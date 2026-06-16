# ==============================================================================
# From Trees to Seas: analysis scripts
#
# Script: 02_wfd_attach_landcover_variables.R
# Stage: WFD ecological condition workflow
#
# Purpose:
#   Attaches land-cover and woodland variables to WFD estuary waterbodies.
#
# Main inputs:
#   WFD waterbody layer, catchment metadata and prepared land-cover rasters/layers.
#
# Main outputs:
#   1_wfd_lc.gpkg, the main WFD ecological condition analysis layer.
#
# Notes:
#   Run after 01_wfd_prepare_catchment_variables.R.
#
# The scripts in this repository reflect the analysis workflow used for the
# report. They are provided for transparency, interpretation and follow-up
# research. They are not packaged software; users may need to update local paths
# and obtain source datasets from the providers listed in the report.
# ==============================================================================

if (dev.cur() > 1) dev.off()
rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(sf)
  library(terra)
  library(tidyverse)
  library(lwgeom)
  library(lubridate)
  library(readr)
})

sf_use_s2(FALSE)
terraOptions(progress = 1)

wd.main <- "C:/Users/benph/Desktop/GIS/OFL_outputs/"
wd.gis  <- "C:/Users/benph/Desktop/GIS/"

###########################################
########## FUNCTIONS AND SET UP ###########
###########################################

RUN_TEST <- FALSE
TEST_N <- 5
TEST_RANDOM <- FALSE
TEST_SEED <- 1
TEST_BUF_M <- c(100)
TEST_TIGHT_CROP <- TRUE

wd.out <- if (RUN_TEST) file.path(wd.main, "tests") else wd.main
dir.create(wd.out, showWarnings = FALSE, recursive = TRUE)

to_bng27700 <- function(x) {
  if (inherits(x, "sf")) {
    if (is.na(sf::st_crs(x)) || sf::st_is_longlat(x)) x <- sf::st_set_crs(x, 4326)
    if (is.na(sf::st_crs(x)$epsg) || sf::st_crs(x)$epsg != 27700) x <- sf::st_transform(x, 27700)
  } else if (inherits(x, c("SpatVector", "SpatRaster"))) {
    if (is.na(terra::crs(x))) terra::crs(x) <- "EPSG:27700"
    if (terra::is.lonlat(x)) x <- terra::project(x, "EPSG:27700")
    if (!terra::is.lonlat(x) && terra::crs(x) != "EPSG:27700") x <- terra::project(x, "EPSG:27700")
  }
  x
}

##########################################
########## INPUTS AND METADATA ###########
##########################################

ws_meta_files <- file.path(wd.main, "1_ws_meta.gpkg")
ws_meta_file <- ws_meta_files[file.exists(ws_meta_files)][1]
if (is.na(ws_meta_file)) stop("No ws_meta file found in wd.main: ", wd.main)

prefix_tag <- "1_lc_"

ws <- sf::st_read(ws_meta_file, quiet = TRUE) |> to_bng27700()

wfd <- sf::st_read(
  file.path(wd.gis, "Marine", "Water Framework Directive", "combined_wfd_eng_wal_sco.gpkg"),
  layer = "wfd_combined",
  quiet = TRUE
) |>
  to_bng27700() |>
  mutate(
    ecological_status = str_squish(ecological_status),
    eco_scale = case_when(
      ecological_status %in% c("High", "Good", "Moderate", "Poor", "Bad") ~ "status",
      ecological_status %in% c("Good ecological potential", "Moderate ecological potential") ~ "potential",
      ecological_status %in% c("Not assessed", "Not Assessed") ~ "not_assessed",
      is.na(ecological_status) ~ "not_assessed",
      TRUE ~ "other"
    ),
    eco_good_or_better = case_when(
      ecological_status %in% c("High", "Good") ~ TRUE,
      ecological_status %in% c("Moderate", "Poor", "Bad") ~ FALSE,
      ecological_status %in% c("Good ecological potential") ~ TRUE,
      ecological_status %in% c("Moderate ecological potential") ~ FALSE,
      TRUE ~ NA
    )
  )

############################################
########## WS -> WFD LANDCOVER JOIN ########
############################################

lc_cols <- names(ws)[str_detect(names(ws), "^ws_") & map_lgl(ws, is.numeric) & !names(ws) %in% c("ws_area_km2")]
if (length(lc_cols) == 0) stop("No numeric ws_* columns found in ws_meta file: ", ws_meta_file)

pairs_sf <- sf::st_intersection(
  ws  |> select(ws_id, ws_area_km2, all_of(lc_cols)),
  wfd |> select(waterbody_id)
)

pairs_sf$int_area_km2 <- as.numeric(sf::st_area(pairs_sf)) / 1e6

wfd$waterbody_area_km2 <- as.numeric(sf::st_area(wfd)) / 1e6

wfd_area_lookup <- wfd |>
  sf::st_drop_geometry() |>
  select(waterbody_id, waterbody_area_km2)

pairs <- pairs_sf |>
  sf::st_drop_geometry() |>
  left_join(wfd_area_lookup, by = "waterbody_id") |>
  mutate(
    overlap_prop_wfd = int_area_km2 / waterbody_area_km2
  )

wfd_lc <- pairs |>
  distinct(waterbody_id, ws_id, .keep_all = TRUE) |>
  mutate(ws_area_weight_km2 = int_area_km2) |>
  group_by(waterbody_id) |>
  summarise(
    across(
      all_of(lc_cols),
      ~ weighted.mean(.x, ws_area_weight_km2, na.rm = TRUE)
    ),
    ws_area_km2 = sum(ws_area_km2, na.rm = TRUE),
    .groups = "drop"
  )

wfd_base <- wfd |>
  filter(waterbody_type == "Transitional") |>
  sf::st_make_valid() |>
  sf::st_collection_extract("POLYGON")

wfd_base <- wfd_base[!sf::st_is_empty(sf::st_geometry(wfd_base)), , drop = FALSE]
wfd_base$wfd_row_id <- seq_len(nrow(wfd_base))

if (RUN_TEST) {
  if (TEST_RANDOM) {
    set.seed(TEST_SEED)
    keep_ids <- sample(wfd_base$wfd_row_id, size = min(TEST_N, nrow(wfd_base)))
    wfd_base <- wfd_base |> filter(wfd_row_id %in% keep_ids)
  } else {
    wfd_base <- wfd_base |> slice_head(n = min(TEST_N, nrow(wfd_base)))
  }
  wfd_base$wfd_row_id <- seq_len(nrow(wfd_base))
}

out_wfd_gpkg <- file.path(wd.out, "1_wfd.gpkg")
sf::st_write(wfd_base |> select(-wfd_row_id), out_wfd_gpkg, layer = "wfd", delete_dsn = TRUE, quiet = TRUE)

wfd <- wfd_base |>
  left_join(wfd_lc, by = "waterbody_id")

############################################
########## LAND MASK AND RASTER STACK ######
############################################

land_path <- file.path(wd.gis, "Ordnance Survey", "boundaryline", "historic_european_region_region.shp")
studyarea <- sf::st_read(land_path, quiet = TRUE) |> to_bng27700() |> sf::st_make_valid()

land_union_geom <- sf::st_union(sf::st_geometry(studyarea))
land_union <- sf::st_as_sf(sf::st_sfc(land_union_geom, crs = sf::st_crs(studyarea)))
land_union <- land_union[!sf::st_is_empty(sf::st_geometry(land_union)), , drop = FALSE]
land_v <- terra::vect(land_union)

raster_files <- c(
  file.path(wd.main, paste0(prefix_tag, "anc.tif")),
  file.path(wd.main, paste0(prefix_tag, "nfi_broadleaf.tif")),
  file.path(wd.main, paste0(prefix_tag, "nfi_conifer.tif")),
  file.path(wd.main, paste0(prefix_tag, "lcm_arable.tif")),
  file.path(wd.main, paste0(prefix_tag, "lcm_impgrass.tif")),
  file.path(wd.main, paste0(prefix_tag, "lcm_urb.tif")),
  file.path(wd.main, paste0(prefix_tag, "lcm_suburb.tif"))
)

missing <- raster_files[!file.exists(raster_files)]
if (length(missing) > 0) stop("Missing required raster(s):\n", paste(missing, collapse = "\n"))

raster_names <- tools::file_path_sans_ext(basename(raster_files)) |>
  (\(x) sub(paste0("^", prefix_tag), "", x))()

r_stack <- terra::rast(raster_files)
names(r_stack) <- raster_names

r_stack <- to_bng27700(r_stack)
if (terra::crs(r_stack) != terra::crs(land_v)) r_stack <- terra::project(r_stack, terra::crs(land_v), method = "near")
r_stack <- terra::crop(r_stack, terra::ext(land_v))
r_stack <- terra::mask(r_stack, land_v)

############################################
########## VECTORS AND BUFFER SETUP ########
############################################

wfd_v <- terra::vect(wfd)
wfd_v <- terra::aggregate(wfd_v, by = "wfd_row_id", dissolve = TRUE)

wfd_union_v <- terra::aggregate(wfd_v, dissolve = TRUE)
land_only_v <- terra::erase(land_v, wfd_union_v)

buf_m <- c(100, 250, 1000, 2500)
if (RUN_TEST) buf_m <- TEST_BUF_M

if (RUN_TEST && TEST_TIGHT_CROP) {
  maxbuf <- max(buf_m)
  ext_tight <- terra::ext(terra::buffer(wfd_v, width = maxbuf))
  r_stack <- terra::crop(r_stack, ext_tight)
  land_only_v <- terra::crop(land_only_v, ext_tight)
}

##########################################
########## BUFFER EXTRACTION #############
##########################################

extract_buf_stats <- function(d) {
  message("--- Buffer ", d, " m ---")

  v_clip <- terra::intersect(terra::buffer(wfd_v, width = d), land_only_v)

  if (is.null(v_clip) || nrow(v_clip) == 0) {
    out <- as_tibble(matrix(NA_real_, nrow = nrow(wfd), ncol = nlyr(r_stack)))
    names(out) <- paste0("rip_", names(r_stack), "_", d, "m")
    return(bind_cols(tibble(wfd_row_id = wfd$wfd_row_id), out))
  }

  v_clip <- terra::aggregate(v_clip, by = "wfd_row_id", dissolve = TRUE)

  ex_all <- terra::extract(
    r_stack,
    v_clip,
    fun = mean,
    weights = TRUE,
    exact = TRUE,
    na.rm = TRUE
  )

  out <- as_tibble(ex_all[, -1, drop = FALSE])
  names(out) <- paste0("rip_", names(r_stack), "_", d, "m")
  bind_cols(tibble(wfd_row_id = v_clip$wfd_row_id), out)
}

buf_stats <- reduce(map(buf_m, extract_buf_stats), left_join, by = "wfd_row_id")

wfd_out <- wfd |>
  left_join(buf_stats, by = "wfd_row_id") |>
  select(-wfd_row_id)

##################################
########## OUTPUT ################
##################################

out_gpkg <- file.path(wd.out, "1_wfd_lc.gpkg")
sf::st_write(wfd_out, out_gpkg, layer = "wfd_lc", delete_dsn = TRUE, quiet = TRUE)
