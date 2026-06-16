# ==============================================================================
# From Trees to Seas: analysis scripts
#
# Script: 01_wfd_prepare_catchment_variables.R
# Stage: WFD ecological condition workflow
#
# Purpose:
#   Prepares catchment-scale raster variables and summaries used in the ecological condition analysis.
#
# Main inputs:
#   Prepared catchment/waterbody layers and source land-cover datasets.
#
# Main outputs:
#   Prefixed land-cover and catchment variable outputs in the project GIS output directory.
#
# Notes:
#   Main WFD data-preparation script. It can be memory intensive because it processes national spatial layers.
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
})

sf_use_s2(FALSE)

terra_tmp <- file.path(tempdir(), "terra_tmp")
dir.create(terra_tmp, showWarnings = FALSE, recursive = TRUE)
terraOptions(progress = 1, memfrac = 0.6, tempdir = terra_tmp)

wd.main <- "C:/Users/benph/Desktop/GIS/OFL_outputs/"
wd.gis  <- "C:/Users/benph/Desktop/GIS/"
dir.create(wd.main, showWarnings = FALSE, recursive = TRUE)

#########################################
######## FUNCTIONS AND SET UP ###########
#########################################

prefix_tag <- "1_"
lc_tag <- "lc_"
prefix_lc <- paste0(prefix_tag, lc_tag)

to_bng27700 <- function(x) {
  if (inherits(x, "sf")) {
    if (is.na(st_crs(x))) stop("CRS is NA on sf object")
    bb <- st_bbox(x)
    looks_like_meters <- all(is.finite(bb)) && max(abs(bb)) > 1000
    if (isTRUE(st_is_longlat(x)) && looks_like_meters) {
      x <- st_set_crs(x, 27700)
    }
    if (!is.na(st_crs(x)$epsg) && st_crs(x)$epsg != 27700) x <- st_transform(x, 27700)
    if (is.na(st_crs(x)$epsg)) x <- st_transform(x, 27700)
  } else if (inherits(x, c("SpatVector", "SpatRaster"))) {
    if (is.na(crs(x))) crs(x) <- "EPSG:27700"
    if (terra::is.lonlat(x) || !grepl("27700", crs(x))) x <- project(x, "EPSG:27700")
  }
  x
}

write_st_with_prefix <- function(obj, filename, ...) {
  st_write(obj, file.path(wd.main, paste0(prefix_tag, filename)), ...)
}

############################################
######## LAND COVER BINARIES (FULL GB) #####
############################################

base_res <- 50
grid_base <- rast(ext(0, 700000, 0, 1300000), res = base_res, crs = "EPSG:27700")

mask_if_needed <- function(r, mask_v) r

############################################
###### NATIONAL FOREST INVENTORY (NFI) #####
############################################

nfi_bin_files <- file.path(wd.main, paste0(prefix_lc, "nfi_", c("broadleaf", "conifer"), ".tif"))
nfi_need_bin <- any(!file.exists(nfi_bin_files))

if (nfi_need_bin) {

  nfi <- st_read(
    file.path(
      wd.gis,
      "Land Cover/National_Forest_Inventory_GB_2021/National_Forest_Inventory_GB_2024.shp"
    ),
    quiet = TRUE
  ) |>
    to_bng27700() |>
    select(-COUNTRY, -Shape__Are, -Shape__Len, -CATEGORY, -Shape_Leng) |>
    st_make_valid() |>
    st_collection_extract("POLYGON") |>
    filter(!st_is_empty(geometry)) |>
    mutate(
      forest_type = dplyr::case_when(
        IFT_IOA %in% c(
          "Broadleaved", "Mixed mainly broadleaved", "Assumed woodland",
          "Low density", "Young trees", "Coppice"
        ) ~ "broadleaf",
        IFT_IOA %in% c(
          "Conifer", "Mixed mainly conifer", "Felled"
        ) ~ "conifer",
        TRUE ~ NA_character_
      )
    ) |>
    filter(!is.na(forest_type)) |>
    select(-IFT_IOA)

  for (wtype in c("broadleaf", "conifer")) {
    bin_file <- file.path(wd.main, paste0(prefix_lc, "nfi_", wtype, ".tif"))
    if (!file.exists(bin_file)) {
      nfi_sub <- dplyr::filter(nfi, forest_type == wtype)

      r_bin <- rasterize(
        vect(nfi_sub),
        grid_base,
        field = 1,
        background = 0
      )
      r_bin[is.na(r_bin)] <- 0

      writeRaster(
        r_bin,
        bin_file,
        overwrite = TRUE,
        wopt = list(datatype = "INT1U", gdal = "COMPRESS=LZW")
      )
      rm(r_bin)
      gc()
    }
  }

  rm(nfi)
  gc()
}

##################################
######## ANCIENT WOODLAND ########
##################################

anc_bin_file <- file.path(wd.main, paste0(prefix_lc, "anc.tif"))
if (!file.exists(anc_bin_file)) {

  anc_v <- terra::vect(file.path(
    wd.gis,
    "Land Cover/Ancient_Woodland/ancient_woodland_gb.gpkg"
  ))
  anc_v <- to_bng27700(anc_v)

  r_bin <- rasterize(
    anc_v,
    grid_base,
    field = 1,
    background = 0
  )
  r_bin[is.na(r_bin)] <- 0

  writeRaster(
    r_bin,
    anc_bin_file,
    overwrite = TRUE,
    wopt = list(datatype = "INT1U", gdal = "COMPRESS=LZW")
  )

  rm(anc_v, r_bin)
  gc()
}

###################################
###### UKCEH LAND COVER MAP #######
###################################

lcm_groups <- list(
  arable      = c(3),
  impgrass    = c(4),
  sngrass     = c(5, 6),
  peatland    = c(11, 8),
  upland      = c(9, 10, 7),
  fwater      = c(14),
  urb         = c(20),
  suburb      = c(21)
)

lcm_bin_files <- file.path(wd.main, paste0(prefix_lc, "lcm_", names(lcm_groups), ".tif"))
lcm_need_bin <- any(!file.exists(lcm_bin_files))

if (lcm_need_bin) {
  lcm <- rast(file.path(
    wd.gis, "Land cover/lcm-2024-25m/gblcm2024_25m.tif"
  )) |>
    subset(1)

  lcm <- ifel(lcm %in% unlist(lcm_groups), lcm, NA)

  lcm_50_file <- file.path(wd.main, paste0(prefix_lc, "lcm_2024_50m_bng.tif"))
  if (!file.exists(lcm_50_file)) {
    lcm50 <- project(
      lcm, grid_base, method = "near",
      filename = lcm_50_file, overwrite = TRUE,
      wopt = list(datatype = "INT2S", gdal = "COMPRESS=LZW")
    )
  } else {
    lcm50 <- rast(lcm_50_file)
  }

  for (grp in names(lcm_groups)) {
    out_file <- file.path(wd.main, paste0(prefix_lc, "lcm_", grp, ".tif"))
    if (!file.exists(out_file)) {
      codes <- lcm_groups[[grp]]
      r_bin <- ifel(lcm50 %in% codes, 1, 0)
      r_bin[is.na(r_bin)] <- 0

      writeRaster(
        r_bin,
        out_file,
        overwrite = TRUE,
        wopt = list(datatype = "INT1U", gdal = "COMPRESS=LZW")
      )
      rm(r_bin)
      gc()
    }
  }

  rm(lcm, lcm50)
  gc()
}

#################################
####### ESTUARY CATCHMENTS ######
#################################

ws_meta_name <- "ws_meta.gpkg"
ws_meta_file <- file.path(wd.main, paste0(prefix_tag, ws_meta_name))

studyarea_name <- "studyarea.gpkg"
studyarea_file <- file.path(wd.main, paste0(prefix_tag, studyarea_name))

ws_path <- file.path(wd.gis, "Land cover/Catchments/MDRExternalStorage.Recordset_12839.shp")

terra_tmp <- file.path(wd.main, "terra_tmp")
dir.create(terra_tmp, showWarnings = FALSE, recursive = TRUE)

terra::terraOptions(tempdir = terra_tmp, progress = 1, memfrac = 0.8)
try(terra::terraOptions(threads = TRUE), silent = TRUE)
sf::sf_use_s2(FALSE)

.nan_to_na <- function(df) {
  for (nm in names(df)) {
    if (is.numeric(df[[nm]])) df[[nm]][is.nan(df[[nm]])] <- NA_real_
  }
  df
}

.crop_mask <- function(r, v) {
  r2 <- terra::crop(r, terra::ext(v), snap = "out")
  terra::mask(r2, v)
}

ws_sf <- sf::st_read(ws_path, quiet = TRUE) |>
  to_bng27700()
ws_sf <- ws_sf[!sf::st_is_empty(ws_sf), , drop = FALSE]

if (!file.exists(studyarea_file)) {

  ws_bbox_wkt <- sf::st_as_text(sf::st_as_sfc(sf::st_bbox(ws_sf), crs = sf::st_crs(ws_sf)))

  lpa_path <- file.path(
    wd.gis,
    "Office for National Statistics",
    "Local_Planning_Authorities_April_2022_UK_BFC_v2_8692974790853135041.gpkg"
  )

  lpa_geom <- sf::st_read(
    lpa_path,
    layer = sf::st_layers(lpa_path)$name[1],
    wkt_filter = ws_bbox_wkt,
    quiet = TRUE
  ) |>
    to_bng27700() |>
    sf::st_geometry()

  lpa_geom <- lpa_geom[!sf::st_is_empty(lpa_geom)]
  lpa_geom <- sf::st_make_valid(lpa_geom)

  ws_union <- sf::st_unary_union(sf::st_make_valid(sf::st_geometry(ws_sf)))

  studyarea_geom <- try(sf::st_intersection(lpa_geom, ws_union), silent = TRUE)
  if (inherits(studyarea_geom, "try-error")) {
    lpa_geom2 <- sf::st_buffer(lpa_geom, 0)
    ws_union2 <- sf::st_buffer(ws_union, 0)
    studyarea_geom <- sf::st_intersection(lpa_geom2, ws_union2)
  }

  studyarea_geom <- studyarea_geom[!sf::st_is_empty(studyarea_geom)]
  studyarea_geom <- sf::st_make_valid(studyarea_geom)
  studyarea_geom <- sf::st_collection_extract(studyarea_geom, "POLYGON", warn = FALSE)
  studyarea_geom <- sf::st_unary_union(studyarea_geom)

  sf::st_write(sf::st_as_sf(studyarea_geom), studyarea_file, delete_dsn = TRUE, quiet = TRUE)

  rm(lpa_geom, ws_union, ws_bbox_wkt, studyarea_geom)
  gc()
}

studyarea <- sf::st_read(studyarea_file, quiet = TRUE)
studyarea_u <- sf::st_union(sf::st_geometry(studyarea))
studyarea_sf_u <- sf::st_as_sf(studyarea_u)
studyarea_v <- terra::vect(studyarea_sf_u)

if (!file.exists(ws_meta_file)) {

  keep <- sf::st_intersects(ws_sf, studyarea_sf_u, sparse = FALSE)
  ws <- ws_sf[keep, , drop = FALSE]

  ws <- ws |>
    dplyr::rename(
      ws_id   = ESW_CatID,
      ws_name = ESW_CNAM
    ) |>
    dplyr::mutate(
      ws_id = as.character(ws_id),
      ws_area_km2 = round(as.numeric(Shape_Area) / 1e6, 2)
    ) |>
    dplyr::select(-COUNT_S_ID, -Shape_Leng, -Shape_Area)

  v_ws <- terra::vect(ws)

  r_base_files <- c(
    file.path(wd.main, paste0(prefix_lc, "nfi_broadleaf.tif")),
    file.path(wd.main, paste0(prefix_lc, "nfi_conifer.tif")),
    file.path(wd.main, paste0(prefix_lc, "anc.tif"))
  )

  r_base <- terra::rast(r_base_files)
  names(r_base) <- c("ws_nfi_broadleaf", "ws_nfi_conifer", "ws_anc")

  r_base_m <- .crop_mask(r_base, studyarea_v)

  z_base <- terra::extract(r_base_m, v_ws, fun = mean, na.rm = TRUE)
  z_base <- .nan_to_na(as.data.frame(z_base))

  base_by_ws <- tibble::tibble(
    ws_id = ws$ws_id,
    ws_nfi_broadleaf = z_base$ws_nfi_broadleaf,
    ws_nfi_conifer   = z_base$ws_nfi_conifer,
    ws_anc           = z_base$ws_anc
  )

  lcm_names <- names(lcm_groups)
  lcm_files <- file.path(wd.main, paste0(prefix_lc, "lcm_", lcm_names, ".tif"))

  r_lcm <- terra::rast(lcm_files)
  names(r_lcm) <- paste0("ws_lcm_", lcm_names)

  r_lcm_m <- .crop_mask(r_lcm, studyarea_v)

  z_lcm <- terra::extract(r_lcm_m, v_ws, fun = mean, na.rm = TRUE)
  z_lcm <- .nan_to_na(as.data.frame(z_lcm))

  lcm_by_ws <- tibble::tibble(ws_id = ws$ws_id) |>
    dplyr::bind_cols(tibble::as_tibble(z_lcm[, -1, drop = FALSE]))

  ws_meta <- ws |>
    dplyr::select(ws_id, ws_name, ws_area_km2, geometry) |>
    dplyr::left_join(base_by_ws, by = "ws_id") |>
    dplyr::left_join(lcm_by_ws,  by = "ws_id") |>
    dplyr::mutate(dplyr::across(where(is.numeric), ~ tidyr::replace_na(.x, 0)))

  write_st_with_prefix(
    ws_meta,
    ws_meta_name,
    delete_layer = TRUE,
    quiet = TRUE
  )

  rm(ws, ws_meta, base_by_ws, lcm_by_ws, v_ws, r_base, r_lcm, r_base_m, r_lcm_m,
     z_base, z_lcm, studyarea, studyarea_u, studyarea_sf_u, studyarea_v, ws_sf, keep,
     terra_tmp)
  gc()

} else {
  message("1_ws_meta.gpkg already exists: ", ws_meta_file)
}
