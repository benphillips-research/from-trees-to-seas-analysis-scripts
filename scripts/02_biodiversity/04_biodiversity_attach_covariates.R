# ==============================================================================
# From Trees to Seas: analysis scripts
#
# Script: 04_biodiversity_attach_covariates.R
# Stage: Biodiversity workflow
#
# Purpose:
#   Attaches spatial covariates to plankton, benthic invertebrate and fish sample metadata.
#
# Main inputs:
#   Prepared biodiversity sample metadata and covariate rasters/layers.
#
# Main outputs:
#   Taxon-specific sample-level covariate GeoPackages used by the biodiversity models.
#
# Notes:
#   Run after 03_biodiversity_prepare_covariates.R.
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

subset_mode <- "A"
prefix_tag <- paste0("2_", subset_mode, "_")

read_with_prefix <- function(filename) {
  st_read(file.path(wd.main, paste0(prefix_tag, filename)), quiet = TRUE)
}

to_bng27700 <- function(x) {
  if (inherits(x, "sf")) {
    if (is.na(st_crs(x))) stop("CRS is NA on sf object")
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

extract_stack_chunked <- function(r, v, chunk = 150000) {
  n <- nrow(v)
  if (n <= chunk) return(terra::extract(r, v, ID = FALSE))
  idx <- split(seq_len(n), ceiling(seq_len(n) / chunk))
  out <- vector("list", length(idx))
  for (k in seq_along(idx)) {
    out[[k]] <- terra::extract(r, v[idx[[k]], ], ID = FALSE)
    gc()
  }
  do.call(rbind, out)
}

group_rasters_by_geom <- function(files, nm) {
  if (length(files) == 0) stop("No raster files supplied to group_rasters_by_geom().")
  if (length(files) != length(nm)) stop("files and nm must be the same length in group_rasters_by_geom().")
  if (any(!file.exists(files))) stop("Some raster files do not exist:\n", paste(files[!file.exists(files)], collapse = "\n"))

  reps <- list()
  grp <- integer(length(files))

  for (i in seq_along(files)) {
    ri <- terra::rast(files[i])
    if (length(reps) == 0) {
      reps[[1]] <- ri
      grp[i] <- 1L
    } else {
      placed <- FALSE
      for (g in seq_along(reps)) {
        if (terra::compareGeom(ri, reps[[g]], stopOnError = FALSE)) {
          grp[i] <- g
          placed <- TRUE
          break
        }
      }
      if (!placed) {
        reps[[length(reps) + 1L]] <- ri
        grp[i] <- length(reps)
      }
    }
    rm(ri)
    if (i %% 50 == 0) gc()
  }

  split_idx <- split(seq_along(files), grp)

  stacks <- lapply(split_idx, function(ix) {
    s <- terra::rast(files[ix])
    names(s) <- nm[ix]
    s
  })

  stacks
}

add_salinity_zone <- function(pts, salinity_zone, studyarea) {
  pts <- st_transform(pts, 27700)
  salinity_zone <- st_transform(salinity_zone, 27700)
  studyarea <- st_transform(studyarea, 27700)

  inside_sal_list <- st_within(pts, salinity_zone)
  inside_sal <- lengths(inside_sal_list) > 0

  inside_sa <- lengths(st_within(pts, studyarea)) > 0
  pts$salinity_zone_within <- inside_sal | inside_sa

  pts$salinity_zone <- NA_character_
  pts$salinity_zone[inside_sal] <- salinity_zone$salinity_zone[
    sapply(inside_sal_list[inside_sal], `[`, 1)
  ]

  missing <- !inside_sal
  if (any(missing)) {
    nn <- st_nearest_feature(pts[missing, ], salinity_zone)
    pts$salinity_zone[missing] <- salinity_zone$salinity_zone[nn]
  }

  pts
}

add_covariates <- function(sf_obj, salinity_zone, depth_m, rasters_grouped, studyarea,
                           shore_bnd = NULL, chunk_pts = 200000, chunk_extract = 150000) {
  sf_obj <- st_transform(sf_obj, 27700)
  salinity_zone <- st_transform(salinity_zone, 27700)
  studyarea <- st_transform(studyarea, 27700)

  if (is.null(shore_bnd)) shore_bnd <- st_boundary(st_union(studyarea))

  sf_obj <- add_salinity_zone(sf_obj, salinity_zone, studyarea)

  inside_sa <- lengths(st_within(sf_obj, studyarea)) > 0
  d <- numeric(nrow(sf_obj))
  d[inside_sa] <- 0

  idx <- which(!inside_sa)
  if (length(idx)) {
    groups <- split(idx, ceiling(seq_along(idx) / chunk_pts))
    for (g in groups) {
      dd <- st_distance(sf_obj[g, ], shore_bnd)
      d[g] <- as.numeric(dd[, 1])
      rm(dd)
      gc()
    }
  }
  sf_obj$shore_m <- round(d)

  v <- terra::vect(sf_obj)
  sf_obj$depth_m <- terra::extract(depth_m, v, ID = FALSE)[, 1]
  sf_obj$depth_m <- -sf_obj$depth_m
  sf_obj$depth_na <- is.na(sf_obj$depth_m)
  sf_obj$depth_m[is.na(sf_obj$depth_m)] <- 0

  for (s in rasters_grouped) {
    vals <- extract_stack_chunked(s, v, chunk = chunk_extract)
    sf_obj <- dplyr::bind_cols(sf_obj, tibble::as_tibble(as.data.frame(vals)))
    rm(vals)
    gc()
  }

  sf_obj
}

spatial_attach_nearest <- function(pts_sf, poly_sf, cols,
                                   out_id = NULL, poly_id_col = NULL,
                                   out_inside = NULL, chunk_pts = 200000) {
  pts_sf  <- st_transform(pts_sf, 27700)
  poly_sf <- st_transform(poly_sf, 27700)

  geom_col <- attr(poly_sf, "sf_column")
  cols <- intersect(cols, setdiff(names(poly_sf), geom_col))

  poly_attr <- st_drop_geometry(poly_sf)

  if (!is.null(out_id)) {
    if (is.null(poly_id_col) || !(poly_id_col %in% names(poly_attr))) stop("poly_id_col not found in poly_sf")
    pts_sf[[out_id]] <- NA
  }
  if (!is.null(out_inside)) {
    pts_sf[[out_inside]] <- FALSE
  }
  for (cc in cols) pts_sf[[cc]] <- NA

  n <- nrow(pts_sf)
  idx_groups <- split(seq_len(n), ceiling(seq_len(n) / chunk_pts))

  for (g in idx_groups) {
    inside_list <- st_within(pts_sf[g, ], poly_sf)
    has_poly <- lengths(inside_list) > 0

    if (any(has_poly)) {
      poly_ix <- sapply(inside_list[has_poly], `[`, 1)
      rows_pts <- g[has_poly]
      if (!is.null(out_id)) pts_sf[[out_id]][rows_pts] <- poly_attr[[poly_id_col]][poly_ix]
      if (!is.null(out_inside)) pts_sf[[out_inside]][rows_pts] <- TRUE
      for (cc in cols) pts_sf[[cc]][rows_pts] <- poly_attr[[cc]][poly_ix]
    }

    missing <- !has_poly
    if (any(missing)) {
      nn <- st_nearest_feature(pts_sf[g[missing], ], poly_sf)
      rows_pts <- g[missing]
      if (!is.null(out_id)) pts_sf[[out_id]][rows_pts] <- poly_attr[[poly_id_col]][nn]
      for (cc in cols) pts_sf[[cc]][rows_pts] <- poly_attr[[cc]][nn]
    }

    gc()
  }

  pts_sf
}

add_habitat_priority <- function(sf_obj, r_ukseamap, lut_ukseamap, r_lcm, lut_lcm, r_corine = NULL, lut_corine = NULL) {
  sf_obj <- st_transform(sf_obj, 27700)
  v <- terra::vect(sf_obj)

  uk_id <- terra::extract(r_ukseamap, v, ID = FALSE)[, 1]

  sf_obj$habitat_source <- NA_character_
  sf_obj$habitat_code   <- NA_character_
  sf_obj$habitat_name   <- NA_character_

  sf_obj$ukseamap_class_id <- as.integer(uk_id)
  sf_obj <- sf_obj |>
    dplyr::left_join(lut_ukseamap, by = c("ukseamap_class_id" = "class_id"))

  ok_uk <- !is.na(sf_obj$ukseamap_class_id)
  sf_obj$habitat_source[ok_uk] <- "UKSeaMap"
  sf_obj$habitat_code[ok_uk] <- sf_obj$ukseamap_code[ok_uk]
  sf_obj$habitat_name[ok_uk] <- sf_obj$ukseamap_name[ok_uk]

  need_lcm <- is.na(sf_obj$habitat_source)
  if (any(need_lcm)) {
    lcm_code <- terra::extract(r_lcm, v, ID = FALSE)[, 1]
    lcm_code <- as.integer(lcm_code)
    lcm_name <- lut_lcm$lcm_name[match(lcm_code, lut_lcm$lcm_code)]

    ok <- need_lcm & !is.na(lcm_code)
    sf_obj$habitat_source[ok] <- "LCM2024"
    sf_obj$habitat_code[ok] <- as.character(lcm_code[ok])
    sf_obj$habitat_name[ok] <- dplyr::coalesce(lcm_name[ok], paste0("LCM_", lcm_code[ok]))
  }

  need_cor <- is.na(sf_obj$habitat_source)
  if (!is.null(r_corine) && any(need_cor)) {
    cor_code <- terra::extract(r_corine, v, ID = FALSE)[, 1]
    cor_code <- as.integer(cor_code)
    cor_name <- lut_corine$corine_name[match(cor_code, lut_corine$corine_code)]

    ok <- need_cor & !is.na(cor_code)
    sf_obj$habitat_source[ok] <- "CORINE2018"
    sf_obj$habitat_code[ok] <- as.character(cor_code[ok])
    sf_obj$habitat_name[ok] <- dplyr::coalesce(cor_name[ok], paste0("CORINE_", cor_code[ok]))
  }

  still_missing <- is.na(sf_obj$habitat_source)
  if (any(still_missing)) {
    sf_obj$habitat_source[still_missing] <- "Unknown"
    sf_obj$habitat_name[still_missing] <- "Unknown"
  }

  sf_obj
}

#########################################
######## STUDY AREA AND GRID ###########
#########################################

studyarea  <- read_with_prefix("studyarea.gpkg") |> to_bng27700()

buf_file <- file.path(wd.main, paste0(prefix_tag, "studyarea_buf5km.gpkg"))
if (file.exists(buf_file)) {
  studyarea_buf5km <- st_read(buf_file, quiet = TRUE) |> to_bng27700()
} else {
  studyarea_buf5km <- vect(studyarea) |> buffer(width = 5000) |> st_as_sf() |> to_bng27700()
  st_write(studyarea_buf5km, buf_file, delete_dsn = TRUE, quiet = TRUE)
}

base_res <- 50
bng_grid <- rast(ext(0, 700000, 0, 1300000), resolution = base_res, crs = "EPSG:27700")
mask_v <- vect(studyarea_buf5km)
grid_base <- if (subset_mode %in% c("B", "C")) crop(bng_grid, ext(mask_v), snap = "out") else bng_grid
rm(bng_grid)
gc()

#########################################
######### STATIC COVARIATE DATA #########
#########################################

depth_path <- file.path(wd.gis, "Marine/EMODnet_Bathymetry_GB/EMODnet_depth_BNG_100m.tif")
stopifnot(file.exists(depth_path))

depth_m <- rast(depth_path) |>
  crop(vect(studyarea_buf5km)) |>
  round()

sal_path <- file.path(wd.gis, "Marine/estuarine_salinity_zones/TidalFresh_Zones_Shapefile.shp")
stopifnot(file.exists(sal_path))

salinity_zone <- st_read(sal_path, quiet = TRUE) |>
  to_bng27700() |>
  st_crop(studyarea_buf5km) |>
  dplyr::rename(salinity_zone = Zone)

ws_path <- file.path(wd.main, "1_ws_meta.gpkg")
stopifnot(file.exists(ws_path))

ws_meta <- st_read(ws_path, quiet = TRUE) |> to_bng27700()

##########################################
######### LAND COVER RASTER STACKS #######
##########################################

lookup_csv <- file.path(wd.main, paste0(prefix_tag, "covariate_lookup.csv"))

if (file.exists(lookup_csv)) {
  cov_lut <- readr::read_csv(lookup_csv, show_col_types = FALSE) |> dplyr::as_tibble()

  file_col <- dplyr::coalesce(
    intersect(names(cov_lut), c("file", "filepath", "path", "raster_file", "filename"))[1],
    NA_character_
  )
  name_col <- dplyr::coalesce(
    intersect(names(cov_lut), c("name", "covariate", "covariate_name", "raster_name", "var"))[1],
    NA_character_
  )

  if (is.na(file_col) || is.na(name_col)) {
    stop("Covariate lookup table must contain file/path and name columns: ", lookup_csv)
  }

  raster_files <- cov_lut[[file_col]]
  raster_files <- ifelse(grepl("^[A-Za-z]:/|^/|^\\\\\\\\", raster_files), raster_files, file.path(wd.main, raster_files))

  raster_names <- cov_lut[[name_col]]

  ok <- file.exists(raster_files)
  raster_files <- raster_files[ok]
  raster_names <- raster_names[ok]

  if (length(raster_files) == 0) stop("No raster files found from covariate lookup table: ", lookup_csv)
} else {
  raster_files <- list.files(
    wd.main,
    pattern = paste0("^", prefix_tag, "lc_buf_(nfi|anc|lcm)_.+\\.tif$"),
    full.names = TRUE
  ) |>
    {\(x) grep("_(\\d+m)\\.tif$", x, value = TRUE)}()

  raster_names <- raster_files |>
    basename() |>
    tools::file_path_sans_ext() |>
    (\(x) sub(paste0("^", prefix_tag, "lc_"), "", x))() |>
    (\(x) ifelse(str_starts(x, "buf_"), x, paste0("buf_", x)))()
}

rasters_grouped <- group_rasters_by_geom(raster_files, raster_names)

studyarea_27700 <- st_transform(studyarea, 27700)
shore_bnd_27700 <- st_boundary(st_union(studyarea_27700))

#########################################
######### UKSEAMAP + LCM LOOKUPS ########
#########################################

ukseamap_r_path <- file.path(
  wd.gis, "Marine/UKSeaMap_Predictive_Map_v2025/UKSeaMap_Predictive_v2025_habitat_50m.tif"
)
ukseamap_lut_path <- file.path(
  wd.gis, "Marine/UKSeaMap_Predictive_Map_v2025/UKSeaMap_v2025_lookup.csv"
)

stopifnot(file.exists(ukseamap_r_path))
stopifnot(file.exists(ukseamap_lut_path))

r_ukseamap <- rast(ukseamap_r_path)

lut_ukseamap <- readr::read_csv(ukseamap_lut_path, show_col_types = FALSE) |>
  dplyr::mutate(class_id = as.integer(class_id)) |>
  dplyr::transmute(
    class_id = class_id,
    ukseamap_code = code,
    ukseamap_name = habitat_name
  )

lcm_r_path <- file.path(wd.gis, "Land cover/lcm-2024-25m/gblcm2024_25m.tif")
stopifnot(file.exists(lcm_r_path))

r_lcm <- rast(lcm_r_path) |> subset(1)
if (!compareGeom(r_lcm, grid_base, stopOnError = FALSE)) {
  r_lcm <- project(r_lcm, grid_base, method = "near")
}

lut_lcm <- tibble::tibble(
  lcm_code = as.integer(1:21),
  lcm_name = c(
    "Deciduous woodland",
    "Coniferous woodland",
    "Arable",
    "Improved grassland",
    "Neutral grassland",
    "Calcareous grassland",
    "Acid grassland",
    "Fen",
    "Heather",
    "Heather grassland",
    "Bog",
    "Inland rock",
    "Saltwater",
    "Freshwater",
    "Supralittoral rock",
    "Supralittoral sediment",
    "Littoral rock",
    "Littoral sediment",
    "Saltmarsh",
    "Urban",
    "Suburban"
  )
)

#########################################
######### CORINE LAND COVER 2018 ########
#########################################

corine_tif <- file.path(
  wd.gis,
  "Land cover/u2018_clc2018_v2020_20u1_raster100m/DATA/U2018_CLC2018_V2020_20u1.tif"
)
stopifnot(file.exists(corine_tif))

r_corine_raw <- terra::rast(corine_tif)

mask_v_cor_27700 <- terra::vect(studyarea_buf5km)
mask_v_cor <- terra::project(mask_v_cor_27700, terra::crs(r_corine_raw))

r_corine_aoi <- terra::crop(r_corine_raw, mask_v_cor, snap = "out")
r_corine_aoi <- terra::mask(r_corine_aoi, mask_v_cor)

ct <- terra::cats(r_corine_aoi)[[1]]
val_col <- if ("ID" %in% names(ct)) "ID" else if ("value" %in% names(ct)) "value" else names(ct)[1]
if (!("CODE_18" %in% names(ct))) stop("CORINE category table is missing CODE_18")

rc <- cbind(as.integer(ct[[val_col]]), as.integer(ct[["CODE_18"]]))
r_corine_code <- terra::classify(r_corine_aoi, rcl = rc, others = NA, include.lowest = TRUE, right = NA)

if (!compareGeom(r_corine_code, grid_base, stopOnError = FALSE)) {
  r_corine_code <- terra::project(r_corine_code, grid_base, method = "near")
}

rm(r_corine_raw, r_corine_aoi, mask_v_cor_27700, mask_v_cor, ct, rc, val_col)
gc()

lut_corine <- tibble::tribble(
  ~corine_code, ~corine_name,
  111L, "Continuous urban fabric",
  112L, "Discontinuous urban fabric",
  121L, "Industrial or commercial units",
  122L, "Road and rail networks and associated land",
  123L, "Port areas",
  124L, "Airports",
  131L, "Mineral extraction sites",
  132L, "Dump sites",
  133L, "Construction sites",
  141L, "Green urban areas",
  142L, "Sport and leisure facilities",
  211L, "Non-irrigated arable land",
  212L, "Permanently irrigated land",
  213L, "Rice fields",
  221L, "Vineyards",
  222L, "Fruit trees and berry plantations",
  223L, "Olive groves",
  231L, "Pastures",
  241L, "Annual crops associated with permanent crops",
  242L, "Complex cultivation patterns",
  243L, "Land principally occupied by agriculture with significant areas of natural vegetation",
  244L, "Agro-forestry areas",
  311L, "Broad-leaved forest",
  312L, "Coniferous forest",
  313L, "Mixed forest",
  321L, "Natural grasslands",
  322L, "Moors and heathland",
  323L, "Sclerophyllous vegetation",
  324L, "Transitional woodland-shrub",
  331L, "Beaches dunes sands",
  332L, "Bare rocks",
  333L, "Sparsely vegetated areas",
  334L, "Burnt areas",
  335L, "Glaciers and perpetual snow",
  411L, "Inland marshes",
  412L, "Peat bogs",
  421L, "Salt marshes",
  422L, "Salines",
  423L, "Intertidal flats",
  511L, "Water courses",
  512L, "Water bodies",
  521L, "Coastal lagoons",
  522L, "Estuaries",
  523L, "Sea and ocean",
  999L, "NODATA"
) |>
  dplyr::rename(corine_code = corine_code, corine_name = corine_name)

###########################################
######### COLLAPSE MARINE HABITATS ########
###########################################

habitat_collapse_map <- tibble::tribble(
  ~source,       ~from,                     ~to,
  "LCM2024",     "Saltwater",               "Sea",
  "CORINE2018",  "Sea and ocean",           "Sea",
  "CORINE2018",  "Salt marshes",            "Saltmarsh",
  "LCM2024",     "Saltmarsh",               "Saltmarsh",
  "LCM2024",     "Freshwater",              "Freshwater",
  "CORINE2018",  "Water courses",           "Freshwater",
  "CORINE2018",  "Water bodies",            "Freshwater"
)

collapse_habitat <- function(habitat_source, habitat_name, habitat_code) {
  cor_code <- suppressWarnings(as.integer(habitat_code))

  dplyr::case_when(
    habitat_source == "CORINE2018" ~ dplyr::case_when(
      cor_code == 523L ~ "Sea",
      cor_code == 522L ~ "Estuaries",
      cor_code == 521L ~ "Coastal lagoons",
      cor_code == 421L ~ "Saltmarsh",
      cor_code == 423L ~ "Intertidal flats",
      cor_code %in% c(511L, 512L) ~ "Freshwater",
      cor_code == 999L ~ NA_character_,
      TRUE ~ habitat_name
    ),
    habitat_source == "LCM2024" & habitat_name == "Saltwater" ~ "Sea",
    habitat_source == "LCM2024" & habitat_name == "Saltmarsh" ~ "Saltmarsh",
    habitat_source == "LCM2024" & habitat_name == "Freshwater" ~ "Freshwater",
    habitat_source == "LCM2024" & habitat_name %in% c(
      "Supralittoral rock",
      "Supralittoral sediment",
      "Littoral rock",
      "Littoral sediment"
    ) ~ habitat_name,
    TRUE ~ habitat_name
  )
}


##########################################
########## ATTACH MARINE HABITAT #########
##########################################

plankton_meta <- read_with_prefix("bdiv_plankton_meta.gpkg")
inverts_meta  <- read_with_prefix("bdiv_inverts_meta.gpkg")
fish_meta     <- read_with_prefix("bdiv_fish_meta.gpkg")

plankton_meta <- add_habitat_priority(plankton_meta, r_ukseamap, lut_ukseamap, r_lcm, lut_lcm, r_corine_code, lut_corine)
inverts_meta  <- add_habitat_priority(inverts_meta,  r_ukseamap, lut_ukseamap, r_lcm, lut_lcm, r_corine_code, lut_corine)
fish_meta     <- add_habitat_priority(fish_meta,     r_ukseamap, lut_ukseamap, r_lcm, lut_lcm, r_corine_code, lut_corine)

plankton_meta$habitat_group <- collapse_habitat(plankton_meta$habitat_source, plankton_meta$habitat_name, plankton_meta$habitat_code)
inverts_meta$habitat_group  <- collapse_habitat(inverts_meta$habitat_source,  inverts_meta$habitat_name,  inverts_meta$habitat_code)
fish_meta$habitat_group     <- collapse_habitat(fish_meta$habitat_source,     fish_meta$habitat_name,     fish_meta$habitat_code)

##########################################
######### ADD OTHER COVARIATES ###########
##########################################

plankton_meta <- add_covariates(plankton_meta, salinity_zone, depth_m, rasters_grouped, studyarea_27700, shore_bnd = shore_bnd_27700)
inverts_meta  <- add_covariates(inverts_meta,  salinity_zone, depth_m, rasters_grouped, studyarea_27700, shore_bnd = shore_bnd_27700)
fish_meta     <- add_covariates(fish_meta,     salinity_zone, depth_m, rasters_grouped, studyarea_27700, shore_bnd = shore_bnd_27700)

plankton_meta <- plankton_meta |> dplyr::select(-dplyr::any_of(c("ukseamap_class_id","ukseamap_code","ukseamap_name")))
inverts_meta  <- inverts_meta  |> dplyr::select(-dplyr::any_of(c("ukseamap_class_id","ukseamap_code","ukseamap_name")))
fish_meta     <- fish_meta     |> dplyr::select(-dplyr::any_of(c("ukseamap_class_id","ukseamap_code","ukseamap_name")))

##########################################
######### ATTACH WS_META COLUMNS #########
##########################################

stopifnot("ws_id" %in% names(ws_meta))
ws_cols <- setdiff(grep("^ws_", names(ws_meta), value = TRUE), c("ws_id", "ws_name", "ws_area_km2"))

plankton_meta <- spatial_attach_nearest(plankton_meta, ws_meta, cols = ws_cols, out_id = "ws_id", poly_id_col = "ws_id", out_inside = "ws_inside")
inverts_meta  <- spatial_attach_nearest(inverts_meta,  ws_meta, cols = ws_cols, out_id = "ws_id", poly_id_col = "ws_id", out_inside = "ws_inside")
fish_meta     <- spatial_attach_nearest(fish_meta,     ws_meta, cols = ws_cols, out_id = "ws_id", poly_id_col = "ws_id", out_inside = "ws_inside")

##########################################
######### APPEND WFD LANDCOVER  ##########
##########################################

wfd_lc_path <- file.path(wd.main, "1_wfd_lc.gpkg")
stopifnot(file.exists(wfd_lc_path))

wfd_lc <- st_read(wfd_lc_path, quiet = TRUE) |> to_bng27700()
geom_wfd <- attr(wfd_lc, "sf_column")

wfd_vars  <- c("nfi_conifer","nfi_broadleaf","anc","lcm_arable","lcm_impgrass","lcm_urb","lcm_suburb")
wfd_dists <- c("100m","250m","1000m","2500m")
wfd_expected_rip <- as.vector(outer(wfd_vars, wfd_dists, FUN = function(v, d) paste0("rip_", v, "_", d)))

wfd_cols_present <- intersect(wfd_expected_rip, names(wfd_lc))

wfd_lc_keep <- wfd_lc |>
  dplyr::select(dplyr::any_of(wfd_cols_present), dplyr::all_of(geom_wfd)) |>
  sf::st_as_sf()

if (length(wfd_cols_present) > 0) {
  rip_cols <- setdiff(names(wfd_lc_keep), geom_wfd)

  plankton_meta <- spatial_attach_nearest(plankton_meta, wfd_lc_keep, cols = rip_cols)
  inverts_meta  <- spatial_attach_nearest(inverts_meta,  wfd_lc_keep, cols = rip_cols)
  fish_meta     <- spatial_attach_nearest(fish_meta,     wfd_lc_keep, cols = rip_cols)
} else {
  wfd_legacy <- as.vector(outer(wfd_vars, wfd_dists, FUN = function(v, d) paste0(v, "_", d)))
  wfd_legacy_present <- intersect(wfd_legacy, names(wfd_lc))

  if (length(wfd_legacy_present) > 0) {
    wfd_lc_keep <- wfd_lc |>
      dplyr::select(dplyr::any_of(wfd_legacy_present), dplyr::all_of(geom_wfd)) |>
      sf::st_as_sf()

    wfd_lc_keep <- wfd_lc_keep |>
      dplyr::rename_with(
        ~ paste0("rip_", .x),
        .cols = dplyr::all_of(wfd_legacy_present)
      )

    rip_cols <- setdiff(names(wfd_lc_keep), geom_wfd)

    plankton_meta <- spatial_attach_nearest(plankton_meta, wfd_lc_keep, cols = rip_cols)
    inverts_meta  <- spatial_attach_nearest(inverts_meta,  wfd_lc_keep, cols = rip_cols)
    fish_meta     <- spatial_attach_nearest(fish_meta,     wfd_lc_keep, cols = rip_cols)
  } else {
    warning("No expected WFD riparian columns were found in 1_wfd_lc.gpkg; nothing appended.")
  }
}

rm(wfd_lc, wfd_lc_keep, wfd_vars, wfd_dists, wfd_cols_present, wfd_expected_rip, geom_wfd)
if (exists("wfd_legacy")) rm(wfd_legacy)
if (exists("wfd_legacy_present")) rm(wfd_legacy_present)
if (exists("rip_cols")) rm(rip_cols)
if (exists("ws_cols")) rm(ws_cols)
gc()

#########################################
######### WRITE OUTPUTS #################
#########################################

write_st_with_prefix(plankton_meta, "bdiv_plankton_meta_covars.gpkg", delete_dsn = TRUE)
write_st_with_prefix(inverts_meta,  "bdiv_inverts_meta_covars.gpkg",  delete_dsn = TRUE)
write_st_with_prefix(fish_meta,     "bdiv_fish_meta_covars.gpkg",     delete_dsn = TRUE)

rm(r_ukseamap, r_lcm, r_corine_code, depth_m, salinity_zone, ws_meta, rasters_grouped, raster_files, raster_names, studyarea, studyarea_buf5km, studyarea_27700, shore_bnd_27700, grid_base, mask_v, lut_ukseamap, lut_lcm, lut_corine)
gc()
