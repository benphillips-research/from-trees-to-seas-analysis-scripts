# ==============================================================================
# From Trees to Seas: analysis scripts
#
# Script: 03_biodiversity_prepare_covariates.R
# Stage: Biodiversity workflow
#
# Purpose:
#   Prepares spatial covariate rasters/layers for the biodiversity analysis.
#
# Main inputs:
#   Study-area layer and source land-cover/covariate datasets.
#
# Main outputs:
#   Prepared covariate rasters/layers in the project GIS output directory.
#
# Notes:
#   Default subset mode is A (England), matching the main biodiversity analysis.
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

Sys.setenv(OMP_NUM_THREADS = "1")
Sys.setenv(OPENBLAS_NUM_THREADS = "1")
Sys.setenv(MKL_NUM_THREADS = "1")

terra_tmp <- file.path(tempdir(), "terra_tmp")
dir.create(terra_tmp, showWarnings = FALSE, recursive = TRUE)
terraOptions(
  progress = 1,
  memfrac = 0.6,
  tempdir = terra_tmp,
  todisk = TRUE
)

wd.main <- "C:/Users/benph/Desktop/GIS/OFL_outputs/"
wd.gis  <- "C:/Users/benph/Desktop/GIS/"
dir.create(wd.main, showWarnings = FALSE, recursive = TRUE)

#########################################
######## FUNCTIONS AND SET UP ###########
#########################################

subset_mode <- "A"
prefix_tag <- paste0("2_", subset_mode, "_")
lc_tag <- "lc_"
prefix_lc <- paste0(prefix_tag, lc_tag)

read_with_prefix <- function(filename) {
  st_read(file.path(wd.main, paste0(prefix_tag, filename)), quiet = TRUE)
}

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

studyarea  <- read_with_prefix("studyarea.gpkg") |> to_bng27700()

buf_file <- file.path(wd.main, paste0(prefix_tag, "studyarea_buf5km.gpkg"))

if (file.exists(buf_file)) {
  studyarea_buf5km <- st_read(buf_file, quiet = TRUE) |> to_bng27700()
} else {
  studyarea_buf5km <- vect(studyarea) |> buffer(width = 5000) |> st_as_sf() |> to_bng27700()
  st_write(studyarea_buf5km, buf_file, delete_dsn = TRUE, quiet = TRUE)
}

read_sf_subset <- function(dsn, ...) {
  x <- st_read(dsn, quiet = TRUE, ...)
  x <- to_bng27700(x)
  if (subset_mode %in% c("B", "C")) {
    x <- st_crop(x, studyarea_buf5km)
  }
  x
}

write_st_with_prefix <- function(obj, filename, ...) {
  st_write(obj, file.path(wd.main, paste0(prefix_tag, filename)), ...)
}

write_raster_with_prefix <- function(r, filename, ...) {
  writeRaster(r, file.path(wd.main, paste0(prefix_tag, filename)), ...)
}

out_raster_path <- function(filename) file.path(wd.main, paste0(prefix_tag, filename))

######################################
########  BATHYMETRY / DEPTH  ########
######################################

tiles_dir <- file.path(wd.gis, "Marine/EMODnet_Bathymetry_GB")
tile_files <- file.path(tiles_dir, c("D3_2024.tif", "D4_2024.tif", "E3_2024.tif", "E4_2024.tif"))

out_path <- file.path(wd.gis, "Marine/EMODnet_Bathymetry_GB/EMODnet_depth_BNG_100m.tif")

if (!file.exists(out_path)) {

  stopifnot(all(file.exists(tile_files)))

  gb_bbox_ll <- ext(-8.8, 2.2, 49.8, 61.2)

  bb_ll <- vect(rbind(
    c(xmin(gb_bbox_ll), ymin(gb_bbox_ll)),
    c(xmin(gb_bbox_ll), ymax(gb_bbox_ll)),
    c(xmax(gb_bbox_ll), ymax(gb_bbox_ll)),
    c(xmax(gb_bbox_ll), ymin(gb_bbox_ll)),
    c(xmin(gb_bbox_ll), ymin(gb_bbox_ll))
  ), type = "polygons", crs = "EPSG:4326")

  rs <- lapply(tile_files, rast)

  bb <- if (same.crs(rs[[1]], "EPSG:4326")) bb_ll else project(bb_ll, crs(rs[[1]]))
  rs <- lapply(rs, crop, y = bb)

  r <- do.call(merge, rs)

  g <- rast(ext(0, 700000, 0, 1300000), res = 100, crs = "EPSG:27700")
  r_bng_100m <- project(r, g, method = "bilinear")

  writeRaster(
    r_bng_100m, out_path, overwrite = TRUE,
    wopt = list(datatype = "FLT4S", gdal = c("COMPRESS=LZW", "BIGTIFF=YES"))
  )

  rm(rs, r, g, r_bng_100m, bb, bb_ll)
  gc()
}

rm(tile_files, out_path, tiles_dir)
gc()

#################################
######## LAND COVER DATA ########
#################################

base_res <- 50
radii <- c(100, 250, 1000, 2500)
aggs  <- c(1, 2, 5, 10)

bng_grid <- rast(ext(0, 700000, 0, 1300000), res = base_res, crs = "EPSG:27700")

mask_v <- vect(studyarea_buf5km)
grid_base <- if (subset_mode %in% c("B", "C")) crop(bng_grid, ext(mask_v), snap = "out") else bng_grid

grid_templates <- map(set_names(aggs), \(f) {
  if (f == 1) grid_base else aggregate(grid_base, fact = f)
})

mask_if_needed <- function(r, mask_v) {
  if (subset_mode %in% c("B", "C")) {
    r <- crop(r, mask_v) |> mask(mask_v)
  }
  r
}

make_rasters <- function(r_bin, mask_v, prefix) {
  maxr <- max(radii)
  proc_v <- terra::buffer(mask_v, width = maxr)

  r0 <- crop(r_bin, proc_v, snap = "out")
  r0[is.na(r0)] <- 0

  out <- vector("list", length(radii))
  names(out) <- paste0(prefix, "_", radii, "m")

  for (i in seq_along(radii)) {
    rr  <- radii[i]
    agg <- aggs[i]
    out_file <- out_raster_path(sprintf("%s_%dm.tif", prefix, rr))

    if (file.exists(out_file)) {
      out[[i]] <- rast(out_file)
      next
    }

    tpl <- grid_templates[[as.character(agg)]]
    tpl <- crop(tpl, proc_v, snap = "out")

    r_coarse <- resample(r0, tpl, method = "near")
    r_coarse[is.na(r_coarse)] <- 0

    w <- focalMat(r_coarse, d = rr, type = "circle")

    tmp_f <- file.path(terraOptions()$tempdir, sprintf("focal_%s_%dm.tif", prefix, rr))

    r_f <- focal(
      r_coarse, w = w, fun = mean,
      na.policy = "omit", expand = FALSE,
      filename = tmp_f, overwrite = TRUE,
      wopt = list(datatype = "FLT4S", gdal = c("BIGTIFF=YES"))
    )

    r_out <- crop(r_f, mask_v, snap = "out")
    r_out <- mask(r_out, mask_v)

    writeRaster(
      r_out,
      out_raster_path(sprintf("%s_%dm.tif", prefix, rr)),
      overwrite = TRUE,
      wopt = list(datatype = "FLT4S", gdal = c("BIGTIFF=YES"))
    )

    out[[i]] <- r_out

    if (file.exists(tmp_f)) file.remove(tmp_f)
    rm(tpl, r_coarse, w, r_f, r_out)
    gc()
  }

  rm(r0, proc_v)
  gc()
  out
}

###########################################
###### NATIONAL FOREST INVENTORY ##########
###########################################

prefix_tag_gb <- "1_"
prefix_lc_gb <- paste0(prefix_tag_gb, "lc_")

gb_lc_path <- function(filename_no_prefix) {
  file.path(wd.main, paste0(prefix_lc_gb, filename_no_prefix))
}

read_gb_bin <- function(filename_no_prefix, grid_base, mask_v) {
  r <- rast(gb_lc_path(filename_no_prefix))
  r <- project(r, grid_base, method = "near")
  proc_v <- terra::buffer(mask_v, width = max(radii))
  r <- crop(r, proc_v, snap = "out")
  r[is.na(r)] <- 0
  r <- mask_if_needed(r, mask_v)
  r
}

for (wtype in c("broadleaf", "conifer")) {
  r_bin <- read_gb_bin(paste0("nfi_", wtype, ".tif"), grid_base, mask_v)

  need_buf_this <- any(!file.exists(file.path(
    wd.main, paste0(prefix_tag, "lc_buf_nfi_", wtype, "_", radii, "m.tif")
  )))
  if (need_buf_this) {
    make_rasters(
      r_bin,
      mask_v,
      prefix = paste0("lc_buf_nfi_", wtype)
    )
  }

  rm(r_bin)
  gc()
}

##################################
#### ANCIENT WOODLAND ENGLAND ####
##################################

r_bin <- read_gb_bin("anc.tif", grid_base, mask_v)

anc_need_buf <- any(!file.exists(file.path(
  wd.main, paste0(prefix_tag, "lc_buf_anc_", radii, "m.tif")
)))
if (anc_need_buf) {
  make_rasters(
    r_bin,
    mask_v,
    prefix = "lc_buf_anc"
  )
}

rm(r_bin)
gc()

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

for (grp in c("arable", "impgrass", "urb", "suburb")) {
  need_buf_this <- any(!file.exists(file.path(
    wd.main, paste0(prefix_tag, "lc_buf_lcm_", grp, "_", radii, "m.tif")
  )))
  if (!need_buf_this) next

  r_bin <- read_gb_bin(paste0("lcm_", grp, ".tif"), grid_base, mask_v)

  make_rasters(
    r_bin,
    mask_v,
    prefix = paste0("lc_buf_lcm_", grp)
  )

  rm(r_bin)
  gc()
}

rm(bng_grid, grid_templates)
gc()
