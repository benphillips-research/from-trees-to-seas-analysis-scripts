# ==============================================================================
# From Trees to Seas: analysis scripts
#
# Script: create_ukseamap_raster.R
# Stage: Supporting source-data preparation
#
# Purpose:
#   Converts the UKSeaMap predictive habitat map to GeoPackage/raster outputs used as marine habitat covariates.
#
# Main inputs:
#   UKSeaMap predictive map geodatabase.
#
# Main outputs:
#   UKSeaMap habitat GeoPackage/raster derivatives in the project GIS output directory.
#
# Notes:
#   Optional upstream preparation script; update local UKSeaMap paths before running.
#
# The scripts in this repository reflect the analysis workflow used for the
# report. They are provided for transparency, interpretation and follow-up
# research. They are not packaged software; users may need to update local paths
# and obtain source datasets from the providers listed in the report.
# ==============================================================================

suppressPackageStartupMessages({
  library(sf)
  library(terra)
  library(fs)
  library(dplyr)
  library(tibble)
})

# --- Settings ---
base_dir  <- "C:/Users/benph/Desktop/GIS/Marine/UKSeaMap_Predictive_Map_v2025"
res_m     <- 50
make_bng_grid_full <- TRUE
mask_to_studyarea <- FALSE
studyarea_path <- NA_character_

tile_km <- 20
try_full_read_first <- FALSE

layer_name <- "UKSeaMap_Habitats_v2025_2"
hab_field_override <- NA_character_

# --- Helpers ---
stop_if <- function(cond, msg) if (isTRUE(cond)) stop(msg, call. = FALSE)

# --- Setup ---
sf_use_s2(FALSE)
terra_tmp <- file.path(tempdir(), "terra_tmp")
dir.create(terra_tmp, showWarnings = FALSE, recursive = TRUE)
terraOptions(progress = 1, memfrac = 0.8, tempdir = terra_tmp)

# --- Locate .gdb ---
gdb_paths <- dir_ls(base_dir, regexp = "\\.gdb$", type = "directory", recurse = TRUE)
stop_if(length(gdb_paths) == 0, paste0("No .gdb folder found under: ", base_dir))
gdb <- gdb_paths[1]
message("Using geodatabase:\n  ", gdb)

layers <- st_layers(gdb)
stop_if(!(layer_name %in% layers$name),
        paste0("Expected layer not found: ", layer_name, "\nAvailable: ", paste(layers$name, collapse = ", ")))

# --- Determine habitat field ---
one <- st_read(gdb, query = sprintf("SELECT * FROM %s LIMIT 1", layer_name), quiet = TRUE)
fields_all <- names(one)
rm(one); gc()

possible <- c(
  "EUNIS_CODE","EUNIS","EUNISCODE",
  "HAB_CODE","HABITAT_CODE","HABITAT",
  "CLASS","CLASS_ID","CODE","CODE_ID",
  "HAB_NAME","HABITAT_NAME"
)

hit <- fields_all[match(toupper(possible), toupper(fields_all))]
hab_field_auto <- hit[!is.na(hit)][1]
hab_field <- if (!is.na(hab_field_override) && nzchar(hab_field_override)) hab_field_override else hab_field_auto

stop_if(is.na(hab_field) || !nzchar(hab_field),
        paste0("Couldn't auto-detect habitat field. Available: ", paste(fields_all, collapse = ", ")))

# --- Optional mask geometry ---
mask_sf <- NULL
if (isTRUE(mask_to_studyarea)) {
  stop_if(is.na(studyarea_path) || !file.exists(studyarea_path),
          "mask_to_studyarea=TRUE but studyarea_path is NA or missing.")
  mask_sf <- st_read(studyarea_path, quiet = TRUE) |> st_transform(27700) |> st_make_valid()
}

# --- Output paths ---
out_gpkg <- file.path(base_dir, "UKSeaMap_Predictive_v2025.gpkg")
lookup_csv <- file.path(base_dir, "UKSeaMap_v2025_lookup.csv")
out_tif <- file.path(base_dir, sprintf("UKSeaMap_Predictive_v2025_habitat_%dm.tif", res_m))

# --- Template raster ---
if (isTRUE(make_bng_grid_full)) {
  r_template <- rast(ext(0, 700000, 0, 1300000), res = res_m, crs = "EPSG:27700")
} else {
  r_template <- rast(ext(0, 700000, 0, 1300000), res = res_m, crs = "EPSG:27700")
}

writeRaster(r_template, out_tif, overwrite = TRUE,
            wopt = list(datatype = "INT4S", gdal = "COMPRESS=LZW"))
rm(r_template); gc()

# --- Attempt full read (optional) ---
if (isTRUE(try_full_read_first)) {
  sf::CPL_set_config_option("OGR_ORGANIZE_POLYGONS", "SKIP")
  t0 <- Sys.time()
  hab <- tryCatch(st_read(dsn = gdb, layer = layer_name, quiet = TRUE), error = function(e) NULL)
  t1 <- Sys.time()
  if (!is.null(hab)) {
    hab <- st_zm(hab, drop = TRUE, what = "ZM")
    hab_bng <- st_transform(hab, 27700)
    rm(hab); gc()
    if (!is.null(mask_sf)) hab_bng <- st_intersection(hab_bng, mask_sf)
    st_write(hab_bng, out_gpkg, layer = "habitat", delete_layer = TRUE, quiet = TRUE)
    vals <- hab_bng[[hab_field]]
    if (is.character(vals) || is.factor(vals)) {
      vals_chr <- as.character(vals)
      lut <- tibble(code = sort(unique(vals_chr))) |> mutate(class_id = row_number())
      hab_bng$class_id <- lut$class_id[match(vals_chr, lut$code)]
      write.csv(lut, lookup_csv, row.names = FALSE)
      raster_field <- "class_id"
    } else {
      raster_field <- hab_field
    }
    v <- terra::vect(hab_bng)
    if (isTRUE(make_bng_grid_full)) {
      r_win <- rast(ext(0, 700000, 0, 1300000), res = res_m, crs = "EPSG:27700")
    } else {
      r_win <- rast(ext(v), res = res_m, crs = "EPSG:27700")
    }
    r_hab <- rasterize(v, r_win, field = raster_field, touches = TRUE)
    writeRaster(r_hab, out_tif, overwrite = TRUE,
                wopt = list(datatype = "INT4S", gdal = "COMPRESS=LZW"))
    rm(hab_bng, v, r_win, r_hab); gc()
    message("Done ✅")
    message("GeoPackage:\n  ", out_gpkg)
    message("Habitat raster:\n  ", out_tif)
    if (file.exists(lookup_csv)) message("Lookup CSV:\n  ", lookup_csv)
    quit(save = "no")
  }
}

# --- Tiled rasterization ---
tile_m <- tile_km * 1000
e <- ext(0, 700000, 0, 1300000)
xs <- seq(e$xmin, e$xmax, by = tile_m)
ys <- seq(e$ymin, e$ymax, by = tile_m)
tiles <- expand.grid(x = xs[-length(xs)], y = ys[-length(ys)])

lut_global <- tibble(code = character(), class_id = integer())

for (i in seq_len(nrow(tiles))) {
  x0 <- tiles$x[i]; y0 <- tiles$y[i]
  x1 <- min(x0 + tile_m, e$xmax)
  y1 <- min(y0 + tile_m, e$ymax)

  tile_bng <- st_as_sfc(st_bbox(c(xmin = x0, ymin = y0, xmax = x1, ymax = y1), crs = 27700))
  tile_wgs <- st_transform(tile_bng, 4326)

  sub <- tryCatch(
    st_read(gdb, layer = layer_name, wkt_filter = st_as_text(tile_wgs), quiet = TRUE),
    error = function(e) NULL
  )
  if (is.null(sub) || nrow(sub) == 0) next

  sub <- st_zm(sub, drop = TRUE, what = "ZM")
  sub <- st_transform(sub, 27700)
  if (!is.null(mask_sf)) {
    if (length(st_intersects(tile_bng, mask_sf)) == 0) {
      rm(sub); gc()
      next
    }
    sub <- tryCatch(st_intersection(sub, mask_sf), error = function(e) sub)
    if (nrow(sub) == 0) {
      rm(sub); gc()
      next
    }
  }

  vals <- sub[[hab_field]]
  if (is.character(vals) || is.factor(vals)) {
    vals_chr <- as.character(vals)
    new_codes <- setdiff(unique(vals_chr), lut_global$code)
    if (length(new_codes) > 0) {
      next_id <- if (nrow(lut_global) == 0) 1L else (max(lut_global$class_id) + 1L)
      add <- tibble(code = sort(new_codes), class_id = seq.int(next_id, length.out = length(new_codes)))
      lut_global <- bind_rows(lut_global, add)
    }
    sub$class_id <- lut_global$class_id[match(vals_chr, lut_global$code)]
    field_to_burn <- "class_id"
  } else {
    field_to_burn <- hab_field
  }

  v <- terra::vect(sub)
  r_win <- rast(ext(x0, x1, y0, y1), res = res_m, crs = "EPSG:27700")
  r_tile <- rasterize(v, r_win, field = field_to_burn, touches = TRUE)

  master <- rast(out_tif)
  master <- mosaic(master, r_tile, fun = "max")
  writeRaster(master, out_tif, overwrite = TRUE,
              wopt = list(datatype = "INT4S", gdal = "COMPRESS=LZW"))

  rm(sub, v, r_win, r_tile, master)
  if (i %% 10 == 0) gc()
}

if (nrow(lut_global) > 0) write.csv(lut_global, lookup_csv, row.names = FALSE)

subsample <- tryCatch({
  st_read(gdb, layer = layer_name, wkt_filter = st_as_text(st_transform(st_as_sfc(st_bbox(c(xmin=-6,ymin=49,xmax=2,ymax=56), crs=4326)),4326)), quiet=TRUE)
}, error = function(e) NULL)

hab_gpkg_written <- FALSE
if (!is.null(subsample)) {
  subsample <- st_zm(subsample, drop = TRUE, what = "ZM")
  subsample <- st_transform(subsample, 27700)
  if (!is.null(mask_sf)) subsample <- tryCatch(st_intersection(subsample, mask_sf), error = function(e) subsample)
  st_write(subsample, out_gpkg, layer = "habitat_sample", delete_layer = TRUE, quiet = TRUE)
  hab_gpkg_written <- TRUE
  rm(subsample); gc()
}

message("Done ✅")
message("Habitat raster:\n  ", out_tif)
if (file.exists(lookup_csv)) message("Lookup CSV:\n  ", lookup_csv)
if (hab_gpkg_written) message("GeoPackage sample written:\n  ", out_gpkg)
if (!hab_gpkg_written) message("GeoPackage full export skipped (tile pipeline).")

# ============================================================
# Append EUNIS habitat names to UKSeaMap_v2025_lookup.csv
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

# --- Explicit path to lookup CSV ---
lookup_csv <- file.path(
  "C:/Users/benph/Desktop/GIS/Marine/UKSeaMap_Predictive_Map_v2025",
  "UKSeaMap_v2025_lookup.csv"
)

stopifnot(file.exists(lookup_csv))

# --- Load lookup ---
lut <- readr::read_csv(lookup_csv, show_col_types = FALSE)

if (!all(c("code", "class_id") %in% names(lut))) {
  stop(
    "Expected columns 'code' and 'class_id' not found in lookup. Found: ",
    paste(names(lut), collapse = ", ")
  )
}

# --- Load EUNIS habitat names ---
if (!requireNamespace("eunis.habitats", quietly = TRUE)) {
  install.packages("eunis.habitats")
}
suppressPackageStartupMessages(library(eunis.habitats))

data("eunis_habitats", package = "eunis.habitats")

e12 <- eunis_habitats |>
  filter(classification == "EUNIS_2012") |>
  select(
    code,
    habitat_name_2012 = name,
    habitat_level_2012 = level,
    habitat_group_2012 = group,
    habitat_description_2012 = description
  ) |>
  distinct(code, .keep_all = TRUE)

em22 <- eunis_habitats |>
  filter(classification == "EUNIS_M_2022") |>
  select(
    code,
    habitat_name_2022 = name,
    habitat_level_2022 = level,
    habitat_group_2022 = group,
    habitat_description_2022 = description
  ) |>
  distinct(code, .keep_all = TRUE)

# --- Join and write back ---
lut2 <- lut |>
  left_join(e12, by = "code") |>
  left_join(em22, by = "code") |>
  mutate(
    habitat_name = coalesce(habitat_name_2022, habitat_name_2012),
    habitat_level = coalesce(habitat_level_2022, habitat_level_2012),
    habitat_group = coalesce(habitat_group_2022, habitat_group_2012),
    habitat_description = coalesce(habitat_description_2022, habitat_description_2012),
    habitat_source = case_when(
      !is.na(habitat_name_2022) ~ "EUNIS_M_2022",
      !is.na(habitat_name_2012) ~ "EUNIS_2012",
      TRUE ~ NA_character_
    )
  ) |>
  select(
    class_id,
    code,
    habitat_name,
    habitat_level,
    habitat_group,
    habitat_source,
    habitat_description
  )

readr::write_csv(lut2, lookup_csv)

# --- Report any unmatched codes ---
missing_codes <- lut2 |>
  filter(is.na(habitat_name)) |>
  distinct(code) |>
  pull(code)

if (length(missing_codes) > 0) {
  message(
    "Some codes were not matched to EUNIS names (showing up to 50):\n  ",
    paste(head(missing_codes, 50), collapse = ", ")
  )
} else {
  message("✓ Lookup updated with EUNIS habitat names:\n  ", lookup_csv)
}
