# ==============================================================================
# From Trees to Seas: analysis scripts
#
# Script: create_ancientwoodland_gb.R
# Stage: Supporting source-data preparation
#
# Purpose:
#   Harmonises ancient woodland inventory layers for England, Scotland and Wales into a Great Britain layer.
#
# Main inputs:
#   Country-level ancient woodland inventory GeoPackages.
#
# Main outputs:
#   Great Britain ancient woodland layer in the project GIS output directory.
#
# Notes:
#   Optional upstream preparation script; update local ancient woodland data paths before running.
#
# The scripts in this repository reflect the analysis workflow used for the
# report. They are provided for transparency, interpretation and follow-up
# research. They are not packaged software; users may need to update local paths
# and obtain source datasets from the providers listed in the report.
# ==============================================================================

library(sf)
library(dplyr)
library(janitor)
library(stringr)

base_dir <- "C:/Users/benph/Desktop/GIS/Land cover/Ancient_Woodland"

pick_layer <- function(gpkg_path) st_layers(gpkg_path)$name[1]
read_gpkg <- function(gpkg_path) st_read(gpkg_path, layer = pick_layer(gpkg_path), quiet = TRUE)

dissolve_by_type <- function(x, type_col) {
  type_col <- janitor::make_clean_names(type_col)
  if (!(type_col %in% names(x))) stop(paste0("Missing column: ", type_col))
  g <- interaction(x$source_country, x[[type_col]], drop = TRUE, lex.order = TRUE)
  idx <- split(seq_len(nrow(x)), g)
  source_country <- vapply(idx, function(i) x$source_country[i[1]], character(1))
  aw_type <- vapply(idx, function(i) as.character(x[[type_col]][i[1]]), character(1))
  geoms <- lapply(idx, function(i) st_union(st_geometry(x)[i])[[1]])
  st_as_sf(
    data.frame(source_country = source_country, aw_type = aw_type),
    geometry = st_sfc(geoms, crs = st_crs(x))
  )
}

england <- read_gpkg(file.path(base_dir, "England", "Ancient_Woodland_England.gpkg")) %>%
  clean_names() %>%
  mutate(source_country = "England")

scotland <- read_gpkg(file.path(base_dir, "Scotland", "AWI_SCOTLAND.gpkg")) %>%
  clean_names() %>%
  mutate(source_country = "Scotland")

wales <- read_gpkg(file.path(base_dir, "Wales", "GWC21_Ancient_Woodland_Inventory_2021.gpkg")) %>%
  clean_names() %>%
  mutate(source_country = "Wales")

target_crs <- st_crs(england)
if (is.na(target_crs)) target_crs <- st_crs(27700)

england <- st_transform(england, target_crs)
scotland <- st_transform(scotland, target_crs)
wales <- st_transform(wales, target_crs)

england <- dissolve_by_type(england, "status")
wales <- dissolve_by_type(wales, "catagory_n")
scotland <- dissolve_by_type(scotland, "antiquity_2")

aw_gb <- bind_rows(england, wales, scotland) %>%
  mutate(aw_uid = paste0(str_to_lower(source_country), "_", row_number()))

out_gpkg <- file.path(base_dir, "ancient_woodland_gb.gpkg")
st_write(aw_gb, out_gpkg, layer = "ancient_woodland_gb", quiet = TRUE, delete_dsn = TRUE)
