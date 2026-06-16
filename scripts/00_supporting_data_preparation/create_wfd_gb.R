# ==============================================================================
# From Trees to Seas: analysis scripts
#
# Script: create_wfd_gb.R
# Stage: Supporting source-data preparation
#
# Purpose:
#   Harmonises WFD transitional/coastal waterbody classification data for England, Wales and Scotland.
#
# Main inputs:
#   Country-level WFD waterbody spatial and classification datasets.
#
# Main outputs:
#   Great Britain WFD estuary waterbody layer used by the main WFD workflow.
#
# Notes:
#   Optional upstream preparation script; update local WFD data paths before running.
#
# The scripts in this repository reflect the analysis workflow used for the
# report. They are provided for transparency, interpretation and follow-up
# research. They are not packaged software; users may need to update local paths
# and obtain source datasets from the providers listed in the report.
# ==============================================================================

library(sf)
library(dplyr)
library(readr)
library(tidyr)
library(janitor)

base <- "C:/Users/benph/Desktop/GIS/Marine/Water Framework Directive"

eng_gpkg <- file.path(
  base,
  "England",
  "Water_Framework_Directive_WFD_Transitional_and_Coastal_Water_Bodies_Cycle_3_Classification_2022_Full_Resolution.gpkg"
)

wal_gpkg <- file.path(
  base,
  "Wales",
  "nrw_wfd_transitional_c3_baseline_classification.gpkg"
)

sco_gpkg <- file.path(
  base,
  "Scotland",
  "Estuaries_-4886471229451820163.gpkg"
)

sco_current <- file.path(
  base,
  "Scotland",
  "RBMP3 - Current condition and future objectives.csv"
)

sco_info <- file.path(
  base,
  "Scotland",
  "RBMP3 - Water body- protected area general information.csv"
)

read_scot_csv <- function(path) {
  tryCatch(
    read_delim(
      path,
      delim = "\t",
      locale = locale(encoding = "UTF-16LE"),
      show_col_types = FALSE
    ),
    error = function(e) {
      read.delim(
        path,
        sep = "\t",
        fileEncoding = "UTF-16LE",
        stringsAsFactors = FALSE,
        check.names = FALSE
      )
    }
  )
}

eng <- st_read(eng_gpkg, quiet = TRUE) |> clean_names()
wal <- st_read(wal_gpkg, quiet = TRUE) |> clean_names()
sco_geo <- st_read(sco_gpkg, quiet = TRUE) |> clean_names()

sco_cur <- read_scot_csv(sco_current) |> clean_names()
sco_inf <- read_scot_csv(sco_info) |> clean_names()

eng2 <- eng |>
  transmute(
    country = "England",
    waterbody_id = water_body_id,
    waterbody_name = water_body_name,
    waterbody_type = water_body_type,
    classification_year,
    overall_status = overall_water_body_class,
    ecological_status = ecological_class,
    chemical_status = chemical_class
  )

wal2 <- wal |>
  transmute(
    country = "Wales",
    waterbody_id = wbid,
    waterbody_name = wb_name,
    waterbody_type = wb_type,
    classification_year = NA_integer_,
    overall_status = overallwb,
    ecological_status = ecological,
    chemical_status = chem
  )

estuary_ids <- sco_geo |>
  mutate(waterbody_id = as.character(wb_id)) |>
  pull(waterbody_id)

sco_cur_clean <- sco_cur |>
  mutate(
    waterbody_id = as.character(id),
    impacted_condition = make_clean_names(impacted_condition)
  ) |>
  filter(waterbody_id %in% estuary_ids) |>
  group_by(waterbody_id, impacted_condition) |>
  summarise(long_term = first(long_term), .groups = "drop") |>
  pivot_wider(
    names_from = impacted_condition,
    values_from = long_term
  )

sco_inf_slim <- sco_inf |>
  mutate(waterbody_id = as.character(id)) |>
  filter(waterbody_id %in% estuary_ids) |>
  select(
    waterbody_id,
    river_basin_district,
    sub_basin_district,
    artificial,
    heavily_modified
  ) |>
  group_by(waterbody_id) |>
  summarise(across(everything(), first), .groups = "drop")

sco2 <- sco_geo |>
  rename(waterbody_type = category) |>
  mutate(waterbody_id = as.character(wb_id)) |>
  left_join(sco_inf_slim, by = "waterbody_id") |>
  left_join(sco_cur_clean, by = "waterbody_id") |>
  transmute(
    country = "Scotland",
    waterbody_id,
    waterbody_name = water_body_name,
    waterbody_type,
    classification_year,
    overall_status = overall_classification,
    ecological_status = overall_classification,
    chemical_status = NA_character_
  )

st_geometry(eng2) <- "geometry"
st_geometry(wal2) <- "geometry"
st_geometry(sco2) <- "geometry"

combined <- bind_rows(eng2, wal2, sco2)

out_gpkg <- file.path(base, "combined_wfd_eng_wal_sco.gpkg")
st_write(
  combined,
  out_gpkg,
  layer = "wfd_combined",
  delete_layer = TRUE,
  quiet = TRUE
)

out_csv <- file.path(base, "combined_wfd_eng_wal_sco_attributes.csv")
write_csv(st_drop_geometry(combined), out_csv)
