# ==============================================================================
# From Trees to Seas: analysis scripts
#
# Script: 05_biodiversity_visualisation.R
# Stage: Biodiversity workflow
#
# Purpose:
#   Creates maps and exploratory figures for the biodiversity analyses.
#
# Main inputs:
#   Taxon-specific biodiversity datasets and covariate layers.
#
# Main outputs:
#   Biodiversity figures saved under a Figures directory beside the script.
#
# Notes:
#   Visualisation script only; does not alter analysis datasets.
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
  library(ggplot2)
  library(dplyr)
  library(terra)
  library(tidyverse)
  library(patchwork)
  library(cowplot)
  library(grid)
  library(purrr)
  library(stringr)
  library(scales)
})

sf_use_s2(FALSE)
theme_set(theme_minimal(base_size = 12))
terraOptions(progress = 1, memfrac = 0.9)

############################################
############### DIRECTORIES ################
############################################

get_source_dir <- function(fallback = getwd()) {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)

  if (length(file_arg) == 1) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg), winslash = "/", mustWork = FALSE)))
  }

  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
    if (nzchar(p)) {
      return(dirname(normalizePath(p, winslash = "/", mustWork = FALSE)))
    }
  }

  fallback
}

wd.source <- get_source_dir()

wd.main   <- "C:/Users/benph/Desktop/GIS/OFL_outputs/"
wd.output <- paste0(wd.source, "/Figures/")
dir.create(wd.output, showWarnings = FALSE, recursive = TRUE)

############################################
################ HELPERS ###################
############################################

get_code_name <- function(fallback = "ocean_forest_visuals") {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) == 1) {
    p <- sub("^--file=", "", file_arg)
    return(tools::file_path_sans_ext(basename(p)))
  }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
    if (nzchar(p)) return(tools::file_path_sans_ext(basename(p)))
  }
  fallback
}

code_name <- get_code_name("ocean_forest_visuals")

clean_method <- function(x) {
  x <- x |> as.character() |> stringr::str_squish()
  x <- stringr::str_replace_all(x, "^MARINE:\\s*", "")
  x <- stringr::str_replace_all(x, "^OTHER:\\s*", "")
  x <- stringr::str_replace_all(x, "\\s*\\(.*?\\)\\s*$", "")
  x <- stringr::str_replace_all(x, "\\s+sample\\s*$", "")
  x <- dplyr::na_if(x, "")

  dplyr::case_when(
    is.na(x) ~ NA_character_,
    stringr::str_detect(x, stringr::regex("surface\\s*water", TRUE)) ~ "Surface water",
    stringr::str_detect(x, stringr::regex("bottle", TRUE)) ~ "Bottle sample",
    stringr::str_detect(x, stringr::regex("integrated\\s*hose|hose", TRUE)) ~ "Integrated hose",
    stringr::str_detect(x, stringr::regex("day\\s*grab|van\\s*veen|hamon\\s*grab|mini\\s*hamon|grab", TRUE)) ~ "Grab",
    stringr::str_detect(x, stringr::regex("core|corer|box\\s*corer|haps\\s*corer", TRUE)) ~ "Core / corer",
    stringr::str_detect(x, stringr::regex("gulley\\s*dredge|dredge", TRUE)) ~ "Dredge",
    stringr::str_detect(x, stringr::regex("kick", TRUE)) ~ "Kick sample",
    stringr::str_detect(x, stringr::regex("pond\\s*net", TRUE)) ~ "Pond net",
    stringr::str_detect(x, stringr::regex("quadrat", TRUE)) ~ "Quadrat",
    stringr::str_detect(x, stringr::regex("beam\\s*trawl", TRUE)) ~ "Beam trawl netting",
    stringr::str_detect(x, stringr::regex("otter\\s*trawl", TRUE)) ~ "Otter trawl netting",
    stringr::str_detect(x, stringr::regex("\\bseine\\b", TRUE)) ~ "Seine netting",
    stringr::str_detect(x, stringr::regex("fyke", TRUE)) ~ "Fyke netting",
    stringr::str_detect(x, stringr::regex("dip\\s*net|long\\s*line", TRUE)) ~ "Other",
    TRUE ~ "Other"
  )
}

add_clean_method_col <- function(df, col = "METHOD") {
  new_col <- paste0(col, "_cleaned")
  df |> dplyr::mutate(!!new_col := clean_method(.data[[col]]))
}

pretty_dataset_label <- function(x) {
  dplyr::case_when(
    x == "plankton" ~ "Phytoplankton",
    x == "inverts"  ~ "Benthic invertebrates",
    x == "fish"     ~ "Fish",
    TRUE ~ x
  )
}

clean_salinity_zone <- function(x) {
  x |>
    as.character() |>
    stringr::str_squish() |>
    dplyr::na_if("")
}

order_salinity_zone <- function(x) {
  x <- clean_salinity_zone(x)

  sal_levels <- c(
    "Fresh",
    "Olig",
    "Brackish",
    "Marine"
  )

  factor(x, levels = sal_levels, ordered = TRUE)
}

select_one_per_survey <- function(df) {
  if (!("SURVEY_ID" %in% names(df))) {
    warning("select_one_per_survey(): SURVEY_ID not found; returning input unchanged.")
    return(df)
  }

  if ("REPLICATE_INDEX" %in% names(df)) {
    df %>%
      dplyr::group_by(SURVEY_ID) %>%
      dplyr::arrange(REPLICATE_INDEX, .by_group = TRUE) %>%
      dplyr::slice(
        if (any(REPLICATE_INDEX == 1, na.rm = TRUE)) {
          which(REPLICATE_INDEX == 1)[1]
        } else {
          1
        }
      ) %>%
      dplyr::ungroup()
  } else {
    warning("REPLICATE_INDEX not found; selecting first row per SURVEY_ID.")
    df %>%
      dplyr::group_by(SURVEY_ID) %>%
      dplyr::slice(1) %>%
      dplyr::ungroup()
  }
}

apply_sample_mode <- function(x, sample_mode = "all_samples") {
  if (!inherits(x, "sf")) return(x)

  if (identical(sample_mode, "all_samples")) {
    return(x)
  }

  if (identical(sample_mode, "one_per_survey")) {
    return(select_one_per_survey(x))
  }

  stop("Unknown sample_mode: ", sample_mode)
}

############################################
############### SUBSET MODE ################
############################################

subset_mode <- "A"
prefix_tag  <- paste0("2_", subset_mode, "_")
gp          <- function(x) st_read(file.path(wd.main, paste0(prefix_tag, x)), quiet = TRUE)

#sample_mode <- "all_samples"
sample_mode <- "one_per_survey"

############################################
############## LOAD BIODIVERSITY ###########
############################################

studyarea     <- gp("studyarea.gpkg")
plankton_meta <- gp("bdiv_plankton_meta_covars.gpkg")
inverts_meta  <- gp("bdiv_inverts_meta_covars.gpkg")
fish_meta     <- gp("bdiv_fish_meta_covars.gpkg")

subset_estuary <- function(x) {
  if (!inherits(x, "sf")) return(x)
  if (!("WATERBODY_TYPE" %in% names(x))) return(x[0, , drop = FALSE])
  x |> dplyr::filter(.data$WATERBODY_TYPE == "ESTUARY")
}

plankton_meta_raw <- subset_estuary(plankton_meta)
inverts_meta_raw  <- subset_estuary(inverts_meta)
fish_meta_raw     <- subset_estuary(fish_meta)

plankton_meta <- apply_sample_mode(plankton_meta_raw, sample_mode)
inverts_meta  <- apply_sample_mode(inverts_meta_raw,  sample_mode)
fish_meta     <- apply_sample_mode(fish_meta_raw,     sample_mode)

message("sample_mode = ", sample_mode)
message("Rows retained: plankton=", nrow(plankton_meta),
        "; inverts=", nrow(inverts_meta),
        "; fish=", nrow(fish_meta))

############################################
########### SUMMARIES OF DATA ##############
############################################

table(plankton_meta$YEAR)
table(plankton_meta$METHOD)/nrow(plankton_meta)
plankton_meta <- add_clean_method_col(plankton_meta, "METHOD")
table(plankton_meta$METHOD_cleaned)/nrow(plankton_meta)
table(plankton_meta$SAMPLE_REASON)/nrow(plankton_meta)
plankton_summary <- plankton_meta %>%
  st_drop_geometry() %>%
  mutate(
    E50 = round(EASTING / 50),
    N50 = round(NORTHING / 50)
  ) %>%
  group_by(DATE, METHOD, E50, N50) %>%
  summarise(
    n_samples = n_distinct(SAMPLE_ID),
    .groups = "drop"
  ) %>%
  summarise(
    `Number of sites` = n_distinct(plankton_meta$SITE_ID),
    `Surveys` = n(),
    `Surveys with replicates` = sum(n_samples > 1),
    `Surveys without replicates` = sum(n_samples == 1),
    `Samples` = sum(n_samples),
    `Samples per survey (mean ± SD)` = sprintf("%.2f ± %.2f", mean(n_samples), sd(n_samples)),
    `Samples per survey (median ± IQR)` = sprintf("%.0f ± %.0f", median(n_samples), IQR(n_samples)),
    `Maximum samples per survey` = max(n_samples)
  ) %>%
  mutate(across(everything(), as.character)) %>%
  pivot_longer(
    everything(),
    names_to = "metric",
    values_to = "value"
  ) %>%
  mutate(
    metric = factor(metric, levels = c(
      "Number of sites",
      "Surveys",
      "Surveys with replicates",
      "Surveys without replicates",
      "Samples",
      "Samples per survey (mean ± SD)",
      "Samples per survey (median ± IQR)",
      "Maximum samples per survey"
    ))
  ) %>%
  arrange(metric) %>%
  mutate(metric = as.character(metric))
plankton_summary

table(inverts_meta$YEAR)
table(inverts_meta$METHOD)/nrow(inverts_meta)
inverts_meta <- add_clean_method_col(inverts_meta, "METHOD")
table(inverts_meta$METHOD_cleaned)/nrow(inverts_meta)
table(inverts_meta$SAMPLE_REASON)/nrow(inverts_meta)
inverts_summary <- inverts_meta %>%
  st_drop_geometry() %>%
  mutate(
    E50 = round(EASTING / 50),
    N50 = round(NORTHING / 50)
  ) %>%
  group_by(DATE, METHOD, E50, N50) %>%
  summarise(
    n_samples = n_distinct(SAMPLE_ID),
    .groups = "drop"
  ) %>%
  summarise(
    `Number of sites` = n_distinct(inverts_meta$SITE_ID),
    `Surveys` = n(),
    `Surveys with replicates` = sum(n_samples > 1),
    `Surveys without replicates` = sum(n_samples == 1),
    `Samples` = sum(n_samples),
    `Samples per survey (mean ± SD)` = sprintf("%.2f ± %.2f", mean(n_samples), sd(n_samples)),
    `Samples per survey (median ± IQR)` = sprintf("%.0f ± %.0f", median(n_samples), IQR(n_samples)),
    `Maximum samples per survey` = max(n_samples)
  ) %>%
  mutate(across(everything(), as.character)) %>%
  pivot_longer(
    everything(),
    names_to = "metric",
    values_to = "value"
  ) %>%
  mutate(
    metric = factor(metric, levels = c(
      "Number of sites",
      "Surveys",
      "Surveys with replicates",
      "Surveys without replicates",
      "Samples",
      "Samples per survey (mean ± SD)",
      "Samples per survey (median ± IQR)",
      "Maximum samples per survey"
    ))
  ) %>%
  arrange(metric) %>%
  mutate(metric = as.character(metric))
inverts_summary

table(fish_meta$YEAR)
table(fish_meta$METHOD)/nrow(fish_meta)
fish_meta <- add_clean_method_col(fish_meta, "METHOD")
table(fish_meta$METHOD_cleaned)/nrow(fish_meta)
fish_summary <- fish_meta %>%
  st_drop_geometry() %>%
  mutate(
    E50 = round(EASTING / 50),
    N50 = round(NORTHING / 50)
  ) %>%
  group_by(DATE, METHOD, E50, N50) %>%
  summarise(
    n_samples = n_distinct(SURVEY_ID),
    .groups = "drop"
  ) %>%
  summarise(
    `Number of sites` = n_distinct(fish_meta$SITE_ID),
    `Surveys` = n(),
    `Surveys with replicates` = sum(n_samples > 1),
    `Surveys without replicates` = sum(n_samples == 1),
    `Samples` = sum(n_samples),
    `Samples per survey (mean ± SD)` = sprintf("%.2f ± %.2f", mean(n_samples), sd(n_samples)),
    `Samples per survey (median ± IQR)` = sprintf("%.0f ± %.0f", median(n_samples), IQR(n_samples)),
    `Maximum samples per survey` = max(n_samples)
  ) %>%
  mutate(across(everything(), as.character)) %>%
  pivot_longer(
    everything(),
    names_to = "metric",
    values_to = "value"
  ) %>%
  mutate(
    metric = factor(metric, levels = c(
      "Number of sites",
      "Surveys",
      "Surveys with replicates",
      "Surveys without replicates",
      "Samples",
      "Samples per survey (mean ± SD)",
      "Samples per survey (median ± IQR)",
      "Maximum samples per survey"
    ))
  ) %>%
  arrange(metric) %>%
  mutate(metric = as.character(metric))
fish_summary

############################################
############ COLOUR PALETTE ################
############################################

cols <- c(
  plankton = "#00A7B3",
  inverts  = "#E76F51",
  fish     = "#3C6EB4"
)

strip_cols <- c(
  plankton = "#D9F3F5",
  inverts  = "#FCE7E2",
  fish     = "#DCE8F7"
)


############################################
########### BIODIVERSITY MAPS ##############
############################################

ws_meta <- st_read(file.path(wd.main, "1_ws_meta.gpkg"), quiet = TRUE)

if (!is.na(st_crs(ws_meta)) && st_crs(ws_meta) != st_crs(studyarea)) {
  ws_meta <- st_transform(ws_meta, st_crs(studyarea))
}

make_bbox_ll <- function(lon_min, lon_max, lat_min, lat_max, to_crs) {
  st_as_sfc(st_bbox(c(xmin = lon_min, xmax = lon_max, ymin = lat_min, ymax = lat_max), crs = 4326)) |>
    st_transform(to_crs) |>
    st_bbox()
}

main_bb   <- make_bbox_ll(-6.15, 2.05, 49.95, 56.35, st_crs(studyarea))
main_xlim <- c(as.numeric(main_bb["xmin"]), as.numeric(main_bb["xmax"]))
main_ylim <- c(as.numeric(main_bb["ymin"]), as.numeric(main_bb["ymax"]))

zoom_bb <- make_bbox_ll(-5.75, -4.1, 49.85, 50.55, st_crs(studyarea))
zoom_xlim <- c(as.numeric(zoom_bb["xmin"]), as.numeric(zoom_bb["xmax"]))
zoom_ylim <- c(as.numeric(zoom_bb["ymin"]), as.numeric(zoom_bb["ymax"]))

ws_main <- suppressWarnings(st_crop(ws_meta, main_bb))

ws_zoom_eng <- suppressWarnings(st_intersection(ws_meta, studyarea))
ws_zoom_eng <- suppressWarnings(st_crop(ws_zoom_eng, zoom_bb))

ws_main_plot <- tryCatch(
  st_simplify(ws_main, dTolerance = max(diff(main_xlim), diff(main_ylim)) * 0.00030, preserveTopology = TRUE),
  error = function(e) ws_main
)

ws_zoom_plot <- tryCatch(
  st_simplify(ws_zoom_eng, dTolerance = max(diff(zoom_xlim), diff(zoom_ylim)) * 0.00018, preserveTopology = TRUE),
  error = function(e) ws_zoom_eng
)

bg_theme <- theme(
  plot.title = element_text(size = 16, face = "bold", margin = margin(b = 6)),
  axis.text  = element_text(size = 8),
  axis.title = element_blank(),
  panel.background = element_rect(fill = "#E8F2FA", colour = NA),
  plot.background  = element_rect(fill = "white", colour = NA),
  panel.grid.major = element_line(colour = "grey88", linewidth = 0.25),
  panel.grid.minor = element_blank(),
  panel.border     = element_rect(colour = "grey85", fill = NA, linewidth = 0.35),
  plot.margin      = margin(6, 6, 6, 6)
)

base_context <- function(ws_poly, xlim, ylim) {
  ggplot() +
    geom_sf(data = ws_poly, fill = "#F6F3EE", colour = "#2E7D32", linewidth = 0.25, alpha = 0.70) +
    coord_sf(xlim = xlim, ylim = ylim, expand = FALSE, clip = "on") +
    bg_theme
}

main_pt_size <- 0.95
zoom_pt_size <- 0.82

p_plankton <- base_context(ws_main_plot, main_xlim, main_ylim) +
  geom_sf(data = plankton_meta, colour = cols["plankton"], size = main_pt_size, alpha = 0.90) +
  labs(title = "Phytoplankton")

p_inverts <- base_context(ws_main_plot, main_xlim, main_ylim) +
  geom_sf(data = inverts_meta, colour = cols["inverts"], size = main_pt_size, alpha = 0.90) +
  labs(title = "Invertebrates")

p_fish <- base_context(ws_main_plot, main_xlim, main_ylim) +
  geom_sf(data = fish_meta, colour = cols["fish"], size = main_pt_size, alpha = 0.90) +
  labs(title = "Fish")

all_zoom_pts <- dplyr::bind_rows(
  plankton_meta |> dplyr::mutate(YEAR = as.numeric(YEAR), taxon = "Phytoplankton"),
  inverts_meta  |> dplyr::mutate(YEAR = as.numeric(YEAR), taxon = "Invertebrates"),
  fish_meta     |> dplyr::mutate(YEAR = as.numeric(YEAR), taxon = "Fish")
)

all_zoom_pts <- suppressWarnings(st_crop(all_zoom_pts, zoom_bb))
all_zoom_pts <- all_zoom_pts |> dplyr::filter(!is.na(.data$taxon))

inv <- dplyr::filter(all_zoom_pts, taxon == "Invertebrates")
pla <- dplyr::filter(all_zoom_pts, taxon == "Phytoplankton")
fis <- dplyr::filter(all_zoom_pts, taxon == "Fish")

p_zoom <- base_context(ws_zoom_plot, zoom_xlim, zoom_ylim) +
  geom_sf(data = inv, colour = cols["inverts"],  size = zoom_pt_size, alpha = 0.95) +
  geom_sf(data = pla, colour = cols["plankton"], size = zoom_pt_size, alpha = 0.95) +
  geom_sf(data = fis, colour = cols["fish"],     size = zoom_pt_size, alpha = 0.95) +
  labs(title = "All taxa (South West England)") +
  theme(
    legend.position = "none",
    plot.title = element_text(size = 17, face = "bold", margin = margin(b = 6))
  )

top_row <- p_plankton | p_inverts | p_fish

p_zoom_centered <- cowplot::ggdraw() +
  cowplot::draw_plot(p_zoom, x = 0.00, y = 0.00, width = 1.00, height = 1.00)

biodiv_fig <- top_row / p_zoom_centered +
  plot_layout(heights = c(1, 1.76)) &
  theme(plot.margin = margin(10,10,10,10))

ggsave(
  file.path(wd.output, paste0(code_name, "_bdiv_maps.png")),
  biodiv_fig,
  width = 12,
  height = 11.2,
  dpi = 250,
  bg = "white"
)

############################################
######## ESTUARY META VARIABLE GRIDS #######
############################################

draw_rect <- function(x = 0.5, y = 0.5, width = 1, height = 1,
                      color = NA, fill = NA, alpha = 1,
                      linewidth = 1, linetype = 1) {
  cowplot::draw_grob(
    grid::rectGrob(
      x = x, y = y, width = width, height = height,
      gp = grid::gpar(col = color, fill = fill, alpha = alpha, lwd = linewidth, lty = linetype)
    )
  )
}

clean_region <- function(x) {
  x |> as.character() |>
    stringr::str_replace_all("\\s+Region\\s*$", "") |>
    stringr::str_replace_all("\\s+English\\s+Region\\s*$", "") |>
    stringr::str_squish() |>
    dplyr::na_if("")
}

abbr_region <- function(x) {
  recode(
    x,
    "South West" = "SW",
    "South East" = "SE",
    "North East" = "NE",
    "Eastern" = "E",
    "North West" = "NW",
    "London" = "Lond.",
    "Yorkshire and the Humber" = "York.",
    "East Midlands" = "EMid",
    .default = NA_character_
  )
}

clean_reason <- function(x) {
  x |> as.character() |>
    stringr::str_squish() |>
    stringr::str_replace_all("\\s+monitoring\\s*$", "") |>
    stringr::str_replace_all("^Historic\\s+", "Hist. ") |>
    stringr::str_replace_all("^National\\s+", "Nat. ") |>
    stringr::str_replace_all("^Local\\s+", "Local ") |>
    stringr::str_replace_all("^Unknown\\s+", "Unknown ") |>
    dplyr::na_if("")
}

month_abbrev <- function(x) {
  m <- suppressWarnings(as.integer(x))
  ifelse(is.na(m), NA_character_, month.abb[pmax(1, pmin(12, m))])
}

get_var <- function(x, var) {
  if (!(var %in% names(x))) return(rep(NA_character_, nrow(x)))
  as.character(sf::st_drop_geometry(x)[[var]])
}

strip_panel <- function(p, label, fill, show_strip = TRUE,
                        strip_w = 0.06, pad_w = 0.02,
                        strip_label_size = 15) {
  if (show_strip) {
    cowplot::ggdraw() +
      draw_rect(x = strip_w/2, y = 0.5, width = strip_w, height = 1, fill = fill) +
      cowplot::draw_label(label, x = strip_w/2, y = 0.5, angle = 90,
                          fontface = "bold", size = strip_label_size) +
      cowplot::draw_plot(p, x = strip_w + pad_w, y = 0,
                         width = 1 - (strip_w + pad_w), height = 1)
  } else {
    cowplot::ggdraw() +
      cowplot::draw_plot(p, x = 0, y = 0, width = 1, height = 1)
  }
}

yrs <- suppressWarnings(as.integer(c(
  get_var(plankton_meta,"YEAR"),
  get_var(inverts_meta,"YEAR"),
  get_var(fish_meta,"YEAR")
)))
yrs <- yrs[!is.na(yrs)]

year_min <- floor(min(yrs) / 10) * 10
year_max <- 2026
year_levels <- as.character(seq(year_min, year_max, 1))
year_breaks <- as.character(seq(year_min, year_max, 10))

month_levels <- month.abb

region_levels <- c(
  clean_region(get_var(plankton_meta,"REGION")),
  clean_region(get_var(inverts_meta,"REGION")),
  clean_region(get_var(fish_meta,"REGION"))
) |> abbr_region() |> na.omit() |> unique()

region_levels <- c("E","SE","SW","York.","NE","NW","Lond.","EMid")

reason_levels <- c(
  clean_reason(get_var(plankton_meta,"SAMPLE_REASON")),
  clean_reason(get_var(inverts_meta,"SAMPLE_REASON"))
) |> na.omit() |> table() |> sort(TRUE) |> names()

salinity_levels <- c(
  "Fresh",
  "Olig",
  "Brackish",
  "Marine"
)

bar_counts <- function(v, fill_col,
                       levels = NULL,
                       top_n = NULL,
                       min_n = NULL,
                       other_lab = "Other",
                       x_angle = 0, x_title = NULL,
                       complete_zeros = TRUE,
                       reorder_by_n = FALSE) {

  v <- dplyr::na_if(as.character(v), "")
  v <- v[!is.na(v)]

  if (length(v) == 0) {
    return(ggplot() + theme_void() + theme(plot.margin = margin(8, 10, 8, 4)))
  }

  if (!is.null(levels)) v <- factor(v, levels = levels) else v <- factor(v)

  if (!is.null(min_n)) {
    v <- forcats::fct_lump_min(v, min = min_n, other_level = other_lab)
  } else if (!is.null(top_n)) {
    v <- forcats::fct_lump_n(v, n = top_n, other_level = other_lab)
  }

  df <- tibble(val = v) |> count(val, name = "n")

  if (!is.null(levels) && isTRUE(complete_zeros) && !isTRUE(reorder_by_n)) {
    df <- tidyr::complete(df, val = factor(levels, levels = levels), fill = list(n = 0))
  }

  if (nrow(df) == 0 || all(df$n == 0)) {
    return(ggplot() + theme_void() + theme(plot.margin = margin(8, 10, 8, 4)))
  }

  if (isTRUE(reorder_by_n)) {
    df <- df |> mutate(val = forcats::fct_reorder(val, n, .desc = TRUE))
  }

  if (other_lab %in% as.character(df$val)) {
    df <- df |> mutate(val = forcats::fct_relevel(val, other_lab, after = Inf))
  }

  ggplot(df, aes(x = val, y = n)) +
    geom_col(fill = fill_col, width = 0.85) +
    labs(x = x_title, y = NULL) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      axis.text.x = element_text(size = 13, angle = x_angle, hjust = ifelse(x_angle == 0, 0.5, 1)),
      axis.text.y = element_text(size = 11),
      axis.ticks  = element_line(linewidth = 0.3),
      axis.title.x = element_text(size = 14, face = "bold", margin = margin(t = 8)),
      plot.margin  = margin(8, 10, 8, 4)
    )
}

bar_counts_binned <- function(x, fill_col, x_title = NULL,
                              breaks = NULL,
                              axis_breaks = scales::pretty_breaks(n = 6),
                              axis_minor_breaks = NULL) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[!is.na(x)]

  if (length(x) == 0) {
    return(ggplot() + theme_void() + theme(plot.margin = margin(8, 10, 8, 4)))
  }

  if (is.null(breaks)) breaks <- unique(pretty(range(x), n = 15))
  breaks <- sort(unique(breaks))
  if (length(breaks) < 2) breaks <- c(min(x), max(x))

  bins <- cut(x, breaks = breaks, include.lowest = TRUE, right = FALSE)
  df <- tibble(bin = bins) |> count(bin, name = "n")

  lev <- levels(bins)
  df <- df |> mutate(
    bin_chr = as.character(bin),
    idx = match(bin_chr, lev),
    xmin = breaks[idx],
    xmax = breaks[idx + 1]
  )

  ggplot(df) +
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = n), fill = fill_col) +
    scale_x_continuous(breaks = axis_breaks, minor_breaks = axis_minor_breaks) +
    labs(x = x_title, y = NULL) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      axis.text.x = element_text(size = 10),
      axis.text.y = element_text(size = 10),
      axis.ticks  = element_line(linewidth = 0.3),
      axis.title.x = element_text(size = 12, face = "bold", margin = margin(t = 8)),
      plot.margin  = margin(8, 10, 8, 4)
    )
}

meta_panel <- function(sf_obj, dataset_key, var_kind, var_name,
                       levels = NULL, top_n = NULL, other_lab = "Other",
                       show_strip = TRUE,
                       x_title = NULL,
                       axis_x_text_size = 13,
                       strip_label_size = 15) {

  raw <- get_var(sf_obj, var_name)

  if (all(is.na(raw)) || all(dplyr::na_if(stringr::str_squish(as.character(raw)), "") %>% is.na())) {
    p <- ggplot() + theme_void() + theme(plot.margin = margin(8, 10, 8, 4))
    return(strip_panel(
      p, pretty_dataset_label(dataset_key), strip_cols[[dataset_key]],
      show_strip = show_strip,
      strip_label_size = strip_label_size
    ))
  }

  if (var_kind %in% c("SHORE", "DEPTH")) {
    x <- suppressWarnings(as.numeric(raw))
    brks <- pretty(range(x, na.rm = TRUE), n = 20)

    if (var_kind == "SHORE") {
      p <- bar_counts_binned(
        x, cols[[dataset_key]],
        x_title = x_title,
        breaks = brks,
        axis_breaks = scales::breaks_width(100),
        axis_minor_breaks = scales::breaks_width(50)
      ) +
        theme(axis.text.x = element_text(size = axis_x_text_size - 3))
    } else {
      p <- bar_counts_binned(
        x, cols[[dataset_key]],
        x_title = x_title,
        breaks = brks
      ) +
        theme(axis.text.x = element_text(size = axis_x_text_size - 3))
    }

    return(strip_panel(
      p, pretty_dataset_label(dataset_key), strip_cols[[dataset_key]],
      show_strip = show_strip,
      strip_label_size = strip_label_size
    ))
  }

  v <- switch(
    var_kind,
    REGION = clean_region(raw) |> abbr_region(),
    YEAR   = raw,
    MONTH  = month_abbrev(raw),
    REASON = clean_reason(raw),
    METHOD = clean_method(raw),
    SAL    = order_salinity_zone(raw),
    raw
  )

  x_angle <- if (var_kind == "METHOD") 55 else if (var_kind %in% c("REGION", "REASON")) 35 else 0

  complete_zeros <- var_kind %in% c("YEAR", "MONTH", "REGION", "REASON")
  reorder_by_n   <- var_kind %in% c("METHOD", "REASON")
  if (var_kind %in% c("SAL")) complete_zeros <- FALSE

  p <- bar_counts(
    v, cols[[dataset_key]],
    levels = levels, top_n = top_n, other_lab = other_lab,
    x_angle = x_angle, x_title = x_title,
    complete_zeros = complete_zeros,
    reorder_by_n = reorder_by_n
  ) +
    theme(axis.text.x = element_text(
      size = axis_x_text_size,
      angle = x_angle,
      hjust = ifelse(x_angle == 0, 0.5, 1)
    ))

  if (var_kind == "YEAR") p <- p + scale_x_discrete(breaks = year_breaks)

  strip_panel(
    p, pretty_dataset_label(dataset_key), strip_cols[[dataset_key]],
    show_strip = show_strip,
    strip_label_size = strip_label_size
  )
}

meta_panel_reason <- function(sf_obj, dataset_key, var_name,
                              min_n,
                              show_strip = TRUE,
                              x_title = NULL,
                              axis_x_text_size = 13,
                              strip_label_size = 15) {

  raw <- get_var(sf_obj, var_name)
  v <- clean_reason(raw)

  x_angle <- 35

  p <- bar_counts(
    v, cols[[dataset_key]],
    levels = NULL,
    min_n = min_n,
    other_lab = "Other",
    x_angle = x_angle,
    x_title = x_title,
    complete_zeros = FALSE,
    reorder_by_n = TRUE
  ) +
    theme(axis.text.x = element_text(size = axis_x_text_size, angle = x_angle, hjust = 1))

  strip_panel(
    p, pretty_dataset_label(dataset_key), strip_cols[[dataset_key]],
    show_strip = show_strip,
    strip_label_size = strip_label_size
  )
}

reason_col <- function(min_n_plankton, min_n_inverts,
                       show_strips = FALSE,
                       bottom_x_title = "Survey reason") {

  plist <- list(
    meta_panel_reason(plankton_meta, "plankton", "SAMPLE_REASON",
                      min_n = min_n_plankton,
                      show_strip = show_strips, x_title = NULL),

    meta_panel_reason(inverts_meta,  "inverts",  "SAMPLE_REASON",
                      min_n = min_n_inverts,
                      show_strip = show_strips, x_title = bottom_x_title),

    ggplot() + theme_void()
  )

  wrap_plots(plist, ncol = 1, heights = c(1, 1, 1.18))
}

meta_column <- function(var_label, var_kind,
                        plank_var, invert_var, fish_var,
                        levels = NULL, top_n = NULL, other_lab = "Other",
                        show_strips = TRUE,
                        bottom_x_title = NULL,
                        heights = c(1, 1, 1.18)) {

  xlab <- if (is.null(bottom_x_title)) var_label else bottom_x_title

  plist <- list(
    meta_panel(plankton_meta, "plankton", var_kind, plank_var, levels, top_n, other_lab,
               show_strip = show_strips, x_title = NULL),
    meta_panel(inverts_meta,  "inverts",  var_kind, invert_var, levels, top_n, other_lab,
               show_strip = show_strips, x_title = NULL),
    meta_panel(fish_meta,     "fish",     var_kind, fish_var,   levels, top_n, other_lab,
               show_strip = show_strips, x_title = xlab)
  )

  wrap_plots(plist, ncol = 1, heights = heights)
}

fig_meta_1 <- wrap_plots(list(
  meta_column("Year",   "YEAR",   "YEAR","YEAR","YEAR",
              year_levels, show_strips = TRUE,  bottom_x_title = "Year"),
  meta_column("Month",  "MONTH",  "MONTH","MONTH","MONTH",
              month_levels, show_strips = FALSE, bottom_x_title = "Month"),
  meta_column("Region", "REGION", "REGION","REGION","REGION",
              region_levels, show_strips = FALSE, bottom_x_title = "Region")
), ncol = 3)

ggsave(file.path(wd.output, paste0(code_name, "_fig_meta_1.png")),
       fig_meta_1, width = 16, height = 10.5, dpi = 300, bg = "white")

p_method_pla <- meta_panel(plankton_meta, "plankton", "METHOD", "METHOD",
                           levels = NULL, top_n = NULL, other_lab = "Other",
                           show_strip = TRUE, x_title = NULL,
                           axis_x_text_size = 15, strip_label_size = 19)

p_method_inv <- meta_panel(inverts_meta,  "inverts",  "METHOD", "METHOD",
                           levels = NULL, top_n = NULL, other_lab = "Other",
                           show_strip = TRUE, x_title = NULL,
                           axis_x_text_size = 15, strip_label_size = 19)

p_method_fis <- meta_panel(fish_meta,     "fish",     "METHOD", "METHOD",
                           levels = NULL, top_n = NULL, other_lab = "Other",
                           show_strip = TRUE, x_title = "Survey method",
                           axis_x_text_size = 15, strip_label_size = 19)

p_reason_pla <- meta_panel_reason(plankton_meta, "plankton", "SAMPLE_REASON",
                                  min_n = 200, show_strip = FALSE, x_title = NULL,
                                  axis_x_text_size = 15, strip_label_size = 19)

p_reason_inv <- meta_panel_reason(inverts_meta,  "inverts",  "SAMPLE_REASON",
                                  min_n = 150, show_strip = FALSE, x_title = NULL,
                                  axis_x_text_size = 15, strip_label_size = 19)

xlab_reason <- cowplot::ggdraw() +
  cowplot::draw_label("Survey reason", fontface = "bold", size = 12, x = 0.5, y = 0.98, vjust = 1) +
  theme(plot.margin = margin(0, 0, 0, 0))

fig_meta_2 <-
  p_method_pla + p_reason_pla +
  p_method_inv + p_reason_inv +
  p_method_fis + xlab_reason +
  patchwork::plot_layout(ncol = 2)

ggsave(file.path(wd.output, paste0(code_name, "_fig_meta_2.png")),
       fig_meta_2, width = 16, height = 13, dpi = 300, bg = "white")

fig_meta_3 <- wrap_plots(list(
  meta_column("Shore distance", "SHORE",
              "shore_m","shore_m","shore_m",
              levels = NULL, top_n = NULL,
              show_strips = TRUE, bottom_x_title = "Distance from mean high water line (m)"),

  meta_column("Depth", "DEPTH",
              "depth_m","depth_m","depth_m",
              levels = NULL, top_n = NULL,
              show_strips = FALSE, bottom_x_title = "Depth (m)"),

  meta_column("Salinity zone", "SAL",
              "salinity_zone","salinity_zone","salinity_zone",
              levels = salinity_levels, top_n = NULL,
              show_strips = FALSE, bottom_x_title = "Salinity zone")
), ncol = 3)

ggsave(file.path(wd.output, paste0(code_name, "_fig_meta_3.png")),
       fig_meta_3, width = 16, height = 10.5, dpi = 300, bg = "white")

############################################
########  LAND COVER - LOCAL (SITE) ########
############################################

library(sf)
library(terra)
library(ggplot2)
library(dplyr)
library(stringr)
library(purrr)
library(patchwork)
library(rnaturalearth)

safe_rast <- function(path) {
  if (!is.na(path) && nzchar(path) && file.exists(path)) rast(path) else NULL
}

pick_file <- function(files, patterns) {
  for (pat in patterns) {
    hit <- files[str_detect(files, regex(pat, ignore_case = TRUE))]
    if (length(hit) > 0) return(hit[1])
  }
  NA_character_
}

expand_bbox <- function(bb, frac = 0.08) {
  dx <- (bb["xmax"] - bb["xmin"]) * frac
  dy <- (bb["ymax"] - bb["ymin"]) * frac
  bb2 <- bb
  bb2["xmin"] <- bb["xmin"] - dx
  bb2["xmax"] <- bb["xmax"] + dx
  bb2["ymin"] <- bb["ymin"] - dy
  bb2["ymax"] <- bb["ymax"] + dy
  bb2
}

panel_limits <- function(v) {
  v <- v[is.finite(v)]
  if (!length(v)) return(c(0, 1))
  hi <- suppressWarnings(as.numeric(stats::quantile(v, probs = 0.99, na.rm = TRUE, names = FALSE, type = 7)))
  hi <- max(hi, 1e-6)
  c(0, hi)
}

make_raster_plot_fast <- function(r, title_lab, bg_sf, bb_plot, max_cells = 250000) {
  if (is.null(r)) {
    return(
      ggplot() +
        geom_blank() +
        labs(title = paste0(title_lab, " (missing)")) +
        theme_void()
    )
  }

  r2 <- terra::crop(r, terra::ext(bb_plot["xmin"], bb_plot["xmax"], bb_plot["ymin"], bb_plot["ymax"]))

  nc <- terra::ncell(r2)
  if (is.finite(nc) && nc > max_cells) {
    f <- max(1L, as.integer(ceiling(sqrt(nc / max_cells))))
    r2 <- terra::aggregate(r2, fact = f, fun = "mean", na.rm = TRUE)
  }

  df <- as.data.frame(r2, xy = TRUE, na.rm = TRUE) |>
    rename(value = 3)

  dx <- terra::res(r2)[1]
  dy <- terra::res(r2)[2]
  lims <- panel_limits(df$value)

  bg_crop <- tryCatch(sf::st_crop(bg_sf, bb_plot), error = function(e) NULL)

  ggplot() +
    {if (!is.null(bg_crop) && nrow(bg_crop) > 0)
      geom_sf(data = bg_crop, fill = "grey93", colour = "grey80", linewidth = 0.2)} +
    geom_tile(data = df, aes(x = x, y = y, fill = value), width = dx, height = dy) +
    geom_sf(data = studyarea, colour = "black", fill = NA, linewidth = 0.35) +
    scale_fill_viridis_c(
      option = "C",
      trans = "sqrt",
      limits = lims,
      oob = scales::squish
    ) +
    coord_sf(
      xlim = c(bb_plot["xmin"], bb_plot["xmax"]),
      ylim = c(bb_plot["ymin"], bb_plot["ymax"]),
      expand = FALSE
    ) +
    labs(title = title_lab, fill = "") +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(size = 14, face = "bold", margin = margin(b = 4)),
      axis.title = element_blank(),
      axis.text  = element_text(size = 7),
      legend.position = "right",
      panel.grid = element_blank(),
      plot.margin = margin(6,6,6,6)
    )
}

blank_panel <- function() {
  ggplot() + theme_void() + theme(plot.margin = margin(6,6,6,6))
}

all_tifs <- list.files(
  wd.main,
  pattern = paste0("^", prefix_tag, "lc_buf_.*_1000m\\.tif$"),
  full.names = TRUE
)

lc_files <- c(
  "Broadleaf woodland" = pick_file(all_tifs, c("lc_buf_.*(broadleaf|nfi_broadleaf).*_1000m\\.tif$")),
  "Conifer woodland"   = pick_file(all_tifs, c("lc_buf_.*(conifer|nfi_conifer).*_1000m\\.tif$")),
  "Ancient woodland"   = pick_file(all_tifs, c("lc_buf_anc_1000m\\.tif$", "lc_buf_.*(ancient|\\banc\\b).*_1000m\\.tif$")),
  "Urban"              = pick_file(all_tifs, c("lc_buf_.*lcm_urb.*_1000m\\.tif$", "lc_buf_.*\\burban\\b.*_1000m\\.tif$")),
  "Suburban"           = pick_file(all_tifs, c("lc_buf_.*lcm_suburb.*_1000m\\.tif$", "lc_buf_.*\\bsuburb\\b.*_1000m\\.tif$")),
  "Arable"             = pick_file(all_tifs, c("lc_buf_.*lcm_arable.*_1000m\\.tif$", "lc_buf_.*\\barable\\b.*_1000m\\.tif$")),
  "Improved grassland" = pick_file(all_tifs, c("lc_buf_.*lcm_impgrass.*_1000m\\.tif$", "lc_buf_.*imp.*grass.*_1000m\\.tif$"))
)

bg_sf <- rnaturalearth::ne_countries(country = "United Kingdom", scale = "medium", returnclass = "sf")
bg_sf <- sf::st_transform(bg_sf, sf::st_crs(studyarea))

bb_eng <- sf::st_bbox(studyarea)
bb_plot <- expand_bbox(bb_eng, frac = 0.08)

p_broad <- make_raster_plot_fast(safe_rast(lc_files[["Broadleaf woodland"]]), "Broadleaf woodland", bg_sf, bb_plot)
p_conif <- make_raster_plot_fast(safe_rast(lc_files[["Conifer woodland"]]), "Conifer woodland", bg_sf, bb_plot)
p_anc   <- make_raster_plot_fast(safe_rast(lc_files[["Ancient woodland"]]), "Ancient woodland", bg_sf, bb_plot)

p_urb   <- make_raster_plot_fast(safe_rast(lc_files[["Urban"]]), "Urban", bg_sf, bb_plot)
p_sub   <- make_raster_plot_fast(safe_rast(lc_files[["Suburban"]]), "Suburban", bg_sf, bb_plot)

p_arab  <- make_raster_plot_fast(safe_rast(lc_files[["Arable"]]), "Arable", bg_sf, bb_plot)
p_imp   <- make_raster_plot_fast(safe_rast(lc_files[["Improved grassland"]]), "Improved grassland", bg_sf, bb_plot)

lc_local_fig <-
  (p_broad | p_conif | p_anc) /
  (p_urb   | p_sub   | blank_panel()) /
  (p_arab  | p_imp   | blank_panel())

ggsave(
  file.path(wd.output, paste0(code_name, "_lc_maps_local.png")),
  lc_local_fig,
  width = 14.0,
  height = 13.0,
  dpi = 300,
  bg = "white"
)


############################################
####### GB CATCHMENT LANDCOVER GRID ########
############################################

gb_bb   <- make_bbox_ll(-8.8, 2.3, 49.7, 61.1, st_crs(ws_meta))
gb_xlim <- c(as.numeric(gb_bb["xmin"]), as.numeric(gb_bb["xmax"]))
gb_ylim <- c(as.numeric(gb_bb["ymin"]), as.numeric(gb_bb["ymax"]))

ws_gb <- suppressWarnings(st_crop(ws_meta, gb_bb))

ws_gb_plot <- tryCatch(
  st_simplify(ws_gb, dTolerance = max(diff(gb_xlim), diff(gb_ylim)) * 0.00030, preserveTopology = TRUE),
  error = function(e) ws_gb
)

bg_theme_gb <- theme(
  plot.title = element_text(size = 15, face = "bold", margin = margin(b = 6)),
  axis.text  = element_text(size = 8),
  axis.title = element_blank(),
  panel.background = element_rect(fill = "#E8F2FA", colour = NA),
  plot.background  = element_rect(fill = "white", colour = NA),
  panel.grid.major = element_line(colour = "grey88", linewidth = 0.25),
  panel.grid.minor = element_blank(),
  panel.border     = element_rect(colour = "grey85", fill = NA, linewidth = 0.35),
  plot.margin      = margin(6, 6, 6, 6),
  legend.title     = element_blank(),
  legend.text      = element_text(size = 8),
  legend.key.height = unit(9, "pt"),
  legend.key.width  = unit(9, "pt"),
  legend.position   = "right"
)

base_context_gb <- function(ws_poly, xlim, ylim) {
  ggplot() +
    geom_sf(data = ws_poly, fill = "#F6F3EE", colour = "#2E7D32", linewidth = 0.22, alpha = 0.70) +
    coord_sf(xlim = xlim, ylim = ylim, expand = FALSE, clip = "on") +
    bg_theme_gb
}

get_vnum <- function(ws_poly, col_name) {
  v <- sf::st_drop_geometry(ws_poly)[[col_name]]
  if (is.factor(v)) v <- as.character(v)
  suppressWarnings(as.numeric(v))
}

panel_limits <- function(vnum) {
  vnum <- vnum[is.finite(vnum)]
  if (!length(vnum)) return(c(0, 1))
  hi <- suppressWarnings(as.numeric(stats::quantile(vnum, probs = 0.99, na.rm = TRUE, names = FALSE, type = 7)))
  hi <- max(hi, 1e-6)
  c(0, hi)
}

pretty_title <- function(col_name) {
  if (col_name == "ws_anc")           return("Ancient woodland")
  if (col_name == "ws_nfi_broadleaf") return("Broadleaf woodland")
  if (col_name == "ws_nfi_conifer")   return("Conifer woodland")

  t <- col_name |>
    str_replace("^ws_nfi_", "") |>
    str_replace("^ws_lcm_", "") |>
    str_replace("^ws_", "") |>
    str_replace_all("_", " ") |>
    str_squish() |>
    str_to_lower()

  t <- recode(
    t,
    "urb"      = "urban",
    "suburb"   = "suburban",
    "impgrass" = "improved grassland",
    "sngrass"  = "semi-natural grassland",
    "fwater"   = "fresh water",
    .default = t
  )

  str_to_sentence(t)
}

make_lc_map <- function(ws_poly, xlim, ylim, col_name) {
  vnum <- get_vnum(ws_poly, col_name)
  lims <- panel_limits(vnum)

  base_context_gb(ws_poly, xlim, ylim) +
    geom_sf(data = ws_poly, aes(fill = vnum), colour = NA, alpha = 0.90) +
    geom_sf(data = ws_poly, fill = NA, colour = "#2E7D32", linewidth = 0.16, alpha = 0.55) +
    scale_fill_viridis_c(
      option = "C",
      limits = lims,
      oob = scales::squish,
      trans = "sqrt",
      breaks = pretty_breaks(n = 4),
      labels = label_number(accuracy = 0.01, trim = TRUE)
    ) +
    labs(title = pretty_title(col_name))
}

blank_panel <- function() {
  ggplot() + theme_void() + theme(plot.margin = margin(6, 6, 6, 6))
}

pick_first_existing <- function(cands, nm) {
  hit <- intersect(cands, nm)
  if (length(hit)) hit[1] else NA_character_
}

nm <- names(ws_meta)

col_broadleaf <- pick_first_existing(c("ws_nfi_broadleaf", "ws_nfi_broadleaf_2500m", "ws_nfi_broadleaf_1000m", "ws_nfi_broadleaf_250m", "ws_nfi_broadleaf_100m"), nm)
col_conifer   <- pick_first_existing(c("ws_nfi_conifer", "ws_nfi_conifer_2500m", "ws_nfi_conifer_1000m", "ws_nfi_conifer_250m", "ws_nfi_conifer_100m"), nm)
col_anc       <- pick_first_existing(c("ws_anc", "ws_anc_2500m", "ws_ancwood_2500m"), nm)

col_urban      <- pick_first_existing(c("ws_lcm_urb", "ws_lcm_urban"), nm)
col_suburban   <- pick_first_existing(c("ws_lcm_suburb", "ws_lcm_suburban"), nm)
col_arable     <- pick_first_existing(c("ws_lcm_arable"), nm)
col_impgrass   <- pick_first_existing(c("ws_lcm_impgrass", "ws_lcm_imp_grass", "ws_lcm_improved_grassland"), nm)

col_upland     <- pick_first_existing(c("ws_lcm_upland"), nm)
col_peatland   <- pick_first_existing(c("ws_lcm_peatland"), nm)
col_sng        <- pick_first_existing(c("ws_lcm_sngrass", "ws_lcm_sngras", "ws_lcm_sng_grass", "ws_lcm_semingrass", "ws_lcm_seminatural_grassland"), nm)
col_fwater     <- pick_first_existing(c("ws_lcm_fwater", "ws_lcm_freshwater", "ws_lcm_fresh_water"), nm)

cols_order <- c(
  col_broadleaf, col_conifer, col_anc, NA_character_,
  col_urban, col_suburban, col_arable, col_impgrass,
  col_upland, col_peatland, col_sng, col_fwater
)

lc_plots <- map(cols_order, function(cc) {
  if (is.na(cc)) return(blank_panel())
  make_lc_map(ws_gb_plot, gb_xlim, gb_ylim, cc)
})

lc_fig <- wrap_plots(lc_plots, ncol = 4)

ggsave(
  file.path(wd.output, paste0(code_name, "_lc_maps_ws.png")),
  lc_fig,
  width = 14.0,
  height = 12.5,
  dpi = 300,
  bg = "white"
)









############################################
########### LAND COVER BARPLOTS ############
############################################

wfd_lc <- st_read(file.path(wd.main, "1_wfd_lc.gpkg"), quiet = TRUE)

all_lcm_cols <- names(wfd_lc) |>
  stringr::str_subset("^ws_lcm_")

agri_cols  <- intersect(c("ws_lcm_arable", "ws_lcm_impgrass"), all_lcm_cols)
urban_cols <- intersect(c("ws_lcm_urb", "ws_lcm_suburb"), all_lcm_cols)
other_cols <- setdiff(all_lcm_cols, c(agri_cols, urban_cols))

rip_scales <- c(100, 250, 1000, 2500)

rip_forest_cols <- unlist(lapply(
  rip_scales,
  function(d) c(
    paste0("rip_anc_", d, "m"),
    paste0("rip_nfi_broadleaf_", d, "m"),
    paste0("rip_nfi_conifer_", d, "m")
  )
))

rip_forest_cols <- intersect(rip_forest_cols, names(wfd_lc))

classify_ecological_condition <- function(x) {
  x <- stringr::str_squish(as.character(x))

  dplyr::case_when(
    x %in% c("High", "Good", "Good ecological potential") ~ "High/Good",
    x %in% c("Moderate", "Moderate ecological potential") ~ "Moderate",
    x %in% c("Poor", "Bad") ~ "Poor/Bad",
    x %in% c("Not assessed") ~ NA_character_,
    TRUE ~ NA_character_
  )
}

forest_df <- wfd_lc |>
  st_drop_geometry() |>
  transmute(
    catchment          = as.character(waterbody_name),
    country            = as.character(country),
    ecological_status  = as.character(ecological_status),
    ws_anc             = suppressWarnings(as.numeric(ws_anc)),
    ws_nfi_broadleaf   = suppressWarnings(as.numeric(ws_nfi_broadleaf)),
    ws_nfi_conifer     = suppressWarnings(as.numeric(ws_nfi_conifer)),
    across(all_of(all_lcm_cols), ~ suppressWarnings(as.numeric(.x))),
    across(all_of(rip_forest_cols), ~ suppressWarnings(as.numeric(.x)))
  ) |>
  mutate(
    catchment         = if_else(is.na(catchment) | catchment == "", "Unknown catchment", catchment),
    country           = if_else(is.na(country)   | country   == "", "Unknown", country),
    ws_anc            = replace_na(ws_anc, 0),
    ws_nfi_broadleaf  = replace_na(ws_nfi_broadleaf, 0),
    ws_nfi_conifer    = replace_na(ws_nfi_conifer, 0),
    across(all_of(all_lcm_cols), ~ replace_na(.x, 0)),
    across(all_of(rip_forest_cols), ~ replace_na(.x, 0)),
    eco_condition     = classify_ecological_condition(ecological_status)
  ) |>
  filter(!is.na(eco_condition)) |>
  mutate(
    forest_total  = ws_nfi_broadleaf + ws_nfi_conifer,
    ancient_used  = pmin(ws_anc, forest_total),
    broadleaf_adj = if_else(
      forest_total > 0,
      pmax(ws_nfi_broadleaf - ancient_used * (ws_nfi_broadleaf / forest_total), 0),
      0
    ),
    conifer_adj = if_else(
      forest_total > 0,
      pmax(ws_nfi_conifer - ancient_used * (ws_nfi_conifer / forest_total), 0),
      0
    ),
    eco_rank = case_when(
      eco_condition == "High/Good" ~ 0L,
      eco_condition == "Moderate" ~ 1L,
      eco_condition == "Poor/Bad" ~ 2L,
      TRUE ~ 99L
    )
  ) |>
  filter(forest_total > 0)

for (d in rip_scales) {
  anc_col   <- paste0("rip_anc_", d, "m")
  broad_col <- paste0("rip_nfi_broadleaf_", d, "m")
  conf_col  <- paste0("rip_nfi_conifer_", d, "m")

  if (all(c(anc_col, broad_col, conf_col) %in% names(forest_df))) {
    total_col      <- paste0("rip_total_", d, "m")
    anc_used_col   <- paste0("rip_anc_used_", d, "m")
    broad_adj_col  <- paste0("rip_broadleaf_adj_", d, "m")
    conf_adj_col   <- paste0("rip_conifer_adj_", d, "m")

    forest_df[[total_col]]    <- forest_df[[broad_col]] + forest_df[[conf_col]]
    forest_df[[anc_used_col]] <- pmin(forest_df[[anc_col]], forest_df[[total_col]])

    forest_df[[broad_adj_col]] <- if_else(
      forest_df[[total_col]] > 0,
      pmax(
        forest_df[[broad_col]] - forest_df[[anc_used_col]] * (forest_df[[broad_col]] / forest_df[[total_col]]),
        0
      ),
      0
    )

    forest_df[[conf_adj_col]] <- if_else(
      forest_df[[total_col]] > 0,
      pmax(
        forest_df[[conf_col]] - forest_df[[anc_used_col]] * (forest_df[[conf_col]] / forest_df[[total_col]]),
        0
      ),
      0
    )
  }
}

preferred_country_order <- c("England", "Scotland", "Wales")
country_levels <- c(
  preferred_country_order[preferred_country_order %in% unique(forest_df$country)],
  setdiff(sort(unique(forest_df$country)), preferred_country_order)
)

forest_df <- forest_df |>
  mutate(country = factor(country, levels = country_levels)) |>
  group_by(country) |>
  arrange(eco_rank, desc(forest_total), catchment, .by_group = TRUE) |>
  mutate(
    estuary_id   = row_number(),
    estuary_id_f = factor(estuary_id, levels = estuary_id)
  ) |>
  ungroup()

country_labs_df <- forest_df |>
  count(country, name = "n") |>
  mutate(lab = paste0(country, "\n(n = ", n, ")"))

country_labs <- stats::setNames(country_labs_df$lab, country_labs_df$country)

forest_long <- forest_df |>
  select(country, estuary_id, estuary_id_f, ancient_used, broadleaf_adj, conifer_adj) |>
  pivot_longer(
    cols = c(conifer_adj, broadleaf_adj, ancient_used),
    names_to = "forest_type",
    values_to = "cover"
  ) |>
  mutate(
    forest_type = recode(
      forest_type,
      conifer_adj   = "Conifer woodland",
      broadleaf_adj = "Broadleaf woodland",
      ancient_used  = "Ancient woodland"
    ),
    forest_type = factor(
      forest_type,
      levels = c("Conifer woodland", "Broadleaf woodland", "Ancient woodland")
    )
  )

make_rip_long <- function(df, d) {
  anc_used_col  <- paste0("rip_anc_used_", d, "m")
  broad_adj_col <- paste0("rip_broadleaf_adj_", d, "m")
  conf_adj_col  <- paste0("rip_conifer_adj_", d, "m")

  needed <- c(anc_used_col, broad_adj_col, conf_adj_col)
  if (!all(needed %in% names(df))) {
    return(tibble(
      country = factor(),
      estuary_id = integer(),
      estuary_id_f = factor(),
      forest_type = factor(),
      cover = numeric(),
      scale = character()
    ))
  }

  df |>
    select(country, estuary_id, estuary_id_f, all_of(needed)) |>
    pivot_longer(
      cols = all_of(c(conf_adj_col, broad_adj_col, anc_used_col)),
      names_to = "forest_type",
      values_to = "cover"
    ) |>
    mutate(
      forest_type = recode(
        forest_type,
        !!conf_adj_col  := "Conifer woodland",
        !!broad_adj_col := "Broadleaf woodland",
        !!anc_used_col  := "Ancient woodland"
      ),
      forest_type = factor(
        forest_type,
        levels = c("Conifer woodland", "Broadleaf woodland", "Ancient woodland")
      ),
      scale = paste0(d, " m")
    )
}

rip_long_list <- lapply(rip_scales, function(d) make_rip_long(forest_df, d))
names(rip_long_list) <- paste0(rip_scales, "m")

make_lcm_long <- function(df, cols) {
  if (length(cols) == 0) {
    return(tibble(
      country = factor(),
      estuary_id = integer(),
      estuary_id_f = factor(),
      land_cover_type = factor(),
      cover = numeric()
    ))
  }

  df |>
    select(country, estuary_id, estuary_id_f, all_of(cols)) |>
    pivot_longer(
      cols = all_of(cols),
      names_to = "land_cover_type",
      values_to = "cover"
    ) |>
    mutate(
      land_cover_type = recode(
        land_cover_type,
        ws_lcm_arable   = "Arable",
        ws_lcm_impgrass = "Improved grassland",
        ws_lcm_urb      = "Urban",
        ws_lcm_suburb   = "Suburban",
        ws_lcm_sngrass  = "Semi-natural grassland",
        ws_lcm_peatland = "Peatland",
        ws_lcm_upland   = "Upland",
        ws_lcm_fwater   = "Freshwater",
        .default = stringr::str_remove(land_cover_type, "^ws_lcm_") |>
          stringr::str_replace_all("_", " ") |>
          stringr::str_to_sentence()
      )
    )
}

agri_long  <- make_lcm_long(forest_df, agri_cols)
urban_long <- make_lcm_long(forest_df, urban_cols)
other_long <- make_lcm_long(forest_df, other_cols)

if (nrow(agri_long) > 0) {
  agri_long <- agri_long |>
    mutate(land_cover_type = factor(land_cover_type, levels = c("Improved grassland", "Arable")))
}

if (nrow(urban_long) > 0) {
  urban_long <- urban_long |>
    mutate(land_cover_type = factor(land_cover_type, levels = c("Suburban", "Urban")))
}

other_levels <- c(
  "Semi-natural grassland",
  "Peatland",
  "Upland",
  "Freshwater",
  setdiff(unique(other_long$land_cover_type), c("Semi-natural grassland", "Peatland", "Upland", "Freshwater"))
)

if (nrow(other_long) > 0) {
  other_long <- other_long |>
    mutate(land_cover_type = factor(land_cover_type, levels = other_levels))
}

forest_cols <- c(
  "Ancient woodland"   = "#1B7837",
  "Broadleaf woodland" = "#5AAE61",
  "Conifer woodland"   = "#00441B"
)

lcm_cols <- c(
  "Arable"                 = "#C2A34A",
  "Improved grassland"     = "#B8DE6F",
  "Suburban"               = "#B2B2B2",
  "Urban"                  = "#7F7F7F",
  "Semi-natural grassland" = "#7CAE00",
  "Peatland"               = "#F8766D",
  "Upland"                 = "#C77CFF",
  "Freshwater"             = "#1FBFCF"
)

missing_lcm_types <- setdiff(
  unique(c(
    as.character(agri_long$land_cover_type),
    as.character(urban_long$land_cover_type),
    as.character(other_long$land_cover_type)
  )),
  names(lcm_cols)
)

if (length(missing_lcm_types) > 0) {
  extra_cols <- scales::hue_pal()(length(missing_lcm_types))
  names(extra_cols) <- missing_lcm_types
  lcm_cols <- c(lcm_cols, extra_cols)
}

condition_cols <- c(
  "High/Good"                   = "#1B9E77",
  "Moderate" = "#2F2F2F",
  "Poor/Bad"             = "#D73027"
)

stacked_max <- function(df, x_col, y_col) {
  if (nrow(df) == 0) return(0)
  df |>
    group_by(.data[[x_col]], country) |>
    summarise(total = sum(.data[[y_col]], na.rm = TRUE), .groups = "drop") |>
    summarise(mx = max(total, na.rm = TRUE)) |>
    pull(mx)
}

forest_y_max <- stacked_max(forest_long, "estuary_id_f", "cover")

other_y_max <- max(
  stacked_max(agri_long,  "estuary_id_f", "cover"),
  stacked_max(urban_long, "estuary_id_f", "cover"),
  stacked_max(other_long, "estuary_id_f", "cover"),
  na.rm = TRUE
)

rip_y_max <- max(
  vapply(
    rip_long_list,
    function(x) stacked_max(x, "estuary_id_f", "cover"),
    numeric(1)
  ),
  na.rm = TRUE
)

forest_y_max <- max(forest_y_max, 0.01)
other_y_max  <- max(other_y_max, 0.01)
rip_y_max    <- max(rip_y_max, 0.01)

show_breaks <- c(0, 0.2, 0.4, 0.6, 0.8)

############################################
############ COMMON THEMES #################
############################################

common_facet <- facet_grid(
  ~ country,
  scales = "free_x",
  space = "free_x",
  labeller = as_labeller(country_labs)
)

common_spacing <- theme(
  panel.spacing.x = unit(12, "pt"),
  plot.margin = margin(2, 6, 2, 8)
)

base_panel_theme <- theme_minimal(base_size = 18) +
  theme(
    strip.text = element_blank(),
    strip.background = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.x = element_blank(),
    axis.text.y = element_text(size = 14.5, margin = margin(r = 6)),
    axis.title.y = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(colour = "grey80", linewidth = 0.5),
    panel.border = element_rect(colour = "grey65", fill = NA, linewidth = 0.8),
    panel.background = element_rect(fill = "white", colour = NA),
    legend.position = "none"
  ) +
  common_spacing

condition_row_theme <- theme_minimal(base_size = 18) +
  theme(
    strip.text = element_blank(),
    strip.background = element_blank(),
    axis.text = element_blank(),
    axis.title = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    panel.border = element_rect(colour = "grey65", fill = NA, linewidth = 0.8),
    panel.background = element_rect(fill = "white", colour = NA),
    legend.position = "none"
  ) +
  common_spacing

first_row_strip_theme <- theme_minimal(base_size = 18) +
  theme(
    strip.text = element_text(size = 20, face = "bold", lineheight = 1.1),
    strip.background = element_rect(fill = "grey94", colour = "grey65", linewidth = 0.8),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.x = element_blank(),
    axis.text.y = element_text(size = 14.5, margin = margin(r = 6)),
    axis.title.y = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(colour = "grey80", linewidth = 0.5),
    panel.border = element_rect(colour = "grey65", fill = NA, linewidth = 0.8),
    panel.background = element_rect(fill = "white", colour = NA),
    legend.position = "none"
  ) +
  common_spacing

label_theme <- theme_void() +
  theme(plot.margin = margin(0, 0, 0, 0))

y_axis_lab <- function(label = "% in catchment", size = 7.5) {
  ggplot() +
    annotate(
      "text", x = 0.78, y = 0.5,
      label = label,
      angle = 90,
      hjust = 0.5, vjust = 0.5,
      fontface = "bold", size = size
    ) +
    xlim(0, 1) + ylim(0, 1) +
    label_theme
}

cond_header_content <- cowplot::ggdraw() +
  cowplot::draw_label(
    "Ecological condition:",
    x = 0.045, y = 0.52,
    hjust = 0, vjust = 0.5,
    fontface = "bold", size = 21
  ) +

  # High/Good
  cowplot::draw_grob(
    grid::rectGrob(
      x = 0.245, y = 0.52, width = 0.024, height = 0.38,
      gp = grid::gpar(fill = condition_cols["High/Good"], col = condition_cols["High/Good"])
    )
  ) +
  cowplot::draw_label(
    "High/Good",
    x = 0.263, y = 0.52,
    hjust = 0, vjust = 0.5, size = 18
  ) +

  # Moderate
  cowplot::draw_grob(
    grid::rectGrob(
      x = 0.365, y = 0.52, width = 0.024, height = 0.38,
      gp = grid::gpar(fill = condition_cols["Moderate"], col = condition_cols["Moderate"])
    )
  ) +
  cowplot::draw_label(
    "Moderate",
    x = 0.383, y = 0.52,
    hjust = 0, vjust = 0.5, size = 18
  ) +

  # Poor/Bad
  cowplot::draw_grob(
    grid::rectGrob(
      x = 0.485, y = 0.52, width = 0.024, height = 0.38,
      gp = grid::gpar(fill = condition_cols["Poor/Bad"], col = condition_cols["Poor/Bad"])
    )
  ) +
  cowplot::draw_label(
    "Poor/Bad",
    x = 0.503, y = 0.52,
    hjust = 0, vjust = 0.5, size = 18
  )

cond_header <- cowplot::plot_grid(
  NULL,
  cond_header_content,
  nrow = 1,
  rel_widths = c(0.032, 0.968)
)

vertical_item <- function(label, fill, text_size = 16) {
  cowplot::ggdraw() +
    cowplot::draw_grob(
      grid::rectGrob(
        x = 0.08, y = 0.5, width = 0.07, height = 0.32,  # smaller box
        gp = grid::gpar(fill = fill, col = fill)
      )
    ) +
    cowplot::draw_label(
      label, x = 0.18, y = 0.5,  # closer to box
      hjust = 0, vjust = 0.5, size = text_size
    )
}

vertical_title <- function(label, text_size = 18) {
  cowplot::ggdraw() +
    cowplot::draw_label(
      label, x = 0.5, y = 0.5,
      hjust = 0.5, vjust = 0.5, size = text_size, fontface = "bold"
    )
}

vertical_group <- function(title, items, cols, text_size = 18) {
  item_grobs <- lapply(items, function(nm) vertical_item(nm, cols[[nm]], text_size = text_size))
  do.call(
    cowplot::plot_grid,
    c(
      list(vertical_title(title, text_size = 18)),
      item_grobs,
      list(
        ncol = 1,
        align = "v",
        rel_heights = c(0.6, rep(0.55, length(item_grobs)))
      )
    )
  )
}

legend_forest <- vertical_group(
  "Forest",
  c("Ancient woodland", "Broadleaf woodland", "Conifer woodland"),
  forest_cols,
  text_size = 18
)

legend_agri <- vertical_group(
  "Agriculture",
  c("Improved grassland", "Arable"),
  lcm_cols,
  text_size = 18
)

legend_urban <- vertical_group(
  "Urban",
  c("Suburban", "Urban"),
  lcm_cols,
  text_size = 18
)

legend_other <- vertical_group(
  "Other semi-natural",
  c("Semi-natural grassland", "Peatland", "Upland", "Freshwater"),
  lcm_cols,
  text_size = 18
)

horizontal_item <- function(label, fill, text_size = 18) {
  cowplot::ggdraw() +
    cowplot::draw_grob(
      grid::rectGrob(
        x = 0.10, y = 0.5, width = 0.10, height = 0.34,
        gp = grid::gpar(fill = fill, col = fill)
      )
    ) +
    cowplot::draw_label(
      label, x = 0.20, y = 0.5,
      hjust = 0, vjust = 0.5, size = text_size
    )
}

forest_legend_block_horizontal <- cowplot::ggdraw() +
  cowplot::draw_label(
    "Forest",
    x = 0.50, y = 0.70,
    fontface = "bold", size = 16
  ) +
  cowplot::draw_grob(
    grid::rectGrob(
      x = 0.30, y = 0.34, width = 0.018, height = 0.13,
      gp = grid::gpar(fill = forest_cols["Ancient woodland"], col = forest_cols["Ancient woodland"])
    )
  ) +
  cowplot::draw_label(
    "Ancient woodland",
    x = 0.325, y = 0.34,
    hjust = 0, vjust = 0.5, size = 14.5
  ) +
  cowplot::draw_grob(
    grid::rectGrob(
      x = 0.48, y = 0.34, width = 0.018, height = 0.13,
      gp = grid::gpar(fill = forest_cols["Broadleaf woodland"], col = forest_cols["Broadleaf woodland"])
    )
  ) +
  cowplot::draw_label(
    "Broadleaf woodland",
    x = 0.505, y = 0.34,
    hjust = 0, vjust = 0.5, size = 14.5
  ) +
  cowplot::draw_grob(
    grid::rectGrob(
      x = 0.68, y = 0.34, width = 0.018, height = 0.13,
      gp = grid::gpar(fill = forest_cols["Conifer woodland"], col = forest_cols["Conifer woodland"])
    )
  ) +
  cowplot::draw_label(
    "Conifer woodland",
    x = 0.705, y = 0.34,
    hjust = 0, vjust = 0.5, size = 14.5
  )

forest_legend_block_horizontal <- cowplot::ggdraw() +
  cowplot::draw_label(
    "Forest",
    x = 0.50, y = 0.72,
    fontface = "bold", size = 18
  ) +
  cowplot::draw_grob(
    grid::rectGrob(
      x = 0.27, y = 0.34, width = 0.022, height = 0.16,
      gp = grid::gpar(fill = forest_cols["Ancient woodland"], col = forest_cols["Ancient woodland"])
    )
  ) +
  cowplot::draw_label(
    "Ancient woodland",
    x = 0.30, y = 0.34,
    hjust = 0, vjust = 0.5, size = 16.5
  ) +
  cowplot::draw_grob(
    grid::rectGrob(
      x = 0.46, y = 0.34, width = 0.022, height = 0.16,
      gp = grid::gpar(fill = forest_cols["Broadleaf woodland"], col = forest_cols["Broadleaf woodland"])
    )
  ) +
  cowplot::draw_label(
    "Broadleaf woodland",
    x = 0.49, y = 0.34,
    hjust = 0, vjust = 0.5, size = 16.5
  ) +
  cowplot::draw_grob(
    grid::rectGrob(
      x = 0.67, y = 0.34, width = 0.022, height = 0.16,
      gp = grid::gpar(fill = forest_cols["Conifer woodland"], col = forest_cols["Conifer woodland"])
    )
  ) +
  cowplot::draw_label(
    "Conifer woodland",
    x = 0.70, y = 0.34,
    hjust = 0, vjust = 0.5, size = 16.5
  )

forest_legend_block_vertical <- cowplot::plot_grid(
  NULL,
  legend_forest,
  NULL,
  nrow = 1,
  rel_widths = c(1.1, 0.9, 1.1)
)

land_cover_legend_block <- cowplot::plot_grid(
  NULL,
  legend_forest,
  legend_agri,
  legend_urban,
  legend_other,
  NULL,
  nrow = 1,
  rel_widths = c(0.35, 0.8, 0.8, 0.8, 0.8, 0.35)
)

############################################
##### FIGURE 1: CATCHMENT LAND COVER #######
############################################

p_condition <- ggplot(forest_df, aes(x = estuary_id_f, y = 1, fill = eco_condition)) +
  geom_tile(width = 0.985, height = 0.94, colour = "white", linewidth = 0.18) +
  scale_fill_manual(values = condition_cols, drop = FALSE) +
  common_facet +
  condition_row_theme

p_forest <- ggplot(forest_long, aes(x = estuary_id_f, y = cover, fill = forest_type)) +
  geom_col(width = 0.985, colour = "white", linewidth = 0.08) +
  scale_fill_manual(values = forest_cols, drop = FALSE) +
  scale_y_continuous(
    labels = scales::label_percent(accuracy = 1),
    breaks = show_breaks,
    limits = c(0, forest_y_max),
    expand = expansion(mult = c(0.05, 0.04))
  ) +
  common_facet +
  first_row_strip_theme

p_agri <- ggplot(agri_long, aes(x = estuary_id_f, y = cover, fill = land_cover_type)) +
  geom_col(width = 0.985, colour = "white", linewidth = 0.08) +
  scale_fill_manual(values = lcm_cols[levels(agri_long$land_cover_type)], drop = FALSE) +
  scale_y_continuous(
    labels = scales::label_percent(accuracy = 1),
    breaks = show_breaks,
    limits = c(0, other_y_max),
    expand = expansion(mult = c(0.05, 0.04))
  ) +
  common_facet +
  base_panel_theme

p_urban <- ggplot(urban_long, aes(x = estuary_id_f, y = cover, fill = land_cover_type)) +
  geom_col(width = 0.985, colour = "white", linewidth = 0.08) +
  scale_fill_manual(values = lcm_cols[levels(urban_long$land_cover_type)], drop = FALSE) +
  scale_y_continuous(
    labels = scales::label_percent(accuracy = 1),
    breaks = show_breaks,
    limits = c(0, other_y_max),
    expand = expansion(mult = c(0.05, 0.04))
  ) +
  common_facet +
  base_panel_theme

p_other <- ggplot(other_long, aes(x = estuary_id_f, y = cover, fill = land_cover_type)) +
  geom_col(width = 0.985, colour = "white", linewidth = 0.08) +
  scale_fill_manual(values = lcm_cols[levels(other_long$land_cover_type)], drop = FALSE) +
  scale_y_continuous(
    labels = scales::label_percent(accuracy = 1),
    breaks = show_breaks,
    limits = c(0, other_y_max),
    expand = expansion(mult = c(0.05, 0.04))
  ) +
  common_facet +
  labs(
    x = "Estuaries across Great Britain\nordered by ecological condition / catchment forest cover"
  ) +
  base_panel_theme +
  theme(
    axis.title.x = element_text(size = 20, face = "bold", margin = margin(t = 16))
  )

current_right_panels <- cowplot::plot_grid(
  p_condition,
  p_forest,
  p_agri,
  p_urban,
  p_other,
  ncol = 1,
  rel_heights = c(0.045, 0.265, 0.23, 0.20, 0.26),
  align = "v",
  axis = "lr"
)

current_main_panels <- cowplot::plot_grid(
  y_axis_lab("% in catchment", size = 7.5),
  current_right_panels,
  nrow = 1,
  rel_widths = c(0.04, 0.96),
  align = "h",
  axis = "tb"
)

land_cover_fig <- cowplot::plot_grid(
  cond_header,
  current_main_panels,
  NULL,
  land_cover_legend_block,
  ncol = 1,
  rel_heights = c(0.04, 0.81, 0.025, 0.125)
)

ggsave(
  file.path(wd.output, paste0(code_name, "_lc_barplots_catchment.png")),
  land_cover_fig,
  width = 18,
  height = 18,
  dpi = 300,
  bg = "white"
)

############################################
########## FIGURE 2: FOREST SCALES #########
############################################

rip_fig_df <- forest_df

if ("rip_total_2500m" %in% names(rip_fig_df)) {
  rip_fig_df <- rip_fig_df |>
    group_by(country) |>
    arrange(eco_rank, desc(rip_total_2500m), catchment, .by_group = TRUE) |>
    mutate(
      estuary_id   = row_number(),
      estuary_id_f = factor(estuary_id, levels = estuary_id)
    ) |>
    ungroup()
} else {
  warning("rip_total_2500m not found; ordering forest-scales figure by ecological condition only.")
  rip_fig_df <- rip_fig_df |>
    group_by(country) |>
    arrange(eco_rank, catchment, .by_group = TRUE) |>
    mutate(
      estuary_id   = row_number(),
      estuary_id_f = factor(estuary_id, levels = estuary_id)
    ) |>
    ungroup()
}

country_labs_rip_df <- rip_fig_df |>
  count(country, name = "n") |>
  mutate(lab = paste0(country, "\n(n = ", n, ")"))

country_labs_rip <- stats::setNames(country_labs_rip_df$lab, country_labs_rip_df$country)

common_facet_rip <- facet_grid(
  ~ country,
  scales = "free_x",
  space = "free_x",
  labeller = as_labeller(country_labs_rip)
)

ws_forest_long <- rip_fig_df |>
  select(country, estuary_id, estuary_id_f, ancient_used, broadleaf_adj, conifer_adj) |>
  pivot_longer(
    cols = c(conifer_adj, broadleaf_adj, ancient_used),
    names_to = "forest_type",
    values_to = "cover"
  ) |>
  mutate(
    forest_type = recode(
      forest_type,
      conifer_adj   = "Conifer woodland",
      broadleaf_adj = "Broadleaf woodland",
      ancient_used  = "Ancient woodland"
    ),
    forest_type = factor(
      forest_type,
      levels = c("Conifer woodland", "Broadleaf woodland", "Ancient woodland")
    )
  )

rip2500_long <- make_rip_long(rip_fig_df, 2500)
rip1000_long <- make_rip_long(rip_fig_df, 1000)
rip250_long  <- make_rip_long(rip_fig_df, 250)
rip100_long  <- make_rip_long(rip_fig_df, 100)

forest_scales_y_max <- max(
  stacked_max(ws_forest_long, "estuary_id_f", "cover"),
  stacked_max(rip2500_long,   "estuary_id_f", "cover"),
  stacked_max(rip1000_long,   "estuary_id_f", "cover"),
  stacked_max(rip250_long,    "estuary_id_f", "cover"),
  stacked_max(rip100_long,    "estuary_id_f", "cover"),
  na.rm = TRUE
)
forest_scales_y_max <- max(forest_scales_y_max, 0.01)

forest_scales_breaks <- c(0, 0.2, 0.4, 0.6, 0.8)

make_forest_row_plot <- function(
    df_long,
    facet_obj,
    y_max,
    breaks,
    row_label = NULL,
    label_y = NULL,
    bottom = FALSE,
    x_lab = NULL,
    first_row = FALSE
) {
  p <- ggplot(df_long, aes(x = estuary_id_f, y = cover, fill = forest_type)) +
    geom_col(width = 0.985, colour = "white", linewidth = 0.08) +
    scale_fill_manual(values = forest_cols, drop = FALSE) +
    scale_y_continuous(
      labels = scales::label_percent(accuracy = 1),
      breaks = breaks,
      limits = c(0, y_max),
      expand = expansion(mult = c(0.06, 0.04))
    ) +
    facet_obj

  if (isTRUE(first_row)) {
    p <- p + first_row_strip_theme
  } else {
    p <- p + base_panel_theme
  }

  if (!is.null(row_label)) {
    if (is.null(label_y)) label_y <- y_max * 0.92

    label_df <- tibble(
      country = factor("England", levels = levels(df_long$country)),
      estuary_id_f = factor(levels(df_long$estuary_id_f)[max(1, round(length(levels(df_long$estuary_id_f)) * 0.38))],
                            levels = levels(df_long$estuary_id_f)),
      cover = label_y,
      lab = row_label
    )

    p <- p +
      geom_text(
        data = label_df,
        aes(x = estuary_id_f, y = cover, label = lab),
        inherit.aes = FALSE,
        hjust = 0, vjust = 1,
        fontface = "bold",
        size = 6.6
      )
  }

  if (isTRUE(bottom)) {
    p <- p +
      labs(x = x_lab) +
      theme(
        axis.title.x = element_text(size = 20, face = "bold", margin = margin(t = 16))
      )
  }

  p
}

p_condition_rip <- ggplot(rip_fig_df, aes(x = estuary_id_f, y = 1, fill = eco_condition)) +
  geom_tile(width = 0.985, height = 0.94, colour = "white", linewidth = 0.18) +
  scale_fill_manual(values = condition_cols, drop = FALSE) +
  common_facet_rip +
  condition_row_theme

p_rip_2500 <- make_forest_row_plot(
  rip2500_long,
  common_facet_rip,
  forest_scales_y_max,
  forest_scales_breaks,
  row_label = "Riparian (2500 m buffer)",
  label_y = forest_scales_y_max * 0.78,
  first_row = TRUE
)

p_rip_1000 <- make_forest_row_plot(
  rip1000_long,
  common_facet_rip,
  forest_scales_y_max,
  forest_scales_breaks,
  row_label = "Riparian (1000 m buffer)",
  label_y = forest_scales_y_max * 0.92
)

p_rip_250 <- make_forest_row_plot(
  rip250_long,
  common_facet_rip,
  forest_scales_y_max,
  forest_scales_breaks,
  row_label = "Riparian (250 m buffer)",
  label_y = forest_scales_y_max * 0.92
)

p_rip_100 <- make_forest_row_plot(
  rip100_long,
  common_facet_rip,
  forest_scales_y_max,
  forest_scales_breaks,
  row_label = "Riparian (100 m buffer)",
  label_y = forest_scales_y_max * 0.92
)

p_ws_forest <- make_forest_row_plot(
  ws_forest_long,
  common_facet_rip,
  forest_scales_y_max,
  forest_scales_breaks,
  row_label = "Catchment",
  label_y = forest_scales_y_max * 0.92,
  bottom = TRUE,
  x_lab = "Estuaries across Great Britain\nordered by ecological condition / riparian forest cover (2500 m buffer)"
)

forest_right_panels <- cowplot::plot_grid(
  p_condition_rip,
  p_rip_2500,
  p_rip_1000,
  p_rip_250,
  p_rip_100,
  p_ws_forest,
  ncol = 1,
  rel_heights = c(0.045, 0.19, 0.19, 0.19, 0.19, 0.205),
  align = "v",
  axis = "lr"
)

forest_main_panels <- cowplot::plot_grid(
  y_axis_lab("% forest cover", size = 7.5),
  forest_right_panels,
  nrow = 1,
  rel_widths = c(0.04, 0.96),
  align = "h",
  axis = "tb"
)

forest_fig <- cowplot::plot_grid(
  cond_header,
  forest_main_panels,
  NULL,
  forest_legend_block_horizontal,
  ncol = 1,
  rel_heights = c(0.04, 0.86, 0.015, 0.07)
)

ggsave(
  file.path(wd.output, paste0(code_name, "_lc_barplots_forest.png")),
  forest_fig,
  width = 18,
  height = 19,
  dpi = 300,
  bg = "white"
)
