# ==============================================================================
# From Trees to Seas: analysis scripts
#
# Script: 02_case_studies_visualisation.R
# Stage: Case-study workflow
#
# Purpose:
#   Creates summary visualisations for the selected case-study estuaries.
#
# Main inputs:
#   Prepared case-study data.
#
# Main outputs:
#   Case-study figures saved under a Figures directory beside the script.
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
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(stringr)
library(patchwork)
})

sf::sf_use_s2(FALSE)
theme_set(theme_minimal(base_size = 14))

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

get_code_name <- function(fallback = "wfd_visuals") {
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

code_name <- get_code_name("wfd_visuals")

############################################
############### COLOUR PALETTE #############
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
################ LOAD DATA #################
############################################

wfd_out <- sf::st_read(file.path(wd.main, "3_wfd_lc_spprich.gpkg"), layer = "wfd_lc", quiet = TRUE)

############################################
############### PREPARE DATA ###############
############################################

wfd_out <- wfd_out |>
  dplyr::filter(country == "England") |>
  dplyr::mutate(
    eco_condition = dplyr::case_when(
      ecological_status == "Good" ~ "Good",
      ecological_status == "Moderate" ~ "Moderate",
      ecological_status %in% c("Poor", "Bad") ~ "Poor",
      TRUE ~ NA_character_
    )
  ) |>
  dplyr::filter(!is.na(eco_condition))

wfd_out$eco_condition <- factor(
  wfd_out$eco_condition,
  levels = c("Poor", "Moderate", "Good"),
  ordered = TRUE
)

metric_levels <- c(
  "SPP_RICH_plankton",
  "SPP_RICH_inverts",
  "SPP_RICH_fish",
  "SPP_RICH_UKconcern",
  "SPP_RICH_commercial",
  "SPP_RICH_estuary_resident",
  "SPP_RICH_migratory_estuary"
)

metric_levels <- metric_levels[metric_levels %in% names(wfd_out)]

metric_labels <- c(
  SPP_RICH_plankton = "Phytoplankton",
  SPP_RICH_inverts = "Benthic invertebrates",
  SPP_RICH_fish = "Fish",
  SPP_RICH_UKconcern = "Fish: UK concern",
  SPP_RICH_commercial = "Fish: commercial",
  SPP_RICH_estuary_resident = "Fish: estuary resident",
  SPP_RICH_migratory_estuary = "Fish: migratory estuary"
)

plot_df <- wfd_out |>
  sf::st_drop_geometry() |>
  dplyr::select(eco_condition, dplyr::all_of(metric_levels)) |>
  tidyr::pivot_longer(
    cols = dplyr::all_of(metric_levels),
    names_to = "metric",
    values_to = "value"
  ) |>
  dplyr::filter(!is.na(value)) |>
  dplyr::mutate(
    metric = factor(metric, levels = metric_levels),
    metric_label = dplyr::recode(as.character(metric), !!!metric_labels)
  )

############################################
############### PANEL THEME ################
############################################

panel_theme <- function(strip_fill, show_y_title = FALSE) {
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(colour = "grey80", linewidth = 0.55),
    panel.border = element_rect(colour = "grey76", fill = NA, linewidth = 0.65),

    strip.text = element_text(size = 20, face = "bold", margin = margin(8, 0, 8, 0)),
    strip.background = element_rect(fill = strip_fill, colour = "grey76", linewidth = 0.65),

    axis.title.x = element_blank(),
    axis.title.y = if (show_y_title) element_text(size = 20, face = "bold", margin = margin(r = 14)) else element_blank(),

    axis.text.x = element_text(size = 16, margin = margin(t = 6)),
    axis.text.y = element_text(size = 16, colour = "black"),
    axis.ticks.y = element_line(linewidth = 0.5),

    plot.margin = margin(8, 18, 8, 8)
  )
}

############################################
############### PLOT FUNCTION ##############
############################################

make_panel <- function(df, fill_col, strip_fill, show_y_title = FALSE, show_x_title = FALSE) {

  df$eco_condition <- factor(
    df$eco_condition,
    levels = c("Poor", "Moderate", "Good"),
    ordered = TRUE
  )

  n_df <- df |>
    dplyr::count(eco_condition, .drop = FALSE) |>
    dplyr::mutate(label = paste0("n = ", n))

  ggplot(df, aes(x = eco_condition, y = value)) +
    geom_boxplot(
      width = 0.62,
      outlier.shape = NA,
      linewidth = 0.7,
      fill = fill_col,
      colour = "black",
      alpha = 0.8
    ) +
    geom_point(
      position = position_jitter(width = 0.07, height = 0),
      size = 1.8,
      alpha = 0.14,
      colour = "grey35"
    ) +
    geom_text(
      data = n_df,
      aes(x = eco_condition, y = Inf, label = label),
      inherit.aes = FALSE,
      vjust = 2,
      size = 5
    ) +
    facet_wrap(~ metric_label, nrow = 1) +
    labs(
      x = if (show_x_title) "Ecological condition" else NULL,
      y = if (show_y_title) "Species richness" else NULL
    ) +
    scale_x_discrete(drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
    panel_theme(strip_fill, show_y_title = show_y_title) +
    theme(
      axis.title.x = if (show_x_title) {
        element_text(size = 18, face = "bold", margin = margin(t = 12))
      } else {
        element_blank()
      },
      plot.margin = if (show_x_title) {
        margin(8, 18, 20, 8)
      } else {
        margin(8, 18, 8, 8)
      }
    )
}

############################################
################### PLOTS ##################
############################################

p1 <- make_panel(
  filter(plot_df, metric == "SPP_RICH_plankton"),
  cols["plankton"],
  strip_cols["plankton"],
  TRUE,
  FALSE
)

p2 <- make_panel(
  filter(plot_df, metric == "SPP_RICH_inverts"),
  cols["inverts"],
  strip_cols["inverts"],
  FALSE,
  TRUE
)

p3 <- make_panel(
  filter(plot_df, metric == "SPP_RICH_fish"),
  cols["fish"],
  strip_cols["fish"],
  FALSE,
  FALSE
)

p4 <- make_panel(
  filter(plot_df, metric == "SPP_RICH_UKconcern"),
  "#5B84C4",
  strip_cols["fish"],
  TRUE
)

p5 <- make_panel(
  filter(plot_df, metric == "SPP_RICH_commercial"),
  "#3C6EB4",
  strip_cols["fish"],
  FALSE
)

p6 <- make_panel(
  filter(plot_df, metric == "SPP_RICH_estuary_resident"),
  "#7EA3D7",
  strip_cols["fish"],
  FALSE
)

p7 <- make_panel(
  filter(plot_df, metric == "SPP_RICH_migratory_estuary"),
  "#A9C0E6",
  strip_cols["fish"],
  FALSE
)

top_row <- p1 | p2 | p3
bottom_row <- p4 | p5 | p6 | p7

p_final <- (top_row / bottom_row) +
  plot_layout(heights = c(1, 1))

print(p_final)

ggsave(
  file.path(wd.output, paste0(code_name, "_spprich_eco_condition.png")),
  p_final,
  width = 15.8,
  height = 10.8,
  dpi = 400,
  bg = "white",
  limitsize = FALSE
)

############################################
############ TOP ROW ONLY PLOT #############
############################################

p_top_only <- top_row

print(p_top_only)

ggsave(
  file.path(wd.output, paste0(code_name, "_spprich_main_taxa.png")),
  p_top_only,
  width = 15.8,
  height = 5.8,
  dpi = 400,
  bg = "white",
  limitsize = FALSE
)
















############################################
###### FOREST + SPP_RICH STRIP PLOT #######
############################################

forest_cols <- c(
  "Ancient woodland"   = "#1E7A34",
  "Broadleaf woodland" = "#5AAE61",
  "Conifer woodland"   = "#004C1A"
)

eco_cols <- c(
  "Good"     = "#1B9E77",
  "Moderate" = "#2F2F2F",
  "Poor"     = "#D73027"
)

metric_cols <- c(
  PCTL_SPP_RICH_plankton          = unname(cols["plankton"]),
  PCTL_SPP_RICH_inverts           = unname(cols["inverts"]),
  PCTL_SPP_RICH_fish              = unname(cols["fish"]),
  PCTL_SPP_RICH_UKconcern         = unname(cols["fish"]),
  PCTL_SPP_RICH_commercial        = unname(cols["fish"]),
  PCTL_SPP_RICH_estuary_resident  = unname(cols["fish"]),
  PCTL_SPP_RICH_migratory_estuary = unname(cols["fish"])
)

metric_titles <- c(
  PCTL_SPP_RICH_plankton          = "Phytoplankton",
  PCTL_SPP_RICH_inverts           = "Benthic invertebrates",
  PCTL_SPP_RICH_fish              = "Fish",
  PCTL_SPP_RICH_UKconcern         = "Fish: UK concern",
  PCTL_SPP_RICH_commercial        = "Fish: commercial",
  PCTL_SPP_RICH_estuary_resident  = "Fish: estuary resident",
  PCTL_SPP_RICH_migratory_estuary = "Fish: migratory estuary"
)

plot_df2 <- wfd_out |>
  sf::st_drop_geometry() |>
  dplyr::filter(country == "England") |>
  dplyr::mutate(
    eco_condition = dplyr::case_when(
      ecological_status == "Good" ~ "Good",
      ecological_status == "Moderate" ~ "Moderate",
      ecological_status %in% c("Poor", "Bad") ~ "Poor",
      TRUE ~ NA_character_
    ),
    ws_anc           = replace_na(suppressWarnings(as.numeric(ws_anc)), 0),
    ws_nfi_broadleaf = replace_na(suppressWarnings(as.numeric(ws_nfi_broadleaf)), 0),
    ws_nfi_conifer   = replace_na(suppressWarnings(as.numeric(ws_nfi_conifer)), 0),

    rip_anc_2500m           = replace_na(suppressWarnings(as.numeric(rip_anc_2500m)), 0),
    rip_nfi_broadleaf_2500m = replace_na(suppressWarnings(as.numeric(rip_nfi_broadleaf_2500m)), 0),
    rip_nfi_conifer_2500m   = replace_na(suppressWarnings(as.numeric(rip_nfi_conifer_2500m)), 0),

    rip_anc_1000m           = replace_na(suppressWarnings(as.numeric(rip_anc_1000m)), 0),
    rip_nfi_broadleaf_1000m = replace_na(suppressWarnings(as.numeric(rip_nfi_broadleaf_1000m)), 0),
    rip_nfi_conifer_1000m   = replace_na(suppressWarnings(as.numeric(rip_nfi_conifer_1000m)), 0),

    rip_anc_250m           = replace_na(suppressWarnings(as.numeric(rip_anc_250m)), 0),
    rip_nfi_broadleaf_250m = replace_na(suppressWarnings(as.numeric(rip_nfi_broadleaf_250m)), 0),
    rip_nfi_conifer_250m   = replace_na(suppressWarnings(as.numeric(rip_nfi_conifer_250m)), 0),

    rip_anc_100m           = replace_na(suppressWarnings(as.numeric(rip_anc_100m)), 0),
    rip_nfi_broadleaf_100m = replace_na(suppressWarnings(as.numeric(rip_nfi_broadleaf_100m)), 0),
    rip_nfi_conifer_100m   = replace_na(suppressWarnings(as.numeric(rip_nfi_conifer_100m)), 0)
  ) |>
  dplyr::filter(!is.na(eco_condition)) |>
  dplyr::mutate(
    ws_total = ws_nfi_broadleaf + ws_nfi_conifer,
    ws_anc_used = pmin(ws_anc, ws_total),
    ws_broadleaf_adj = if_else(
      ws_total > 0,
      pmax(ws_nfi_broadleaf - ws_anc_used * (ws_nfi_broadleaf / ws_total), 0),
      0
    ),
    ws_conifer_adj = if_else(
      ws_total > 0,
      pmax(ws_nfi_conifer - ws_anc_used * (ws_nfi_conifer / ws_total), 0),
      0
    ),

    rip_total_2500m = rip_nfi_broadleaf_2500m + rip_nfi_conifer_2500m,
    rip_anc_used_2500m = pmin(rip_anc_2500m, rip_total_2500m),
    rip_broadleaf_adj_2500m = if_else(
      rip_total_2500m > 0,
      pmax(rip_nfi_broadleaf_2500m - rip_anc_used_2500m * (rip_nfi_broadleaf_2500m / rip_total_2500m), 0),
      0
    ),
    rip_conifer_adj_2500m = if_else(
      rip_total_2500m > 0,
      pmax(rip_nfi_conifer_2500m - rip_anc_used_2500m * (rip_nfi_conifer_2500m / rip_total_2500m), 0),
      0
    ),

    rip_total_1000m = rip_nfi_broadleaf_1000m + rip_nfi_conifer_1000m,
    rip_anc_used_1000m = pmin(rip_anc_1000m, rip_total_1000m),
    rip_broadleaf_adj_1000m = if_else(
      rip_total_1000m > 0,
      pmax(rip_nfi_broadleaf_1000m - rip_anc_used_1000m * (rip_nfi_broadleaf_1000m / rip_total_1000m), 0),
      0
    ),
    rip_conifer_adj_1000m = if_else(
      rip_total_1000m > 0,
      pmax(rip_nfi_conifer_1000m - rip_anc_used_1000m * (rip_nfi_conifer_1000m / rip_total_1000m), 0),
      0
    ),

    rip_total_250m = rip_nfi_broadleaf_250m + rip_nfi_conifer_250m,
    rip_anc_used_250m = pmin(rip_anc_250m, rip_total_250m),
    rip_broadleaf_adj_250m = if_else(
      rip_total_250m > 0,
      pmax(rip_nfi_broadleaf_250m - rip_anc_used_250m * (rip_nfi_broadleaf_250m / rip_total_250m), 0),
      0
    ),
    rip_conifer_adj_250m = if_else(
      rip_total_250m > 0,
      pmax(rip_nfi_conifer_250m - rip_anc_used_250m * (rip_nfi_conifer_250m / rip_total_250m), 0),
      0
    ),

    rip_total_100m = rip_nfi_broadleaf_100m + rip_nfi_conifer_100m,
    rip_anc_used_100m = pmin(rip_anc_100m, rip_total_100m),
    rip_broadleaf_adj_100m = if_else(
      rip_total_100m > 0,
      pmax(rip_nfi_broadleaf_100m - rip_anc_used_100m * (rip_nfi_broadleaf_100m / rip_total_100m), 0),
      0
    ),
    rip_conifer_adj_100m = if_else(
      rip_total_100m > 0,
      pmax(rip_nfi_conifer_100m - rip_anc_used_100m * (rip_nfi_conifer_100m / rip_total_100m), 0),
      0
    )
  ) |>
  dplyr::arrange(dplyr::desc(rip_total_2500m), waterbody_name) |>
  dplyr::mutate(
    estuary_id = dplyr::row_number(),
    estuary_id_f = factor(estuary_id, levels = estuary_id)
  )

pct_cols <- names(plot_df2)[stringr::str_starts(names(plot_df2), "PCTL_")]
pct_cols <- pct_cols[pct_cols %in% names(metric_titles)]

make_strip_cat <- function(df, title_text) {
  ggplot(df, aes(x = estuary_id_f, y = 1, fill = eco_condition)) +
    geom_tile(height = 0.92) +
    scale_fill_manual(values = eco_cols, drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0.20, 0.20))) +
    labs(title = title_text) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(size = 20, face = "bold", hjust = 0, margin = margin(b = 6)),
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank(),
      legend.position = "none",
      plot.margin = margin(6, 8, 4, 8)
    )
}

make_strip_num <- function(df, value_col, title_text, fill_col) {
  ggplot(df, aes(x = estuary_id_f, y = 1, fill = .data[[value_col]])) +
    geom_tile(height = 0.92) +
    scale_fill_gradientn(
      colours = c("grey97", fill_col),
      limits = c(0, 100),
      na.value = "grey88"
    ) +
    scale_y_continuous(expand = expansion(mult = c(0.20, 0.20))) +
    labs(title = title_text) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(size = 20, face = "bold", hjust = 0, margin = margin(b = 6)),
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank(),
      legend.position = "none",
      plot.margin = margin(6, 8, 4, 8)
    )
}

make_forest_long <- function(df, anc_col, broad_col, conf_col, scale_lab) {
  df |>
    dplyr::select(estuary_id_f, all_of(c(anc_col, broad_col, conf_col))) |>
    tidyr::pivot_longer(
      cols = all_of(c(conf_col, broad_col, anc_col)),
      names_to = "forest_type",
      values_to = "cover"
    ) |>
    dplyr::mutate(
      forest_type = dplyr::recode(
        forest_type,
        !!conf_col  := "Conifer woodland",
        !!broad_col := "Broadleaf woodland",
        !!anc_col   := "Ancient woodland"
      ),
      forest_type = factor(
        forest_type,
        levels = c("Conifer woodland", "Broadleaf woodland", "Ancient woodland")
      ),
      scale_lab = scale_lab
    )
}

forest_long_all <- dplyr::bind_rows(
  make_forest_long(plot_df2, "rip_anc_used_2500m", "rip_broadleaf_adj_2500m", "rip_conifer_adj_2500m", "Riparian (2500 m buffer)"),
  make_forest_long(plot_df2, "rip_anc_used_1000m", "rip_broadleaf_adj_1000m", "rip_conifer_adj_1000m", "Riparian (1000 m buffer)"),
  make_forest_long(plot_df2, "rip_anc_used_250m",  "rip_broadleaf_adj_250m",  "rip_conifer_adj_250m",  "Riparian (250 m buffer)"),
  make_forest_long(plot_df2, "rip_anc_used_100m",  "rip_broadleaf_adj_100m",  "rip_conifer_adj_100m",  "Riparian (100 m buffer)"),
  make_forest_long(plot_df2, "ws_anc_used",        "ws_broadleaf_adj",        "ws_conifer_adj",        "Catchment")
)

forest_scale_levels <- c(
  "Riparian (2500 m buffer)",
  "Riparian (1000 m buffer)",
  "Riparian (250 m buffer)",
  "Riparian (100 m buffer)",
  "Catchment"
)

forest_long_all$scale_lab <- factor(forest_long_all$scale_lab, levels = forest_scale_levels)

max_cover_all <- max(forest_long_all$cover, na.rm = TRUE)
max_cover_all <- max(max_cover_all, 0.45)

make_forest_panel <- function(df, scale_name, show_legend = FALSE, show_y = FALSE) {
  ggplot(
    dplyr::filter(df, scale_lab == scale_name),
    aes(x = estuary_id_f, y = cover, fill = forest_type)
  ) +
    geom_col(width = 0.95) +
    scale_fill_manual(values = forest_cols, drop = FALSE) +
    coord_cartesian(ylim = c(0, max_cover_all)) +
    scale_y_continuous(
      breaks = c(0, 0.2, 0.4),
      labels = function(x) paste0(round(x * 100), "%"),
      expand = expansion(mult = c(0, 0.02))
    ) +
    labs(title = scale_name, y = NULL, x = NULL) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(size = 20, face = "bold", hjust = 0.5, margin = margin(b = 8)),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.y = if (show_y) element_text(size = 16) else element_blank(),
      axis.ticks.y = if (show_y) element_line() else element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(colour = "grey80", linewidth = 0.55),
      legend.position = if (show_legend) "bottom" else "none",
      legend.title = element_blank(),
      legend.text = element_text(size = 14),
      plot.margin = margin(2, 8, 2, 8)
    )
}

strip_plots <- list(
  make_strip_cat(plot_df2, "Ecological condition")
)

for (cc in pct_cols) {
  strip_plots[[length(strip_plots) + 1]] <- make_strip_num(
    plot_df2,
    cc,
    metric_titles[[cc]],
    metric_cols[[cc]]
  )
}

forest_plots <- list(
  make_forest_panel(forest_long_all, "Riparian (2500 m buffer)", FALSE, TRUE),
  make_forest_panel(forest_long_all, "Riparian (1000 m buffer)", FALSE, TRUE),
  make_forest_panel(forest_long_all, "Riparian (250 m buffer)", FALSE, TRUE),
  make_forest_panel(forest_long_all, "Riparian (100 m buffer)", FALSE, TRUE),
  make_forest_panel(forest_long_all, "Catchment", TRUE, TRUE)
)

eco_legend_df <- tibble::tibble(
  label = factor(c("Good", "Moderate", "Poor"), levels = c("Good", "Moderate", "Poor")),
  x = c(1, 2, 3),
  y = 1
)

eco_legend_plot <- ggplot(eco_legend_df, aes(x = x, y = y, fill = label)) +
  geom_tile(width = 0.42, height = 0.5) +
  geom_text(
    aes(x = x + 0.32, label = label),
    hjust = 0,
    size = 6,
    fontface = "plain"
  ) +
  annotate(
    "text",
    x = -0.15, y = 1,
    label = "Ecological condition:",
    hjust = 0,
    size = 7,
    fontface = "bold"
  ) +
  scale_fill_manual(values = eco_cols, drop = FALSE) +
  coord_cartesian(xlim = c(-0.25, 4.2), ylim = c(0.6, 1.4), clip = "off") +
  theme_void() +
  theme(
    legend.position = "none",
    plot.margin = margin(4, 8, 6, 8)
  )

x_lab_plot <- ggplot() +
  annotate(
    "text",
    x = 0.5, y = 0.55,
    label = "Estuaries across England ordered by riparian forest cover (2500 m buffer)",
    fontface = "bold",
    size = 7
  ) +
  theme_void() +
  theme(plot.margin = margin(8, 0, 0, 0))

strip_block <- wrap_plots(
  strip_plots,
  ncol = 1,
  heights = rep(0.48, length(strip_plots))
)

forest_block <- wrap_plots(
  forest_plots,
  ncol = 1,
  heights = c(1, 1, 1, 1, 1.15)
)

full_strip_forest_fig <-
  patchwork::wrap_elements(full = eco_legend_plot) /
  patchwork::wrap_elements(full = strip_block) /
  patchwork::wrap_elements(full = forest_block) /
  patchwork::wrap_elements(full = x_lab_plot) +
  plot_layout(
    heights = c(0.42, length(strip_plots) * 0.48, 5.25, 0.28)
  )

print(full_strip_forest_fig)

ggsave(
  file.path(wd.output, paste0(code_name, "_spprich_strips_forest.png")),
  full_strip_forest_fig,
  width = 16,
  height = 0.9 + (0.52 * length(strip_plots)) + 9.6,
  dpi = 350,
  bg = "white",
  limitsize = FALSE
)
