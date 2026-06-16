# ==============================================================================
# From Trees to Seas: analysis scripts
#
# Script: 03_case_studies_maps_and_tables.R
# Stage: Case-study workflow
#
# Purpose:
#   Creates detailed case-study maps, tables and template outputs for selected estuaries.
#
# Main inputs:
#   Prepared case-study layers, land-cover raster, basemap inputs and boundary layers.
#
# Main outputs:
#   Case-study map and table outputs.
#
# Notes:
#   Requires local basemap/land-cover resources to be available and paths to be updated if needed.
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
  library(ggplot2)
  library(units)
  library(stringr)
  library(patchwork)
  library(maptiles)
  library(terra)
  library(scales)
  library(grid)
  library(ggspatial)
  library(ggtext)
})

sf::sf_use_s2(FALSE)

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

cfg <- list(
  wfd_gpkg = "C:/Users/benph/Desktop/GIS/OFL_outputs/3_wfd_lc_spprich.gpkg",
  wfd_layer = "wfd_lc",
  ws_gpkg = "C:/Users/benph/Desktop/GIS/OFL_outputs/1_ws_meta.gpkg",
  lcm_raster = "C:/Users/benph/Desktop/GIS/Land cover/lcm-2024-25m/gblcm2024_25m.tif",
  wd_main = "C:/Users/benph/Desktop/GIS/OFL_outputs/",
  out_dir = paste0(wd.source, "/Figures/case_studies/"),
  map_buffer_km = 5,
  gb_outline_path = "C:/Users/benph/Desktop/GIS/Ordnance Survey/gb-outlines/greatbritain.shp",
  england_outline_path = "C:/Users/benph/Desktop/GIS/Ordnance Survey/gb-outlines/england.shp",
  tile_provider = "Esri.WorldImagery",
  tile_zoom = 12,
  combined_width_in = 15
)

estuary_options <- list(
  run_mode = "all_selected",  # "all_selected" or "first_named_only"

  use_named_list = TRUE,
  named_estuaries = c(
    "CARRICK ROADS INNER",
    "FOWEY",
    "DART",
    "HELFORD"
  ),
  sample_mode = "all", #"all" or "random_n"
  sample_n = 4,
  random_seed = 123,
  min_waterbody_area_km2_for_auto = 1,
  include_extreme_cases = TRUE,
  include_lowest_woodland = 5,
  include_highest_woodland = 5,
  include_lowest_phytoplankton = 5,
  include_highest_phytoplankton = 5,
  include_lowest_inverts = 5,
  include_highest_inverts = 5,
  include_lowest_fish = 5,
  include_highest_fish = 5,
  include_good_ecological_condition = 5,
  include_poor_ecological_condition = 5
)

table_text_scale <- 1.3

ts <- function(x) x * table_text_scale

dir.create(cfg$out_dir, showWarnings = FALSE, recursive = TRUE)

eco_cols <- c(
  "Good" = "#1B9E77",
  "Moderate" = "#E69F00",
  "Poor" = "#D73027",
  "Bad" = "#D73027"
)

muted_text_col <- "#7A7A7A"

landcover_palette <- c(
  "Ancient woodland" = "#002E1A",
  "Conifer woodland" = "#0B5D1E",
  "Broadleaf woodland" = "#2E8B57",
  "Urban" = "#202020",
  "Suburban" = "#5C5C5C",
  "Arable" = "#9C7A3C",
  "Improved grassland" = "#C9F2B1",
  "Semi-natural grassland" = "#C9D65C",
  "Peatland" = "#5B2A86",
  "Upland" = "#9C7ACF",
  "Freshwater" = "#2F7FD8",
  "Other" = "#E8E8E8"
)

legend_order <- c(
  "Ancient woodland",
  "Conifer woodland",
  "Broadleaf woodland",
  "Urban",
  "Suburban",
  "Arable",
  "Improved grassland",
  "Semi-natural grassland",
  "Peatland",
  "Upland",
  "Freshwater"
)

overlay_fill <- c(
  "Broadleaf woodland" = alpha("#2E8B57", 0.65),
  "Conifer woodland" = alpha("#0B5D1E", 0.72),
  "Ancient woodland" = alpha("#002E1A", 0.85)
)

percentile_gradient_cols <- c(
  "#F7FBFF",
  "#DEEBF7",
  "#9ECAE1",
  "#3182BD",
  "#08519C"
)

bbox_to_sf <- function(bbox, crs) {
  sf::st_as_sfc(bbox) |>
    sf::st_as_sf() |>
    sf::st_set_crs(crs)
}

read_outline <- function(path) {
  if (!file.exists(path)) stop("Outline file not found: ", path)
  sf::st_read(path, quiet = TRUE)
}

tile_rgb_df <- function(r) {
  df <- terra::as.data.frame(r[[1:3]], xy = TRUE, na.rm = FALSE)
  names(df)[3:5] <- c("red", "green", "blue")
  df |>
    dplyr::filter(!is.na(red), !is.na(green), !is.na(blue)) |>
    dplyr::mutate(fill_hex = rgb(red, green, blue, maxColorValue = 255))
}

tile_df_to_raster <- function(tile_df) {
  xs <- sort(unique(tile_df$x))
  ys <- sort(unique(tile_df$y), decreasing = TRUE)
  full <- expand.grid(x = xs, y = ys) |>
    dplyr::left_join(tile_df[, c("x", "y", "fill_hex")], by = c("x", "y"))
  mat <- matrix(full$fill_hex, nrow = length(ys), ncol = length(xs), byrow = TRUE)
  list(
    raster = as.raster(mat),
    xmin = min(xs),
    xmax = max(xs),
    ymin = min(ys),
    ymax = max(ys)
  )
}

mask_out_estuary <- function(r, estuary_sf) {
  est_v <- terra::vect(estuary_sf)
  terra::mask(r, est_v, inverse = TRUE)
}

mix_with_white <- function(col, amount = 0.12) {
  rgb_mat <- grDevices::col2rgb(col) / 255
  mixed <- rgb_mat * (1 - amount) + amount
  grDevices::rgb(mixed[1, ], mixed[2, ], mixed[3, ])
}

hex_luminance <- function(fill) {
  if (length(fill) == 0) return(numeric(0))
  rgb_mat <- grDevices::col2rgb(fill) / 255
  as.numeric(0.2126 * rgb_mat[1, ] + 0.7152 * rgb_mat[2, ] + 0.0722 * rgb_mat[3, ])
}

text_col_from_fill <- function(fill) {
  ifelse(is.na(fill) | fill == "", "#222222", ifelse(hex_luminance(fill) < 0.56, "white", "#222222"))
}

shade_colour <- function(col, p) {
  if (is.na(p)) return(NA_character_)
  pal <- grDevices::colorRampPalette(c("#F7F7F7", mix_with_white(col, 0.06)))
  pal(101)[max(1, min(101, round(p) + 1))]
}

percentile_fill_continuous <- function(x) {
  if (is.na(x)) return(NA_character_)
  pal <- grDevices::colorRampPalette(percentile_gradient_cols)
  idx <- max(1, min(256, round(scales::rescale(x, to = c(1, 256), from = c(0, 100)))))
  pal(256)[idx]
}

fmt_pct_context <- function(x) {
  if (is.na(x)) return("")
  if (abs(x) < 1e-12) return("0%")
  if (x > 0 && x < 0.001) return("<0.1%")
  paste0(format(round(x * 100, 1), nsmall = 1, trim = TRUE), "%")
}

top_percent_label <- function(x) {
  if (is.na(x)) return("")

  p <- round((100 - x) / 10) * 10

  # avoid awkward "top 0%"
  if (p == 0) p <- 5

  if (p <= 50) {
    paste0("top ", p, "%")
  } else {
    paste0("bottom ", 100 - p, "%")
  }
}

prepare_lcm_df <- function(r) {
  r <- r[[1]]
  vals <- terra::as.data.frame(r, xy = TRUE, na.rm = FALSE)
  names(vals) <- c("x", "y", "value")
  class_levels <- c(
    "Ancient woodland",
    "Conifer woodland",
    "Broadleaf woodland",
    "Urban",
    "Suburban",
    "Arable",
    "Improved grassland",
    "Semi-natural grassland",
    "Peatland",
    "Upland",
    "Freshwater",
    "Other"
  )
  vals |>
    dplyr::select(x, y, value) |>
    dplyr::filter(!is.na(value)) |>
    dplyr::mutate(
      value = as.integer(value),
      class_label = dplyr::case_when(
        value == 1 ~ "Broadleaf woodland",
        value == 2 ~ "Conifer woodland",
        value == 3 ~ "Arable",
        value == 4 ~ "Improved grassland",
        value %in% c(5, 6) ~ "Semi-natural grassland",
        value %in% c(11, 8) ~ "Peatland",
        value %in% c(7, 9, 10, 12) ~ "Upland",
        value == 14 ~ "Freshwater",
        value %in% c(13, 15:19) ~ NA_character_,
        value == 20 ~ "Urban",
        value == 21 ~ "Suburban",
        TRUE ~ "Other"
      )
    ) |>
    dplyr::filter(!is.na(class_label)) |>
    dplyr::mutate(
      class_label = factor(class_label, levels = class_levels),
      fill_col = landcover_palette[as.character(class_label)]
    )
}

prepare_binary_overlay_df <- function(path, bbox, target_crs, estuary_sf) {
  if (!file.exists(path)) stop("Raster not found: ", path)
  r <- terra::rast(path)
  if (terra::crs(r) != sf::st_crs(target_crs)$wkt) {
    r <- terra::project(r, sf::st_crs(target_crs)$wkt, method = "near")
  }
  r <- terra::crop(
    r,
    terra::ext(as.numeric(bbox[c("xmin", "xmax", "ymin", "ymax")]))
  )
  r <- mask_out_estuary(r, estuary_sf)
  df <- terra::as.data.frame(r[[1]], xy = TRUE, na.rm = FALSE)
  names(df) <- c("x", "y", "value")
  df |>
    dplyr::filter(!is.na(value), value == 1)
}

make_locator_plot <- function(gb_outline, eng_outline, estuary_point) {
  ggplot() +
    geom_sf(data = gb_outline, fill = "#E6E2D8", colour = "white", linewidth = 0.4) +
    geom_sf(data = gb_outline, fill = NA, colour = "#5A5A5A", linewidth = 0.25) +
    geom_sf(data = eng_outline, fill = "#C3D6BC", colour = "#4F4F4F", linewidth = 0.25) +
    geom_sf(data = estuary_point, colour = "white", size = 3.8) +
    geom_sf(data = estuary_point, colour = "#D7191C", size = 2.8) +
    coord_sf(
      xlim = c(
        sf::st_bbox(gb_outline)["xmin"],
        sf::st_bbox(gb_outline)["xmax"] + 0.12 * diff(sf::st_bbox(gb_outline)[c("xmin", "xmax")])
      ),
      ylim = c(
        sf::st_bbox(gb_outline)["ymin"] - 0.06 * diff(sf::st_bbox(gb_outline)[c("ymin", "ymax")]),
        sf::st_bbox(gb_outline)["ymax"] + 0.06 * diff(sf::st_bbox(gb_outline)[c("ymin", "ymax")])
      ),
      expand = FALSE
    ) +
    theme_void() +
    theme(
      panel.background = element_rect(
        fill = "#EAF6FB",
        colour = "#8A8A8A",
        linewidth = 0.3
      ),
      plot.background = element_rect(fill = "#EAF6FB", colour = NA),
      plot.margin = margin(0, 0, 0, 0)
    )
}

add_estuary_outline <- function(estuary) {
  list(
    geom_sf(data = estuary, fill = alpha("white", 0.05), colour = NA),
    geom_sf(
      data = estuary, fill = NA,
      colour = alpha("black", 0.9),
      linewidth = 1.3,
      linejoin = "round"
    ),
    geom_sf(
      data = estuary, fill = NA,
      colour = "white",
      linewidth = 0.8,
      linejoin = "round"
    ),
    geom_sf(
      data = estuary, fill = NA,
      colour = "red3",
      linewidth = 0.6,
      linejoin = "round"
    )
  )
}

left_metric_label <- function(x) {
  dplyr::case_when(
    x == "ws_area_km2" ~ "Catchment area",
    x == "ecological_status" ~ "Ecological condition",
    x == "SPP_RICH_plankton" ~ "Phytoplankton",
    x == "SPP_RICH_inverts" ~ "Benthic invertebrates",
    x == "SPP_RICH_fish" ~ "Fish",
    x == "SPP_RICH_UKconcern" ~ "… of UK conservation concern",
    x == "SPP_RICH_commercial" ~ "… of commercial interest",
    x == "SPP_RICH_estuary_resident" ~ "… estuary residents",
    x == "SPP_RICH_migratory_estuary" ~ "… estuary migrants",
    TRUE ~ x
  )
}

is_core_species_metric <- function(metric) {
  metric %in% c("SPP_RICH_plankton", "SPP_RICH_inverts", "SPP_RICH_fish")
}

is_fish_subcategory <- function(metric) {
  metric %in% c(
    "SPP_RICH_UKconcern",
    "SPP_RICH_commercial",
    "SPP_RICH_estuary_resident",
    "SPP_RICH_migratory_estuary"
  )
}

species_value_label <- function(value_num, n_raw) {
  if (is.na(n_raw) || n_raw < 5 || is.na(value_num)) return("Insufficient data")
  scales::number(value_num, accuracy = 0.01)
}

build_left_table_df <- function(wfd_sf, selected_sf) {
  selected_row <- sf::st_drop_geometry(selected_sf)[1, , drop = FALSE]

  spp_order <- c(
    "SPP_RICH_plankton",
    "SPP_RICH_inverts",
    "SPP_RICH_fish",
    "SPP_RICH_UKconcern",
    "SPP_RICH_commercial",
    "SPP_RICH_estuary_resident",
    "SPP_RICH_migratory_estuary"
  )

  species_rows <- lapply(spp_order, function(col) {
    pctl_col <- paste0("PCTL_", col)
    n_col <- paste0("N_", col)

    value_num <- selected_row[[col]][1]
    n_raw <- if (n_col %in% names(selected_row)) selected_row[[n_col]][1] else NA_real_
    pctl_raw <- if (pctl_col %in% names(selected_row)) selected_row[[pctl_col]][1] else NA_real_

    value_label <- species_value_label(value_num, n_raw)
    surveys_label <- ifelse(is.na(n_raw), "0", as.character(as.integer(n_raw)))
    value_fill <- if (value_label == "Insufficient data") NA_character_ else percentile_fill_continuous(pctl_raw)

    data.frame(
      row_type = "data",
      section = "Species richness",
      metric = col,
      label = left_metric_label(col),
      indent = is_fish_subcategory(col),
      value = value_label,
      surveys = surveys_label,
      value_fill = value_fill,
      value_text_col = ifelse(is.na(value_fill), muted_text_col, text_col_from_fill(value_fill)),
      stringsAsFactors = FALSE
    )
  }) |>
    dplyr::bind_rows() |>
    dplyr::mutate(
      keep_row = dplyr::case_when(
        is_core_species_metric(metric) ~ TRUE,
        TRUE ~ !(value %in% c("Insufficient data", ""))
      )
    ) |>
    dplyr::filter(keep_row) |>
    dplyr::select(-keep_row)

  eco_value_raw <- as.character(selected_row$ecological_status[1])
  eco_value <- ifelse(is.na(eco_value_raw) || eco_value_raw == "", "Not assessed", eco_value_raw)

  area_val <- selected_row$ws_area_km2[1]
  area_pct <- dplyr::percent_rank(wfd_sf$ws_area_km2) * 100
  area_pct_val <- area_pct[match(selected_row$waterbody_id[1], wfd_sf$waterbody_id)]

  catchment_area_value <- ifelse(
    is.na(area_val),
    "",
    paste0(
      'paste(bold("',
      scales::number(area_val, accuracy = 0.01, big.mark = ","),
      ' km²"), "',
      ifelse(is.na(area_pct_val), "", paste0(" (", top_percent_label(area_pct_val), ")")),
      '")'
    )
  )

  wb_area_val <- selected_row$waterbody_area_km2[1]
  wb_area_pct <- dplyr::percent_rank(wfd_sf$waterbody_area_km2) * 100
  wb_area_pct_val <- wb_area_pct[match(selected_row$waterbody_id[1], wfd_sf$waterbody_id)]

  waterbody_area_value <- ifelse(
    is.na(wb_area_val),
    "",
    paste0(
      'paste(bold("',
      scales::number(wb_area_val, accuracy = 0.01, big.mark = ","),
      ' km²"), "',
      ifelse(is.na(wb_area_pct_val), "", paste0(" (", top_percent_label(wb_area_pct_val), ")")),
      '")'
    )
  )

  site_rows <- dplyr::bind_rows(
    data.frame(
      row_type = "data",
      section = "Site characteristics",
      metric = "waterbody_area_km2",
      label = "Waterbody area",
      indent = FALSE,
      value = waterbody_area_value,
      surveys = "",
      value_fill = NA_character_,
      value_text_col = "#222222",
      stringsAsFactors = FALSE
    ),
    data.frame(
      row_type = "data",
      section = "Site characteristics",
      metric = "ws_area_km2",
      label = "Catchment area",
      indent = FALSE,
      value = catchment_area_value,
      surveys = "",
      value_fill = NA_character_,
      value_text_col = "#222222",
      stringsAsFactors = FALSE
    ),
    data.frame(
      row_type = "data",
      section = "Site characteristics",
      metric = "ecological_status",
      label = "Ecological condition",
      indent = FALSE,
      value = eco_value,
      surveys = "",
      value_fill = ifelse(eco_value %in% names(eco_cols), eco_cols[[eco_value]], NA_character_),
      value_text_col = ifelse(eco_value %in% names(eco_cols), "white", muted_text_col),
      stringsAsFactors = FALSE
    )
  )

  dplyr::bind_rows(
    data.frame(
      row_type = "section_header",
      section = "Site characteristics",
      metric = NA_character_,
      label = "Site characteristics",
      indent = FALSE,
      value = "",
      surveys = "",
      value_fill = NA_character_,
      value_text_col = "#111111",
      stringsAsFactors = FALSE
    ),
    site_rows,
    data.frame(
      row_type = "section_header_with_cols",
      section = "Species richness",
      metric = NA_character_,
      label = "Species richness",
      indent = FALSE,
      value = "Mean species per survey",
      surveys = "No. of surveys",
      value_fill = NA_character_,
      value_text_col = "#111111",
      stringsAsFactors = FALSE
    ),
    species_rows
  ) |>
    dplyr::mutate(row_id = dplyr::row_number())
}

build_right_table_df <- function(wfd_sf, selected_sf) {
  wfd_df <- sf::st_drop_geometry(wfd_sf)
  selected_row <- sf::st_drop_geometry(selected_sf)[1, , drop = FALSE]
  sel_idx <- match(selected_row$waterbody_id[1], wfd_df$waterbody_id)

  cover_spec <- data.frame(
    cover_type = c(
      "Ancient woodland", "Broadleaf woodland", "Conifer woodland",
      "Arable", "Improved grassland", "Urban", "Suburban"
    ),
    ws = c(
      "ws_anc", "ws_nfi_broadleaf", "ws_nfi_conifer",
      "ws_lcm_arable", "ws_lcm_impgrass", "ws_lcm_urb", "ws_lcm_suburb"
    ),
    rip100 = c(
      "rip_anc_100m", "rip_nfi_broadleaf_100m", "rip_nfi_conifer_100m",
      "rip_lcm_arable_100m", "rip_lcm_impgrass_100m", "rip_lcm_urb_100m", "rip_lcm_suburb_100m"
    ),
    rip2500 = c(
      "rip_anc_2500m", "rip_nfi_broadleaf_2500m", "rip_nfi_conifer_2500m",
      "rip_lcm_arable_2500m", "rip_lcm_impgrass_2500m", "rip_lcm_urb_2500m", "rip_lcm_suburb_2500m"
    ),
    stringsAsFactors = FALSE
  )

  get_cell <- function(metric_name, base_col) {
    vals <- wfd_df[[metric_name]]
    pctls <- dplyr::percent_rank(vals) * 100
    fill_val <- shade_colour(base_col, pctls[sel_idx])
    list(
      label = fmt_pct_context(selected_row[[metric_name]][1]),
      fill = fill_val,
      text_col = text_col_from_fill(fill_val)
    )
  }

  header_row <- data.frame(
    row_type = "header_row",
    cover_type = "",
    label_fill = "#F7F7F7",
    label_text = "#111111",
    catchment = "Catchment",
    catchment_fill = NA_character_,
    catchment_text = "#111111",
    rip2500 = "Riparian 2500 m",
    rip2500_fill = NA_character_,
    rip2500_text = "#111111",
    rip100 = "Riparian 100 m",
    rip100_fill = NA_character_,
    rip100_text = "#111111",
    stringsAsFactors = FALSE
  )

  data_rows <- lapply(seq_len(nrow(cover_spec)), function(i) {
    base_col <- mix_with_white(landcover_palette[[cover_spec$cover_type[i]]], 0.04)

    c1 <- get_cell(cover_spec$ws[i], base_col)
    c2 <- get_cell(cover_spec$rip100[i], base_col)
    c3 <- get_cell(cover_spec$rip2500[i], base_col)

    data.frame(
      row_type = "data",
      cover_type = cover_spec$cover_type[i],
      label_fill = base_col,
      label_text = text_col_from_fill(base_col),
      catchment = c1$label,
      catchment_fill = c1$fill,
      catchment_text = c1$text_col,
      rip2500 = c3$label,
      rip2500_fill = c3$fill,
      rip2500_text = c3$text_col,
      rip100 = c2$label,
      rip100_fill = c2$fill,
      rip100_text = c2$text_col,
      stringsAsFactors = FALSE
    )
  }) |>
    dplyr::bind_rows()

  dplyr::bind_rows(header_row, data_rows) |>
    dplyr::mutate(row_id = dplyr::row_number())
}

make_left_table_plot <- function(tbl_df, title_text = "Estuary information") {
  n_rows <- nrow(tbl_df)

  title_y <- n_rows + 1.02
  line_y <- n_rows + 0.58

  x_lab <- 0.04
  x_val_l <- 0.44
  x_val_r <- 0.82
  x_val_c <- (x_val_l + x_val_r) / 2
  x_surv_l <- 0.84
  x_surv_r <- 0.96
  x_surv_c <- (x_surv_l + x_surv_r) / 2

  tbl_df <- tbl_df |>
    dplyr::mutate(
      y = rev(seq_len(n_rows)),
      bg_fill = dplyr::case_when(
        row_type %in% c("section_header", "section_header_with_cols") ~ "#F7F7F7",
        TRUE ~ "white"
      ),
      value_centered = (!is.na(value_fill) & value_fill != "") | value %in% c("Insufficient data", "Not assessed"),
      value_x = ifelse(value_centered, x_val_c, 0.85),
      value_hjust = ifelse(value_centered, 0.5, 1)
    )

  left_value_bg <- tbl_df |>
    dplyr::filter(row_type == "data", !is.na(value_fill), value_fill != "", value != "") |>
    dplyr::transmute(
      xmin = x_val_l,
      xmax = x_val_r,
      ymin = y - 0.24,
      ymax = y + 0.24,
      fill = value_fill
    )

  plain_nonindent <- tbl_df |>
    dplyr::filter(row_type == "data", !indent)

  indented_df <- tbl_df |>
    dplyr::filter(row_type == "data", indent)

  value_df <- tbl_df |>
    dplyr::filter(
      row_type == "data",
      metric != "ecological_status" | value == "Not assessed"
    )

  insufficient_df <- value_df |>
    dplyr::filter(value %in% c("Insufficient data", "Not assessed"))

  regular_value_df <- value_df |>
    dplyr::filter(!value %in% c("Insufficient data", "Not assessed"))

  area_value_df <- regular_value_df |>
    dplyr::filter(metric %in% c("waterbody_area_km2", "ws_area_km2"))

  regular_value_df <- regular_value_df |>
    dplyr::filter(!metric %in% c("waterbody_area_km2", "ws_area_km2"))

  ggplot() +
    annotate(
      "text",
      x = x_lab, y = title_y,
      label = title_text,
      hjust = 0, vjust = 0.5,
      fontface = "bold",
      size = 5.0,
      colour = "#111111"
    ) +
    annotate(
      "segment",
      x = 0.035, xend = 0.985,
      y = line_y, yend = line_y,
      linewidth = 0.45, colour = "black"
    ) +
    geom_rect(
      data = tbl_df,
      aes(xmin = 0.035, xmax = 0.985, ymin = y - 0.34, ymax = y + 0.34, fill = bg_fill),
      colour = NA,
      inherit.aes = FALSE,
      show.legend = FALSE
    ) +
    geom_rect(
      data = left_value_bg,
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill),
      colour = NA,
      inherit.aes = FALSE,
      show.legend = FALSE
    ) +
    geom_text(
      data = tbl_df |>
        dplyr::filter(row_type == "section_header"),
      aes(x = x_lab, y = y, label = label),
      hjust = 0,
      fontface = "bold",
      size = ts(2.95),
      colour = "#111111"
    ) +
    geom_text(
      data = tbl_df |>
        dplyr::filter(row_type == "section_header_with_cols"),
      aes(x = x_lab, y = y, label = label),
      hjust = 0,
      fontface = "bold",
      size = ts(2.95),
      colour = "#111111"
    ) +
    geom_text(
      data = tbl_df |>
        dplyr::filter(row_type == "section_header_with_cols"),
      aes(x = x_val_c, y = y, label = value),
      hjust = 0.5,
      fontface = "bold",
      size = ts(2.32),
      colour = "#111111"
    ) +
    geom_text(
      data = tbl_df |>
        dplyr::filter(row_type == "section_header_with_cols"),
      aes(x = x_surv_c, y = y, label = surveys),
      hjust = 0.5,
      fontface = "bold",
      size = ts(2.32),
      colour = "#111111"
    ) +
    geom_text(
      data = plain_nonindent,
      aes(x = x_lab, y = y, label = label),
      hjust = 0,
      size = ts(2.62),
      colour = "#222222"
    ) +
    geom_text(
      data = indented_df,
      aes(x = x_lab + 0.04, y = y, label = label),
      hjust = 0,
      size = ts(2.50),
      colour = "#444444"
    ) +
    geom_label(
      data = tbl_df |>
        dplyr::filter(row_type == "data", metric == "ecological_status", !is.na(value_fill), value_fill != ""),
      aes(x = x_val_c, y = y, label = value, fill = value_fill),
      hjust = 0.5,
      size = ts(2.46),
      label.size = 0,
      label.r = unit(0.08, "lines"),
      label.padding = unit(0.08, "lines"),
      colour = "white",
      fontface = "bold",
      show.legend = FALSE
    ) +
    geom_text(
      data = regular_value_df,
      aes(x = value_x, y = y, label = value, colour = value_text_col),
      hjust = regular_value_df$value_hjust,
      size = ts(2.56),
      fontface = "bold",
      show.legend = FALSE
    ) +
    geom_text(
      data = area_value_df,
      aes(x = value_x, y = y, label = value, colour = value_text_col),
      hjust = area_value_df$value_hjust,
      size = ts(2.56),
      parse = TRUE,
      show.legend = FALSE
    ) +
    geom_text(
      data = insufficient_df,
      aes(x = value_x, y = y, label = value, hjust = value_hjust),
      size = ts(2.34),
      colour = muted_text_col,
      fontface = "italic"
    ) +
    geom_text(
      data = tbl_df |>
        dplyr::filter(row_type == "data"),
      aes(x = x_surv_c, y = y, label = surveys),
      hjust = 0.5,
      size = ts(2.50),
      colour = "#666666"
    ) +
    scale_fill_identity() +
    scale_colour_identity() +
    annotate(
      "segment",
      x = 0.035, xend = 0.985,
      y = 0.34, yend = 0.34,
      linewidth = 0.38, colour = "#AFAFAF"
    ) +
    coord_cartesian(
      xlim = c(0, 1),
      ylim = c(0, title_y + 0.04),
      expand = FALSE,
      clip = "off"
    ) +
    theme_void() +
    theme(
      plot.background = element_rect(fill = "white", colour = NA),
      plot.margin = margin(3, 3, 2, 3)
    )
}

make_right_table_plot <- function(tbl_df, title_text = "Surrounding land cover") {
  n_rows <- nrow(tbl_df)

  tbl_df <- tbl_df |>
    dplyr::mutate(
      y = rev(seq_len(n_rows)),
      bg_fill = dplyr::case_when(
        row_type == "header_row" ~ "#F7F7F7",
        TRUE ~ "white"
      )
    )

  title_y <- n_rows + 1.02
  line_y <- n_rows + 0.58

  x_lab_l <- 0.05
  x_lab_r <- 0.26

  # 100 m (LEFT)
  x_100_l <- 0.30
  x_100_r <- 0.48
  x_100_c <- (x_100_l + x_100_r) / 2

  # 2500 m (MIDDLE)
  x_2500_l <- 0.52
  x_2500_r <- 0.70
  x_2500_c <- (x_2500_l + x_2500_r) / 2

  # Catchment (RIGHT)
  x_c_l <- 0.74
  x_c_r <- 0.94
  x_c_c <- (x_c_l + x_c_r) / 2

  cell_bg <- dplyr::bind_rows(
    tbl_df |>
      dplyr::filter(row_type == "data") |>
      dplyr::transmute(xmin = x_100_l, xmax = x_100_r, ymin = y - 0.24, ymax = y + 0.24, fill = rip100_fill),
    tbl_df |>
      dplyr::filter(row_type == "data") |>
      dplyr::transmute(xmin = x_2500_l, xmax = x_2500_r, ymin = y - 0.24, ymax = y + 0.24, fill = rip2500_fill),
    tbl_df |>
      dplyr::filter(row_type == "data") |>
      dplyr::transmute(xmin = x_c_l, xmax = x_c_r, ymin = y - 0.24, ymax = y + 0.24, fill = catchment_fill)
  ) |>
    dplyr::filter(!is.na(fill), fill != "")

  label_bg <- tbl_df |>
    dplyr::filter(row_type == "data") |>
    dplyr::transmute(xmin = 0.04, xmax = x_lab_r, ymin = y - 0.24, ymax = y + 0.24, fill = label_fill)

  ggplot() +
    annotate(
      "text",
      x = 0.05, y = title_y,
      label = title_text,
      hjust = 0, vjust = 0.5,
      fontface = "bold",
      size = 5.0,
      colour = "#111111"
    ) +
    annotate(
      "segment",
      x = 0.04, xend = 0.985,
      y = line_y, yend = line_y,
      linewidth = 0.45, colour = "black"
    ) +
    geom_rect(
      data = tbl_df,
      aes(xmin = 0.04, xmax = 0.985, ymin = y - 0.34, ymax = y + 0.34, fill = bg_fill),
      colour = NA,
      inherit.aes = FALSE,
      show.legend = FALSE
    ) +
    geom_rect(
      data = cell_bg,
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill),
      colour = NA,
      inherit.aes = FALSE,
      show.legend = FALSE
    ) +
    geom_rect(
      data = label_bg,
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill),
      colour = NA,
      inherit.aes = FALSE,
      show.legend = FALSE
    ) +
    geom_text(
      data = tbl_df |>
        dplyr::filter(row_type == "header_row"),
      aes(x = x_100_c, y = y, label = rip100),
      hjust = 0.5,
      fontface = "bold",
      size = ts(2.95),
      colour = "#111111"
    ) +
    geom_text(
      data = tbl_df |>
        dplyr::filter(row_type == "header_row"),
      aes(x = x_2500_c, y = y, label = rip2500),
      hjust = 0.5,
      fontface = "bold",
      size = ts(2.95),
      colour = "#111111"
    ) +
    geom_text(
      data = tbl_df |>
        dplyr::filter(row_type == "header_row"),
      aes(x = x_c_c, y = y, label = catchment),
      hjust = 0.5,
      fontface = "bold",
      size = ts(2.95),
      colour = "#111111"
    ) +
    geom_text(
      data = tbl_df |>
        dplyr::filter(row_type == "data"),
      aes(x = x_lab_l, y = y, label = cover_type, colour = label_text),
      hjust = 0,
      size = ts(2.58),
      fontface = "bold"
    ) +
    geom_text(
      data = tbl_df |>
        dplyr::filter(row_type == "data"),
      aes(x = x_c_c, y = y, label = catchment, colour = catchment_text),
      hjust = 0.5,
      size = ts(2.52),
      fontface = "bold"
    ) +
    geom_text(
      data = tbl_df |>
        dplyr::filter(row_type == "data"),
      aes(x = x_100_c, y = y, label = rip100, colour = rip100_text),
      hjust = 0.5,
      size = ts(2.52),
      fontface = "bold"
    ) +
    geom_text(
      data = tbl_df |>
        dplyr::filter(row_type == "data"),
      aes(x = x_2500_c, y = y, label = rip2500, colour = rip2500_text),
      hjust = 0.5,
      size = ts(2.52),
      fontface = "bold"
    ) +
    scale_fill_identity() +
    scale_colour_identity() +
    annotate(
      "segment",
      x = 0.04, xend = 0.985,
      y = 0.34, yend = 0.34,
      linewidth = 0.38, colour = "#AFAFAF"
    ) +
    coord_cartesian(
      xlim = c(0, 1),
      ylim = c(0, title_y + 0.04),
      expand = FALSE,
      clip = "off"
    ) +
    theme_void() +
    theme(
      plot.background = element_rect(fill = "white", colour = NA),
      plot.margin = margin(3, 3, 2, 3)
    )
}

make_percentile_legend_plot <- function() {
  grad_col <- grDevices::colorRampPalette(percentile_gradient_cols)(256)
  grad_mat <- matrix(grad_col, nrow = 1)

  ggplot() +
    annotate(
      "text",
      x = 0.28, y = 1,
      label = "Rank:",
      hjust = 1, vjust = 0.5,
      fontface = "bold",
      size = ts(2.85),
      colour = "#333333"
    ) +
    annotation_raster(
      raster = as.raster(grad_mat),
      xmin = 0.30, xmax = 0.88,
      ymin = 0.87, ymax = 1.13
    ) +
    annotate(
      "text",
      x = 0.30, y = 1,
      label = "Lowest",
      hjust = 0, vjust = 0.5,
      size = ts(2.65),
      colour = "#333333",
      fontface = "bold"
    ) +
    annotate(
      "text",
      x = 0.88, y = 1,
      label = "Highest",
      hjust = 1, vjust = 0.5,
      size = ts(2.65),
      colour = "white",
      fontface = "bold"
    ) +
    coord_cartesian(
      xlim = c(0, 1),
      ylim = c(0.84, 1.16),
      expand = FALSE,
      clip = "off"
    ) +
    theme_void() +
    theme(
      plot.background = element_rect(fill = "white", colour = NA),
      plot.margin = margin(0, 0, 0, 0)
    )
}

make_intensity_legend_plot <- function() {
  grad_col <- grDevices::colorRampPalette(c("#F2F2F2", "#4D4D4D"))(256)
  grad_mat <- matrix(grad_col, nrow = 1)

  ggplot() +
    annotate(
      "text",
      x = 0.28, y = 1,
      label = "Rank:",
      hjust = 1, vjust = 0.5,
      fontface = "bold",
      size = ts(2.85),
      colour = "#333333"
    ) +
    annotation_raster(
      raster = as.raster(grad_mat),
      xmin = 0.30, xmax = 0.88,
      ymin = 0.87, ymax = 1.13
    ) +
    annotate(
      "text",
      x = 0.30, y = 1,
      label = "Lowest",
      hjust = 0, vjust = 0.5,
      size = ts(2.65),
      colour = "#333333",
      fontface = "bold"
    ) +
    annotate(
      "text",
      x = 0.88, y = 1,
      label = "Highest",
      hjust = 1, vjust = 0.5,
      size = ts(2.65),
      colour = "white",
      fontface = "bold"
    ) +
    coord_cartesian(
      xlim = c(0, 1),
      ylim = c(0.84, 1.16),
      expand = FALSE,
      clip = "off"
    ) +
    theme_void() +
    theme(
      plot.background = element_rect(fill = "white", colour = NA),
      plot.margin = margin(0, 0, 0, 0)
    )
}

base_map_theme <- theme_bw(base_size = 11) +
  theme(
    panel.grid.major = element_line(colour = alpha("white", 0.18), linewidth = 0.16),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.7),
    axis.text = element_text(size = 8.0, colour = "black"),
    axis.ticks = element_line(colour = "black", linewidth = 0.3),
    axis.ticks.length = unit(0.08, "cm"),
    plot.margin = margin(2, 2, 2, 2)
  )

wfd <- sf::st_read(cfg$wfd_gpkg, layer = cfg$wfd_layer, quiet = TRUE)

ws <- sf::st_read(cfg$ws_gpkg, quiet = TRUE)

estuaries_eng <- wfd |>
  dplyr::filter(country == "England", waterbody_type == "Transitional")

candidate_estuaries <- if (identical(estuary_options$run_mode, "first_named_only")) {
  estuaries_eng |>
    dplyr::filter(waterbody_name == estuary_options$named_estuaries[1]) |>
    dplyr::slice(1)
} else if (isTRUE(estuary_options$use_named_list)) {
  estuaries_eng |>
    dplyr::filter(waterbody_name %in% estuary_options$named_estuaries)
} else {
  estuaries_eng
}

if (nrow(candidate_estuaries) == 0) {
  stop("No estuaries found matching the selection settings.")
}

if (!is.null(estuary_options$random_seed)) {
  set.seed(estuary_options$random_seed)
}

selected_estuaries <- if (identical(estuary_options$sample_mode, "all")) {
  candidate_estuaries
} else if (identical(estuary_options$sample_mode, "random_n")) {
  n_to_take <- min(estuary_options$sample_n, nrow(candidate_estuaries))
  candidate_estuaries |>
    dplyr::slice_sample(n = n_to_take)
} else {
  stop("sample_mode must be either 'all' or 'random_n'.")
}

selected_estuaries <- selected_estuaries |>
  dplyr::mutate(
    selection_reason = "WTfocal"
  )

extreme_source <- estuaries_eng |>
  dplyr::filter(
    !waterbody_id %in% selected_estuaries$waterbody_id,
    !is.na(waterbody_area_km2),
    waterbody_area_km2 >= estuary_options$min_waterbody_area_km2_for_auto
  )

extreme_estuaries <- extreme_source[0, ]

add_selection <- function(source, selected, new_rows) {
  selected <- dplyr::bind_rows(selected, new_rows)
  source <- source |>
    dplyr::filter(!waterbody_id %in% new_rows$waterbody_id)
  list(source = source, selected = selected)
}

if (
  isTRUE(estuary_options$include_extreme_cases) &&
  !identical(estuary_options$run_mode, "first_named_only")
) {

  if (estuary_options$include_good_ecological_condition > 0) {
    new_pool <- extreme_source |>
      dplyr::filter(ecological_status == "Good")

    new_rows <- new_pool |>
      dplyr::slice_sample(
        n = min(estuary_options$include_good_ecological_condition, nrow(new_pool))
      ) |>
      dplyr::mutate(selection_reason = "ecocondgood")

    tmp <- add_selection(extreme_source, extreme_estuaries, new_rows)
    extreme_source <- tmp$source
    extreme_estuaries <- tmp$selected
  }

  if (estuary_options$include_poor_ecological_condition > 0) {
    new_pool <- extreme_source |>
      dplyr::filter(ecological_status %in% c("Poor", "Bad"))

    new_rows <- new_pool |>
      dplyr::slice_sample(
        n = min(estuary_options$include_poor_ecological_condition, nrow(new_pool))
      ) |>
      dplyr::mutate(selection_reason = "ecocondpoor")

    tmp <- add_selection(extreme_source, extreme_estuaries, new_rows)
    extreme_source <- tmp$source
    extreme_estuaries <- tmp$selected
  }

  if (estuary_options$include_lowest_woodland > 0) {
    new_pool <- extreme_source |>
      dplyr::filter(!is.na(ws_nfi_broadleaf), !is.na(ws_nfi_conifer), !is.na(ws_anc)) |>
      dplyr::mutate(ws_woodland_total = ws_nfi_broadleaf + ws_nfi_conifer + ws_anc)

    new_rows <- new_pool |>
      dplyr::slice_min(
        ws_woodland_total,
        n = min(estuary_options$include_lowest_woodland, nrow(new_pool)),
        with_ties = FALSE
      ) |>
      dplyr::select(-ws_woodland_total) |>
      dplyr::mutate(selection_reason = "woodlandlowest")

    tmp <- add_selection(extreme_source, extreme_estuaries, new_rows)
    extreme_source <- tmp$source
    extreme_estuaries <- tmp$selected
  }

  if (estuary_options$include_highest_woodland > 0) {
    new_pool <- extreme_source |>
      dplyr::filter(!is.na(ws_nfi_broadleaf), !is.na(ws_nfi_conifer), !is.na(ws_anc)) |>
      dplyr::mutate(ws_woodland_total = ws_nfi_broadleaf + ws_nfi_conifer + ws_anc)

    new_rows <- new_pool |>
      dplyr::slice_max(
        ws_woodland_total,
        n = min(estuary_options$include_highest_woodland, nrow(new_pool)),
        with_ties = FALSE
      ) |>
      dplyr::select(-ws_woodland_total) |>
      dplyr::mutate(selection_reason = "woodlandhighest")

    tmp <- add_selection(extreme_source, extreme_estuaries, new_rows)
    extreme_source <- tmp$source
    extreme_estuaries <- tmp$selected
  }

  if (estuary_options$include_lowest_phytoplankton > 0) {
    new_pool <- extreme_source |>
      dplyr::filter(!is.na(SPP_RICH_plankton))

    new_rows <- new_pool |>
      dplyr::slice_min(
        SPP_RICH_plankton,
        n = min(estuary_options$include_lowest_phytoplankton, nrow(new_pool)),
        with_ties = FALSE
      ) |>
      dplyr::mutate(selection_reason = "planktonlowest")

    tmp <- add_selection(extreme_source, extreme_estuaries, new_rows)
    extreme_source <- tmp$source
    extreme_estuaries <- tmp$selected
  }

  if (estuary_options$include_highest_phytoplankton > 0) {
    new_pool <- extreme_source |>
      dplyr::filter(!is.na(SPP_RICH_plankton))

    new_rows <- new_pool |>
      dplyr::slice_max(
        SPP_RICH_plankton,
        n = min(estuary_options$include_highest_phytoplankton, nrow(new_pool)),
        with_ties = FALSE
      ) |>
      dplyr::mutate(selection_reason = "planktonhighest")

    tmp <- add_selection(extreme_source, extreme_estuaries, new_rows)
    extreme_source <- tmp$source
    extreme_estuaries <- tmp$selected
  }

  if (estuary_options$include_lowest_inverts > 0) {
    new_pool <- extreme_source |>
      dplyr::filter(!is.na(SPP_RICH_inverts))

    new_rows <- new_pool |>
      dplyr::slice_min(
        SPP_RICH_inverts,
        n = min(estuary_options$include_lowest_inverts, nrow(new_pool)),
        with_ties = FALSE
      ) |>
      dplyr::mutate(selection_reason = "invertslowest")

    tmp <- add_selection(extreme_source, extreme_estuaries, new_rows)
    extreme_source <- tmp$source
    extreme_estuaries <- tmp$selected
  }

  if (estuary_options$include_highest_inverts > 0) {
    new_pool <- extreme_source |>
      dplyr::filter(!is.na(SPP_RICH_inverts))

    new_rows <- new_pool |>
      dplyr::slice_max(
        SPP_RICH_inverts,
        n = min(estuary_options$include_highest_inverts, nrow(new_pool)),
        with_ties = FALSE
      ) |>
      dplyr::mutate(selection_reason = "invertshighest")

    tmp <- add_selection(extreme_source, extreme_estuaries, new_rows)
    extreme_source <- tmp$source
    extreme_estuaries <- tmp$selected
  }

  if (estuary_options$include_lowest_fish > 0) {
    new_pool <- extreme_source |>
      dplyr::filter(!is.na(SPP_RICH_fish))

    new_rows <- new_pool |>
      dplyr::slice_min(
        SPP_RICH_fish,
        n = min(estuary_options$include_lowest_fish, nrow(new_pool)),
        with_ties = FALSE
      ) |>
      dplyr::mutate(selection_reason = "fishlowest")

    tmp <- add_selection(extreme_source, extreme_estuaries, new_rows)
    extreme_source <- tmp$source
    extreme_estuaries <- tmp$selected
  }

  if (estuary_options$include_highest_fish > 0) {
    new_pool <- extreme_source |>
      dplyr::filter(!is.na(SPP_RICH_fish))

    new_rows <- new_pool |>
      dplyr::slice_max(
        SPP_RICH_fish,
        n = min(estuary_options$include_highest_fish, nrow(new_pool)),
        with_ties = FALSE
      ) |>
      dplyr::mutate(selection_reason = "fishhighest")

    tmp <- add_selection(extreme_source, extreme_estuaries, new_rows)
    extreme_source <- tmp$source
    extreme_estuaries <- tmp$selected
  }
}

selected_estuaries <- dplyr::bind_rows(
  selected_estuaries,
  extreme_estuaries
)

for (i in seq_len(nrow(selected_estuaries))) {
  selected_estuary <- selected_estuaries[i, , drop = FALSE]

  selected_name <- stringr::str_to_title(stringr::str_to_lower(selected_estuary$waterbody_name[[1]]))

  reason_stub <- selected_estuary$selection_reason[[1]]

  file_stub <- paste0(
    reason_stub,
    "_",
    stringr::str_replace_all(stringr::str_to_lower(selected_name), "[^a-z0-9]+", "_")
  )

  outfile_combined <- file.path(cfg$out_dir, paste0(file_stub, ".png"))

  if (file.exists(outfile_combined)) {
    message("Skipping existing figure: ", outfile_combined)
    next
  }

  map_extent <- selected_estuary |>
    sf::st_buffer(units::set_units(cfg$map_buffer_km, "km"))

  map_bbox <- sf::st_bbox(map_extent)
  map_bbox_sf <- bbox_to_sf(map_bbox, sf::st_crs(selected_estuary))

  ws_map <- ws

  if (sf::st_crs(ws_map) != sf::st_crs(selected_estuary)) {
    ws_map <- sf::st_transform(ws_map, sf::st_crs(selected_estuary))
  }

  ws_map <- ws_map[sf::st_intersects(ws_map, map_bbox_sf, sparse = FALSE), , drop = FALSE]

  ws_map <- suppressWarnings(
    sf::st_intersection(
      sf::st_make_valid(ws_map),
      sf::st_make_valid(map_bbox_sf)
    )
  )

  ws_map <- ws_map[!sf::st_is_empty(ws_map), , drop = FALSE]

  gb_outline <- read_outline(cfg$gb_outline_path)
  eng_outline <- read_outline(cfg$england_outline_path)

  if (sf::st_crs(gb_outline) != sf::st_crs(selected_estuary)) {
    gb_outline <- sf::st_transform(gb_outline, sf::st_crs(selected_estuary))
  }
  if (sf::st_crs(eng_outline) != sf::st_crs(selected_estuary)) {
    eng_outline <- sf::st_transform(eng_outline, sf::st_crs(selected_estuary))
  }

  gb_outline <- gb_outline |>
    dplyr::summarise()

  eng_outline <- eng_outline |>
    dplyr::summarise()

  estuary_point <- selected_estuary |>
    sf::st_point_on_surface()

  p_locator <- make_locator_plot(gb_outline, eng_outline, estuary_point)

  tiles <- maptiles::get_tiles(
    x = map_bbox_sf,
    provider = cfg$tile_provider,
    zoom = cfg$tile_zoom,
    crop = TRUE,
    cachedir = tempdir()
  )

  if (terra::crs(tiles) != sf::st_crs(selected_estuary)$wkt) {
    tiles <- terra::project(tiles, sf::st_crs(selected_estuary)$wkt, method = "near")
  }

  tile_df <- tile_rgb_df(tiles)
  tile_img <- tile_df_to_raster(tile_df)

  p_sat <- ggplot() +
    annotation_raster(
      raster = tile_img$raster,
      xmin = tile_img$xmin,
      xmax = tile_img$xmax,
      ymin = tile_img$ymin,
      ymax = tile_img$ymax,
      interpolate = TRUE
    ) +
    geom_sf(data = map_bbox_sf, fill = NA, colour = NA) +
    geom_sf(
      data = ws_map,
      fill = NA,
      colour = alpha("black", 0.8),
      linewidth = 1.2
    ) +
    geom_sf(
      data = ws_map,
      fill = NA,
      colour = alpha("white", 1),
      linewidth = 0.7
    ) +
    add_estuary_outline(selected_estuary) +
    ggtext::geom_richtext(
      aes(
        x = map_bbox["xmin"] + 0.015 * (map_bbox["xmax"] - map_bbox["xmin"]),
        y = map_bbox["ymin"] + 0.02 * (map_bbox["ymax"] - map_bbox["ymin"])
      ),
      label = "<span style='color:#C23B3B;'>Red outline = estuary</span><br><span style='color:#444444;'>White outline = catchment</span>",
      hjust = 0,
      vjust = 0,
      size = 3.2,
      fontface = "bold",
      fill = "white",
      label.color = "black",
      label.size = 0.3,
      label.padding = unit(0.25, "lines")
    ) +
    annotation_scale(
      location = "br",
      width_hint = 0.27,
      text_cex = 0.8,
      line_width = 0.8,
      pad_x = unit(0.45, "cm"),
      pad_y = unit(0.45, "cm"),
      style = "bar",
      unit_category = "metric",
      text_col = "white"
    ) +
    coord_sf(expand = FALSE) +
    labs(x = NULL, y = NULL) +
    base_map_theme

  p_sat_final <- p_sat +
    inset_element(
      p_locator,
      left = 0.02,
      bottom = 0.72,
      right = 0.22,
      top = 0.985,
      align_to = "panel"
    )

  lcm <- terra::rast(cfg$lcm_raster)[[1]]

  if (terra::crs(lcm) != sf::st_crs(selected_estuary)$wkt) {
    lcm <- terra::project(lcm, sf::st_crs(selected_estuary)$wkt, method = "near")
  }

  lcm <- terra::crop(
    lcm,
    terra::ext(as.numeric(map_bbox[c("xmin", "xmax", "ymin", "ymax")]))
  )

  lcm <- mask_out_estuary(lcm, selected_estuary)

  lcm_df <- prepare_lcm_df(lcm)
  lcm_df$class_label <- factor(lcm_df$class_label, levels = names(landcover_palette))

  nfi_broad_df <- prepare_binary_overlay_df(
    file.path(cfg$wd_main, "1_lc_nfi_broadleaf.tif"),
    map_bbox,
    sf::st_crs(selected_estuary),
    selected_estuary
  )

  nfi_conifer_df <- prepare_binary_overlay_df(
    file.path(cfg$wd_main, "1_lc_nfi_conifer.tif"),
    map_bbox,
    sf::st_crs(selected_estuary),
    selected_estuary
  )

  ancient_df <- prepare_binary_overlay_df(
    file.path(cfg$wd_main, "1_lc_anc.tif"),
    map_bbox,
    sf::st_crs(selected_estuary),
    selected_estuary
  )

  legend_dummy_df <- data.frame(
    x = rep(tile_img$xmin, length(legend_order)),
    y = rep(tile_img$ymin, length(legend_order)),
    class_label = factor(legend_order, levels = names(landcover_palette))
  )

  p_lc <- ggplot() +
    annotation_raster(
      raster = tile_img$raster,
      xmin = tile_img$xmin,
      xmax = tile_img$xmax,
      ymin = tile_img$ymin,
      ymax = tile_img$ymax,
      interpolate = TRUE
    ) +
    geom_tile(
      data = lcm_df,
      aes(x = x, y = y, fill = class_label)
    ) +
    geom_tile(
      data = nfi_broad_df,
      aes(x = x, y = y),
      fill = overlay_fill["Broadleaf woodland"]
    ) +
    geom_tile(
      data = nfi_conifer_df,
      aes(x = x, y = y),
      fill = overlay_fill["Conifer woodland"]
    ) +
    geom_tile(
      data = ancient_df,
      aes(x = x, y = y),
      fill = overlay_fill["Ancient woodland"]
    ) +
    geom_tile(
      data = legend_dummy_df,
      aes(x = x, y = y, fill = class_label),
      width = 1,
      height = 1,
      alpha = 0,
      inherit.aes = FALSE
    ) +
    scale_fill_manual(
      values = landcover_palette,
      breaks = legend_order,
      limits = names(landcover_palette),
      drop = FALSE,
      name = NULL,
      guide = guide_legend(
        override.aes = list(alpha = 1, colour = NA)
      )
    ) +
    geom_sf(data = map_bbox_sf, fill = NA, colour = NA) +
    coord_sf(expand = FALSE) +
    labs(x = NULL, y = NULL) +
    base_map_theme +
    theme(
      legend.position = c(0.975, 0.975),
      legend.justification = c(1, 1),
      legend.direction = "vertical",
      legend.background = element_rect(fill = "white", colour = "grey45", linewidth = 0.35),
      legend.key = element_rect(fill = NA, colour = NA),
      legend.key.height = unit(0.31, "cm"),
      legend.key.width = unit(0.47, "cm"),
      legend.text = element_text(size = 8.8, colour = "black"),
      legend.margin = margin(4, 4, 4, 4),
      legend.box.margin = margin(0, 0, 0, 0)
    )

  left_tbl <- build_left_table_df(wfd, selected_estuary)
  right_tbl <- build_right_table_df(wfd, selected_estuary)

  p_left_tbl <- make_left_table_plot(left_tbl, title_text = "Estuary information")
  p_right_tbl <- make_right_table_plot(right_tbl, title_text = "Surrounding land cover")
  p_pct_legend <- make_percentile_legend_plot()
  p_intensity_legend <- make_intensity_legend_plot()

  p_maps <- (p_sat_final | p_lc) +
    plot_layout(widths = c(1, 1))

  p_left_stack <- (p_left_tbl / p_pct_legend) +
    plot_layout(heights = c(1, 0.085))

  p_right_stack <- (p_right_tbl / p_intensity_legend) +
    plot_layout(heights = c(1, 0.085))

  p_bottom <- (p_left_stack | p_right_stack) +
    plot_layout(widths = c(0.99, 1.01))

  p_combined <- (p_maps / plot_spacer() / p_bottom) +
    plot_layout(heights = c(3.45, 0.06, 1.40)) +
    plot_annotation(
      title = paste0("Estuary: ", selected_name),
      theme = theme(
        plot.title = element_text(face = "bold", size = 19, hjust = 0.5, margin = margin(b = 2))
      )
    )

  print(p_combined)

  bbox_width <- unname(map_bbox["xmax"] - map_bbox["xmin"])
  bbox_height <- unname(map_bbox["ymax"] - map_bbox["ymin"])
  map_aspect <- bbox_width / bbox_height

  combined_width <- cfg$combined_width_in
  panel_width <- combined_width / 2
  maps_height <- max(4.8, (panel_width / map_aspect) + 0.35)
  gap_height <- 0.12
  table_height <- 2.25 * table_text_scale
  combined_height <- maps_height + gap_height + table_height

  ggsave(
    filename = outfile_combined,
    plot = p_combined,
    width = combined_width,
    height = combined_height,
    dpi = 300,
    bg = "white"
  )

  message("Saved combined figure: ", outfile_combined)
}
