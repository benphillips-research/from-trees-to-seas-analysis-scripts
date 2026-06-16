# ==============================================================================
# From Trees to Seas: analysis scripts
#
# Script: 03_wfd_visualisation.R
# Stage: WFD ecological condition workflow
#
# Purpose:
#   Creates maps and summary figures for the WFD ecological condition analysis.
#
# Main inputs:
#   1_wfd_lc.gpkg and supporting boundary/cache layers.
#
# Main outputs:
#   WFD figures saved under a Figures directory beside the script.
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
  library(terra)
  library(tidyverse)
  library(lwgeom)
  library(cowplot)
  library(ggspatial)
})

set.seed(1)
sf_use_s2(FALSE)

############################################
########## FUNCTIONS AND SET UP ###########
############################################

get_script_stem <- function(default_stem = "visualisation") {
  path <- NA_character_

  if (requireNamespace("rstudioapi", quietly = TRUE)) {
    if (rstudioapi::isAvailable()) {
      p <- rstudioapi::getActiveDocumentContext()$path
      if (nzchar(p)) path <- p
    }
  }

  if (is.na(path)) {
    args <- commandArgs(trailingOnly = FALSE)
    file_arg <- grep("^--file=", args, value = TRUE)
    if (length(file_arg) == 1) path <- sub("^--file=", "", file_arg)
  }

  if (is.na(path)) return(default_stem)
  tools::file_path_sans_ext(basename(path))
}

SCRIPT_STEM <- get_script_stem("wfd_visualisation")

log_msg <- function(...) message(format(Sys.time(), "%H:%M:%S"), " | ", paste0(..., collapse = ""))
stop_if_missing <- function(path) { if (!file.exists(path)) stop("Missing: ", path, call. = FALSE); invisible(path) }

############################################
########## INPUTS AND OUTPUTS ###########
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

cfg <- list(
  paths = list(
    wd_main   = "C:/Users/benph/Desktop/GIS/OFL_outputs/",
    wd_gis    = "C:/Users/benph/Desktop/GIS/",
    fig_dir   = paste0(wd.source, "/Figures"),
    cache_dir = "C:/Users/benph/Desktop/GIS/OFL_outputs/cache"
  ),
  inputs = list(
    wfd_gpkg     = "1_wfd_lc.gpkg",
    wfd_layer    = "wfd_lc",
    ws_meta_gpkg = "1_ws_meta.gpkg",
    land_shp     = file.path("Ordnance Survey", "boundaryline", "historic_european_region_region.shp")
  ),
  cache = list(
    rings_gpkg  = "rings_gb_buffers.gpkg",
    rings_layer = "rings_gb"
  ),
  output = list(
    suffix = "maps_estuaries_gb",
    width  = 12.8,
    height = 11.5,
    dpi    = 420,
    bg     = "white"
  ),
  geo = list(
    epsg = 27700,
    land_simplify_tol = 200,
    ring_simplify_tol = 10,
    buffers_m = c(100, 250, 1000, 2500),
    target_ratio = 1.55
  )
)

dir.create(cfg$paths$fig_dir,   showWarnings = FALSE, recursive = TRUE)
dir.create(cfg$paths$cache_dir, showWarnings = FALSE, recursive = TRUE)

rings_cache_gpkg <- file.path(cfg$paths$cache_dir, cfg$cache$rings_gpkg)
out_file <- file.path(cfg$paths$fig_dir, paste0(SCRIPT_STEM, "_", cfg$output$suffix, ".png"))

############################################
########## GIS SETTINGS ###########
############################################

terraOptions(
  progress = 1,
  memfrac  = 0.9,
  tempdir  = tempdir(),
  cores    = max(1, parallel::detectCores() - 1)
)

################################
########## UTILITIES ###########
################################

to_bng27700 <- function(x) {
  if (inherits(x, "sf")) {
    if (is.na(st_crs(x)) || st_is_longlat(x)) x <- st_set_crs(x, 4326)
    if (is.na(st_crs(x)$epsg) || st_crs(x)$epsg != cfg$geo$epsg) x <- st_transform(x, cfg$geo$epsg)
    return(x)
  }
  if (inherits(x, c("SpatVector", "SpatRaster"))) {
    if (is.na(terra::crs(x))) terra::crs(x) <- paste0("EPSG:", cfg$geo$epsg)
    if (terra::is.lonlat(x)) x <- terra::project(x, paste0("EPSG:", cfg$geo$epsg))
    if (terra::crs(x) != paste0("EPSG:", cfg$geo$epsg)) x <- terra::project(x, paste0("EPSG:", cfg$geo$epsg))
    return(x)
  }
  x
}

safe_simplify <- function(x, tol) st_make_valid(x) %>% st_simplify(dTolerance = tol, preserveTopology = TRUE)

sf_union_all <- function(x) st_as_sf(st_sfc(st_union(st_geometry(x)), crs = st_crs(x)))

st_crop_safe <- function(x, bb) {
  out <- suppressWarnings(st_crop(x, bb))
  if (nrow(out) == 0) return(out)
  out[!st_is_empty(st_geometry(out)), , drop = FALSE]
}

expand_bbox <- function(bb, f = 0.06) {
  xr <- as.numeric(bb["xmax"] - bb["xmin"])
  yr <- as.numeric(bb["ymax"] - bb["ymin"])
  bb["xmin"] <- bb["xmin"] - f * xr
  bb["xmax"] <- bb["xmax"] + f * xr
  bb["ymin"] <- bb["ymin"] - f * yr
  bb["ymax"] <- bb["ymax"] + f * yr
  bb
}

shift_bbox <- function(bb, dx = 0, dy = 0) {
  st_bbox(c(
    xmin = as.numeric(bb["xmin"] + dx),
    xmax = as.numeric(bb["xmax"] + dx),
    ymin = as.numeric(bb["ymin"] + dy),
    ymax = as.numeric(bb["ymax"] + dy)
  ), crs = st_crs(bb))
}

bbox_set_aspect <- function(bb, target_ratio = cfg$geo$target_ratio) {
  xr <- as.numeric(bb["xmax"] - bb["xmin"])
  yr <- as.numeric(bb["ymax"] - bb["ymin"])
  cx <- as.numeric((bb["xmin"] + bb["xmax"]) / 2)
  cy <- as.numeric((bb["ymin"] + bb["ymax"]) / 2)

  cur_ratio <- xr / yr
  if (is.na(cur_ratio) || cur_ratio <= 0) return(bb)

  if (cur_ratio < target_ratio) {
    new_xr <- target_ratio * yr
    st_bbox(c(
      xmin = cx - new_xr / 2, xmax = cx + new_xr / 2,
      ymin = cy - yr / 2,     ymax = cy + yr / 2
    ), crs = st_crs(bb))
  } else {
    new_yr <- xr / target_ratio
    st_bbox(c(
      xmin = cx - xr / 2,     xmax = cx + xr / 2,
      ymin = cy - new_yr / 2, ymax = cy + new_yr / 2
    ), crs = st_crs(bb))
  }
}

zoom_in_bbox <- function(bb, zoom_in = 0.10) {
  xr <- as.numeric(bb["xmax"] - bb["xmin"])
  yr <- as.numeric(bb["ymax"] - bb["ymin"])
  cx <- as.numeric((bb["xmin"] + bb["xmax"]) / 2)
  cy <- as.numeric((bb["ymin"] + bb["ymax"]) / 2)
  f  <- 1 - zoom_in

  st_bbox(c(
    xmin = cx - (xr * f) / 2, xmax = cx + (xr * f) / 2,
    ymin = cy - (yr * f) / 2, ymax = cy + (yr * f) / 2
  ), crs = st_crs(bb))
}

crop_bbox_bl <- function(bb, fx = 1, fy = 1) {
  xr <- as.numeric(bb["xmax"] - bb["xmin"])
  yr <- as.numeric(bb["ymax"] - bb["ymin"])
  st_bbox(c(
    xmin = as.numeric(bb["xmin"]),
    xmax = as.numeric(bb["xmin"] + fx * xr),
    ymin = as.numeric(bb["ymin"]),
    ymax = as.numeric(bb["ymin"] + fy * yr)
  ), crs = st_crs(bb))
}

largest_polygon_only <- function(x) {
  g <- st_make_valid(x) %>% st_cast("POLYGON", warn = FALSE)
  if (nrow(g) == 0) return(x[0, ])
  a <- as.numeric(st_area(g))
  st_as_sf(g[which.max(a), ])
}

bbox_as_sf <- function(bb) st_as_sf(st_sfc(st_as_sfc(bb), crs = st_crs(bb)))

find_name_col <- function(x, pattern) {
  chr_cols <- names(x)[vapply(x, is.character, logical(1))]
  for (nm in chr_cols) {
    v <- x[[nm]]
    if (any(str_detect(v %||% "", regex(pattern, ignore_case = TRUE)), na.rm = TRUE)) return(nm)
  }
  NA_character_
}

ggsave_png <- function(filename, plot, width, height, dpi = cfg$output$dpi, bg = cfg$output$bg) {
  if (requireNamespace("ragg", quietly = TRUE)) {
    ggsave(filename, plot = plot, width = width, height = height, dpi = dpi, bg = bg, device = ragg::agg_png)
  } else {
    ggsave(filename, plot = plot, width = width, height = height, dpi = dpi, bg = bg)
  }
}

############################################
########## STYLING ###########
############################################

band_levels <- c("0–100 m", "100–250 m", "250–1000 m", "1000–2500 m")
band_cols <- c(
  "0–100 m"     = "#46D7CC",
  "100–250 m"   = "#4AA6FF",
  "250–1000 m"  = "#4C73FF",
  "1000–2500 m" = "#7B56FF"
)
band_labels <- c("100 m", "250 m", "1000 m", "2500 m")

land_fill   <- "#EEF1EA"
ocean_fill  <- "#EAF3FF"
coast_line  <- "#6F6F6F"
catch_line  <- "#2E8B57"
estuary_col <- "#FFD24A"

zoom_fill  <- "#000000"
zoom_alpha <- 0.030
zoom_line  <- "#1E1E1E"

theme_report_map <- function(base_size = 12) {
  theme_void(base_size = base_size) +
    theme(
      plot.background   = element_rect(fill = "white", colour = NA),
      panel.background  = element_rect(fill = "white", colour = NA),
      panel.border      = element_rect(fill = NA, colour = "#2B2B2B", linewidth = 0.45),
      plot.margin       = margin(0, 0, 0, 0),
      legend.background = element_rect(fill = "white", colour = NA),
      legend.key        = element_rect(fill = "white", colour = NA),
      legend.title      = element_text(face = "bold"),
      legend.text       = element_text(size = rel(0.95)),
      plot.title        = element_text(face = "bold", size = 14, margin = margin(b = 2))
    )
}

legend_scales <- list(
  scale_fill_manual(
    values = c("Estuary" = estuary_col, band_cols),
    breaks = c("Estuary", band_levels),
    labels = c("Estuary", band_labels),
    name   = "Estuaries and buffers",
    drop   = FALSE
  ),
  scale_colour_manual(
    values = c("Catchment boundary" = catch_line),
    name = NULL
  ),
  guides(
    fill = guide_legend(
      direction = "vertical",
      ncol = 1,
      byrow = TRUE,
      override.aes = list(alpha = rep(0.9, 1 + length(band_levels)), colour = NA)
    ),
    colour = guide_legend(
      direction = "vertical",
      ncol = 1,
      byrow = TRUE,
      override.aes = list(linewidth = 0.8, alpha = 0.9, fill = land_fill)
    )
  )
)

############################################
########## READ INPUTS ###########
############################################

wfd_path  <- stop_if_missing(file.path(cfg$paths$wd_main, cfg$inputs$wfd_gpkg))
ws_path   <- stop_if_missing(file.path(cfg$paths$wd_main, cfg$inputs$ws_meta_gpkg))
land_path <- stop_if_missing(file.path(cfg$paths$wd_gis,  cfg$inputs$land_shp))

log_msg("Reading WFD: ", wfd_path)
wfd_plot <- st_read(wfd_path, layer = cfg$inputs$wfd_layer, quiet = TRUE) |>
  to_bng27700() |>
  st_make_valid()

if ("waterbody_type" %in% names(wfd_plot)) {
  wfd_plot <- wfd_plot |>
    filter(waterbody_type == "Transitional") |>
    st_make_valid()
}

log_msg("Reading catchments: ", ws_path)
ws_plot <- st_read(ws_path, quiet = TRUE) |>
  to_bng27700() |>
  st_make_valid()

log_msg("Reading land: ", land_path)
land_plot <- st_read(land_path, quiet = TRUE) |>
  select(NAME) |>
  to_bng27700() |>
  filter(str_detect(NAME, regex("Euro Region", ignore_case = TRUE)))

gb_land <- land_plot |>
  safe_simplify(tol = cfg$geo$land_simplify_tol) |>
  sf_union_all() |>
  st_make_valid()

wfd_union <- wfd_plot |>
  sf_union_all() |>
  st_make_valid()

gb_land_v   <- terra::vect(gb_land)
wfd_union_v <- terra::vect(wfd_union)

############################################
########## BUFFER RINGS (CACHED) ###########
############################################

load_rings_cache <- function(path) {
  st_read(path, layer = cfg$cache$rings_layer, quiet = TRUE) |>
    to_bng27700() |>
    st_make_valid() |>
    mutate(band = factor(band, levels = band_levels))
}

build_rings <- function() {
  make_land_only_buffer_v <- function(d) {
    b <- terra::buffer(wfd_union_v, width = d)
    b <- terra::intersect(b, gb_land_v)
    terra::aggregate(b, dissolve = TRUE)
  }

  buffers_v <- purrr::map(cfg$geo$buffers_m, make_land_only_buffer_v)
  idx <- setNames(seq_along(cfg$geo$buffers_m), as.character(cfg$geo$buffers_m))

  ring_v <- function(inner, outer) {
    o <- buffers_v[[idx[as.character(outer)]]]
    if (is.null(inner)) {
      r <- o
      band <- paste0("0–", outer, " m")
    } else {
      i <- buffers_v[[idx[as.character(inner)]]]
      r <- terra::erase(o, i)
      band <- paste0(inner, "–", outer, " m")
    }

    terra::aggregate(r, dissolve = TRUE) |>
      st_as_sf() |>
      st_make_valid() |>
      st_simplify(dTolerance = cfg$geo$ring_simplify_tol, preserveTopology = TRUE) |>
      mutate(band = band)
  }

  bind_rows(
    ring_v(NULL, 100),
    ring_v(100, 250),
    ring_v(250, 1000),
    ring_v(1000, 2500)
  ) |>
    mutate(band = factor(band, levels = band_levels)) |>
    st_make_valid()
}

rings_gb <- if (file.exists(rings_cache_gpkg)) {
  log_msg("Loading cached rings: ", rings_cache_gpkg)
  load_rings_cache(rings_cache_gpkg)
} else {
  log_msg("Building rings (no cache found)")
  rings <- build_rings()
  log_msg("Saving rings cache: ", rings_cache_gpkg)
  if (file.exists(rings_cache_gpkg)) file.remove(rings_cache_gpkg)
  st_write(rings, rings_cache_gpkg, layer = cfg$cache$rings_layer, quiet = TRUE)
  rings
}

############################################
########## MAP WINDOWS ###########
############################################

clip_to_bb <- function(x, bb) st_crop_safe(x, bb) |> st_make_valid()

bb_gb <- expand_bbox(st_bbox(gb_land), f = 0.03)

sw_window2 <- st_bbox(c(
  xmin = 140000, xmax = 430000,
  ymin =   5000, ymax = 290000
), crs = st_crs(gb_land))

land_sw_seed <- clip_to_bb(gb_land, sw_window2)
land_sw_main <- largest_polygon_only(land_sw_seed)

bb_sw <- bbox_set_aspect(expand_bbox(st_bbox(land_sw_main), f = 0.05))
bb_sw <- zoom_in_bbox(bb_sw, zoom_in = 0.10)
bb_sw <- crop_bbox_bl(bb_sw, fx = 0.75, fy = 0.75)
bb_sw <- shift_bbox(bb_sw, dx = 60000, dy = 0)

wfd_cent <- st_coordinates(st_centroid(wfd_plot))
nm_h <- find_name_col(st_drop_geometry(wfd_plot), "helford")

hel_idx <- if (is.na(nm_h)) {
  hel_pt <- c(174000, 27000)
  which.min((wfd_cent[, 1] - hel_pt[1])^2 + (wfd_cent[, 2] - hel_pt[2])^2)
} else {
  i <- which(str_detect(wfd_plot[[nm_h]] %||% "", regex("helford", ignore_case = TRUE)))[1]
  if (length(i) == 0 || is.na(i)) 1 else i
}

hel_geom <- st_geometry(wfd_plot)[hel_idx]

bb_corn_seed <- bbox_set_aspect(expand_bbox(st_bbox(hel_geom), f = 8.0))
land_corn_seed <- clip_to_bb(gb_land, bb_corn_seed)
land_corn_main <- largest_polygon_only(land_corn_seed)

bb_corn <- bbox_set_aspect(expand_bbox(st_bbox(land_corn_main), f = 0.08))
bb_corn <- shift_bbox(
  bb_corn,
  dx = -0.03 * as.numeric(bb_corn["xmax"] - bb_corn["xmin"]),
  dy = 0
)

xw <- as.numeric(bb_corn["xmax"] - bb_corn["xmin"])
bb_corn["xmax"] <- as.numeric(bb_corn["xmin"]) + 0.975 * xw

############################################
########## CLIP DATA ###########
############################################

rings_sw   <- clip_to_bb(rings_gb,  bb_sw)
rings_corn <- clip_to_bb(rings_gb,  bb_corn)

wfd_sw     <- clip_to_bb(wfd_plot,  bb_sw)
wfd_corn   <- clip_to_bb(wfd_plot,  bb_corn)

ws_sw      <- clip_to_bb(ws_plot,   bb_sw)
ws_corn    <- clip_to_bb(ws_plot,   bb_corn)

land_sw    <- clip_to_bb(gb_land,   bb_sw)
land_corn  <- clip_to_bb(gb_land,   bb_corn)

rings_gb   <- rings_gb   |> arrange(desc(band))
rings_sw   <- rings_sw   |> arrange(desc(band))
rings_corn <- rings_corn |> arrange(desc(band))

############################################
########## PLOTTING ###########
############################################

base_map <- function(bb) {
  ggplot() +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, fill = ocean_fill, colour = NA) +
    coord_sf(
      xlim   = c(bb["xmin"], bb["xmax"]),
      ylim   = c(bb["ymin"], bb["ymax"]),
      expand = expansion(mult = 0, add = 0),
      clip   = "on"
    )
}

draw_land <- function(p, land) p + geom_sf(data = land, fill = land_fill, colour = coast_line, linewidth = 0.35)

draw_buffers <- function(p, rings, show_legend = FALSE) {
  p + geom_sf(data = rings, aes(fill = band), colour = NA, linewidth = 0, alpha = 0.8, show.legend = show_legend)
}

draw_estuary <- function(p, wfd, show_legend = FALSE) {
  p + geom_sf(data = wfd, aes(fill = "Estuary"), colour = NA, alpha = 0.97, show.legend = show_legend)
}

draw_catchments <- function(p, ws, lw = 0.35, a = 0.65, show_legend = FALSE) {
  p + geom_sf(data = ws, aes(colour = "Catchment boundary"), fill = NA, linewidth = lw, alpha = a, show.legend = show_legend)
}

add_zoom_box <- function(p, bb, label_text) {
  box_sf <- bbox_as_sf(bb)
  dd <- data.frame(
    x   = as.numeric(bb["xmin"] + 0.02 * (bb["xmax"] - bb["xmin"])),
    y   = as.numeric(bb["ymax"] - 0.02 * (bb["ymax"] - bb["ymin"])),
    lab = label_text
  )

  p +
    geom_sf(data = box_sf, fill = zoom_fill, colour = NA, alpha = zoom_alpha, inherit.aes = FALSE) +
    geom_sf(data = box_sf, fill = NA, colour = zoom_line, linewidth = 0.55, inherit.aes = FALSE) +
    geom_label(
      data = dd, aes(x = x, y = y, label = lab),
      size = 3.1, label.size = 0.25,
      fill = "white", colour = "#1E1E1E", alpha = 0.97,
      inherit.aes = FALSE
    )
}

add_scale_north <- function(p, scale_loc = "br", north_loc = "tl",
                            scale_pad = unit(0.25, "cm"), north_pad = unit(0.45, "cm")) {
  p +
    ggspatial::annotation_scale(location = scale_loc, pad_x = scale_pad, pad_y = scale_pad,
                                text_cex = 0.7, line_width = 0.4) +
    ggspatial::annotation_north_arrow(location = north_loc, pad_x = north_pad, pad_y = north_pad,
                                      style = ggspatial::north_arrow_fancy_orienteering(text_size = 8, line_width = 0.4))
}

p_gb <- base_map(bb_gb) |>
  draw_land(gb_land) |>
  draw_buffers(rings_gb) |>
  draw_estuary(wfd_plot) |>
  draw_catchments(ws_plot, lw = 0.16, a = 0.45) |>
  add_zoom_box(bb_sw, "2") |>
  add_scale_north() +
  labs(title = "1. Great Britain") +
  theme_report_map(12) +
  theme(legend.position = "none") +
  legend_scales

p_sw <- base_map(bb_sw) |>
  draw_land(land_sw) |>
  draw_buffers(rings_sw) |>
  draw_estuary(wfd_sw) |>
  draw_catchments(ws_sw, lw = 0.18, a = 0.50) |>
  add_zoom_box(bb_corn, "3") |>
  add_scale_north() +
  labs(title = "2. South West England & South Wales") +
  theme_report_map(12) +
  theme(legend.position = "none") +
  legend_scales

p_corn <- base_map(bb_corn) |>
  draw_land(land_corn) |>
  draw_buffers(rings_corn) |>
  draw_estuary(wfd_corn) |>
  draw_catchments(ws_corn, lw = 0.35, a = 0.65) |>
  add_scale_north() +
  labs(title = "3. Cornwall") +
  theme_report_map(12) +
  theme(legend.position = "none") +
  legend_scales

############################################
########## LAYOUT AND SAVE ###########
############################################

wrap_gutter4 <- function(p, left = 0.012, right = 0.012, top = 0.012, bottom = 0.012, scale = 1) {
  cowplot::ggdraw() +
    cowplot::draw_plot(p, x = left, y = bottom, width = 1 - left - right, height = 1 - top - bottom, scale = scale)
}

p_gb_w <- wrap_gutter4(p_gb + theme(plot.margin = margin(2, 0, 2, 2)), left = 0.010, right = 0.000, top = 0.012, bottom = 0.012)
p_sw_w <- wrap_gutter4(p_sw + theme(plot.margin = margin(2, 2, 2, 0)), left = 0.000, right = 0.000, top = 0.012, bottom = 0.012)

p_corn_w <- cowplot::ggdraw() +
  cowplot::draw_plot(
    wrap_gutter4(p_corn + theme(plot.margin = margin(3, 3, 3, 3)), left = 0.012, right = 0.035, top = 0.012, bottom = 0.012),
    x = -0.10, y = 0, width = 1.20, height = 1
  )

w_gb <- 0.62 / (0.62 + 1.38)
w_sw <- 1 - w_gb
seam_overlap <- 0.11

top_row <- cowplot::ggdraw() +
  cowplot::draw_plot(p_gb_w, x = 0, y = 0, width = w_gb + seam_overlap, height = 1) +
  cowplot::draw_plot(p_sw_w, x = w_gb - seam_overlap, y = 0, width = w_sw + seam_overlap, height = 1)

left_block <- cowplot::plot_grid(top_row, p_corn_w, ncol = 1, rel_heights = c(1, 1.28))

p_leg_src <- base_map(bb_corn) |>
  draw_land(land_corn) |>
  draw_buffers(rings_corn, show_legend = TRUE) |>
  draw_estuary(wfd_corn, show_legend = TRUE) |>
  draw_catchments(ws_corn, lw = 0.35, a = 0.65, show_legend = TRUE) +
  theme_report_map(12) +
  legend_scales +
  theme(
    legend.position = "right",
    legend.box = "vertical",
    legend.box.spacing = unit(0, "pt"),
    legend.spacing.y = unit(1, "pt"),
    legend.box.background = element_rect(fill = "white", colour = "black", linewidth = 0.8),
    legend.box.margin = margin(8, 8, 8, 8),
    legend.background = element_rect(fill = "white", colour = NA),
    legend.key = element_rect(fill = "white", colour = NA)
  )

leg <- cowplot::get_legend(p_leg_src)

final <- cowplot::ggdraw() +
  cowplot::draw_plot(left_block, x = 0, y = 0, width = 1, height = 1) +
  cowplot::draw_grob(leg, x = 0.075, y = 0.21, width = 0.28, height = 0.30)

log_msg("Saving: ", out_file)
ggsave_png(filename = out_file, plot = final, width = cfg$output$width, height = cfg$output$height, dpi = cfg$output$dpi, bg = cfg$output$bg)
log_msg("Done.")
cat("Saved file:\n", out_file, "\n")
