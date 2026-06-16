# ==============================================================================
# From Trees to Seas: analysis scripts
#
# Script: 01_biodiversity_prepare_records.R
# Stage: Biodiversity workflow
#
# Purpose:
#   Prepares estuary biodiversity records and sample metadata for plankton, benthic invertebrates and fish.
#
# Main inputs:
#   Raw biodiversity records, spatial boundary layers and supporting metadata.
#
# Main outputs:
#   Taxon-specific biodiversity count, metadata and taxa lookup files.
#
# Notes:
#   Default subset mode is set to A (England), matching the main biodiversity analysis scripts.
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
  library(lubridate)
  library(readr)
  library(stringr)
})

sf_use_s2(FALSE)
terraOptions(progress = 1, memfrac = 0.9, tempdir = tempdir())

wd.main <- "C:/Users/benph/Desktop/GIS/OFL_outputs/"
wd.gis  <- "C:/Users/benph/Desktop/GIS/"

dir.create(wd.main, showWarnings = FALSE, recursive = TRUE)

#########################################
######## FUNCTIONS AND SET UP ###########
#########################################

# Subset modes:
# A = England
# B = Southwest England
# C = Fal & Helford box
subset_mode <- "A"

prefix_tag <- paste0("2_", subset_mode, "_")

assump_log <- list()
report_blocks <- list()

log_assumption <- function(section, assumption, n, denom, details = NULL) {
  pct <- NA_real_
  if (!is.null(denom) && !is.na(denom) && denom > 0 &&
      !is.null(n) && !is.na(n)) {
    pct <- 100 * n / denom
  }

  assump_log[[length(assump_log) + 1]] <<- list(
    section = section,
    assumption = assumption,
    n = if (is.null(n)) NA_integer_ else as.integer(n),
    denom = if (is.null(denom)) NA_integer_ else as.integer(denom),
    pct = pct,
    details = details
  )
  invisible(TRUE)
}

add_report_block <- function(title, lines) {
  if (is.null(lines)) lines <- character()
  report_blocks[[length(report_blocks) + 1]] <<- list(
    title = as.character(title),
    lines = as.character(lines)
  )
  invisible(TRUE)
}

schema_lines <- function(x, max_example_chars = 70) {
  if (inherits(x, "sf")) {
    df <- sf::st_drop_geometry(x)
  } else if (inherits(x, "SpatVector")) {
    df <- as.data.frame(x)
  } else if (inherits(x, "SpatRaster")) {
    df <- as.data.frame(x, xy = TRUE, cells = FALSE)
  } else {
    df <- x
  }

  if (!is.data.frame(df)) {
    return(c("Schema: (object is not a data.frame/sf/Spat*)"))
  }

  nm <- names(df)
  if (length(nm) == 0) {
    return(c("Schema: (no columns)"))
  }

  cls <- vapply(df, function(v) paste(class(v), collapse = "/"), character(1))
  na_n <- vapply(df, function(v) sum(is.na(v)), integer(1))
  n <- nrow(df)
  na_pct <- if (n > 0) round(100 * na_n / n, 2) else rep(NA_real_, length(nm))

  example_val <- vapply(df, function(v) {
    if (length(v) == 0) return("")
    idx <- which(!is.na(v))[1]
    if (is.na(idx)) return("<all NA>")
    val <- v[[idx]]
    if (inherits(val, "Date")) val <- format(val)
    s <- as.character(val)
    if (is.na(s) || !nzchar(s)) s <- "<blank>"
    if (nchar(s) > max_example_chars) s <- paste0(substr(s, 1, max_example_chars - 3), "...")
    s
  }, character(1))

  header <- sprintf("%-32s %-18s %10s %8s  %s", "Column", "Class", "NA_n", "NA_%", "Example")
  sep <- strrep("-", 90)
  rows <- vapply(seq_along(nm), function(i) {
    sprintf("%-32s %-18s %10d %7.2f%%  %s", nm[i], cls[i], na_n[i], na_pct[i], example_val[i])
  }, character(1))

  c("SCHEMA", sep, header, sep, rows)
}

geo_lines <- function(x) {
  if (!inherits(x, "sf")) return(character())
  gt <- tryCatch(as.character(unique(sf::st_geometry_type(x))), error = function(e) character())
  crs <- tryCatch(sf::st_crs(x), error = function(e) NULL)
  epsg <- if (!is.null(crs) && !is.na(crs$epsg)) as.character(crs$epsg) else "NA"
  crsname <- if (!is.null(crs) && !is.na(crs$input)) as.character(crs$input) else "NA"
  bb <- tryCatch(sf::st_bbox(x), error = function(e) NULL)
  bb_txt <- if (!is.null(bb)) {
    paste0("xmin=", bb[["xmin"]], ", xmax=", bb[["xmax"]], ", ymin=", bb[["ymin"]], ", ymax=", bb[["ymax"]])
  } else {
    "NA"
  }
  c(
    "GEOMETRY",
    strrep("-", 90),
    paste0("Geometry type(s): ", paste(gt, collapse = ", ")),
    paste0("CRS EPSG: ", epsg),
    paste0("CRS input: ", crsname),
    paste0("BBox: ", bb_txt)
  )
}

str_lines <- function(x) {
  capture.output(utils::str(x, give.attr = FALSE))
}

record_dataset <- function(label, x) {
  dims <- c()
  if (inherits(x, "sf")) {
    dims <- c(dims, paste0("Rows: ", nrow(x), " | Columns (non-geometry): ", ncol(sf::st_drop_geometry(x))))
  } else if (is.data.frame(x)) {
    dims <- c(dims, paste0("Rows: ", nrow(x), " | Columns: ", ncol(x)))
  } else if (inherits(x, "SpatVector")) {
    dims <- c(dims, paste0("Rows: ", nrow(x), " | Columns: ", ncol(x)))
  } else if (inherits(x, "SpatRaster")) {
    dims <- c(dims, paste0("Layers: ", terra::nlyr(x), " | nrow: ", terra::nrow(x), " | ncol: ", terra::ncol(x)))
  } else {
    dims <- c(dims, "Dimensions: NA")
  }

  lines <- c()
  lines <- c(lines, dims, "")
  lines <- c(lines, schema_lines(x), "")
  gl <- geo_lines(x)
  if (length(gl) > 0) lines <- c(lines, gl, "")
  lines <- c(lines, "STR()", strrep("-", 90), str_lines(x))

  add_report_block(label, lines)
  invisible(TRUE)
}

format_log <- function(log_list, meta_lines = character(), blocks = list()) {
  lines <- c()
  lines <- c(lines, "ASSUMPTION SUMMARY", strrep("=", 60), "")
  if (length(meta_lines) > 0) {
    lines <- c(lines, meta_lines, "")
  }
  if (length(log_list) == 0) {
    lines <- c(lines, "No assumptions were logged.", "")
  } else {
    sections <- unique(vapply(log_list, `[[`, character(1), "section"))
    for (sec in sections) {
      lines <- c(lines, paste0("[", sec, "]"), strrep("-", 60))
      items <- log_list[vapply(log_list, function(x) x$section == sec, logical(1))]

      for (it in items) {
        pct_txt <- if (is.na(it$pct)) "NA" else sprintf("%.1f%%", it$pct)
        lines <- c(lines, sprintf("* %s", it$assumption))
        if (!is.na(it$n) && !is.na(it$denom)) {
          lines <- c(lines, sprintf("  - Cases: %d / %d (%s)", it$n, it$denom, pct_txt))
        } else if (!is.na(it$n) && is.na(it$denom)) {
          lines <- c(lines, sprintf("  - Cases: %d", it$n))
        } else {
          lines <- c(lines, "  - Cases: NA")
        }
        if (!is.null(it$details) && nzchar(it$details)) {
          lines <- c(lines, sprintf("  - Details: %s", it$details))
        }
      }
      lines <- c(lines, "")
    }
  }

  lines <- c(lines, "", "DATASET STRUCTURE", strrep("=", 60), "")
  if (length(blocks) == 0) {
    lines <- c(lines, "No dataset structure blocks were recorded.", "")
  } else {
    for (b in blocks) {
      lines <- c(lines, paste0("[", b$title, "]"), strrep("-", 60))
      lines <- c(lines, b$lines, "")
    }
  }

  paste(lines, collapse = "\n")
}

get_script_path <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) == 1) return(normalizePath(sub("^--file=", "", file_arg)))

  if (requireNamespace("rstudioapi", quietly = TRUE) &&
      rstudioapi::isAvailable()) {
    p <- rstudioapi::getSourceEditorContext()$path
    if (!is.null(p) && nzchar(p)) return(normalizePath(p))
  }

  NA
}

write_assumption_report <- function(out_dir, subset_mode) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  script_path <- get_script_path()
  base <- if (!is.na(script_path)) tools::file_path_sans_ext(basename(script_path)) else "script"
  out_file <- file.path(out_dir, paste0(base, "_report_", subset_mode, ".txt"))
  meta <- c(
    paste0("Script: ", ifelse(is.na(script_path), "Unknown (not saved or not detectable)", script_path)),
    paste0("Subset mode: ", subset_mode),
    paste0("Run time: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    paste0("Output directory: ", wd.main)
  )
  txt <- format_log(assump_log, meta_lines = meta, blocks = report_blocks)
  writeLines(txt, out_file, useBytes = TRUE)
  invisible(out_file)
}

assump_out_dir <- file.path(wd.main, "reports")

write_st_with_prefix <- function(obj, filename, ...) {
  st_write(obj, file.path(wd.main, paste0(prefix_tag, filename)), ...)
}

write_csv_with_prefix <- function(obj, filename, ...) {
  if (inherits(obj, "sf")) obj <- sf::st_drop_geometry(obj)
  readr::write_csv(obj, file.path(wd.main, paste0(prefix_tag, filename)), ...)
}

to_bng27700 <- function(x) {
  if (inherits(x, "sf")) {
    if (is.na(st_crs(x))) x <- st_set_crs(x, 27700)
    if (!is.na(st_crs(x)$epsg) && st_crs(x)$epsg != 27700) x <- st_transform(x, 27700)
    if (is.na(st_crs(x)$epsg)) x <- st_transform(x, 27700)
  } else if (inherits(x, c("SpatVector", "SpatRaster"))) {
    if (is.na(crs(x))) crs(x) <- "EPSG:27700"
    if (terra::is.lonlat(x)) x <- project(x, "EPSG:27700")
  }
  x
}

clip_points <- function(pts, studyarea, studyarea_buf1km, shore_buf1km, label = "dataset") {
  pts_n0 <- as.integer(nrow(pts))

  pts_region <- pts |>
    st_filter(studyarea_buf1km, .predicate = st_within)

  removed_offshore <- as.integer(pts_n0 - nrow(pts_region))

  inside_shore <- lengths(st_within(pts_region, shore_buf1km)) > 0
  pts_keep <- pts_region[inside_shore, ]
  pts_removed <- pts_region[!inside_shore, ]

  removed_inland <- as.integer(nrow(pts_removed))
  remaining_after_region <- as.integer(nrow(pts_region))

  pct_offshore <- if (pts_n0 > 0) 100 * removed_offshore / pts_n0 else 0
  pct_inland   <- if (remaining_after_region > 0) 100 * removed_inland / remaining_after_region else 0

  message(sprintf(
    "%s: %d points (%.1f%%) excluded for being >1 km seaward of the mean high water line.",
    label, removed_offshore, pct_offshore
  ))

  message(sprintf(
    "A further %d points (%.1f%% of remaining) excluded for being >1 km landward of the mean high water line.",
    removed_inland, pct_inland
  ))

  log_assumption(
    label,
    "Shore band filter (clip_points): excluded points >1 km seaward of the mean high water line.",
    n = removed_offshore,
    denom = pts_n0
  )
  log_assumption(
    label,
    "Shore band filter (clip_points): excluded points >1 km landward of the mean high water line (after offshore exclusion).",
    n = removed_inland,
    denom = remaining_after_region
  )
  log_assumption(
    label,
    "Shore band filter (clip_points): retained points after both exclusions.",
    n = as.integer(nrow(pts_keep)),
    denom = pts_n0
  )

  pts_keep
}

region_shp <- file.path(wd.gis, "Ordnance Survey/boundaryline/english_region_region.shp")

regions_sf <- NULL
regions_cent <- NULL

if (file.exists(region_shp)) {
  regions_sf <- st_read(region_shp, quiet = TRUE) |>
    to_bng27700() |>
    dplyr::select(NAME) |>
    st_make_valid()

  regions_cent <- regions_sf |>
    st_centroid(of_largest_polygon = TRUE) |>
    st_as_sf()
}

add_region_field <- function(pts_sf, regions_sf, regions_cent, buffer_m = 20000) {
  if (!inherits(pts_sf, "sf")) return(pts_sf)
  if (is.null(regions_sf) || is.null(regions_cent)) return(pts_sf)

  pts_sf <- to_bng27700(pts_sf)

  bb <- st_bbox(pts_sf)
  bb_buf <- bb
  bb_buf["xmin"] <- bb["xmin"] - buffer_m
  bb_buf["xmax"] <- bb["xmax"] + buffer_m
  bb_buf["ymin"] <- bb["ymin"] - buffer_m
  bb_buf["ymax"] <- bb["ymax"] + buffer_m
  bb_sfc <- st_as_sfc(bb_buf, crs = st_crs(pts_sf))

  regs <- tryCatch(st_intersection(regions_sf, bb_sfc), error = function(e) st_crop(regions_sf, bb_buf))
  regs <- regs[!st_is_empty(regs), , drop = FALSE]
  if (nrow(regs) == 0) regs <- regions_sf

  regs_cent <- tryCatch(st_intersection(regions_cent, bb_sfc), error = function(e) st_crop(regions_cent, bb_buf))
  regs_cent <- regs_cent[!st_is_empty(regs_cent), , drop = FALSE]
  if (nrow(regs_cent) == 0) regs_cent <- regions_cent

  joined <- st_join(pts_sf, regs, join = st_intersects, left = TRUE)

  reg_raw <- joined$NAME
  miss <- is.na(reg_raw)
  if (any(miss)) {
    nn <- st_nearest_feature(pts_sf[miss, ], regs_cent)
    reg_raw[miss] <- as.character(regs_cent$NAME[nn])
  }

  nm <- stringr::str_remove(as.character(reg_raw), "\\s*English Region\\s*$")
  nm <- stringr::str_squish(nm)

  pts_sf$REGION <- nm
  pts_sf
}

plot_points <- function(area, pts, title) {
  has_wb <- "WATERBODY_TYPE" %in% names(pts)

  p <- ggplot() +
    geom_sf(data = area, fill = "grey95", colour = "grey40") +
    labs(title = title, x = "Easting", y = "Northing") +
    theme_minimal() +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      panel.grid = element_blank()
    )

  if (has_wb) {
    p <- p +
      geom_sf(
        data = pts,
        aes(colour = WATERBODY_TYPE),
        size = 0.9,
        alpha = 0.7
      ) +
      scale_colour_manual(
        values = c(
          "COASTAL WATER" = "#1f78b4",
          "ESTUARY"       = "#33a02c"
        ),
        na.value = "grey60"
      ) +
      labs(colour = "Waterbody type")
  } else {
    p <- p +
      geom_sf(
        data = pts,
        colour = "#1f78b4",
        size = 0.9,
        alpha = 0.7
      )
  }

  p
}

download_if_missing <- function(url, dest) {
  if (!file.exists(dest)) {
    dir.create(dirname(dest), showWarnings = FALSE, recursive = TRUE)
    utils::download.file(url, destfile = dest, mode = "wb", quiet = TRUE)
  }
  invisible(dest)
}

parse_ea_date <- function(x) {
  lubridate::as_date(lubridate::parse_date_time(
    x,
    orders = c("Y-m-d","d/m/Y","m/d/Y","d-m-Y",
               "y-m-d","d/m/y","m/d/y","d-m-y"),
    tz = "UTC",
    quiet = TRUE
  ))
}

unzip_if_missing <- function(zipfile, out_dir, needed_files = NULL) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  if (is.null(needed_files)) {
    utils::unzip(zipfile, exdir = out_dir)
    return(invisible(TRUE))
  }
  missing <- needed_files[!file.exists(file.path(out_dir, needed_files))]
  if (length(missing) == 0) return(invisible(TRUE))
  utils::unzip(zipfile, exdir = out_dir)
  invisible(TRUE)
}

drop_constant_cols <- function(x, label = "dataset") {
  is_sf <- inherits(x, "sf")
  df <- x
  d0 <- if (is_sf) sf::st_drop_geometry(df) else df

  nm <- names(d0)

  info <- lapply(nm, function(col) {
    v <- d0[[col]]
    u <- unique(v)
    if (length(u) == 1) {
      val <- u[[1]]
      val_txt <- if (is.na(val)) "NA" else as.character(val)
      return(list(col = col, val = val_txt))
    }
    NULL
  })

  info <- info[!vapply(info, is.null, logical(1))]
  if (length(info) == 0) return(df)

  drop_cols <- vapply(info, `[[`, character(1), "col")
  drop_vals <- vapply(info, `[[`, character(1), "val")

  keep_idx <- drop_cols != "REGION"
  drop_cols <- drop_cols[keep_idx]
  drop_vals <- drop_vals[keep_idx]

  if (length(drop_cols) == 0) return(df)

  msg <- paste0(
    label, ": The following columns were removed as they all contained the same value:\n  ",
    paste0(drop_cols, " [", drop_vals, "]", collapse = "\n  ")
  )
  message(msg)

  log_assumption(
    label,
    "Constant columns removed (drop_constant_cols): columns with a single unique value were removed from the dataset.",
    n = length(drop_cols),
    denom = length(nm),
    details = paste0(paste0(drop_cols, " [", drop_vals, "]", collapse = "; "))
  )

  df |> dplyr::select(-dplyr::any_of(drop_cols))
}

make_taxon_lookup <- function(taxon_csv, out_rds) {
  if (file.exists(out_rds)) return(readRDS(out_rds))

  tax <- readr::read_csv(
    taxon_csv,
    show_col_types = FALSE,
    progress = FALSE,
    col_types = readr::cols(.default = readr::col_character())
  )

  lookup <- tax |>
    mutate(
      TAXON_LIST_ITEM_KEY = as.character(TAXON_LIST_ITEM_KEY),
      TAXON_NAME = as.character(TAXON_NAME)
    ) |>
    filter(!is.na(TAXON_LIST_ITEM_KEY), TAXON_LIST_ITEM_KEY != "") |>
    distinct(TAXON_LIST_ITEM_KEY, .keep_all = TRUE)

  saveRDS(lookup, out_rds)
  lookup
}

reclass_waterbody_type_manual <- function(pts_sf, label, wfd_poly, studyarea_poly, compare_old = TRUE) {
  if (!inherits(pts_sf, "sf")) return(pts_sf)
  denom <- as.integer(nrow(pts_sf))
  if (denom == 0L) {
    log_assumption(label, "Manual WATERBODY_TYPE QA: no rows.", n = 0L, denom = 0L)
    return(pts_sf)
  }

  in_wfd   <- lengths(st_within(pts_sf, wfd_poly)) > 0
  in_study <- lengths(st_within(pts_sf, studyarea_poly)) > 0
  new <- ifelse(in_wfd | in_study, "ESTUARY", "COASTAL WATER")

  log_assumption(
    label,
    "Manual WATERBODY_TYPE QA: total records classified using rule (ESTUARY if within 1_wfd.gpkg OR within studyarea; else COASTAL WATER).",
    n = denom, denom = denom
  )

  if (compare_old && ("WATERBODY_TYPE" %in% names(pts_sf))) {
    old <- as.character(pts_sf$WATERBODY_TYPE)
    n_changed <- as.integer(sum(is.na(old) | (old != new), na.rm = TRUE))
    log_assumption(
      label,
      "Manual WATERBODY_TYPE QA: reclassified (old NA or different) after applying rule.",
      n = n_changed, denom = denom
    )
  }

  pts_sf$WATERBODY_TYPE <- new
  pts_sf
}

##################################
########### STUDY AREA ###########
##################################

studyarea_file      <- file.path(
  wd.gis,
  "Office for National Statistics",
  "Local_Planning_Authorities_April_2022_UK_BFC_v2_8692974790853135041.gpkg"
)
studyarea_buf_file  <- file.path(wd.main, paste0(prefix_tag, "studyarea_buf1km.gpkg"))
shore_buf_file  <- file.path(wd.main, paste0(prefix_tag, "studyarea_shorebuf1km.gpkg"))

studyarea_simple <- NULL

if (file.exists(file.path(wd.main, paste0(prefix_tag, "studyarea.gpkg")))) {

  studyarea <- st_read(file.path(wd.main, paste0(prefix_tag, "studyarea.gpkg")), quiet = TRUE)

} else {

  regions <- st_read(
    file.path(wd.gis, "Ordnance Survey/boundaryline/historic_european_region_region.shp"),
    quiet = TRUE
  ) |>
    to_bng27700() |>
    dplyr::select(NAME)

  if (subset_mode == "A") {
    region <- regions |>
      dplyr::filter(!NAME %in% c("Scotland Euro Region", "Wales Euro Region"))
  } else if (subset_mode == "B") {
    region <- regions |>
      dplyr::filter(NAME == "South West Euro Region")
  } else if (subset_mode == "C") {
    region <- regions |>
      dplyr::filter(NAME == "South West Euro Region") |>
      st_intersection(
        st_as_sfc(
          st_bbox(
            c(xmin = 165000, xmax = 195000, ymin = 20000, ymax = 50000),
            crs = st_crs(regions)
          )
        )
      )
  }

  region <- st_as_sf(st_union(region)) |> st_make_valid()

  reg_bb <- st_bbox(region)
  reg_sfc <- st_as_sfc(reg_bb, crs = st_crs(region))

  lpas <- st_read(studyarea_file, quiet = TRUE) |>
    to_bng27700()

  lpas <- st_as_sf(st_geometry(lpas)) |>
    st_crop(reg_bb) |>
    st_filter(reg_sfc, .predicate = st_intersects)

  studyarea_sfc <- tryCatch({
    st_union(st_intersection(lpas, region))
  }, error = function(e) {
    st_union(st_intersection(st_make_valid(lpas), st_make_valid(region)))
  })

  studyarea <- st_as_sf(studyarea_sfc) |>
    st_make_valid() |>
    st_collection_extract("POLYGON")

  studyarea <- studyarea[!st_is_empty(st_geometry(studyarea)), , drop = FALSE]
  studyarea <- st_union(studyarea) |> st_as_sf() |> st_make_valid()

  write_st_with_prefix(studyarea, "studyarea.gpkg", delete_layer = TRUE, quiet = TRUE)

  rm(region, regions, lpas, reg_bb, reg_sfc, studyarea_sfc)
  gc()
}

if (file.exists(studyarea_buf_file)) {

  studyarea_buf1km <- st_read(studyarea_buf_file, quiet = TRUE)

} else {

  if (is.null(studyarea_simple)) studyarea_simple <- st_simplify(studyarea, dTolerance = 5)
  studyarea_buf1km <- st_buffer(studyarea_simple, 1000, nQuadSegs = 8)
  if (any(!st_is_valid(studyarea_buf1km))) studyarea_buf1km <- st_make_valid(studyarea_buf1km)

  st_write(studyarea_buf1km, studyarea_buf_file, delete_dsn = TRUE, quiet = TRUE)

  gc()
}

if (file.exists(shore_buf_file)) {

  shore_buf1km <- st_read(shore_buf_file, quiet = TRUE)

} else {

  if (is.null(studyarea_simple)) studyarea_simple <- st_simplify(studyarea, dTolerance = 5)
  buf_out <- st_buffer(studyarea_simple, 1000, nQuadSegs = 8)
  buf_in  <- st_buffer(studyarea_simple, -1000, nQuadSegs = 8)

  shore_buf1km <- st_difference(buf_out, buf_in)
  if (any(!st_is_valid(shore_buf1km))) shore_buf1km <- st_make_valid(shore_buf1km)

  st_write(shore_buf1km, shore_buf_file, delete_dsn = TRUE, quiet = TRUE)

  rm(buf_out, buf_in)
  gc()
}

ggplot() +
  geom_sf(data = studyarea, fill = "lightgreen", colour = "darkgreen", linewidth = 0.4) +
  geom_sf(data = studyarea_buf1km, fill = "dodgerblue", alpha = 0.15, colour = NA) +
  geom_sf(data = shore_buf1km, fill = "red", alpha = 0.35, colour = NA) +
  theme_minimal() +
  ggtitle("Study Area with 1 km Buffer and ±1 km Shore Band") +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    panel.grid = element_blank()
  )

bb1 <- st_bbox(studyarea_buf1km)

wfd_file <- file.path(wd.main, "1_wfd.gpkg")
wfd_poly <- st_read(wfd_file, quiet = TRUE) |>
  to_bng27700() |>
  st_make_valid() |>
  st_union() |>
  st_as_sf() |>
  st_make_valid()

rm(studyarea_simple)
gc()

###################################
##### OCEAN BIODIVERSITY DATA #####
###################################

ea_dir <- file.path(wd.gis, "EA Ecology Fish")
dir.create(ea_dir, showWarnings = FALSE, recursive = TRUE)

phyt_zip  <- file.path(ea_dir, "PHYT_OPEN_DATA_TAXA.zip")
bent_zip  <- file.path(ea_dir, "TC_BENT_OPEN_DATA_TAXA.zip")
fish_zip  <- file.path(ea_dir, "TRAC_Fish_Counts.zip")
fish_sites_zip  <- file.path(ea_dir, "TRAC_Fish_Sites.zip")
tax_zip   <- file.path(ea_dir, "OPEN_DATA_TAXON_INFO.zip")

phyt_url <- "https://environment.data.gov.uk/ecology/explorer/downloads/PHYT_OPEN_DATA_TAXA.zip"
bent_url <- "https://environment.data.gov.uk/ecology/explorer/downloads/TC_BENT_OPEN_DATA_TAXA.zip"
fish_url <- "https://environment.data.gov.uk/ecology/explorer/downloads/TRAC_Fish_Counts.zip"
fish_sites_url <- "https://environment.data.gov.uk/ecology/explorer/downloads/TRAC_Fish_Sites.zip"
tax_url  <- "https://environment.data.gov.uk/ecology/explorer/downloads/OPEN_DATA_TAXON_INFO.zip"

need_phyt  <- !file.exists(file.path(ea_dir, "PHYT_OPEN_DATA_TAXA.csv"))
need_bent  <- !file.exists(file.path(ea_dir, "TC_BENT_OPEN_DATA_TAXA.csv"))
need_fish  <- !file.exists(file.path(ea_dir, "TRAC_Fish_Counts.csv"))
need_sites <- !file.exists(file.path(ea_dir, "TRAC_Fish_Sites.csv"))
need_tax   <- !file.exists(file.path(ea_dir, "OPEN_DATA_TAXON_INFO.csv"))

if (need_phyt)  download_if_missing(phyt_url, phyt_zip)
if (need_bent)  download_if_missing(bent_url, bent_zip)
if (need_fish)  download_if_missing(fish_url, fish_zip)
if (need_sites) download_if_missing(fish_sites_url, fish_sites_zip)
if (need_tax)   download_if_missing(tax_url,  tax_zip)

if (need_phyt)  unzip_if_missing(phyt_zip, ea_dir, needed_files = c("PHYT_OPEN_DATA_TAXA.csv"))
if (need_bent)  unzip_if_missing(bent_zip, ea_dir, needed_files = c("TC_BENT_OPEN_DATA_TAXA.csv"))
if (need_fish)  unzip_if_missing(fish_zip, ea_dir, needed_files = c("TRAC_Fish_Counts.csv"))
if (need_sites) unzip_if_missing(fish_sites_zip, ea_dir, needed_files = c("TRAC_Fish_Sites.csv"))
if (need_tax)   unzip_if_missing(tax_zip,  ea_dir, needed_files = c("OPEN_DATA_TAXON_INFO.csv"))

zips <- c(phyt_zip, bent_zip, fish_zip, fish_sites_zip, tax_zip)
ok_to_delete <- c(
  file.exists(file.path(ea_dir, "PHYT_OPEN_DATA_TAXA.csv")),
  file.exists(file.path(ea_dir, "TC_BENT_OPEN_DATA_TAXA.csv")),
  file.exists(file.path(ea_dir, "TRAC_Fish_Counts.csv")),
  file.exists(file.path(ea_dir, "TRAC_Fish_Sites.csv")),
  file.exists(file.path(ea_dir, "OPEN_DATA_TAXON_INFO.csv"))
)

file.remove(zips[ok_to_delete])

fish_csv  <- file.path(ea_dir, "TRAC_Fish_Counts.csv")

taxon_csv <- file.path(ea_dir, "OPEN_DATA_TAXON_INFO.csv")
taxon_rds <- file.path(ea_dir, "OPEN_DATA_TAXON_INFO_lookup.rds")
taxon_lookup <- make_taxon_lookup(taxon_csv, taxon_rds)


#### PHTYOPLANKTON ####

cols_to_remove <- c(
  "AGENCY_AREA","REPORTING_AREA","SEA_AREA","SITE_VERSION","SITE_NGR_PREFIX",
  "SITE_EASTING","SITE_NORTHING","SAMPLE_NGR_10_FIG","WIMS_SITE_ID",
  "WFD_WATERBODY_ID","SAMPLE_VERSION","SAMPLE_NGR_PREFIX","SAMPLE_EASTING",
  "SAMPLE_NORTHING","SITE_NGR_10_FIG", "IS_THIRD_PARTY_DATA",
  "SITE_FULL_EASTING","SITE_FULL_NORTHING",
  "SAMPLE_FULL_EASTING","SAMPLE_FULL_NORTHING",
  "WATERBODY_TYPE_DESCRIPTION",
  "SAMPLE_METHOD","SAMPLE_METHOD_DESCRIPTION",
  "ANALYSIS_METHOD_DESCRIPTION","ANALYSIS_TYPE_DESCRIPTION",
  "ANALYSIS_COUNT_STRATEGY_CODE","ANALYSIS_COUNT_STRATEGY_DESC"
)

taxa_cols_to_remove <- c(
  "PREFERRED_NAME_TVK","NBN_RECOMMENDED_TVK","PARENT_TLIK","AUTHORITY",
  "SORT_CODE", "PREFERRED_TAXON_NAME","TAXON_NAME_CURRENT"
)

plankton_raw <- readr::read_csv(
  file.path(ea_dir, "PHYT_OPEN_DATA_TAXA.csv"),
  show_col_types = FALSE,
  progress = FALSE,
  col_types = readr::cols(.default = readr::col_character())
)

record_dataset("Plankton (raw EA CSV)", plankton_raw)

plankton <- plankton_raw |>
  mutate(
    EASTING  = readr::parse_number(coalesce(SAMPLE_FULL_EASTING,  SITE_FULL_EASTING)),
    NORTHING = readr::parse_number(coalesce(SAMPLE_FULL_NORTHING, SITE_FULL_NORTHING))
  )

log_assumption(
  "Plankton",
  "Coordinates: if sample coordinates were missing, site coordinates were used instead (EASTING/NORTHING).",
  n = sum((is.na(plankton_raw$SAMPLE_FULL_EASTING) & !is.na(plankton_raw$SITE_FULL_EASTING)) |
            (is.na(plankton_raw$SAMPLE_FULL_NORTHING) & !is.na(plankton_raw$SITE_FULL_NORTHING)), na.rm = TRUE),
  denom = nrow(plankton_raw)
)

na_xy_plankton <- sum(is.na(plankton$EASTING) | is.na(plankton$NORTHING))
out_xy_plankton <- sum(!is.na(plankton$EASTING) & !is.na(plankton$NORTHING) &
                         (plankton$EASTING < bb1["xmin"] | plankton$EASTING > bb1["xmax"] |
                            plankton$NORTHING < bb1["ymin"] | plankton$NORTHING > bb1["ymax"]))
log_assumption(
  "Plankton",
  "Bounding box filter: excluded records with missing coordinates (EASTING/NORTHING).",
  n = na_xy_plankton,
  denom = nrow(plankton)
)
log_assumption(
  "Plankton",
  "Bounding box filter: excluded records outside the study area bounding box (pre-clip).",
  n = out_xy_plankton,
  denom = nrow(plankton)
)

plankton <- plankton |>
  filter(
    !is.na(EASTING), !is.na(NORTHING),
    EASTING  >= bb1["xmin"], EASTING  <= bb1["xmax"],
    NORTHING >= bb1["ymin"], NORTHING <= bb1["ymax"]
  ) |>
  st_as_sf(coords = c("EASTING","NORTHING"), crs = 27700, remove = FALSE)

plankton <- clip_points(plankton, studyarea, studyarea_buf1km, shore_buf1km, label = "Plankton")
plankton <- add_region_field(plankton, regions_sf, regions_cent)

plankton <- plankton |>
  select(-any_of(c("ANALYSIS_TYPE", "ANALYSIS_METHOD"))) |>
  rename(
    DATE = SAMPLE_DATE,
    METHOD = SAMPLE_METHOD_DESCRIPTION,
    ANALYSIS_METHOD = ANALYSIS_METHOD_DESCRIPTION,
    ANALYSIS_TYPE = ANALYSIS_TYPE_DESCRIPTION,
    ANALYSIS_COUNT_STRATEGY = ANALYSIS_COUNT_STRATEGY_DESC,
  ) |>
  mutate(
    METHOD = str_remove(METHOD, "^MARINE:\\s*"),
    METHOD = if_else(str_detect(METHOD, "^OTHER:"), "OTHER", METHOD),
    METHOD = if_else(str_detect(METHOD, "^3-MIN POND NET"), "3-MIN POND NET", METHOD),
    DATE = parse_ea_date(DATE),
    YEAR = lubridate::year(DATE),
    MONTH = month(DATE),
    WATERBODY_TYPE = dplyr::recode(
      WATERBODY_TYPE,
      "WBCW" = "COASTAL WATER",
      "WBES" = "ESTUARY",
      .default = WATERBODY_TYPE
    ),
    TAXON_LIST_ITEM_KEY = as.character(TAXON_LIST_ITEM_KEY),
    COUNT = as.integer(round(coalesce(
      readr::parse_number(CELLS_LITRE),
      readr::parse_number(COLS_LITRE)
    ), 0)),
    COUNT_TYPE = case_when(
      !is.na(CELLS_LITRE) & readr::parse_number(CELLS_LITRE) > 0 ~ "cells",
      !is.na(COLS_LITRE)  & readr::parse_number(COLS_LITRE)  > 0 ~ "cols",
      TRUE ~ NA_character_
    )
  )

plankton <- reclass_waterbody_type_manual(plankton, "Plankton", wfd_poly, studyarea, compare_old = TRUE)

log_assumption(
  "Plankton",
  "Date parsing: SAMPLE_DATE was parsed into DATE; unparseable dates become NA.",
  n = sum(is.na(plankton$DATE)),
  denom = nrow(plankton)
)

log_assumption(
  "Plankton",
  "Waterbody type recode: WBCW→COASTAL WATER and WBES→ESTUARY; all other values left unchanged.",
  n = sum(plankton_raw$WATERBODY_TYPE %in% c("WBCW", "WBES"), na.rm = TRUE),
  denom = nrow(plankton_raw)
)

log_assumption(
  "Plankton",
  "COUNT: where CELLS_LITRE was missing, COLS_LITRE was used instead (then rounded to an integer).",
  n = sum(is.na(plankton_raw$CELLS_LITRE) & !is.na(plankton_raw$COLS_LITRE), na.rm = TRUE),
  denom = nrow(plankton_raw)
)

n_before_count_impute <- nrow(plankton)
eligible_missing_plankton <- is.na(plankton$COUNT) & !is.na(plankton$TAXON_LIST_ITEM_KEY) & plankton$TAXON_LIST_ITEM_KEY != ""

plankton_medians <- plankton |>
  st_drop_geometry() |>
  group_by(TAXON_LIST_ITEM_KEY) |>
  summarise(
    MEDIAN_COUNT = if_else(all(is.na(COUNT)), NA_real_, as.numeric(median(COUNT, na.rm = TRUE))),
    .groups = "drop"
  )

plankton <- plankton |>
  left_join(plankton_medians, by = "TAXON_LIST_ITEM_KEY") |>
  mutate(
    COUNT = if_else(
      eligible_missing_plankton,
      as.integer(if_else(!is.na(MEDIAN_COUNT), round(MEDIAN_COUNT), 1)),
      COUNT
    )
  )

n_imputed_median_plankton <- sum(eligible_missing_plankton & !is.na(plankton$MEDIAN_COUNT), na.rm = TRUE)
n_imputed_one_plankton <- sum(eligible_missing_plankton & is.na(plankton$MEDIAN_COUNT), na.rm = TRUE)

log_assumption(
  "Plankton",
  "COUNT: if a taxon was listed but COUNT was missing, COUNT was set to the taxon median; if no median, COUNT was set to 1.",
  n = as.integer(n_imputed_median_plankton + n_imputed_one_plankton),
  denom = as.integer(n_before_count_impute),
  details = paste0("Median used: ", n_imputed_median_plankton, "; Fallback 1 used: ", n_imputed_one_plankton, ".")
)

plankton <- plankton |>
  select(-MEDIAN_COUNT)

plankton <- plankton |>
  filter(!is.na(COUNT)) |>
  left_join(taxon_lookup, by = "TAXON_LIST_ITEM_KEY")

n_before_group_excl <- nrow(plankton)
plankton <- plankton |>
  filter(
    !str_detect(coalesce(TAXON_GROUP_NAME, ""), regex("fish", ignore_case = TRUE)) &
      !str_detect(coalesce(TAXON_GROUP_NAME, ""), regex("protozoan", ignore_case = TRUE)) &
      !str_detect(coalesce(TAXON_GROUP_NAME, ""), regex("fung", ignore_case = TRUE)) &
      !str_detect(coalesce(TAXON_GROUP_NAME, ""), regex("springtail|collembola", ignore_case = TRUE)) &
      !str_detect(coalesce(TAXON_GROUP_NAME, ""), regex("unassigned|undetermined", ignore_case = TRUE))
  ) |>
  mutate(
    TAXON_NAME = coalesce(TAXON_NAME, TAXON_LIST_ITEM_KEY)
  ) |>
  select(-any_of(c(cols_to_remove, "CELLS_LITRE", "COLS_LITRE")))

log_assumption(
  "Plankton",
  "Taxonomic exclusions: records were excluded based on TAXON_GROUP_NAME matching fish/protozoan/fungi/springtail/unassigned/undetermined.",
  n = as.integer(n_before_group_excl - nrow(plankton)),
  denom = as.integer(n_before_group_excl)
)

log_assumption(
  "Plankton",
  "Taxon name fallback: where TAXON_NAME was missing, TAXON_LIST_ITEM_KEY was used as the identifier.",
  n = sum(is.na(plankton$TAXON_NAME), na.rm = TRUE),
  denom = nrow(plankton)
)

plankton <- drop_constant_cols(plankton, label = "Plankton")

plot_points(studyarea, plankton, "Plankton sample locations")

const_cols <- plankton |>
  st_drop_geometry() |>
  group_by(SAMPLE_ID) |>
  summarise(across(everything(), ~ n_distinct(.x, na.rm = TRUE)), .groups = "drop") |>
  summarise(across(everything(), ~ all(.x <= 1))) |>
  pivot_longer(everything(), names_to = "col", values_to = "keep") |>
  filter(keep) |> pull(col)

const_cols <- setdiff(const_cols, c(
  "SAMPLE_ID","COUNT","COUNT_TYPE","TAXON_NAME"
))

plankton_meta <- plankton |>
  group_by(SAMPLE_ID) |>
  summarise(
    COUNT = sum(COUNT, na.rm = TRUE),
    SPP_RICH = if_else(COUNT == 0, 0L, n()),
    COUNT_TYPE = if_else(
      COUNT == 0,
      "cells",
      first(na.omit(COUNT_TYPE))
    ),
    across(all_of(const_cols), first),
    .groups = "drop"
  ) |>
  st_as_sf()

plankton_meta <- plankton_meta %>%
  mutate(
    E50 = round(EASTING / 50),
    N50 = round(NORTHING / 50)
  ) %>%
  group_by(DATE, METHOD, E50, N50) %>%
  mutate(
    SURVEY_ID = sprintf("P%06d", cur_group_id()),
    REPLICATE_N = n(),
    REPLICATE_INDEX = row_number()
  ) %>%
  ungroup() %>%
  select(-E50, -N50)

log_assumption(
  "Plankton",
  "Sample metadata: if total COUNT for a sample was 0, COUNT_TYPE was set to 'cells'.",
  n = sum(plankton_meta$COUNT == 0, na.rm = TRUE),
  denom = nrow(plankton_meta)
)

plankton_taxa_keys_present <- plankton |>
  st_drop_geometry() |>
  distinct(TAXON_LIST_ITEM_KEY) |>
  filter(!is.na(TAXON_LIST_ITEM_KEY), TAXON_LIST_ITEM_KEY != "") |>
  pull(TAXON_LIST_ITEM_KEY)

plankton_meta_taxa <- taxon_lookup |>
  filter(TAXON_LIST_ITEM_KEY %in% plankton_taxa_keys_present) |>
  distinct(TAXON_LIST_ITEM_KEY, .keep_all = TRUE) |>
  select(-any_of(taxa_cols_to_remove))

plankton <- plankton |>
  st_drop_geometry() |>
  select(SAMPLE_ID, TAXON_NAME, COUNT)

record_dataset("Plankton (final community CSV object)", plankton)
record_dataset("Plankton (final sample metadata GPKG object)", plankton_meta)
record_dataset("Plankton (final taxon metadata CSV object)", plankton_meta_taxa)

write_csv_with_prefix(plankton, "bdiv_plankton.csv")
write_st_with_prefix(plankton_meta, "bdiv_plankton_meta.gpkg", delete_dsn = TRUE)
write_csv_with_prefix(plankton_meta_taxa, "bdiv_plankton_meta_taxa.csv")

rm(const_cols, plankton, plankton_meta, plankton_meta_taxa, plankton_raw, plankton_medians, eligible_missing_plankton)
gc()


#### BENTHIC INVERTEBRATES ####

inverts_raw <- readr::read_csv(
  file.path(ea_dir, "TC_BENT_OPEN_DATA_TAXA.csv"),
  show_col_types = FALSE,
  progress = FALSE,
  col_types = readr::cols(.default = readr::col_character())
)

record_dataset("Invertebrates (raw EA CSV)", inverts_raw)

inverts <- inverts_raw |>
  mutate(
    EASTING  = readr::parse_number(coalesce(SAMPLE_FULL_EASTING,  SITE_FULL_EASTING)),
    NORTHING = readr::parse_number(coalesce(SAMPLE_FULL_NORTHING, SITE_FULL_NORTHING))
  )

log_assumption(
  "Invertebrates",
  "Coordinates: if sample coordinates were missing, site coordinates were used instead (EASTING/NORTHING).",
  n = sum((is.na(inverts_raw$SAMPLE_FULL_EASTING) & !is.na(inverts_raw$SITE_FULL_EASTING)) |
            (is.na(inverts_raw$SAMPLE_FULL_NORTHING) & !is.na(inverts_raw$SITE_FULL_NORTHING)), na.rm = TRUE),
  denom = nrow(inverts_raw)
)

na_xy_inverts <- sum(is.na(inverts$EASTING) | is.na(inverts$NORTHING))
out_xy_inverts <- sum(!is.na(inverts$EASTING) & !is.na(inverts$NORTHING) &
                        (inverts$EASTING < bb1["xmin"] | inverts$EASTING > bb1["xmax"] |
                           inverts$NORTHING < bb1["ymin"] | inverts$NORTHING > bb1["ymax"]))
log_assumption(
  "Invertebrates",
  "Bounding box filter: excluded records with missing coordinates (EASTING/NORTHING).",
  n = na_xy_inverts,
  denom = nrow(inverts)
)
log_assumption(
  "Invertebrates",
  "Bounding box filter: excluded records outside the study area bounding box (pre-clip).",
  n = out_xy_inverts,
  denom = nrow(inverts)
)

inverts <- inverts |>
  filter(
    !is.na(EASTING), !is.na(NORTHING),
    EASTING  >= bb1["xmin"], EASTING  <= bb1["xmax"],
    NORTHING >= bb1["ymin"], NORTHING <= bb1["ymax"]
  ) |>
  st_as_sf(coords = c("EASTING","NORTHING"), crs = 27700, remove = FALSE) |>
  to_bng27700()

inverts <- clip_points(inverts, studyarea, studyarea_buf1km, shore_buf1km, label = "Invertebrates")
inverts  <- add_region_field(inverts,  regions_sf, regions_cent)

inverts <- inverts |>
  select(-any_of("ANALYSIS_METHOD")) |>
  rename(
    DATE = SAMPLE_DATE,
    METHOD = SAMPLE_METHOD_DESCRIPTION,
    ANALYSIS_METHOD = ANALYSIS_METHOD_DESCRIPTION
  ) |>
  mutate(
    METHOD = str_remove(METHOD, "^MARINE:\\s*"),
    METHOD = if_else(str_detect(METHOD, "^OTHER:"), "OTHER", METHOD),
    METHOD = if_else(str_detect(METHOD, "^3-MIN POND NET"), "3-MIN POND NET", METHOD),
    DATE = parse_ea_date(DATE),
    YEAR = lubridate::year(DATE),
    MONTH = month(DATE),
    WATERBODY_TYPE = dplyr::recode(
      WATERBODY_TYPE,
      "WBCW" = "COASTAL WATER",
      "WBES" = "ESTUARY",
      .default = WATERBODY_TYPE
    ),
    TAXON_LIST_ITEM_KEY = as.character(TAXON_LIST_ITEM_KEY),
    NUMBER_FOUND_RAW = as.character(NUMBER_FOUND),
    NUMBER_FOUND_RAW = if_else(is.na(NUMBER_FOUND_RAW) | NUMBER_FOUND_RAW == "", "<NA/blank>", NUMBER_FOUND_RAW),
    COUNT_NUM = readr::parse_number(as.character(NUMBER_FOUND)),
    COUNT = as.integer(COUNT_NUM)
  )

inverts <- reclass_waterbody_type_manual(inverts,  "Invertebrates", wfd_poly, studyarea, compare_old = TRUE)

log_assumption(
  "Invertebrates",
  "Date parsing: SAMPLE_DATE was parsed into DATE; unparseable dates become NA.",
  n = sum(is.na(inverts$DATE)),
  denom = nrow(inverts)
)

log_assumption(
  "Invertebrates",
  "Waterbody type recode: WBCW→COASTAL WATER and WBES→ESTUARY; all other values left unchanged.",
  n = sum(inverts_raw$WATERBODY_TYPE %in% c("WBCW", "WBES"), na.rm = TRUE),
  denom = nrow(inverts_raw)
)

n_before_invert_impute <- nrow(inverts)
eligible_missing_inverts <- is.na(inverts$COUNT_NUM) & !is.na(inverts$TAXON_LIST_ITEM_KEY) & inverts$TAXON_LIST_ITEM_KEY != ""

inverts_medians <- inverts |>
  st_drop_geometry() |>
  group_by(TAXON_LIST_ITEM_KEY) |>
  summarise(
    MEDIAN_COUNT = if_else(all(is.na(COUNT_NUM)), NA_real_, as.numeric(median(COUNT_NUM, na.rm = TRUE))),
    .groups = "drop"
  )

inverts <- inverts |>
  left_join(inverts_medians, by = "TAXON_LIST_ITEM_KEY") |>
  mutate(
    COUNT = if_else(
      eligible_missing_inverts,
      as.integer(if_else(!is.na(MEDIAN_COUNT), round(MEDIAN_COUNT), 1)),
      COUNT
    )
  )

n_imputed_median_inverts <- sum(eligible_missing_inverts & !is.na(inverts$MEDIAN_COUNT), na.rm = TRUE)
n_imputed_one_inverts <- sum(eligible_missing_inverts & is.na(inverts$MEDIAN_COUNT), na.rm = TRUE)

bad_value_summary <- inverts |>
  st_drop_geometry() |>
  filter(is.na(COUNT_NUM)) |>
  count(NUMBER_FOUND_RAW, sort = TRUE) |>
  slice_head(n = 30)

bad_value_text <- if (nrow(bad_value_summary) > 0) {
  paste0(paste0(bad_value_summary$NUMBER_FOUND_RAW, " (n=", bad_value_summary$n, ")", collapse = "; "))
} else {
  ""
}

log_assumption(
  "Invertebrates",
  "COUNT: if NUMBER_FOUND was missing/unparseable for a listed taxon, COUNT was set to the taxon median; if no median, COUNT was set to 1.",
  n = as.integer(n_imputed_median_inverts + n_imputed_one_inverts),
  denom = as.integer(n_before_invert_impute),
  details = paste0(
    "Median used: ", n_imputed_median_inverts,
    "; Fallback 1 used: ", n_imputed_one_inverts,
    if (nrow(bad_value_summary) > 0) paste0("; Top missing/unparseable NUMBER_FOUND values: ", bad_value_text) else ""
  )
)

inverts <- inverts |>
  select(-COUNT_NUM, -MEDIAN_COUNT)

inverts <- inverts |>
  filter(!is.na(COUNT)) |>
  left_join(taxon_lookup, by = "TAXON_LIST_ITEM_KEY")

n_before_taxon_type <- nrow(inverts)
inverts <- inverts |>
  filter(TAXON_TYPE == "Other Macroinvertebrates") |>
  mutate(
    TAXON_NAME = coalesce(TAXON_NAME, as.character(TAXON_LIST_ITEM_KEY))
  ) |>
  select(-any_of(cols_to_remove))

log_assumption(
  "Invertebrates",
  "Taxon type filter: retained only records where TAXON_TYPE == 'Other Macroinvertebrates'.",
  n = as.integer(n_before_taxon_type - nrow(inverts)),
  denom = as.integer(n_before_taxon_type)
)

log_assumption(
  "Invertebrates",
  "Taxon name fallback: where TAXON_NAME was missing, TAXON_LIST_ITEM_KEY was used as the identifier.",
  n = sum(is.na(inverts$TAXON_NAME), na.rm = TRUE),
  denom = nrow(inverts)
)

inverts <- drop_constant_cols(inverts, label = "Invertebrates")

plot_points(studyarea, inverts, "Benthic invertebrates sample locations")

const_cols <- inverts |>
  st_drop_geometry() |>
  group_by(SAMPLE_ID) |>
  summarise(across(everything(), ~ n_distinct(.x, na.rm = TRUE)), .groups = "drop") |>
  summarise(across(everything(), ~ all(.x <= 1))) |>
  pivot_longer(everything(), names_to = "col", values_to = "keep") |>
  filter(keep) |> pull(col)

const_cols <- setdiff(const_cols, c(
  "SAMPLE_ID","COUNT","TAXON_NAME"
))

inverts_meta <- inverts |>
  group_by(SAMPLE_ID) |>
  summarise(
    COUNT = sum(COUNT, na.rm = TRUE),
    SPP_RICH = if_else(COUNT == 0, 0L, n()),
    across(all_of(const_cols), first),
    .groups = "drop"
  ) |>
  st_as_sf()

inverts_meta <- inverts_meta %>%
  mutate(
    E50 = round(EASTING / 50),
    N50 = round(NORTHING / 50)
  ) %>%
  group_by(DATE, METHOD, E50, N50) %>%
  mutate(
    SURVEY_ID = sprintf("I%06d", cur_group_id()),
    REPLICATE_N = n(),
    REPLICATE_INDEX = row_number()
  ) %>%
  ungroup() %>%
  select(-E50, -N50)

inverts_taxa_keys_present <- inverts |>
  st_drop_geometry() |>
  distinct(TAXON_LIST_ITEM_KEY) |>
  filter(!is.na(TAXON_LIST_ITEM_KEY), TAXON_LIST_ITEM_KEY != "") |>
  pull(TAXON_LIST_ITEM_KEY)

inverts_meta_taxa <- taxon_lookup |>
  filter(TAXON_LIST_ITEM_KEY %in% inverts_taxa_keys_present) |>
  distinct(TAXON_LIST_ITEM_KEY, .keep_all = TRUE) |>
  select(-any_of(taxa_cols_to_remove))

inverts <- inverts |>
  st_drop_geometry() |>
  select(SAMPLE_ID, TAXON_NAME, COUNT)

record_dataset("Invertebrates (final community CSV object)", inverts)
record_dataset("Invertebrates (final sample metadata GPKG object)", inverts_meta)
record_dataset("Invertebrates (final taxon metadata CSV object)", inverts_meta_taxa)

write_csv_with_prefix(inverts, "bdiv_inverts.csv")
write_st_with_prefix(inverts_meta, "bdiv_inverts_meta.gpkg", delete_dsn = TRUE)
write_csv_with_prefix(inverts_meta_taxa, "bdiv_inverts_meta_taxa.csv")

rm(const_cols, inverts, inverts_meta, inverts_meta_taxa, inverts_raw, inverts_medians, eligible_missing_inverts, bad_value_summary, bad_value_text)
gc()


#### TRANSITIONAL FISH ####

cols_to_remove <- c(
  "SURVEY_RANKED_NGR","SURVEY_SPECIES_ID","FISH_COUNT","OBSERVED_ABUNDANCE",
  "SURVEY_STATUS","IS_THIRD_PARTY","SURVEY_INSERT_DATE","ZERO_CATCH",
  "EVENT_DATE_YEAR", "SAMPLE_CODE"
)

fish_raw <- readr::read_csv(
  fish_csv,
  show_col_types = FALSE,
  progress = FALSE,
  col_types = readr::cols(.default = readr::col_character())
)

record_dataset("Fish (raw EA CSV)", fish_raw)

fish <- fish_raw |>
  mutate(
    EASTING  = readr::parse_number(SURVEY_RANKED_EASTING),
    NORTHING = readr::parse_number(SURVEY_RANKED_NORTHING)
  ) |>
  select(-SURVEY_RANKED_EASTING, -SURVEY_RANKED_NORTHING)

na_xy_fish <- sum(is.na(fish$EASTING) | is.na(fish$NORTHING))
out_xy_fish <- sum(!is.na(fish$EASTING) & !is.na(fish$NORTHING) &
                     (fish$EASTING < bb1["xmin"] | fish$EASTING > bb1["xmax"] |
                        fish$NORTHING < bb1["ymin"] | fish$NORTHING > bb1["ymax"]))
log_assumption(
  "Fish",
  "Bounding box filter: excluded records with missing coordinates (EASTING/NORTHING).",
  n = na_xy_fish,
  denom = nrow(fish)
)
log_assumption(
  "Fish",
  "Bounding box filter: excluded records outside the study area bounding box (pre-clip).",
  n = out_xy_fish,
  denom = nrow(fish)
)

fish <- fish |>
  filter(
    !is.na(EASTING), !is.na(NORTHING),
    EASTING  >= bb1["xmin"], EASTING  <= bb1["xmax"],
    NORTHING >= bb1["ymin"], NORTHING <= bb1["ymax"]
  ) |>
  st_as_sf(coords = c("EASTING","NORTHING"), crs = 27700, remove = FALSE) |>
  to_bng27700()

fish <- clip_points(fish, studyarea, studyarea_buf1km, shore_buf1km, label = "Fish")
fish     <- add_region_field(fish,     regions_sf, regions_cent)

fish <- reclass_waterbody_type_manual(fish,     "Fish", wfd_poly, studyarea, compare_old = FALSE)

fish <- fish |>
  rename(
    DATE = EVENT_DATE,
    METHOD = SURVEY_METHOD,
    SAMPLE_ID = SURVEY_ID,
    TAXON_NAME = SPECIES_NAME
  ) |>
  mutate(
    DATE = parse_ea_date(DATE),
    YEAR = lubridate::year(DATE),
    MONTH = month(DATE, label = FALSE),
    COUNT_RAW = coalesce(as.character(FISH_COUNT), as.character(OBSERVED_ABUNDANCE))
  )

log_assumption(
  "Fish",
  "Date parsing: EVENT_DATE was parsed into DATE; unparseable dates become NA.",
  n = sum(is.na(fish$DATE)),
  denom = nrow(fish)
)

log_assumption(
  "Fish",
  "COUNT source: when FISH_COUNT was missing, OBSERVED_ABUNDANCE was used instead.",
  n = sum(is.na(fish_raw$FISH_COUNT) & !is.na(fish_raw$OBSERVED_ABUNDANCE), na.rm = TRUE),
  denom = nrow(fish_raw)
)

count0_safe <- tidyr::replace_na(fish$COUNT_RAW, "")

fish <- fish |>
  mutate(
    COUNT_RAW = stringr::str_squish(COUNT_RAW),
    IS_PRESENT = stringr::str_detect(COUNT_RAW %||% "", stringr::regex("\\bpresent\\b", ignore_case = TRUE)),
    IS_RANGE = stringr::str_detect(COUNT_RAW %||% "", stringr::regex("\\d+\\s*(to|-|–|—)\\s*\\d+", ignore_case = TRUE)),
    RANGE_LO = if_else(
      IS_RANGE,
      as.integer(stringr::str_extract(COUNT_RAW, "\\d+")),
      NA_integer_
    ),
    RANGE_HI = if_else(
      IS_RANGE,
      as.integer(stringr::str_extract(COUNT_RAW, "(\\d+)\\s*$")),
      NA_integer_
    ),
    COUNT_NUM = if_else(
      !IS_PRESENT & !IS_RANGE,
      suppressWarnings(as.numeric(stringr::str_extract(COUNT_RAW %||% "", "\\d+"))),
      NA_real_
    ),
    COUNT_NUM = if_else(ZERO_CATCH == "Yes", 0, COUNT_NUM)
  )

n_present_entries <- sum(fish$IS_PRESENT, na.rm = TRUE)
n_range_entries <- sum(fish$IS_RANGE, na.rm = TRUE)
n_qual_entries_total <- sum(fish$IS_PRESENT | fish$IS_RANGE, na.rm = TRUE)

log_assumption(
  "Fish",
  "COUNT conversion: if COUNT contained 'present' (case-insensitive), COUNT was set to the species median; if no median, COUNT was set to 1.",
  n = as.integer(n_present_entries),
  denom = length(count0_safe)
)

log_assumption(
  "Fish",
  "COUNT conversion: if COUNT contained a range (e.g., '1 to 9'), COUNT was set to the species median within that range; if no within-range median, the overall species median was used; if no median, COUNT was set to 1.",
  n = as.integer(n_range_entries),
  denom = length(count0_safe)
)

log_assumption(
  "Fish",
  "COUNT override: if ZERO_CATCH == 'Yes', COUNT was forced to 0.",
  n = sum(fish$ZERO_CATCH == "Yes", na.rm = TRUE),
  denom = nrow(fish)
)

log_assumption(
  "Fish",
  "COUNT conversion: total qualitative entries ('present' or ranges) processed for median-based conversion.",
  n = as.integer(n_qual_entries_total),
  denom = length(count0_safe),
  details = paste0("present: ", n_present_entries, "; ranges: ", n_range_entries, ".")
)

fish_medians_num <- fish |>
  st_drop_geometry() |>
  group_by(TAXON_NAME) |>
  summarise(
    MEDIAN_ALL = if_else(all(is.na(COUNT_NUM)), NA_real_, as.numeric(median(COUNT_NUM, na.rm = TRUE))),
    .groups = "drop"
  )

range_lookup <- fish |>
  st_drop_geometry() |>
  filter(IS_RANGE, !is.na(RANGE_LO), !is.na(RANGE_HI), !is.na(TAXON_NAME) & TAXON_NAME != "") |>
  distinct(TAXON_NAME, RANGE_LO, RANGE_HI)

range_medians <- fish |>
  st_drop_geometry() |>
  filter(!is.na(COUNT_NUM), !is.na(TAXON_NAME) & TAXON_NAME != "") |>
  select(TAXON_NAME, COUNT_NUM) |>
  inner_join(range_lookup, by = "TAXON_NAME") |>
  filter(COUNT_NUM >= RANGE_LO, COUNT_NUM <= RANGE_HI) |>
  group_by(TAXON_NAME, RANGE_LO, RANGE_HI) |>
  summarise(
    MEDIAN_RANGE = if_else(all(is.na(COUNT_NUM)), NA_real_, as.numeric(median(COUNT_NUM, na.rm = TRUE))),
    .groups = "drop"
  )

fish <- fish |>
  left_join(fish_medians_num, by = "TAXON_NAME") |>
  left_join(range_medians, by = c("TAXON_NAME", "RANGE_LO", "RANGE_HI")) |>
  mutate(
    COUNT = case_when(
      !is.na(COUNT_NUM) ~ COUNT_NUM,
      IS_RANGE ~ coalesce(MEDIAN_RANGE, MEDIAN_ALL, 1),
      IS_PRESENT ~ coalesce(MEDIAN_ALL, 1),
      TRUE ~ NA_real_
    )
  )

n_before_fish_impute <- nrow(fish)
eligible_missing_fish <- is.na(fish$COUNT) & !is.na(fish$TAXON_NAME) & fish$TAXON_NAME != ""

fish_medians_num_count <- fish |>
  st_drop_geometry() |>
  group_by(TAXON_NAME) |>
  summarise(
    MEDIAN_COUNT = if_else(all(is.na(COUNT)), NA_real_, as.numeric(median(COUNT, na.rm = TRUE))),
    .groups = "drop"
  )

fish <- fish |>
  left_join(fish_medians_num_count, by = "TAXON_NAME") |>
  mutate(
    COUNT = if_else(
      eligible_missing_fish,
      if_else(!is.na(MEDIAN_COUNT), MEDIAN_COUNT, 1),
      COUNT
    )
  )

n_imputed_median_fish <- sum(eligible_missing_fish & !is.na(fish$MEDIAN_COUNT), na.rm = TRUE)
n_imputed_one_fish <- sum(eligible_missing_fish & is.na(fish$MEDIAN_COUNT), na.rm = TRUE)

log_assumption(
  "Fish",
  "COUNT: if a species was listed but COUNT could not be converted, COUNT was set to the species median; if no median, COUNT was set to 1.",
  n = as.integer(n_imputed_median_fish + n_imputed_one_fish),
  denom = as.integer(n_before_fish_impute),
  details = paste0("Median used: ", n_imputed_median_fish, "; Fallback 1 used: ", n_imputed_one_fish, ".")
)

fish <- fish |>
  select(-COUNT_NUM, -IS_PRESENT, -IS_RANGE, -RANGE_LO, -RANGE_HI, -MEDIAN_ALL, -MEDIAN_RANGE, -COUNT_RAW, -MEDIAN_COUNT)

fish <- fish |>
  filter(!is.na(COUNT)) |>
  select(-any_of(cols_to_remove))

fish <- drop_constant_cols(fish, label = "Fish")

plot_points(studyarea, fish, "Fish survey locations")

const_cols <- fish |>
  st_drop_geometry() |>
  group_by(SAMPLE_ID) |>
  summarise(across(everything(), ~ n_distinct(.x, na.rm = TRUE)), .groups = "drop") |>
  summarise(across(everything(), ~ all(.x <= 1))) |>
  pivot_longer(everything(), names_to = "col", values_to = "keep") |>
  filter(keep) |> pull(col)

const_cols <- setdiff(const_cols, c("SAMPLE_ID","COUNT",
                                    "TAXON_NAME","SPECIES_ID","LATIN_NAME","IS_SPECIES_SELECTIVE"))

fish_meta <- fish |>
  group_by(SAMPLE_ID) |>
  summarise(
    COUNT = sum(COUNT, na.rm = TRUE),
    SPP_RICH = if_else(COUNT == 0, 0L, n()),
    across(all_of(const_cols), dplyr::first),
    .groups = "drop"
  )

fish_meta <- fish_meta %>%
  mutate(
    E50 = round(EASTING / 50),
    N50 = round(NORTHING / 50)
  ) %>%
  group_by(DATE, METHOD, E50, N50) %>%
  mutate(
    SURVEY_ID = sprintf("F%06d", cur_group_id()),
    REPLICATE_N = n(),
    REPLICATE_INDEX = row_number()
  ) %>%
  ungroup() %>%
  select(-E50, -N50)

fish_meta_taxa <- fish |>
  st_drop_geometry() |>
  select(
    SPECIES_ID,
    TAXON_NAME,
    LATIN_NAME
  ) |>
  filter(!is.na(TAXON_NAME) & TAXON_NAME != "") |>
  distinct(TAXON_NAME, .keep_all = TRUE)

fish <- fish |>
  st_drop_geometry() |>
  filter(!is.na(TAXON_NAME)) |>
  select(any_of(c("SAMPLE_ID", "TAXON_NAME", "COUNT")))

record_dataset("Fish (final community CSV object)", fish)
record_dataset("Fish (final sample metadata GPKG object)", fish_meta)
record_dataset("Fish (final taxon metadata CSV object)", fish_meta_taxa)

write_csv_with_prefix(fish, "bdiv_fish.csv")
write_st_with_prefix(fish_meta, "bdiv_fish_meta.gpkg", delete_dsn = TRUE)
write_csv_with_prefix(fish_meta_taxa, "bdiv_fish_meta_taxa.csv")

rm(fish, fish_meta, fish_meta_taxa, const_cols, taxon_lookup, fish_raw, fish_medians_num, fish_medians_num_count, eligible_missing_fish, count0_safe, range_lookup, range_medians, n_present_entries, n_range_entries, n_qual_entries_total)
gc()

write_assumption_report(assump_out_dir, subset_mode)
