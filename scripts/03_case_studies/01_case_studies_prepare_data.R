# ==============================================================================
# From Trees to Seas: analysis scripts
#
# Script: 01_case_studies_prepare_data.R
# Stage: Case-study workflow
#
# Purpose:
#   Combines WFD and biodiversity outputs for the Dart, Fowey, Helford and related case-study analyses.
#
# Main inputs:
#   WFD ecological condition layer and biodiversity analysis outputs.
#
# Main outputs:
#   Case-study spatial and tabular datasets.
#
# Notes:
#   Run after the WFD and biodiversity analysis workflows.
#
# The scripts in this repository reflect the analysis workflow used for the
# report. They are provided for transparency, interpretation and follow-up
# research. They are not packaged software; users may need to update local paths
# and obtain source datasets from the providers listed in the report.
# ==============================================================================

if (dev.cur() > 1) dev.off()
rm(list = ls())

suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
  library(readr)
  library(stringr)
  library(lubridate)
  library(mgcv)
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

#### 01 CONFIG ------------------------------------------------------------------
cfg <- list(
  wd_main   = "C:/Users/benph/Desktop/GIS/OFL_outputs/",
  wfd_gpkg  = "C:/Users/benph/Desktop/GIS/OFL_outputs/1_wfd_lc.gpkg",
  wfd_layer = "wfd_lc",

  report_dir = paste0(wd.source, "/reports"),

  taxa_mode = "all",

  fish_subset_responses = c(
    "SPP_RICH_UKconcern",
    "SPP_RICH_commercial",
    "SPP_RICH_estuary_resident",
    "SPP_RICH_migratory_estuary"
  ),

  method_fit = "fREML",
  discrete   = TRUE,

  subset_estuary_only = TRUE,
  min_surveys_for_score = 10
)

prefix_tag <- "2_A_"

dir.create(cfg$report_dir, showWarnings = FALSE, recursive = TRUE)

taxa_modes <- if (identical(cfg$taxa_mode, "all")) c("plankton", "inverts", "fish") else cfg$taxa_mode

script_name_base <- tryCatch(
  tools::file_path_sans_ext(basename(rstudioapi::getActiveDocumentContext()$path)),
  error = function(e) "analysis"
)

combined_report_path <- file.path(
  cfg$report_dir,
  paste0(script_name_base, "_combined_report.txt")
)

#### 02 RUN LOOP + REPORT LOGGING ------------------------------------------------
zz_combined <- file(combined_report_path, open = "wt")

sink(zz_combined, type = "output", split = TRUE)
sink(zz_combined, type = "message")

cat("========================================\n")
cat("SESSION INFO (printed once)\n")
print(sessionInfo())
cat("========================================\n\n")

#### 03 SMALL HELPERS -----------------------------------------------------------
log_line <- function(...) cat(..., "\n", sep = "")

normalize_dates <- function(df) {
  if (!inherits(df, "data.frame")) return(df)
  if ("DATE" %in% names(df) && !inherits(df$DATE, "Date")) {
    df$DATE <- suppressWarnings(lubridate::ymd(df$DATE))
  }
  if ("YEAR" %in% names(df))  df$YEAR  <- as.integer(as.character(df$YEAR))
  if ("MONTH" %in% names(df)) df$MONTH <- as.integer(as.character(df$MONTH))
  df
}

safe_k <- function(x, max_k = 10) {
  u <- length(unique(x[!is.na(x)]))
  max(3, min(max_k, u - 1))
}

select_one_per_survey <- function(df) {
  if (!("SURVEY_ID" %in% names(df))) stop("select_one_per_survey(): SURVEY_ID column not found.")

  if ("REPLICATE_INDEX" %in% names(df)) {
    df %>%
      group_by(SURVEY_ID) %>%
      arrange(REPLICATE_INDEX, .by_group = TRUE) %>%
      slice(if (any(REPLICATE_INDEX == 1, na.rm = TRUE)) which(REPLICATE_INDEX == 1)[1] else 1) %>%
      ungroup()
  } else {
    warning("REPLICATE_INDEX not found; selecting the first row per SURVEY_ID.")
    df %>%
      group_by(SURVEY_ID) %>%
      slice(1) %>%
      ungroup()
  }
}

get_response_vars <- function(taxa_mode, cfg) {
  if (identical(taxa_mode, "fish")) {
    c("SPP_RICH", cfg$fish_subset_responses)
  } else {
    "SPP_RICH"
  }
}

output_colname <- function(taxa_mode, response_variable) {
  if (taxa_mode == "plankton" && response_variable == "SPP_RICH") return("SPP_RICH_plankton")
  if (taxa_mode == "inverts"  && response_variable == "SPP_RICH") return("SPP_RICH_inverts")
  if (taxa_mode == "fish"     && response_variable == "SPP_RICH") return("SPP_RICH_fish")
  response_variable
}

load_group <- function(taxa_mode, prefix_tag, wd_main, subset_estuary = FALSE) {
  meta <- sf::st_read(
    file.path(wd_main, paste0(prefix_tag, "bdiv_", taxa_mode, "_meta_covars.gpkg")),
    quiet = TRUE
  )

  meta <- normalize_dates(meta)

  if (isTRUE(subset_estuary)) {
    if (inherits(meta, "sf") && "WATERBODY_TYPE" %in% names(meta)) {
      meta <- dplyr::filter(meta, .data$WATERBODY_TYPE == "ESTUARY")
    } else {
      meta <- meta[0, , drop = FALSE]
    }
  }

  meta
}

fit_response_model <- function(meta_joined, response_variable, cfg) {
  need_cols <- c(
    response_variable, "YEAR", "MONTH", "METHOD",
    "SITE_ID", "SURVEY_ID", "waterbody_id", "waterbody_name"
  )

  missing_need <- setdiff(need_cols, names(meta_joined))
  if (length(missing_need) > 0) {
    stop("Missing required columns: ", paste(missing_need, collapse = ", "))
  }

  meta_fit <- as.data.frame(meta_joined) |>
    dplyr::filter(!is.na(.data[[response_variable]])) |>
    dplyr::filter(!is.na(waterbody_id), !is.na(waterbody_name)) |>
    dplyr::filter(!is.na(YEAR), !is.na(MONTH), !is.na(METHOD))

  meta_fit$SITE_ID   <- droplevels(factor(meta_fit$SITE_ID))
  meta_fit$SURVEY_ID <- droplevels(factor(meta_fit$SURVEY_ID))
  meta_fit$METHOD    <- droplevels(factor(meta_fit$METHOD))
  meta_fit$YEAR      <- as.integer(meta_fit$YEAR)
  meta_fit$MONTH     <- as.integer(meta_fit$MONTH)

  stopifnot(all(meta_fit$MONTH %in% 1:12, na.rm = TRUE))

  meta_fit_1per <- select_one_per_survey(meta_fit)

  fam_rich <- mgcv::nb()

  k_year  <- safe_k(meta_fit_1per$YEAR, 10)
  k_month <- min(12, safe_k(meta_fit_1per$MONTH, 12))
  knots_list <- list(MONTH = c(0.5, 12.5))

  base_formula <- paste(
    response_variable, "~",
    sprintf("s(YEAR, k=%d)", k_year), "+",
    sprintf("s(MONTH, bs='cc', k=%d)", k_month), "+",
    "METHOD"
  )

  model_base <- suppressWarnings(
    mgcv::bam(
      as.formula(base_formula),
      data     = meta_fit_1per,
      family   = fam_rich,
      method   = cfg$method_fit,
      discrete = cfg$discrete,
      knots    = knots_list
    )
  )

  meta_fit_1per$pred_rich <- as.numeric(
    predict(model_base, newdata = meta_fit_1per, type = "response")
  )

  estuary_summary <- meta_fit_1per |>
    dplyr::group_by(waterbody_id, waterbody_name) |>
    dplyr::summarise(
      adjusted_richness = mean(pred_rich, na.rm = TRUE),
      n_surveys = dplyr::n(),
      .groups = "drop"
    )

  list(
    model = model_base,
    data_1per = meta_fit_1per,
    estuary_summary = estuary_summary,
    formula_text = base_formula
  )
}

#### 10 LOAD DATA ---------------------------------------------------------------
cat("\n====================\n10) LOAD DATA\n====================\n")

wfd <- sf::st_read(cfg$wfd_gpkg, layer = cfg$wfd_layer, quiet = TRUE)

wfd <- wfd |>
  dplyr::filter(country == "England")

if (!inherits(wfd, "sf")) stop("WFD layer did not read as sf.")
if (!all(c("waterbody_type", "waterbody_id", "waterbody_name") %in% names(wfd))) {
  stop("WFD layer is missing one or more required columns: waterbody_type, waterbody_id, waterbody_name")
}

wfd_est <- wfd |>
  dplyr::filter(waterbody_type == "Transitional") |>
  dplyr::mutate(.wfd_join_id = dplyr::row_number())

if (nrow(wfd_est) == 0) stop("No Transitional water bodies found in WFD layer.")

log_line("N WFD rows: ", nrow(wfd))
log_line("N WFD Transitional rows: ", nrow(wfd_est))
log_line("Unique WFD estuaries: ", dplyr::n_distinct(wfd_est$waterbody_id), "\n")

wfd_out <- wfd

#### 20 PREPARE DATA ------------------------------------------------------------
cat("\n====================\n20) PREPARE DATA\n====================\n")

for (taxa_mode in taxa_modes) {
  cat("\n")
  cat("############################################\n")
  cat("TAXA:", taxa_mode, "\n")
  cat("############################################\n\n")

  meta <- load_group(
    taxa_mode = taxa_mode,
    prefix_tag = prefix_tag,
    wd_main = cfg$wd_main,
    subset_estuary = cfg$subset_estuary_only
  )

  if (sf::st_crs(meta) != sf::st_crs(wfd_est)) {
    meta <- sf::st_transform(meta, sf::st_crs(wfd_est))
  }

  meta_joined <- sf::st_join(meta, wfd_est, join = sf::st_intersects, left = TRUE)

  log_line("Rows in ", taxa_mode, " meta: ", nrow(meta))
  log_line("Rows after WFD join: ", nrow(meta_joined))
  log_line("Matched to WFD Transitional polygons: ", sum(!is.na(meta_joined$waterbody_id)), "\n")

  response_variables <- get_response_vars(taxa_mode, cfg)

  for (response_variable in response_variables) {
    cat("========================================\n")
    cat("RUN START: ", as.character(Sys.time()), "\n", sep = "")
    cat("taxa: ", taxa_mode, "\n", sep = "")
    cat("response: ", response_variable, "\n", sep = "")
    cat("========================================\n\n")

    if (!response_variable %in% names(meta_joined)) {
      log_line("Response not present, skipping: ", response_variable, "\n")
      next
    }

    res <- fit_response_model(meta_joined, response_variable, cfg)

    out_col <- output_colname(taxa_mode, response_variable)

    log_line("Formula:")
    log_line(res$formula_text)
    log_line("Rows used in model: ", nrow(res$data_1per))
    log_line("Distinct surveys used: ", dplyr::n_distinct(res$data_1per$SURVEY_ID))
    log_line("Distinct estuaries used: ", dplyr::n_distinct(res$data_1per$waterbody_id))
    log_line("AIC: ", AIC(res$model))
    log_line("Output column: ", out_col)
    log_line("Minimum surveys required for score: ", cfg$min_surveys_for_score, "\n")

    n_col    <- paste0("N_", out_col)
    pctl_col <- paste0("PCTL_", out_col)

    append_tbl <- res$estuary_summary |>
      dplyr::mutate(
        adjusted_richness = dplyr::if_else(
          n_surveys >= cfg$min_surveys_for_score,
          adjusted_richness,
          NA_real_
        )
      ) |>
      dplyr::mutate(
        pctl_value = dplyr::percent_rank(adjusted_richness) * 100,
        pctl_value = dplyr::if_else(
          !is.na(adjusted_richness),
          pctl_value,
          NA_real_
        )
      ) |>
      dplyr::transmute(
        waterbody_id = as.character(waterbody_id),
        !!out_col := adjusted_richness,
        !!n_col := n_surveys,
        !!pctl_col := pctl_value
      )

    wfd_out <- wfd_out |>
      dplyr::left_join(append_tbl, by = "waterbody_id")
  }
}

#### 30 SAVE OUTPUT -------------------------------------------------------------
cat("\n====================\n30) SAVE OUTPUT\n====================\n")

out_gpkg <- file.path(cfg$wd_main, "3_wfd_lc_spprich.gpkg")
out_csv  <- file.path(cfg$wd_main, "3_wfd_lc_spprich.csv")

if (file.exists(out_gpkg)) file.remove(out_gpkg)
if (file.exists(out_csv))  file.remove(out_csv)

sf::st_write(
  wfd_out,
  dsn = out_gpkg,
  layer = cfg$wfd_layer,
  delete_layer = TRUE,
  quiet = TRUE
)

wfd_out_tabular <- wfd_out |>
  sf::st_drop_geometry()

readr::write_csv(wfd_out_tabular, out_csv)

cat("Output GPKG: ", out_gpkg, "\n", sep = "")
cat("Output CSV: ", out_csv, "\n", sep = "")
cat("Log file: ", combined_report_path, "\n", sep = "")

sink(type = "message")
sink(type = "output")
close(zz_combined)

message("Done.")
message("Output GPKG: ", out_gpkg)
message("Log file: ", combined_report_path)
