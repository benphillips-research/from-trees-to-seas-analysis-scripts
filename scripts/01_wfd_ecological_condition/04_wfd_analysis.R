# ==============================================================================
# From Trees to Seas: analysis scripts
#
# Script: 04_wfd_analysis.R
# Stage: WFD ecological condition workflow
#
# Purpose:
#   Runs the WFD ecological condition models and variable-importance analyses.
#
# Main inputs:
#   1_wfd_lc.gpkg.
#
# Main outputs:
#   Text reports and model outputs saved under a reports directory beside the script.
#
# Notes:
#   Modelling logic has been preserved; only formatting and documentation have been cleaned.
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
  library(tidyverse)
  library(janitor)
  library(blockCV)
  library(glmnet)
  library(recipes)
  library(parsnip)
  library(workflows)
  library(tune)
  library(dials)
  library(yardstick)
  library(rsample)
  library(ggplot2)
  library(cowplot)
  library(grid)
})

set.seed(1)
sf_use_s2(FALSE)

############################################
########## FUNCTIONS AND SET UP ###########
############################################

RUN_TEST <- FALSE
TEST_N <- 250
TEST_RANDOM <- TRUE
TEST_SEED <- 1

REPEATS_PERF <- 3
REPEATS_IMP  <- 1
K_FOLDS <- 5
BLOCK_SIZE_M <- 50000

PENALTY_LEVELS <- 15
MIXTURE_LEVELS <- 3
PENALTY_RANGE <- c(-4, 1)

N_PERM_WS  <- 10
N_PERM_RIP <- 3

OUTCOME_NAME <- "eco_good_or_better"

GPKG_PATH  <- "C:/Users/benph/Desktop/GIS/OFL_outputs/1_wfd_lc.gpkg"
LAYER_NAME <- "wfd_lc"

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

OUT_DIR <- paste0(wd.source, "/reports")
if (RUN_TEST) OUT_DIR <- file.path(OUT_DIR, "tests")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

get_script_stem <- function(default_stem = "analysis") {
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

SCRIPT_STEM <- get_script_stem("final_landcover_importance_model")
OUT_TXT <- file.path(OUT_DIR, paste0(SCRIPT_STEM, "_report.txt"))

assert_true <- function(cond, msg) if (!isTRUE(cond)) stop(msg, call. = FALSE)

is_null_model <- function(df, outcome_name) {
  setequal(names(df), outcome_name)
}

write_block <- function(lines, title, body = character(0)) {
  c(lines, title, body, "")
}

close_composition <- function(df, vars, eps = 1e-6) {
  X <- df |> select(all_of(vars)) |> mutate(across(everything(), as.numeric))
  X0 <- X |> mutate(across(everything(), ~ replace_na(.x, 0)))
  rs <- rowSums(X0)
  rs[rs == 0] <- NA_real_
  Xc <- sweep(as.matrix(X0), 1, rs, "/") |> as.data.frame()
  Xc <- Xc |> mutate(across(everything(), ~ ifelse(.x == 0, eps, .x)))
  Xm <- as.matrix(Xc)
  Xm <- Xm / rowSums(Xm)
  as_tibble(Xm) |> setNames(vars)
}

make_manual_folds <- function(df_model, fold_id, k) {
  splits <- vector("list", k)
  ids <- paste0("Fold", 1:k)
  for (i in 1:k) {
    assess_idx <- which(fold_id == i)
    analysis_idx <- setdiff(seq_len(nrow(df_model)), assess_idx)
    splits[[i]] <- rsample::make_splits(
      list(analysis = analysis_idx, assessment = assess_idx),
      df_model
    )
  }
  rsample::manual_rset(splits = splits, ids = ids)
}

get_outcome_col <- function(pred_df, outcome_name) {
  if (outcome_name %in% names(pred_df)) return(outcome_name)
  if ("truth" %in% names(pred_df)) return("truth")
  facs <- names(pred_df)[vapply(pred_df, is.factor, logical(1))]
  if (length(facs) >= 1) return(facs[1])
  stop("Could not identify outcome column in prediction output.", call. = FALSE)
}

get_prob_col <- function(pred_df, positive_level) {
  prob_cols <- names(pred_df)[stringr::str_detect(names(pred_df), "^\\.pred_")]
  nm <- paste0(".pred_", positive_level)
  if (nm %in% prob_cols) return(nm)
  if (".pred_TRUE" %in% prob_cols) return(".pred_TRUE")
  if (".pred_1" %in% prob_cols) return(".pred_1")
  if (length(prob_cols) >= 1) return(tail(prob_cols, 1))
  stop("No .pred_ probability column found.", call. = FALSE)
}

build_workflow <- function(df_model, outcome_name) {
  rec <- recipes::recipe(as.formula(paste(outcome_name, "~ .")), data = df_model) |>
    recipes::step_impute_median(recipes::all_numeric_predictors()) |>
    recipes::step_impute_mode(recipes::all_nominal_predictors()) |>
    recipes::step_unknown(recipes::all_nominal_predictors()) |>
    recipes::step_dummy(recipes::all_nominal_predictors(), one_hot = FALSE) |>
    recipes::step_zv(recipes::all_predictors()) |>
    recipes::step_normalize(recipes::all_numeric_predictors())

  mod <- parsnip::logistic_reg(
    penalty = tune::tune(),
    mixture = tune::tune()
  ) |>
    parsnip::set_engine("glmnet", maxit = 1e6)

  workflows::workflow() |>
    workflows::add_recipe(rec) |>
    workflows::add_model(mod)
}

run_tuned_model <- function(df_model, folds, label, outcome_name) {

  if (is_null_model(df_model, outcome_name)) {
    stop(paste0("Model ", label, " has no predictors."), call. = FALSE)
  }

  wf <- build_workflow(df_model, outcome_name)

  grid <- dials::grid_regular(
    dials::penalty(range = PENALTY_RANGE),
    dials::mixture(range = c(0, 1)),
    levels = c(PENALTY_LEVELS, MIXTURE_LEVELS)
  )

  ctrl <- tune::control_grid(save_pred = TRUE, allow_par = TRUE)
  metrics <- yardstick::metric_set(
    yardstick::roc_auc,
    yardstick::brier_class,
    yardstick::mn_log_loss
  )

  set.seed(1)
  tuned <- tune::tune_grid(
    wf,
    resamples = folds,
    grid = grid,
    metrics = metrics,
    control = ctrl
  )

  best <- tune::select_best(tuned, metric = "roc_auc")

  met <- tuned |>
    tune::collect_metrics() |>
    semi_join(best, by = c("penalty", "mixture")) |>
    select(.metric, mean, std_err) |>
    arrange(match(.metric, c("roc_auc", "brier_class", "mn_log_loss")))

  preds <- tune::collect_predictions(tuned, parameters = best)
  out_col <- get_outcome_col(preds, outcome_name)
  pos_level <- levels(df_model[[outcome_name]])[2]
  pcol <- get_prob_col(preds, pos_level)

  cal <- preds |>
    mutate(
      p = .data[[pcol]],
      truth_num = as.numeric(.data[[out_col]] == pos_level),
      bin = ntile(p, 10)
    ) |>
    group_by(bin) |>
    summarise(
      n = n(),
      p_mean = mean(p, na.rm = TRUE),
      obs = mean(truth_num, na.rm = TRUE),
      .groups = "drop"
    )

  list(label = label, best = best, metrics = met, calibration = cal)
}

run_null_model <- function(df_model, folds, label, outcome_name) {

  pos_level <- levels(df_model[[outcome_name]])[2]

  fold_metrics <- purrr::map_dfr(seq_along(folds$splits), function(i) {
    sp <- folds$splits[[i]]
    train <- rsample::analysis(sp)
    test  <- rsample::assessment(sp)

    train_y <- train[[outcome_name]]
    test_y  <- test[[outcome_name]]

    p_hat <- mean(train_y == pos_level, na.rm = TRUE)
    p_hat <- pmin(pmax(p_hat, 1e-6), 1 - 1e-6)

    prob_df <- tibble(
      truth = test_y,
      .pred_FALSE = 1 - p_hat,
      .pred_TRUE  = p_hat
    )

    event_prob <- prob_df$.pred_TRUE

    tibble(
      .metric = c("roc_auc", "brier_class", "mn_log_loss"),
      mean = c(
        yardstick::roc_auc_vec(
          truth = prob_df$truth,
          estimate = event_prob,
          event_level = "second"
        ),
        yardstick::brier_class_vec(
          truth = prob_df$truth,
          estimate = event_prob,
          event_level = "second"
        ),
        yardstick::mn_log_loss_vec(
          truth = prob_df$truth,
          estimate = event_prob,
          event_level = "second"
        )
      ),
      fold = i
    )
  })

  met <- fold_metrics |>
    group_by(.metric) |>
    summarise(
      mean = mean(mean, na.rm = TRUE),
      std_err = sd(mean, na.rm = TRUE) / sqrt(dplyr::n()),
      .groups = "drop"
    ) |>
    arrange(match(.metric, c("roc_auc", "brier_class", "mn_log_loss")))

  full_p <- mean(df_model[[outcome_name]] == pos_level, na.rm = TRUE)
  full_p <- pmin(pmax(full_p, 1e-6), 1 - 1e-6)

  cal <- df_model |>
    transmute(
      p = full_p,
      truth_num = as.numeric(.data[[outcome_name]] == pos_level),
      bin = 1L
    ) |>
    group_by(bin) |>
    summarise(
      n = n(),
      p_mean = mean(p, na.rm = TRUE),
      obs = mean(truth_num, na.rm = TRUE),
      .groups = "drop"
    )

  list(
    label = label,
    best = tibble(penalty = NA_real_, mixture = NA_real_),
    metrics = met,
    calibration = cal
  )
}

# Returns fold-level deltas (for correct SD across repeats)
perm_importance_auc_fold <- function(df_model, folds, best_params, predictors, outcome_name, n_perm) {
  predictors <- intersect(predictors, names(df_model))
  predictors <- setdiff(predictors, outcome_name)
  if (length(predictors) == 0) return(NULL)

  wf <- build_workflow(df_model, outcome_name) |> tune::finalize_workflow(best_params)
  pos_level <- levels(df_model[[outcome_name]])[2]
  auc_fun <- yardstick::roc_auc_vec

  purrr::map_dfr(seq_along(folds$splits), function(i) {
    sp <- folds$splits[[i]]
    train <- rsample::analysis(sp)
    test  <- rsample::assessment(sp)

    fit_wf <- fit(wf, data = train)

    base_p <- predict(fit_wf, new_data = test, type = "prob") |>
      dplyr::pull(paste0(".pred_", pos_level))
    truth <- test[[outcome_name]]
    base_auc <- auc_fun(truth = truth, estimate = base_p, event_level = "second")

    purrr::map_dfr(predictors, function(v) {
      deltas <- replicate(n_perm, {
        testp <- test
        testp[[v]] <- sample(testp[[v]])
        pp <- predict(fit_wf, new_data = testp, type = "prob") |>
          dplyr::pull(paste0(".pred_", pos_level))
        auc_fun(truth = truth, estimate = pp, event_level = "second") - base_auc
      })
      tibble(fold = i, predictor = v, delta_auc = mean(deltas, na.rm = TRUE))
    })
  })
}

build_models <- function(tbl2, covars_use, ws_vars, rip_vars, outcome_name) {

  df_A <- tbl2 |> select(all_of(c(outcome_name, covars_use)))

  ws_closed <- close_composition(tbl2, ws_vars)
  ws_ref <- tail(ws_vars, 1)
  ws_use <- setdiff(ws_vars, ws_ref)

  df_C <- tbl2 |>
    transmute(
      !!outcome_name := .data[[outcome_name]],
      across(all_of(covars_use))
    ) |>
    bind_cols(ws_closed |> select(all_of(ws_use)))

  df_D <- if (length(rip_vars) > 0) {
    tbl2 |>
      transmute(
        !!outcome_name := .data[[outcome_name]],
        across(all_of(covars_use))
      ) |>
      bind_cols(tbl2 |> select(all_of(rip_vars)))
  } else {
    NULL
  }

  df_E <- if (length(rip_vars) > 0) {
    tbl2 |>
      transmute(
        !!outcome_name := .data[[outcome_name]],
        across(all_of(covars_use))
      ) |>
      bind_cols(ws_closed |> select(all_of(ws_use))) |>
      bind_cols(tbl2 |> select(all_of(rip_vars)))
  } else {
    NULL
  }

  list(
    df_A = df_A,
    df_C = df_C,
    df_D = df_D,
    df_E = df_E,
    ws_use = ws_use,
    ws_ref = ws_ref
  )
}

audit_data <- function(tbl2, outcome_name, ws_vars, rip_vars, covars) {

  out_counts <- tbl2 |>
    count(.data[[outcome_name]], name = "n") |>
    mutate(prop = n / sum(n))

  miss_top <- tibble(
    column = names(tbl2),
    n_missing = colSums(is.na(tbl2))
  ) |>
    arrange(desc(n_missing)) |>
    slice_head(n = 30)

  ws_sum <- tibble(
    var = ws_vars,
    n_missing = colSums(is.na(tbl2[ws_vars])),
    min = suppressWarnings(vapply(tbl2[ws_vars], \(x) min(x, na.rm = TRUE), numeric(1))),
    max = suppressWarnings(vapply(tbl2[ws_vars], \(x) max(x, na.rm = TRUE), numeric(1)))
  )

  rip_sum <- if (length(rip_vars) > 0) {
    tibble(
      var = rip_vars,
      n_missing = colSums(is.na(tbl2[rip_vars])),
      min = suppressWarnings(vapply(tbl2[rip_vars], \(x) min(x, na.rm = TRUE), numeric(1))),
      max = suppressWarnings(vapply(tbl2[rip_vars], \(x) max(x, na.rm = TRUE), numeric(1)))
    )
  } else {
    tibble(note = "No riparian variables detected")
  }

  cov_levels <- if (length(covars) > 0) {
    purrr::map_dfr(covars, function(v) {
      x <- droplevels(tbl2[[v]])
      tibble(covariate = v, n_levels = nlevels(x), levels = paste(levels(x), collapse = ", "))
    })
  } else {
    tibble(note = "No covariates with >=2 levels")
  }

  list(
    n_rows = nrow(tbl2),
    n_cols = ncol(tbl2),
    names = names(tbl2),
    structure = capture.output(str(tbl2)),
    outcome_counts = out_counts,
    missing_top = miss_top,
    ws_summary = ws_sum,
    rip_summary = rip_sum,
    covar_levels = cov_levels
  )
}

woodland_pattern <- function(x) str_detect(x, regex("broadleaf|conifer|anc", ignore_case = TRUE))

predict_pos_prob <- function(fit_wf, new_data, positive_level) {
  predict(fit_wf, new_data = new_data, type = "prob") |>
    dplyr::pull(paste0(".pred_", positive_level))
}

fit_final_workflow <- function(df_model, best_params, outcome_name) {
  wf <- build_workflow(df_model, outcome_name) |>
    tune::finalize_workflow(best_params)
  fit(wf, data = df_model)
}

calc_ws_effects <- function(fit_wf, df_model, ws_use, ws_ref, outcome_name, probs = c(0.05, 0.95)) {
  pos_level <- levels(df_model[[outcome_name]])[2]

  purrr::map_dfr(ws_use, function(v) {
    x <- df_model[[v]]

    if (!is.numeric(x) || all(is.na(x))) {
      return(tibble(
        predictor = v,
        effect_prob_mean = NA_real_,
        effect_prob_median = NA_real_,
        effect_pct_median = NA_real_,
        direction = NA_character_,
        effect_note = "non-numeric or all NA"
      ))
    }

    qs <- quantile(x, probs = probs, na.rm = TRUE, names = FALSE)
    nd_lo <- df_model
    nd_hi <- df_model

    nd_lo[[v]] <- qs[1]
    nd_hi[[v]] <- qs[2]

    p_lo <- predict_pos_prob(fit_wf, nd_lo, pos_level)
    p_hi <- predict_pos_prob(fit_wf, nd_hi, pos_level)

    delta_prob <- p_hi - p_lo
    med_lo <- median(p_lo, na.rm = TRUE)
    med_hi <- median(p_hi, na.rm = TRUE)

    tibble(
      predictor = v,
      effect_prob_mean = mean(delta_prob, na.rm = TRUE),
      effect_prob_median = median(delta_prob, na.rm = TRUE),
      effect_pct_median = 100 * (med_hi - med_lo) / max(med_lo, 1e-6),
      direction = case_when(
        effect_prob_median > 0 ~ "positive",
        effect_prob_median < 0 ~ "negative",
        TRUE ~ "neutral"
      ),
      effect_note = paste0(
        "95th vs 5th percentile in ", v,
        " (", signif(qs[1], 4), " \u2192 ", signif(qs[2], 4),
        "); reference component = ", ws_ref
      )
    )
  })
}

calc_rip_effects <- function(fit_wf, df_model, predictors, outcome_name, probs = c(0.05, 0.95)) {
  pos_level <- levels(df_model[[outcome_name]])[2]

  purrr::map_dfr(predictors, function(v) {
    x <- df_model[[v]]

    if (!is.numeric(x) || all(is.na(x))) {
      return(tibble(
        predictor = v,
        effect_prob_mean = NA_real_,
        effect_prob_median = NA_real_,
        effect_pct_median = NA_real_,
        direction = NA_character_,
        effect_note = "non-numeric or all NA"
      ))
    }

    qs <- quantile(x, probs = probs, na.rm = TRUE, names = FALSE)
    nd_lo <- df_model
    nd_hi <- df_model

    nd_lo[[v]] <- qs[1]
    nd_hi[[v]] <- qs[2]

    p_lo <- predict_pos_prob(fit_wf, nd_lo, pos_level)
    p_hi <- predict_pos_prob(fit_wf, nd_hi, pos_level)

    delta_prob <- p_hi - p_lo
    med_lo <- median(p_lo, na.rm = TRUE)
    med_hi <- median(p_hi, na.rm = TRUE)

    tibble(
      predictor = v,
      effect_prob_mean = mean(delta_prob, na.rm = TRUE),
      effect_prob_median = median(delta_prob, na.rm = TRUE),
      effect_pct_median = 100 * (med_hi - med_lo) / max(med_lo, 1e-6),
      direction = case_when(
        effect_prob_median > 0 ~ "positive",
        effect_prob_median < 0 ~ "negative",
        TRUE ~ "neutral"
      ),
      effect_note = paste0(
        "95th vs 5th percentile: ",
        signif(qs[1], 4), " \u2192 ", signif(qs[2], 4)
      )
    )
  })
}

pretty_lc <- function(x) {
  x <- str_to_lower(x)
  x <- str_replace(x, "_ws$", "")
  x <- str_replace(x, "^lcm_", "")
  x <- str_replace(x, "^nfi_", "")
  x <- str_replace_all(x, c(
    "broadleaf" = "broadleaf woodland",
    "conifer" = "conifer woodland",
    "anc" = "ancient woodland",
    "urb" = "urban",
    "suburb" = "suburban",
    "impgrass" = "improved grassland",
    "arable" = "arable",
    "sngrass" = "semi-natural grassland",
    "peatland" = "peatland",
    "upland" = "upland",
    "fwater" = "freshwater"
  ))
  x <- str_replace_all(x, "_", " ")
  x <- str_squish(x)
  str_to_sentence(x)
}

############################################
########## INPUTS AND METADATA ###########
############################################

assert_true(file.exists(GPKG_PATH), paste0("Input GPKG not found: ", GPKG_PATH))
wfd <- st_read(GPKG_PATH, layer = LAYER_NAME, quiet = TRUE)
assert_true(inherits(wfd, "sf"), "Input layer did not read as an sf object.")
assert_true(nrow(wfd) > 0, "Input layer has zero rows.")

tbl <- wfd |> st_drop_geometry() |> clean_names()

ws_vars <- names(tbl) |> str_subset("^ws_")
rip_vars <- names(tbl) |> str_subset("_\\d+m$")

assert_true(OUTCOME_NAME %in% names(tbl), paste0("Outcome column missing: ", OUTCOME_NAME))
assert_true(length(ws_vars) > 0, "No catchment ws_* variables detected.")

covars_raw <- intersect("country", names(tbl))

keep <- !is.na(tbl[[OUTCOME_NAME]])
tbl2 <- tbl[keep, , drop = FALSE]
sf2  <- wfd[keep, ]

if (RUN_TEST) {
  set.seed(TEST_SEED)
  idx <- if (TEST_RANDOM) sample.int(nrow(tbl2), min(TEST_N, nrow(tbl2))) else seq_len(min(TEST_N, nrow(tbl2)))
  tbl2 <- tbl2[idx, , drop = FALSE]
  sf2  <- sf2[idx, ]
}

tbl2 <- tbl2 |>
  mutate(
    !!OUTCOME_NAME := factor(.data[[OUTCOME_NAME]], levels = c(FALSE, TRUE)),
    across(all_of(c(ws_vars, rip_vars)), ~ as.numeric(.x)),
    across(all_of(covars_raw), ~ as.factor(.x))
  )

assert_true(nlevels(tbl2[[OUTCOME_NAME]]) == 2, "Outcome does not have exactly 2 levels.")
assert_true(all(table(tbl2[[OUTCOME_NAME]]) > 0), "One outcome class is absent after filtering.")

covars <- if ("country" %in% covars_raw && nlevels(droplevels(tbl2$country)) >= 2) "country" else character(0)

#####################################
########## RUN SETTINGS #############
#####################################

RUN_NO_COUNTRY_SENSITIVITY <- TRUE

FIG_DIR_MAIN <- paste0(wd.source, "/figures")

dir.create(FIG_DIR_MAIN, recursive = TRUE, showWarnings = FALSE)

covars_with_country <- covars
covars_no_country <- setdiff(covars, "country")

#####################################
########## HELPER FUNCTIONS #########
#####################################

pretty_model_labels <- function(model_vec, has_country) {
  case_when(
    has_country & model_vec == "A_baseline" ~ "Country only",
    has_country & model_vec == "C_ws" ~ "Country + catchment",
    has_country & model_vec == "D_rip" ~ "Country + riparian",
    has_country & model_vec == "E_ws_rip" ~ "Country + catchment + riparian",
    !has_country & model_vec == "A_baseline" ~ "Baseline",
    !has_country & model_vec == "C_ws" ~ "Catchment only",
    !has_country & model_vec == "D_rip" ~ "Riparian only",
    !has_country & model_vec == "E_ws_rip" ~ "Catchment + riparian",
    TRUE ~ model_vec
  )
}

compare_scenarios <- function(res_with_country, res_no_country) {
  if (is.null(res_no_country)) return(NULL)

  full_join(
    res_with_country$perf_summary |>
      select(model, roc_auc_mean, brier_mean, log_loss_mean) |>
      rename_with(~ paste0(.x, "_with_country"), -model),
    res_no_country$perf_summary |>
      select(model, roc_auc_mean, brier_mean, log_loss_mean) |>
      rename_with(~ paste0(.x, "_no_country"), -model),
    by = "model"
  ) |>
    mutate(
      delta_roc_auc = roc_auc_mean_with_country - roc_auc_mean_no_country,
      delta_brier_improvement = brier_mean_no_country - brier_mean_with_country,
      delta_log_loss_improvement = log_loss_mean_no_country - log_loss_mean_with_country
    )
}

run_analysis_set <- function(tbl2, sf2, covars_use, outcome_name, ws_vars, rip_vars,
                             scenario_name = c("with_country", "no_country")) {

  scenario_name <- match.arg(scenario_name)
  has_country <- "country" %in% covars_use

  aud <- audit_data(tbl2, outcome_name, ws_vars, rip_vars, covars_use)

  perf_runs <- vector("list", REPEATS_PERF)
  imp_fold_runs <- vector("list", REPEATS_IMP)
  best_params_runs <- vector("list", REPEATS_PERF)

  for (r in seq_len(REPEATS_PERF)) {

    set.seed(1000 + r)

    sb <- blockCV::cv_spatial(
      x = sf2,
      column = outcome_name,
      k = K_FOLDS,
      size = BLOCK_SIZE_M,
      selection = "random",
      iteration = 200,
      progress = FALSE
    )

    fold_id <- sb$folds_ids
    assert_true(length(fold_id) == nrow(tbl2), "fold_id length mismatch with modelling table.")

    dfs <- build_models(tbl2, covars_use, ws_vars, rip_vars, outcome_name)

    has_rip <- !is.null(dfs$df_D)
    has_ws_rip <- !is.null(dfs$df_E)

    if (is_null_model(dfs$df_A, outcome_name)) {
      message("Running A_baseline in scenario '", scenario_name, "' as an intercept-only null model.")
    }

    folds_A <- make_manual_folds(dfs$df_A, fold_id, K_FOLDS)
    folds_C <- make_manual_folds(dfs$df_C, fold_id, K_FOLDS)

    folds_D <- if (has_rip) make_manual_folds(dfs$df_D, fold_id, K_FOLDS) else NULL
    folds_E <- if (has_ws_rip) make_manual_folds(dfs$df_E, fold_id, K_FOLDS) else NULL

    res_A <- if (is_null_model(dfs$df_A, outcome_name)) {
      run_null_model(dfs$df_A, folds_A, "A_baseline", outcome_name)
    } else {
      run_tuned_model(dfs$df_A, folds_A, "A_baseline", outcome_name)
    }

    res_C <- run_tuned_model(dfs$df_C, folds_C, "C_ws", outcome_name)

    res_D <- if (has_rip) {
      run_tuned_model(dfs$df_D, folds_D, "D_rip", outcome_name)
    } else {
      NULL
    }

    res_E <- if (has_ws_rip) {
      run_tuned_model(dfs$df_E, folds_E, "E_ws_rip", outcome_name)
    } else {
      NULL
    }

    best_params_runs[[r]] <- bind_rows(
      tibble(
        repeat_id = r,
        model = res_A$label,
        penalty = res_A$best$penalty,
        mixture = res_A$best$mixture
      ),
      tibble(
        repeat_id = r,
        model = res_C$label,
        penalty = res_C$best$penalty,
        mixture = res_C$best$mixture
      ),
      if (!is.null(res_D)) tibble(
        repeat_id = r,
        model = res_D$label,
        penalty = res_D$best$penalty,
        mixture = res_D$best$mixture
      ) else NULL,
      if (!is.null(res_E)) tibble(
        repeat_id = r,
        model = res_E$label,
        penalty = res_E$best$penalty,
        mixture = res_E$best$mixture
      ) else NULL
    )

    perf_runs[[r]] <- bind_rows(
      tibble(
        repeat_id = r, model = res_A$label,
        roc_auc  = res_A$metrics |> filter(.metric == "roc_auc") |> pull(mean),
        brier    = res_A$metrics |> filter(.metric == "brier_class") |> pull(mean),
        log_loss = res_A$metrics |> filter(.metric == "mn_log_loss") |> pull(mean)
      ),
      tibble(
        repeat_id = r, model = res_C$label,
        roc_auc  = res_C$metrics |> filter(.metric == "roc_auc") |> pull(mean),
        brier    = res_C$metrics |> filter(.metric == "brier_class") |> pull(mean),
        log_loss = res_C$metrics |> filter(.metric == "mn_log_loss") |> pull(mean)
      ),
      if (!is.null(res_D)) tibble(
        repeat_id = r, model = res_D$label,
        roc_auc  = res_D$metrics |> filter(.metric == "roc_auc") |> pull(mean),
        brier    = res_D$metrics |> filter(.metric == "brier_class") |> pull(mean),
        log_loss = res_D$metrics |> filter(.metric == "mn_log_loss") |> pull(mean)
      ) else NULL,
      if (!is.null(res_E)) tibble(
        repeat_id = r, model = res_E$label,
        roc_auc  = res_E$metrics |> filter(.metric == "roc_auc") |> pull(mean),
        brier    = res_E$metrics |> filter(.metric == "brier_class") |> pull(mean),
        log_loss = res_E$metrics |> filter(.metric == "mn_log_loss") |> pull(mean)
      ) else NULL
    )

    if (r <= REPEATS_IMP) {
      imp_parts <- list()

      imp_parts[["C_ws"]] <- perm_importance_auc_fold(
        df_model = dfs$df_C,
        folds = folds_C,
        best_params = res_C$best,
        predictors = dfs$ws_use,
        outcome_name = outcome_name,
        n_perm = N_PERM_WS
      ) |>
        mutate(repeat_id = r, model = "C_ws")

      if (has_rip) {
        imp_parts[["D_rip"]] <- perm_importance_auc_fold(
          df_model = dfs$df_D,
          folds = folds_D,
          best_params = res_D$best,
          predictors = rip_vars,
          outcome_name = outcome_name,
          n_perm = N_PERM_RIP
        ) |>
          mutate(repeat_id = r, model = "D_rip")
      }

      imp_fold_runs[[r]] <- bind_rows(imp_parts)
    }
  }

  best_params_df <- bind_rows(best_params_runs)

  best_params_final <- best_params_df |>
    count(model, penalty, mixture, sort = TRUE) |>
    group_by(model) |>
    slice_max(n, n = 1, with_ties = FALSE) |>
    ungroup()

  perf_df <- bind_rows(perf_runs)
  imp_fold_df <- bind_rows(imp_fold_runs)

  perf_summary <- perf_df |>
    group_by(model) |>
    summarise(
      repeats = n_distinct(repeat_id),
      roc_auc_mean = mean(roc_auc, na.rm = TRUE),
      roc_auc_sd   = sd(roc_auc, na.rm = TRUE),
      brier_mean   = mean(brier, na.rm = TRUE),
      brier_sd     = sd(brier, na.rm = TRUE),
      log_loss_mean = mean(log_loss, na.rm = TRUE),
      log_loss_sd   = sd(log_loss, na.rm = TRUE),
      .groups = "drop"
    ) |>
    arrange(desc(roc_auc_mean), brier_mean)

  imp_summary <- imp_fold_df |>
    group_by(model, predictor) |>
    summarise(
      delta_auc_mean = mean(delta_auc, na.rm = TRUE),
      delta_auc_sd   = sd(delta_auc, na.rm = TRUE),
      .groups = "drop"
    ) |>
    arrange(model, delta_auc_mean)

  imp_top <- imp_summary |>
    group_by(model) |>
    slice_head(n = 30) |>
    ungroup()

  imp_woodland <- imp_summary |>
    filter(woodland_pattern(predictor)) |>
    arrange(model, delta_auc_mean)

  dfs_final <- build_models(tbl2, covars_use, ws_vars, rip_vars, outcome_name)

  best_C <- best_params_final |>
    filter(model == "C_ws") |>
    select(penalty, mixture)

  fit_C_final <- fit_final_workflow(
    df_model = dfs_final$df_C,
    best_params = best_C,
    outcome_name = outcome_name
  )

  ws_effect_df <- calc_ws_effects(
    fit_wf = fit_C_final,
    df_model = dfs_final$df_C,
    ws_use = dfs_final$ws_use,
    ws_ref = dfs_final$ws_ref,
    outcome_name = outcome_name,
    probs = c(0.05, 0.95)
  )

  effect_plot_df_C <- imp_summary |>
    filter(model == "C_ws") |>
    left_join(ws_effect_df, by = "predictor") |>
    mutate(
      land_cover = pretty_lc(predictor),
      importance_auc = -delta_auc_mean
    )

  effect_plot_df_D <- NULL

  has_rip_final <- !is.null(dfs_final$df_D)

  if (has_rip_final) {
    best_D <- best_params_final |>
      filter(model == "D_rip") |>
      select(penalty, mixture)

    fit_D_final <- fit_final_workflow(
      df_model = dfs_final$df_D,
      best_params = best_D,
      outcome_name = outcome_name
    )

    rip_effect_df <- calc_rip_effects(
      fit_wf = fit_D_final,
      df_model = dfs_final$df_D,
      predictors = rip_vars,
      outcome_name = outcome_name
    )

    effect_plot_df_D <- imp_summary |>
      filter(model == "D_rip") |>
      left_join(rip_effect_df, by = "predictor") |>
      mutate(
        land_cover = pretty_lc(predictor),
        importance_auc = -delta_auc_mean
      )
  }

  list(
    scenario_name = scenario_name,
    has_country = has_country,
    covars_use = covars_use,
    aud = aud,
    perf_summary = perf_summary,
    imp_summary = imp_summary,
    imp_top = imp_top,
    imp_woodland = imp_woodland,
    best_params_final = best_params_final,
    effect_plot_df_C = effect_plot_df_C,
    effect_plot_df_D = effect_plot_df_D,
    scatter_report_table = make_scatter_report_table(list(
      effect_plot_df_C = effect_plot_df_C,
      effect_plot_df_D = effect_plot_df_D
    ))
  )
}

append_report_section <- function(lines, res, section_title) {
  lines <- write_block(lines, "--------------------------------------------------")
  lines <- write_block(lines, section_title)
  lines <- write_block(lines, paste0("Covariates included: ", if (length(res$covars_use) == 0) "NONE" else paste(res$covars_use, collapse = ", ")))

  lines <- write_block(lines, "Data audit:")
  lines <- write_block(lines, "Dimensions:", c(
    paste0(" - rows: ", res$aud$n_rows),
    paste0(" - cols: ", res$aud$n_cols)
  ))
  lines <- write_block(lines, "Outcome balance:", capture.output(print(res$aud$outcome_counts)))
  lines <- write_block(lines, "Covariate levels:", capture.output(print(res$aud$covar_levels)))

  if (!("country" %in% res$covars_use)) {
    lines <- write_block(
      lines,
      "Note: In this scenario, A_baseline is an intercept-only null model (no covariates), so land-cover models are evaluated against the overall prevalence baseline rather than against a country-only model."
    )
  }

  lines <- write_block(lines, "Best tuning parameters:", capture.output(print(res$best_params_final)))

  lines <- write_block(lines, "Model comparison (mean ± SD across performance repeats):",
                       capture.output(print(res$perf_summary)))

  lines <- write_block(lines, "Permutation importance (AUC change; more negative = more important):")
  lines <- write_block(lines, "Top 30 predictors per model:", capture.output(print(res$imp_top)))
  lines <- write_block(lines, "Woodland-only predictors:",
                       if (nrow(res$imp_woodland) > 0) capture.output(print(res$imp_woodland)) else "NONE FOUND")
  lines <- write_block(lines, "Full permutation table:", capture.output(print(res$imp_summary)))

  lines <- write_block(
    lines,
    "Catchment-scale predicted effects (95th vs 5th percentile):",
    capture.output(print(
      res$effect_plot_df_C |>
        mutate(effect_pp_median = effect_prob_median * 100) |>
        select(predictor, land_cover, importance_auc, effect_prob_mean, effect_prob_median,
               effect_pp_median, direction, effect_note) |>
        arrange(desc(importance_auc))
    ))
  )

  if (!is.null(res$effect_plot_df_D)) {
    lines <- write_block(
      lines,
      "Riparian-scale predicted effects (95th vs 5th percentile):",
      capture.output(print(
        res$effect_plot_df_D |>
          mutate(effect_pp_median = effect_prob_median * 100) |>
          select(predictor, land_cover, importance_auc, effect_prob_mean, effect_prob_median,
                 effect_pp_median, direction, effect_note) |>
          arrange(desc(importance_auc))
      ))
    )
  }

  if (all(c("importance_auc", "effect_pp") %in% names(res$scatter_report_table))) {
    lines <- write_block(
      lines,
      "Scatterplot point values used in the summary figures:",
      capture.output(print(
        res$scatter_report_table |>
          mutate(
            importance_auc = round(importance_auc, 4),
            effect_pp = round(effect_pp, 2)
          )
      ))
    )
  } else {
    lines <- write_block(
      lines,
      "Scatterplot point values used in the summary figures:",
      capture.output(print(res$scatter_report_table))
    )
  }

  lines
}

classify_land_cover <- function(x) {
  case_when(
    str_detect(x, regex("(^|_)anc($|_)", ignore_case = TRUE)) ~ "Ancient woodland",
    str_detect(x, regex("broadleaf", ignore_case = TRUE)) ~ "Broadleaf woodland",
    str_detect(x, regex("conifer", ignore_case = TRUE)) ~ "Conifer woodland",
    str_detect(x, regex("arable", ignore_case = TRUE)) ~ "Arable",
    str_detect(x, regex("impgrass|improved grassland", ignore_case = TRUE)) ~ "Improved grassland",
    str_detect(x, regex("(^|_)urb($|_)|urban", ignore_case = TRUE)) ~ "Urban",
    str_detect(x, regex("suburb|suburban", ignore_case = TRUE)) ~ "Suburban",
    str_detect(x, regex("sngrass|semi-natural grassland", ignore_case = TRUE)) ~ "Semi-natural grassland",
    str_detect(x, regex("peatland", ignore_case = TRUE)) ~ "Peatland",
    str_detect(x, regex("upland", ignore_case = TRUE)) ~ "Upland",
    str_detect(x, regex("fwater|freshwater", ignore_case = TRUE)) ~ "Freshwater",
    TRUE ~ "Other"
  )
}

land_class_levels <- c(
  "Ancient woodland", "Arable", "Semi-natural grassland",
  "Broadleaf woodland", "Improved grassland", "Peatland",
  "Conifer woodland", "Urban", "Upland",
  "__blank__", "Suburban", "Freshwater"
)

legend_labels <- c(
  "Ancient woodland", "Arable", "Semi-natural grassland",
  "Broadleaf woodland", "Improved grassland", "Peatland",
  "Conifer woodland", "Urban", "Upland",
  "", "Suburban", "Freshwater"
)

shape_vals <- c(
  "Ancient woodland"       = 15,
  "Broadleaf woodland"     = 17,
  "Conifer woodland"       = 18,
  "Arable"                 = 16,
  "Improved grassland"     = 8,
  "Urban"                  = 7,
  "Suburban"               = 4,
  "Semi-natural grassland" = 2,
  "Peatland"               = 6,
  "Upland"                 = 3,
  "Freshwater"             = 18,
  "__blank__"              = NA
)

class_cols <- c(
  "Ancient woodland"       = "#1B7837",
  "Broadleaf woodland"     = "#5AAE61",
  "Conifer woodland"       = "#00441B",
  "Arable"                 = "#A6611A",
  "Improved grassland"     = "#DF8F44",
  "Urban"                  = "#000000",
  "Suburban"               = "#000000",
  "Semi-natural grassland" = "#6A3D9A",
  "Peatland"               = "#6A3D9A",
  "Upland"                 = "#6A3D9A",
  "Freshwater"             = "#1F78B4",
  "__blank__"              = NA
)

make_importance_effect_df <- function(res) {

  df_c <- res$effect_plot_df_C |>
    mutate(
      scale = "Catchment scale",
      lc_base = classify_land_cover(predictor)
    ) |>
    filter(lc_base != "Other")

  df_d <- if (!is.null(res$effect_plot_df_D)) {
    res$effect_plot_df_D |>
      mutate(
        scale = "Riparian scale",
        lc_base = classify_land_cover(predictor)
      ) |>
      filter(lc_base != "Other") |>
      group_by(lc_base) |>
      slice_max(order_by = importance_auc, n = 1, with_ties = FALSE) |>
      ungroup()
  } else {
    NULL
  }

  df <- bind_rows(df_c, df_d)

  if (!("land_cover" %in% names(df))) {
    df <- df |> mutate(land_cover = pretty_lc(predictor))
  }

  df |>
    mutate(
      scale = factor(scale, levels = c("Catchment scale", "Riparian scale")),
      land_class = factor(lc_base, levels = land_class_levels),
      effect_pp = effect_prob_median * 100
    ) |>
    select(-lc_base)
}

make_scatter_report_table <- function(res) {

  df <- make_importance_effect_df(res)

  if (nrow(df) == 0) {
    return(tibble(note = "No scatterplot values available"))
  }

  df |>
    mutate(
      land_cover_class = as.character(land_class),
      spatial_scale = as.character(scale)
    ) |>
    select(
      spatial_scale,
      land_cover_class,
      predictor,
      land_cover,
      importance_auc,
      effect_pp,
      direction,
      effect_note
    ) |>
    arrange(spatial_scale, desc(importance_auc), land_cover_class, predictor)
}

plot_importance_vs_effect_faceted <- function(
    df,
    title_text = "(b) Statistical support vs ecological importance",
    show_legend = TRUE,
    y_limits = NULL
) {

  BASE_SIZE   <- 17
  TITLE_SIZE  <- 20
  STRIP_SIZE  <- 18
  AXIS_SIZE   <- 16
  TICK_SIZE   <- 14.5
  LEGEND_SIZE <- 14

  ymax <- suppressWarnings(max(abs(df$effect_pp), na.rm = TRUE))
  if (!is.finite(ymax)) ymax <- 10
  ymax <- max(ymax, 10)

  if (is.null(y_limits)) {
    y_limits <- c(-ymax, ymax)
  }

  ggplot(df, aes(x = importance_auc, y = effect_pp)) +
    annotate(
      "rect",
      xmin = 0, xmax = Inf,
      ymin = 0, ymax = Inf,
      fill = "#D9F0D3", alpha = 0.18
    ) +
    annotate(
      "rect",
      xmin = 0, xmax = Inf,
      ymin = -Inf, ymax = 0,
      fill = "#FDDDD7", alpha = 0.18
    ) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey70") +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey70") +
    geom_point(
      aes(colour = land_class, shape = land_class),
      size = 5.6, stroke = 1.2
    ) +
    facet_wrap(~ scale, nrow = 1) +
    scale_colour_manual(
      values = class_cols,
      limits = land_class_levels,
      drop = FALSE,
      labels = legend_labels,
      guide = guide_legend(
        ncol = 3,
        byrow = TRUE,
        override.aes = list(size = 5.5)
      )
    ) +
    scale_shape_manual(
      values = shape_vals,
      limits = land_class_levels,
      drop = FALSE,
      labels = legend_labels,
      guide = guide_legend(
        ncol = 3,
        byrow = TRUE,
        override.aes = list(size = 5.5)
      )
    ) +
    coord_cartesian(ylim = y_limits) +
    labs(
      title = title_text,
      x = "Statistical support (AUC loss when permuted)",
      y = "Ecological importance\n(predicted % change in probability\nof good ecological condition)",
      colour = NULL,
      shape = NULL
    ) +
    theme_minimal(base_size = BASE_SIZE) +
    theme(
      plot.title.position = "plot",
      plot.title = element_text(face = "bold", size = TITLE_SIZE, margin = margin(b = 10)),
      panel.grid.minor = element_blank(),
      strip.text = element_text(size = STRIP_SIZE, face = "plain"),
      legend.position = if (show_legend) "bottom" else "none",
      legend.box = "horizontal",
      legend.direction = "horizontal",
      legend.spacing.x = unit(0.28, "cm"),
      legend.spacing.y = unit(0.02, "cm"),
      legend.key.width = unit(1.0, "cm"),
      legend.key.height = unit(0.65, "cm"),
      legend.margin = margin(t = 5, r = 0, b = 0, l = 0),
      legend.box.margin = margin(0, 0, 0, 0),
      legend.text = element_text(size = LEGEND_SIZE),
      axis.title.x = element_text(size = AXIS_SIZE, margin = margin(t = 10)),
      axis.title.y = element_text(size = AXIS_SIZE, margin = margin(r = 1)),
      axis.text = element_text(size = TICK_SIZE, colour = "grey15"),
      plot.margin = margin(4, 10, 4, 2)
    )
}

make_top_perf_plot_original <- function(res_with_country, res_no_country) {

  BASE_SIZE   <- 17
  TITLE_SIZE  <- 20
  AXIS_SIZE   <- 16
  TICK_SIZE   <- 14.5

  theme_top <- function() {
    theme_minimal(base_size = BASE_SIZE) +
      theme(
        plot.title.position = "plot",
        plot.title = element_text(face = "bold", size = TITLE_SIZE, margin = margin(b = 10)),
        axis.title.x = element_text(size = AXIS_SIZE, margin = margin(t = 10)),
        axis.title.y = element_blank(),
        axis.text.x = element_text(size = TICK_SIZE, colour = "grey15"),
        axis.text.y = element_text(size = TICK_SIZE, colour = "grey15", face = "plain"),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = "grey88", linewidth = 0.9),
        plot.margin = margin(12, 12, 6, 12)
      )
  }

  perf_combined <- bind_rows(
    res_no_country$perf_summary |>
      mutate(
        model_label = case_when(
          model == "A_baseline" ~ "Baseline",
          model == "C_ws" ~ "Catchment only",
          model == "D_rip" ~ "Riparian only",
          model == "E_ws_rip" ~ "Catchment + riparian",
          TRUE ~ model
        )
      ),
    res_with_country$perf_summary |>
      mutate(
        model_label = case_when(
          model == "A_baseline" ~ "Country only",
          model == "C_ws" ~ "Country + catchment",
          model == "D_rip" ~ "Country + riparian",
          model == "E_ws_rip" ~ "Country + catchment + riparian",
          TRUE ~ model
        )
      )
  ) |>
    filter(!is.na(model_label)) |>
    mutate(
      model_label = factor(
        model_label,
        levels = rev(c(
          "Baseline",
          "Catchment only",
          "Riparian only",
          "Catchment + riparian",
          "Country only",
          "Country + catchment",
          "Country + riparian",
          "Country + catchment + riparian"
        ))
      )
    )

  x_min <- min(perf_combined$roc_auc_mean - perf_combined$roc_auc_sd, na.rm = TRUE) - 0.01
  x_max <- max(perf_combined$roc_auc_mean + perf_combined$roc_auc_sd, na.rm = TRUE) + 0.01

  ggplot(perf_combined, aes(x = roc_auc_mean, y = model_label)) +
    geom_errorbar(
      aes(xmin = roc_auc_mean - roc_auc_sd, xmax = roc_auc_mean + roc_auc_sd),
      width = 0.12, linewidth = 1.1, colour = "grey35",
      orientation = "y"
    ) +
    geom_point(size = 4.8, colour = "grey10") +
    coord_cartesian(xlim = c(x_min, x_max), clip = "off") +
    labs(
      title = "(a) Model performance by spatial scale",
      x = "Statistical support (AUC: mean ± SD across spatial cross-validation repeats)"
    ) +
    theme_top()
}

make_summary_figures <- function(res_with_country, res_no_country, fig_dir, stem_suffix = "_combined_summary") {

  stopifnot(!is.null(res_with_country))
  stopifnot(!is.null(res_no_country))

  p_top <- make_top_perf_plot_original(res_with_country, res_no_country)

  plot_df_no_country <- make_importance_effect_df(res_no_country)
  plot_df_with_country <- make_importance_effect_df(res_with_country)

  stopifnot(nrow(plot_df_no_country) > 0)
  stopifnot(nrow(plot_df_with_country) > 0)

  p_mid <- plot_importance_vs_effect_faceted(
    df = plot_df_no_country,
    title_text = "(b) Statistical support vs ecological importance (excluding country)",
    show_legend = FALSE,
    y_limits = NULL
  )

  p_bottom <- plot_importance_vs_effect_faceted(
    df = plot_df_with_country,
    title_text = "(c) Statistical support vs ecological importance (including country)",
    show_legend = TRUE,
    y_limits = c(-20, 20)
  )

  spacer <- ggplot() + theme_void()

  combined_fig <- cowplot::plot_grid(
    p_top,
    spacer,
    p_mid,
    spacer,
    p_bottom,
    ncol = 1,
    align = "none",
    rel_heights = c(1.8, 0.06, 3.0, 0.06, 3.6)
  )

  fig_path <- file.path(fig_dir, paste0(SCRIPT_STEM, stem_suffix, ".png"))

  ggsave(
    fig_path,
    combined_fig,
    width = 13.2,
    height = 21.5,
    dpi = 400,
    bg = "white"
  )
}

#####################################
########## RUN ANALYSES #############
#####################################

res_with_country <- run_analysis_set(
  tbl2 = tbl2,
  sf2 = sf2,
  covars_use = covars_with_country,
  outcome_name = OUTCOME_NAME,
  ws_vars = ws_vars,
  rip_vars = rip_vars,
  scenario_name = "with_country"
)

res_no_country <- NULL
if (RUN_NO_COUNTRY_SENSITIVITY) {
  res_no_country <- run_analysis_set(
    tbl2 = tbl2,
    sf2 = sf2,
    covars_use = covars_no_country,
    outcome_name = OUTCOME_NAME,
    ws_vars = ws_vars,
    rip_vars = rip_vars,
    scenario_name = "no_country"
  )
}

scenario_compare <- compare_scenarios(res_with_country, res_no_country)

###########################################
########## WRITE ONE OUTPUT FILE ##########
###########################################

lines <- character(0)

lines <- write_block(lines, "=============================================")
lines <- write_block(lines, "FINAL LAND-COVER IMPORTANCE SUMMARY")
lines <- write_block(lines, paste0("Generated: ", as.character(Sys.time())))
lines <- write_block(lines, paste0("Script stem: ", SCRIPT_STEM))
lines <- write_block(lines, paste0("Output: ", OUT_TXT))
lines <- write_block(lines, paste0("Input: ", GPKG_PATH, " | layer: ", LAYER_NAME))
lines <- write_block(lines, "=============================================")

lines <- write_block(lines, "MODEL SETTINGS:", c(
  paste0(" - Spatial CV: ", K_FOLDS, " folds; block size ", BLOCK_SIZE_M, " m"),
  paste0(" - Performance repeats: ", REPEATS_PERF),
  paste0(" - Importance repeats: ", REPEATS_IMP),
  paste0(" - Tuning grid: penalty levels ", PENALTY_LEVELS, ", mixture levels ", MIXTURE_LEVELS, ", penalty range [", PENALTY_RANGE[1], ", ", PENALTY_RANGE[2], "]"),
  paste0(" - Permutations: ws ", N_PERM_WS, ", rip ", N_PERM_RIP),
  paste0(" - No-country sensitivity run: ", RUN_NO_COUNTRY_SENSITIVITY)
))

lines <- write_block(
  lines,
  "INTERPRETATION NOTE:",
  "Predicted effect summaries represent model-implied changes in predicted probability for high-vs-low predictor values (95th vs 5th percentile). These are associative prediction summaries, not causal effect estimates."
)

lines <- append_report_section(lines, res_with_country, "PRIMARY ANALYSIS: WITH COUNTRY")
if (!is.null(res_no_country)) {
  lines <- append_report_section(lines, res_no_country, "SENSITIVITY ANALYSIS: WITHOUT COUNTRY")
}

if (!is.null(scenario_compare)) {
  lines <- write_block(
    lines,
    "SCENARIO COMPARISON NOTE:",
    "A_baseline is country-only in the primary analysis and intercept-only in the no-country sensitivity analysis."
  )

  lines <- write_block(lines, "SCENARIO COMPARISON: WITH COUNTRY VS WITHOUT COUNTRY",
                       capture.output(print(scenario_compare)))
}

lines <- write_block(lines, "Session info:", capture.output(sessionInfo()))

writeLines(lines, OUT_TXT)
cat("DONE. Wrote ONE file:\n", OUT_TXT, "\n")

############################################
########## FIGURE OUTPUT ###################
############################################

if (!is.null(res_no_country)) {
  make_summary_figures(
    res_with_country = res_with_country,
    res_no_country = res_no_country,
    fig_dir = FIG_DIR_MAIN,
    stem_suffix = "_combined_summary"
  )
}

cat("Saved combined summary figure to:\n", FIG_DIR_MAIN, "\n")
