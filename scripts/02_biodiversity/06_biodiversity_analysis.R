# ==============================================================================
# From Trees to Seas: analysis scripts
#
# Script: 06_biodiversity_analysis.R
# Stage: Biodiversity workflow
#
# Purpose:
#   Runs the biodiversity GAM analyses for plankton, benthic invertebrates and fish.
#
# Main inputs:
#   Taxon-specific biodiversity data, taxa metadata and sample-level covariate GeoPackages.
#
# Main outputs:
#   Biodiversity model reports, figures and analysis outputs.
#
# Notes:
#   The two uploaded test_drop sensitivity scripts are intentionally excluded from this GitHub-ready set.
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
  library(terra)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
  library(stringr)
  library(lubridate)
  library(mgcv)
  library(gratia)
  library(cowplot)
  library(openxlsx)
library(future.apply)
})

theme_set(theme_minimal())
sf::sf_use_s2(FALSE)

terra_tmp <- file.path(tempdir(), "terra_tmp")
dir.create(terra_tmp, showWarnings = FALSE, recursive = TRUE)
terraOptions(progress = 1, memfrac = 0.6, tempdir = terra_tmp)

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
  # Input directories (still read from wd.main like your original)
  wd_main = "C:/Users/benph/Desktop/GIS/OFL_outputs/",
  wd_gis  = "C:/Users/benph/Desktop/GIS/",

  # Output directories (ONLY written here)
  report_dir = paste0(wd.source, "/reports"),
  fig_dir    = paste0(wd.source, "/figures"),
  out_dir    = paste0(wd.source, "/analysis_outputs"),

  # Modes
  taxa_mode = "all",   # plankton/inverts/fish/all
  response_variable = "SPP_RICH",

  fish_subset_responses = c(
    "SPP_RICH_UKconcern",
    "SPP_RICH_commercial",
    "SPP_RICH_estuary_resident",
    "SPP_RICH_migratory_estuary"
  ),

  # Optional quick run (for speed testing)
  run_quick = FALSE,
  quick_n   = 3000,

  # Parallel screening (AIC-only) — keep simple & stable
  use_parallel = FALSE,
  n_workers    = 2,

  # Spatial control
  run_spatial_sensitivity = TRUE,
  primary_spatial_mode    = "smooth",   # main reported model
  sensitivity_spatial_modes = c("none", "grid"),  # extra checks only
  grid_m = 10000,         # 10 km grid
  k_space_primary = 60,
  k_space_sensitivity = c(40, 80, 160),

  # Modelling choices
  method_fit = "fREML",
  discrete   = TRUE,

  # Reporting / plots
  plot_eda = TRUE,        # you can set FALSE
  top_n_importance = 18,   # for summary bar plot
  report_n_parts = 2
)

prefix_tag <- "2_A_"

dir.create(cfg$report_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(cfg$fig_dir,    showWarnings = FALSE, recursive = TRUE)
dir.create(cfg$out_dir,    showWarnings = FALSE, recursive = TRUE)

cfg$report_dir_sens <- file.path(cfg$report_dir, "sensitivity_analyses")
cfg$fig_dir_sens    <- file.path(cfg$fig_dir, "sensitivity_analyses")
cfg$out_dir_sens    <- file.path(cfg$out_dir, "sensitivity_analyses")
cfg$rds_dir         <- file.path(cfg$out_dir, "rds")

dir.create(cfg$report_dir_sens, showWarnings = FALSE, recursive = TRUE)
dir.create(cfg$fig_dir_sens,    showWarnings = FALSE, recursive = TRUE)
dir.create(cfg$out_dir_sens,    showWarnings = FALSE, recursive = TRUE)
dir.create(cfg$rds_dir,         showWarnings = FALSE, recursive = TRUE)

taxa_modes <- if (identical(cfg$taxa_mode, "all")) c("plankton", "inverts", "fish") else cfg$taxa_mode

cfg$spatial_modes <- if (isTRUE(cfg$run_spatial_sensitivity)) {
  unique(c(cfg$primary_spatial_mode, cfg$sensitivity_spatial_modes))
} else {
  cfg$primary_spatial_mode
}

get_response_vars <- function(taxa_mode, cfg) {
  if (identical(taxa_mode, "fish")) {
    c("SPP_RICH", cfg$fish_subset_responses)
  } else {
    "SPP_RICH"
  }
}

response_tag <- function(x) {
  if (identical(x, "SPP_RICH")) {
    "SPPRICH"
  } else {
    sub("^SPP_RICH_", "", x)
  }
}

spatial_tag <- function(sp_mode, k_val = NA) {
  if (identical(sp_mode, "smooth")) {
    paste0("k", k_val)
  } else {
    sp_mode
  }
}

legend_levels <- c(
  "Ancient woodland",
  "Arable",
  "Semi-natural grassland",
  "Broadleaf woodland",
  "Improved grassland",
  "Peatland",
  "Conifer woodland",
  "Urban",
  "Upland",
  "__blank__",
  "Suburban",
  "Freshwater"
)

legend_labels <- c(
  "Ancient woodland",
  "Arable",
  "Semi-natural grassland",
  "Broadleaf woodland",
  "Improved grassland",
  "Peatland",
  "Conifer woodland",
  "Urban",
  "Upland",
  "",
  "Suburban",
  "Freshwater"
)

panel_levels <- c(
  "Ancient woodland",
  "Broadleaf woodland",
  "Conifer woodland",
  "Arable",
  "Improved grassland",
  "Semi-natural grassland",
  "Suburban",
  "Urban",
  "Freshwater",
  "Peatland",
  "Upland"
)

shape_vals <- c(
  "Ancient woodland"       = 15,
  "Broadleaf woodland"     = 17,
  "Conifer woodland"       = 18,
  "Arable"                 = 16,
  "Improved grassland"     = 8,
  "Urban"                  = 4,
  "Suburban"               = 7,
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

plot_scale_scatter_panel <- function(
    df,
    title_text = "",
    show_x_title = TRUE,
    show_y_title = TRUE,
    x_title_text = "Statistical support (ΔAIC improvement vs baseline)",
    y_title_text = "Ecological importance\n(predicted change in number of taxa)",
    y_limits = NULL,
    x_limits = NULL
) {

  df <- df |>
    dplyr::mutate(
      land_class = factor(as.character(land_class), levels = legend_levels)
    )

  ggplot2::ggplot(
    df,
    ggplot2::aes(
      x = deltaAIC_improve,
      y = y_plot,
      colour = land_class,
      shape  = land_class
    )
  ) +
    ggplot2::annotate(
      "rect",
      xmin = 10, xmax = Inf,
      ymin = 0, ymax = Inf,
      fill = "#D9F0D3", alpha = 0.18
    ) +
    ggplot2::annotate(
      "rect",
      xmin = 10, xmax = Inf,
      ymin = -Inf, ymax = 0,
      fill = "#FDDDD7", alpha = 0.18
    ) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey70") +
    ggplot2::geom_vline(xintercept = 10, linetype = "dashed", colour = "grey70") +
    ggplot2::geom_point(size = 5.6, stroke = 1.2, na.rm = TRUE) +
    ggplot2::facet_wrap(~ lcscale_plot, nrow = 1) +
    ggplot2::scale_colour_manual(
      values = class_cols,
      limits = legend_levels,
      breaks = panel_levels,
      drop = FALSE,
      name = NULL
    ) +
    ggplot2::scale_shape_manual(
      values = shape_vals,
      limits = legend_levels,
      breaks = panel_levels,
      drop = FALSE,
      name = NULL
    ) +
    ggplot2::coord_cartesian(
      xlim = x_limits,
      ylim = y_limits,
      clip = "off"
    ) +
    ggplot2::labs(
      title = title_text,
      x = if (show_x_title) x_title_text else NULL,
      y = if (show_y_title) y_title_text else NULL
    ) +
    ggplot2::theme_minimal(base_size = 17) +
    ggplot2::theme(
      plot.title.position = "plot",
      plot.title = ggplot2::element_text(face = "bold", size = 20, margin = ggplot2::margin(b = 12)),
      panel.grid.minor = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(size = 17, face = "plain"),
      legend.position = "none",
      axis.title.x = ggplot2::element_text(size = 16, margin = ggplot2::margin(t = 10)),
      axis.title.y = ggplot2::element_text(size = 16, margin = ggplot2::margin(r = 6)),
      axis.text = ggplot2::element_text(size = 14.5, colour = "grey15"),
      plot.margin = ggplot2::margin(8, 18, 8, 10)
    )
}

make_legend_plot <- function() {

  legend_df <- tibble::tibble(
    land_class = factor(legend_levels, levels = legend_levels),
    x = seq_along(legend_levels),
    y = 1
  )

  ggplot2::ggplot(legend_df, ggplot2::aes(x = x, y = y, colour = land_class, shape = land_class)) +
    ggplot2::geom_point(size = 5.8, stroke = 1.2, alpha = 0) +
    ggplot2::scale_colour_manual(
      values = class_cols,
      limits = legend_levels,
      breaks = legend_levels,
      labels = legend_labels,
      drop = FALSE,
      name = NULL,
      guide = ggplot2::guide_legend(
        ncol = 3,
        byrow = TRUE,
        override.aes = list(
          alpha = c(rep(1, 9), 0, 1, 1),
          size = 5.8
        )
      )
    ) +
    ggplot2::scale_shape_manual(
      values = shape_vals,
      limits = legend_levels,
      breaks = legend_levels,
      labels = legend_labels,
      drop = FALSE,
      name = NULL
    ) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::theme_void() +
    ggplot2::theme(
      legend.position = "bottom",
      legend.box = "horizontal",
      legend.direction = "horizontal",
      legend.spacing.x = grid::unit(0.85, "cm"),
      legend.spacing.y = grid::unit(0.18, "cm"),
      legend.key.width = grid::unit(1.4, "cm"),
      legend.key.height = grid::unit(0.85, "cm"),
      legend.margin = ggplot2::margin(0, 0, 0, 0),
      legend.box.margin = ggplot2::margin(0, 0, 0, 0),
      legend.text = ggplot2::element_text(size = 14),
      plot.margin = ggplot2::margin(0, 0, 0, 0)
    )
}

compute_shared_x_limits <- function(scaleplot_data_list, available_names) {

  all_x <- unlist(lapply(scaleplot_data_list[available_names], function(x) x$deltaAIC_improve))
  all_x <- all_x[is.finite(all_x)]

  if (length(all_x) == 0) {
    return(c(0, 1))
  }

  x_min <- min(all_x, na.rm = TRUE)
  x_max <- max(all_x, na.rm = TRUE)
  x_span <- max(1, x_max - x_min)
  x_pad  <- max(0.8, 0.08 * x_span)

  c(min(0, x_min - x_pad), x_max + x_pad)
}

compute_panel_y_limits <- function(df) {

  y <- df$y_plot
  y <- y[is.finite(y)]

  if (length(y) == 0) {
    return(c(-1, 1))
  }

  y_abs <- max(abs(y), na.rm = TRUE)
  y_top_raw <- y_abs * 1.08

  if (y_top_raw <= 0.5) {
    y_top <- ceiling(y_top_raw / 0.1) * 0.1
  } else if (y_top_raw <= 1) {
    y_top <- ceiling(y_top_raw / 0.2) * 0.2
  } else if (y_top_raw <= 2) {
    y_top <- ceiling(y_top_raw / 0.25) * 0.25
  } else if (y_top_raw <= 5) {
    y_top <- ceiling(y_top_raw / 0.5) * 0.5
  } else if (y_top_raw <= 10) {
    y_top <- ceiling(y_top_raw / 1) * 1
  } else if (y_top_raw <= 20) {
    y_top <- ceiling(y_top_raw / 2) * 2
  } else {
    y_top <- ceiling(y_top_raw / 5) * 5
  }

  y_top <- max(y_top, 0.3)
  c(-y_top, y_top)
}

script_name_base <- tryCatch(
  tools::file_path_sans_ext(basename(rstudioapi::getActiveDocumentContext()$path)),
  error = function(e) "analysis"
)

alltaxa_plot_name_base   <- paste0(script_name_base, "_alltaxa")
fishsubset_plot_name_base <- paste0(script_name_base, "_fishsubset")

save_alltaxa_scaleplot <- function(scaleplot_data_list, fig_dir, alltaxa_name_base, run_label) {

  wanted_order <- c("plankton", "inverts", "fish")
  available <- intersect(wanted_order, names(scaleplot_data_list))

  if (length(available) == 0) {
    cat("No scaleplot data available for combined taxa figure.\n")
    return(invisible(NULL))
  }

  scaleplot_data_list <- lapply(scaleplot_data_list, function(df) {
    df |>
      dplyr::mutate(
        land_class = factor(as.character(land_class), levels = panel_levels),
        lcscale_plot = factor(
          as.character(lcscale_plot),
          levels = c("Catchment scale", "Riparian scale", "Local scale")
        )
      ) |>
      dplyr::filter(!is.na(land_class))
  })

  x_limits <- compute_shared_x_limits(scaleplot_data_list, available)

  panel_plots <- lapply(seq_along(available), function(i) {
    tx <- available[i]
    df_i <- scaleplot_data_list[[tx]]
    y_limits_i <- compute_panel_y_limits(df_i)

    plot_scale_scatter_panel(
      df = df_i,
      title_text = taxa_panel_titles[[tx]],
      show_x_title = (i == length(available)),
      show_y_title = TRUE,
      x_title_text = "Statistical support (ΔAIC improvement vs baseline)",
      y_limits = y_limits_i,
      x_limits = x_limits
    )
  })

  combined_panels <- cowplot::plot_grid(
    plotlist = panel_plots,
    ncol = 1,
    align = "v",
    rel_heights = rep(1, length(panel_plots))
  )

  legend_plot <- make_legend_plot()

  final_fig <- cowplot::plot_grid(
    combined_panels,
    legend_plot,
    ncol = 1,
    rel_heights = c(1, 0.09)
  )

  out_path <- file.path(fig_dir, paste0(alltaxa_name_base, "_", run_label, "_scaleplot.png"))
  ggplot2::ggsave(out_path, final_fig, width = 13.2, height = 18.2, dpi = 400, bg = "white")

  cat("Saved combined taxa scaleplot: ", out_path, "\n", sep = "")
}

save_fishsubset_scaleplot <- function(scaleplot_data_list, fig_dir, alltaxa_name_base, run_label) {

  wanted_order <- c(
    "SPP_RICH_UKconcern",
    "SPP_RICH_estuary_resident",
    "SPP_RICH_migratory_estuary",
    "SPP_RICH_commercial"
  )

  available <- intersect(wanted_order, names(scaleplot_data_list))

  if (length(available) == 0) {
    cat("No fish subset scaleplot data available.\n")
    return(invisible(NULL))
  }

  scaleplot_data_list <- lapply(scaleplot_data_list, function(df) {
    df |>
      dplyr::mutate(
        land_class = factor(as.character(land_class), levels = panel_levels),
        lcscale_plot = factor(
          as.character(lcscale_plot),
          levels = c("Catchment scale", "Riparian scale", "Local scale")
        )
      ) |>
      dplyr::filter(!is.na(land_class))
  })

  x_limits <- compute_shared_x_limits(scaleplot_data_list, available)

  panel_plots <- lapply(seq_along(available), function(i) {
    rv <- available[i]
    is_bottom <- (i == length(available))
    df_i <- scaleplot_data_list[[rv]]
    y_limits_i <- compute_panel_y_limits(df_i)

    plot_scale_scatter_panel(
      df = df_i,
      title_text = if (rv %in% names(fishsubset_panel_titles)) fishsubset_panel_titles[[rv]] else rv,
      show_x_title = is_bottom,
      show_y_title = TRUE,
      x_title_text = "Statistical support (ΔAIC improvement vs baseline)",
      y_title_text = "Ecological importance\n(predicted change in number of taxa)",
      y_limits = y_limits_i,
      x_limits = x_limits
    )
  })

  combined_panels <- cowplot::plot_grid(
    plotlist = panel_plots,
    ncol = 1,
    align = "v",
    rel_heights = rep(1, length(panel_plots))
  )

  legend_plot <- make_legend_plot()

  final_fig <- cowplot::plot_grid(
    combined_panels,
    legend_plot,
    ncol = 1,
    rel_heights = c(1, 0.09)
  )

  out_path <- file.path(fig_dir, paste0(alltaxa_name_base, "_", run_label, "_scaleplot.png"))
  ggplot2::ggsave(
    out_path,
    final_fig,
    width = 13.2,
    height = 20.0,
    dpi = 400,
    bg = "white"
  )

  cat("Saved fish subset scaleplot: ", out_path, "\n", sep = "")
}

#### 02 RUN LOOP + REPORT LOGGING ------------------------------------------------
woodland_spatial_compare <- tibble::tibble()

scaleplot_data_by_run <- list()
fishsubset_scaleplot_data_by_run <- list()

all_tabs_primary <- list()
all_tabs_sens    <- list()

taxa_panel_titles <- c(
  plankton = "(a) Phytoplankton",
  inverts  = "(b) Benthic invertebrates",
  fish     = "(c) Fish"
)

fishsubset_panel_titles <- c(
  SPP_RICH_UKconcern = "(a) Fish species of UK conservation concern",
  SPP_RICH_estuary_resident = "(b) Estuary-resident fish species",
  SPP_RICH_migratory_estuary = "(c) Migratory fish species using estuaries",
  SPP_RICH_commercial = "(d) Fish species of commercial interest"
)

combined_report_path <- file.path(
  cfg$report_dir,
  paste0(alltaxa_plot_name_base, "_ALL_RUNS_combined_report.txt")
)

zz_combined <- file(combined_report_path, open = "wt")

cat("========================================\n")
cat("SESSION INFO (printed once)\n")
print(sessionInfo())
cat("========================================\n\n")

for (taxa_mode in taxa_modes) {
  response_variables <- get_response_vars(taxa_mode, cfg)

  for (response_variable in response_variables) {
    for (sp_mode in cfg$spatial_modes) {

    k_values <- if (sp_mode == "smooth") {
      if (isTRUE(cfg$run_spatial_sensitivity)) {
        sort(unique(c(cfg$k_space_primary, cfg$k_space_sensitivity)))
      } else {
        cfg$k_space_primary
      }
    } else {
      NA
    }

    for (k_val in k_values) {

      cfg$spatial_mode <- sp_mode

      cfg$taxa_mode <- taxa_mode
      cfg$response_variable <- response_variable

  if (sp_mode == "smooth") {
    cfg$k_space <- k_val
  } else {
    cfg$k_space <- cfg$k_space_primary
  }

  is_primary_run <- (
    sp_mode == cfg$primary_spatial_mode &&
      (sp_mode != "smooth" || k_val == cfg$k_space_primary)
  )

  run_label <- if (sp_mode == "smooth") {
    paste0("k", cfg$k_space)
  } else {
    sp_mode
  }

  run_folder <- paste0(cfg$primary_spatial_mode, "_", run_label)

  report_dir_run <- if (is_primary_run) {
    cfg$report_dir
  } else {
    file.path(cfg$report_dir_sens, run_folder)
  }

  fig_dir_run <- if (is_primary_run) {
    cfg$fig_dir
  } else {
    file.path(cfg$fig_dir_sens, run_folder)
  }

  out_dir_run <- if (is_primary_run) {
    cfg$out_dir
  } else {
    file.path(cfg$out_dir_sens, run_folder)
  }

  rds_dir_run <- cfg$rds_dir

  dir.create(report_dir_run, showWarnings = FALSE, recursive = TRUE)
  dir.create(fig_dir_run,    showWarnings = FALSE, recursive = TRUE)
  dir.create(out_dir_run,    showWarnings = FALSE, recursive = TRUE)

  script_name <- paste0(
    script_name_base, "_",
    cfg$taxa_mode, "_",
    response_tag(cfg$response_variable), "_",
    run_label
  )

  sink(zz_combined, type = "output", split = TRUE)
  sink(zz_combined, type = "message")

  cat("\n")
  cat("############################################\n")
  cat("TAXA:", cfg$taxa_mode, "\n")
  cat("SPATIAL MODE:", cfg$spatial_mode, "\n")
  cat("PRIMARY MODEL:", is_primary_run, "\n")
  cat("k_space:", cfg$k_space, "\n")
  cat("grid_m:", cfg$grid_m, "\n")
  cat("############################################\n")
  cat("\n")

  cat("========================================\n")
  cat("RUN START: ", as.character(Sys.time()), "\n", sep = "")
  cat("SCRIPT: ", script_name_base, "\n", sep = "")
  cat("COMBINED LOG: ", combined_report_path, "\n", sep = "")
  cat("taxa: ", cfg$taxa_mode, "\n", sep = "")
  cat("response: ", cfg$response_variable, "\n", sep = "")
  cat("========================================\n\n")

  if (isTRUE(cfg$use_parallel)) {
    future::plan(future::multisession, workers = cfg$n_workers)
    options(future.globals.maxSize = 2 * 1024^3)
  } else {
    future::plan(future::sequential)
  }

  tryCatch({

    #### 03 SMALL HELPERS -----------------------------------------------------------
    log_line <- function(...) cat(..., "\n", sep = "")

    to_factor <- function(df) {
      if (!inherits(df, "data.frame")) return(df)
      dplyr::mutate(df, dplyr::across(dplyr::where(is.character), as.factor))
    }

    normalize_dates <- function(df) {
      if (!inherits(df, "data.frame")) return(df)

      if ("DATE" %in% names(df))  df$DATE  <- lubridate::ymd(df$DATE)
      if ("YEAR" %in% names(df))  df$YEAR  <- as.integer(as.character(df$YEAR))
      if ("MONTH" %in% names(df)) df$MONTH <- as.integer(as.character(df$MONTH))
      df
    }

    safe_k <- function(x, max_k = 10) {
      u <- length(unique(x[!is.na(x)]))
      max(3, min(max_k, u - 1))
    }

    model_metrics <- function(m) {
      sm <- tryCatch(summary(m), error = function(e) NULL)
      tibble::tibble(
        AIC  = AIC(m),
        r_sq = if (!is.null(sm) && !is.null(sm$r.sq)) sm$r.sq else NA_real_
      )
    }

    report_spatial_smooth_diagnostics <- function(model, label = "model") {
      cat("\n====================\n")
      cat("SPATIAL SMOOTH DIAGNOSTICS:", label, "\n")
      cat("====================\n")

      sm <- tryCatch(summary(model), error = function(e) NULL)

      if (!is.null(sm) && !is.null(sm$s.table)) {
        st <- as.data.frame(sm$s.table)
        st$term <- rownames(st)
        rownames(st) <- NULL
        cat("\nSmooth table:\n")
        print(st[, c("term", intersect(c("edf", "Ref.df", "Chi.sq", "F", "p-value"), names(st)))])
      } else {
        cat("\nNo smooth table available.\n")
      }

      kc <- tryCatch(mgcv::k.check(model), error = function(e) NULL)
      if (!is.null(kc)) {
        cat("\nk.check:\n")
        print(as.data.frame(kc))
      } else {
        cat("\nk.check unavailable\n")
      }

      invisible(NULL)
    }

    report_object <- function(x, name = "object", max_levels = 12, max_print = 8, na_top = 15) {
      cat("\n--------------------\n")
      cat("OBJECT: ", name, "\n", sep = "")
      cat("CLASS:  ", paste(class(x), collapse = ", "), "\n", sep = "")

      if (inherits(x, "sf")) {
        cat("SF geometry types: ")
        gt <- tryCatch(unique(as.character(sf::st_geometry_type(x))), error = function(e) NA_character_)
        cat(paste(gt, collapse = ", "), "\n", sep = "")

        cat("SF CRS: ")
        crs_txt <- tryCatch(sf::st_crs(x)$input, error = function(e) NA_character_)
        cat(crs_txt, "\n", sep = "")

        bb <- tryCatch(sf::st_bbox(x), error = function(e) NULL)
        if (!is.null(bb)) {
          cat("SF bbox:\n")
          print(bb)
        }
      }

      if (inherits(x, "data.frame")) {
        cat("DIM:   ", nrow(x), " x ", ncol(x), "\n", sep = "")
        cat("NAMES: ", paste(names(x), collapse = ", "), "\n", sep = "")

        cat("\nCOLUMN CLASSES:\n")
        cls <- vapply(x, function(z) paste(class(z), collapse = ","), character(1))
        print(data.frame(column = names(cls), class = cls, row.names = NULL))

        na_counts <- vapply(x, function(z) sum(is.na(z)), integer(1))
        if (any(na_counts > 0)) {
          na_tbl <- tibble::tibble(
            col = names(na_counts),
            na_n = as.integer(na_counts),
            na_prop = round(as.numeric(na_counts) / max(1, nrow(x)), 4)
          ) |>
            dplyr::filter(na_n > 0) |>
            dplyr::arrange(dplyr::desc(na_n))

          cat("\nNA COUNTS (top columns with NA only):\n")
          print(utils::head(na_tbl, na_top))
        } else {
          cat("\nNA COUNTS: none\n")
        }

        num_cols <- names(x)[vapply(x, is.numeric, logical(1))]
        if (length(num_cols) > 0) {
          num_summary <- lapply(x[num_cols], function(z) {
            c(
              min = suppressWarnings(min(z, na.rm = TRUE)),
              median = suppressWarnings(stats::median(z, na.rm = TRUE)),
              mean = suppressWarnings(mean(z, na.rm = TRUE)),
              max = suppressWarnings(max(z, na.rm = TRUE))
            )
          })
          num_summary <- do.call(rbind, num_summary)
          num_summary <- data.frame(variable = rownames(num_summary), num_summary, row.names = NULL)
          cat("\nNUMERIC SUMMARY (min / median / mean / max):\n")
          print(utils::head(num_summary, max_print))
          if (nrow(num_summary) > max_print) {
            cat("... ", nrow(num_summary) - max_print, " more numeric columns not shown\n", sep = "")
          }
        }

        fac_cols <- names(x)[vapply(x, function(z) is.factor(z) || is.character(z), logical(1))]
        if (length(fac_cols) > 0) {
          cat("\nFACTOR / CHARACTER SUMMARY:\n")
          for (cc in utils::head(fac_cols, max_print)) {
            z <- x[[cc]]
            if (is.character(z)) z <- factor(z)
            levs <- levels(z)
            cat(cc, ": n_levels = ", length(levs), "\n", sep = "")
            if (length(levs) > 0) {
              cat("  top levels: ", paste(utils::head(levs, max_levels), collapse = ", "), "\n", sep = "")
            }
          }
          if (length(fac_cols) > max_print) {
            cat("... ", length(fac_cols) - max_print, " more factor/character columns not shown\n", sep = "")
          }
        }

        cat("\nHEAD:\n")
        print(utils::head(x, 4))
      } else {
        utils::str(x, max.level = 1)
      }

      cat("--------------------\n")
    }

    # Conservative term builder for screening
    build_term_screen <- function(df, v) {
      x <- df[[v]]
      u <- length(unique(x[!is.na(x)]))
      if (is.numeric(x) && u >= 10) {
        sprintf("s(%s, k=%d, bs='tp')", v, max(4, min(6, u - 1)))
      } else if (is.numeric(x) && u >= 6) {
        sprintf("s(%s, k=%d, bs='tp')", v, max(3, min(5, u - 1)))
      } else if (is.numeric(x) && u >= 3) {
        sprintf("s(%s, k=%d, bs='tp')", v, max(3, min(4, u - 1)))
      } else {
        sprintf("factor(%s)", v)
      }
    }

    # Slightly more flexible term builder for the final combined model
    build_term_final <- function(df, v) {
      x <- df[[v]]
      u <- length(unique(x[!is.na(x)]))
      if (is.numeric(x) && u >= 12) {
        sprintf("s(%s, k=%d, bs='tp')", v, max(5, min(10, u - 1)))
      } else if (is.numeric(x) && u >= 6) {
        sprintf("s(%s, k=%d, bs='tp')", v, max(4, min(8, u - 1)))
      } else if (is.numeric(x) && u >= 3) {
        sprintf("s(%s, k=%d, bs='tp')", v, max(3, min(5, u - 1)))
      } else {
        sprintf("factor(%s)", v)
      }
    }

parse_base_scale <- function(v) {
  v0 <- v
  v1 <- sub("^(ws_|buf_|rip_)", "", v0)
  scale <- NA_character_
  m <- regexpr("(_[0-9]+m|_[0-9]+)$", v1)
  if (m[1] > 0) {
    scale <- regmatches(v1, m)
    v1 <- sub("(_[0-9]+m|_[0-9]+)$", "", v1)
    scale <- sub("^_", "", scale)
  }
  tibble::tibble(var = v0, base = v1, scale = scale)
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

write_xlsx_tables <- function(path, tabs) {
  tabs <- tabs[vapply(tabs, function(x) is.data.frame(x) && nrow(x) > 0, logical(1))]
  if (length(tabs) == 0) return(invisible(NULL))

  wb <- openxlsx::createWorkbook()

  clean_sheet <- function(nm) {
    nm <- gsub("[\\[\\]\\*\\?:/\\\\]", "_", nm)  # illegal Excel chars
    nm <- substr(nm, 1, 31)                      # Excel max sheet length
    nm
  }

  make_unique_sheet_names <- function(x) {
    out <- character(length(x))

    for (i in seq_along(x)) {
      base <- clean_sheet(x[i])
      candidate <- base
      j <- 1

      while (candidate %in% out) {
        suffix <- paste0("_", j)
        candidate <- paste0(substr(base, 1, 31 - nchar(suffix)), suffix)
        j <- j + 1
      }

      out[i] <- candidate
    }

    out
  }

  sheet_names <- make_unique_sheet_names(names(tabs))

  for (i in seq_along(tabs)) {
    openxlsx::addWorksheet(wb, sheetName = sheet_names[i])
    openxlsx::writeDataTable(wb, sheet = sheet_names[i], x = tabs[[i]])
  }

  openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
}

split_text_file_into_n_parts <- function(
    input_path,
    n_parts = 2,
    output_dir = dirname(input_path),
    suffix_sep = "_"
) {
  if (!file.exists(input_path)) {
    stop("Input file not found: ", input_path)
  }
  if (!is.numeric(n_parts) || length(n_parts) != 1 || n_parts < 1) {
    stop("n_parts must be a single number >= 1")
  }

  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  lines <- readLines(input_path, warn = FALSE, encoding = "UTF-8")
  if (length(lines) == 0) {
    warning("Input file is empty: ", input_path)
    return(invisible(character(0)))
  }

  base_name <- tools::file_path_sans_ext(basename(input_path))
  ext <- tools::file_ext(input_path)
  if (!nzchar(ext)) ext <- "txt"

  line_sizes <- nchar(lines, type = "chars", allowNA = FALSE) + 1L
  total_size <- sum(line_sizes)
  target_size <- ceiling(total_size / n_parts)

  out_files <- character(0)
  part_idx <- 1
  current_lines <- character(0)
  current_size <- 0L

  flush_part <- function(lines_to_write, idx) {
    out_path <- file.path(
      output_dir,
      paste0(base_name, suffix_sep, idx, ".", ext)
    )
    writeLines(lines_to_write, out_path, useBytes = TRUE)
    out_path
  }

  for (i in seq_along(lines)) {
    ln <- lines[i]
    ln_size <- line_sizes[i]

    if (
      current_size > 0 &&
      (current_size + ln_size) > target_size &&
      part_idx < n_parts
    ) {
      out_files <- c(out_files, flush_part(current_lines, part_idx))
      part_idx <- part_idx + 1
      current_lines <- ln
      current_size <- ln_size
    } else {
      current_lines <- c(current_lines, ln)
      current_size <- current_size + ln_size
    }
  }

  if (length(current_lines) > 0) {
    out_files <- c(out_files, flush_part(current_lines, part_idx))
  }

  cat("Split file into ", length(out_files), " parts:\n", sep = "")
  for (f in out_files) cat("  ", f, "\n", sep = "")

  invisible(out_files)
}

#### 10 LOAD DATA ---------------------------------------------------------------
cat("\n====================\n10) LOAD DATA\n====================\n")

load_group <- function(taxa_mode, prefix_tag, wd_main, subset_estuary = FALSE) {
  abu  <- readr::read_csv(file.path(wd_main, paste0(prefix_tag, "bdiv_", taxa_mode, ".csv")))
  meta <- sf::st_read(file.path(wd_main, paste0(prefix_tag, "bdiv_", taxa_mode, "_meta_covars.gpkg")),
                      quiet = TRUE)

  taxa_file <- if (taxa_mode == "fish") {
    paste0(prefix_tag, "bdiv_", taxa_mode, "_meta_taxa_traits.csv")
  } else {
    paste0(prefix_tag, "bdiv_", taxa_mode, "_meta_taxa.csv")
  }
  taxa <- readr::read_csv(file.path(wd_main, taxa_file))

  if (isTRUE(subset_estuary)) {
    if (inherits(meta, "sf") && "WATERBODY_TYPE" %in% names(meta)) {
      meta <- dplyr::filter(meta, .data$WATERBODY_TYPE == "ESTUARY")
    } else {
      meta <- meta[0, , drop = FALSE]
    }
    if ("SAMPLE_ID" %in% names(abu) && "SAMPLE_ID" %in% names(meta)) {
      abu <- dplyr::filter(abu, SAMPLE_ID %in% meta$SAMPLE_ID)
    }
    if ("TAXON_NAME" %in% names(taxa) && "TAXON_NAME" %in% names(abu)) {
      taxa <- dplyr::filter(taxa, TAXON_NAME %in% abu$TAXON_NAME)
    }
  }

  meta <- meta |> to_factor() |> normalize_dates()
  list(abu = abu, meta = meta, taxa = taxa)
}

dat <- load_group(cfg$taxa_mode, prefix_tag, cfg$wd_main, subset_estuary = TRUE)
abu  <- dat$abu
meta <- dat$meta
taxa <- dat$taxa

report_object(abu,  "abu (raw csv)")
report_object(meta, "meta (raw sf gpkg)")
report_object(taxa, "taxa (raw csv)")

preds_ws <- setdiff(names(meta)[startsWith(names(meta), "ws_")], c("ws_id", "ws_inside"))
preds_buf <- names(meta)[startsWith(names(meta), "buf_")]
preds_rip <- names(meta)[startsWith(names(meta), "rip_")]

preds_common <- c(preds_ws, preds_rip, preds_buf)

log_line("N rows meta (sf): ", nrow(meta))
log_line("N ws preds: ", length(preds_ws))
log_line("N buf preds: ", length(preds_buf))
log_line("N rip preds: ", length(preds_rip))
log_line("N total preds_common: ", length(preds_common), "\n")

#### 20 PREPARE DATA ------------------------------------------------------------
cat("\n====================\n20) PREPARE DATA\n====================\n")

# Drop geometry for modelling
meta_df <- as.data.frame(meta)
report_object(meta_df, "meta_df (geometry dropped)")

# Optional quick mode
if (isTRUE(cfg$run_quick)) {
  set.seed(1)
  idx <- sample(seq_len(nrow(meta_df)), min(cfg$quick_n, nrow(meta_df)))
  meta_fit <- meta_df[idx, , drop = FALSE]
  log_line("RUN MODE: QUICK SUBSET | rows: ", nrow(meta_fit), " / ", nrow(meta_df), "\n")
} else {
  meta_fit <- meta_df
  log_line("RUN MODE: FULL DATA | rows: ", nrow(meta_fit), "\n")
}

report_object(meta_fit, "meta_fit (pre-1per)")

need_cols <- c(cfg$response_variable, "EASTING", "NORTHING", "YEAR", "MONTH", "METHOD", "SITE_ID", "SURVEY_ID")
missing_need <- setdiff(need_cols, names(meta_fit))
if (length(missing_need) > 0) stop("Missing required columns: ", paste(missing_need, collapse = ", "))

# Coerce types
meta_fit$SITE_ID   <- droplevels(factor(meta_fit$SITE_ID))
meta_fit$SURVEY_ID <- droplevels(factor(meta_fit$SURVEY_ID))
meta_fit$METHOD    <- droplevels(factor(meta_fit$METHOD))
meta_fit$YEAR      <- as.integer(meta_fit$YEAR)
meta_fit$MONTH     <- as.integer(meta_fit$MONTH)
stopifnot(all(meta_fit$MONTH %in% 1:12, na.rm = TRUE))

# Broad spatial control
meta_fit$GRID_ID <- interaction(
  round(meta_fit$EASTING / cfg$grid_m),
  round(meta_fit$NORTHING / cfg$grid_m),
  drop = TRUE
) |> droplevels()

log_line("Grid cells (unique GRID_ID): ", nlevels(meta_fit$GRID_ID))
log_line("Surveys (unique SURVEY_ID):  ", nlevels(meta_fit$SURVEY_ID))
log_line("Rows:                        ", nrow(meta_fit), "\n")

# 1 row per survey event
meta_fit_1per <- select_one_per_survey(meta_fit)

if (!cfg$response_variable %in% names(meta_fit_1per)) {
  stop("Response variable not found in meta data: ", cfg$response_variable)
}

# Ensure GRID_ID exists post-selection
if (!"GRID_ID" %in% names(meta_fit_1per)) {
  meta_fit_1per$GRID_ID <- interaction(
    round(meta_fit_1per$EASTING / cfg$grid_m),
    round(meta_fit_1per$NORTHING / cfg$grid_m),
    drop = TRUE
  ) |> factor()
} else {
  meta_fit_1per$GRID_ID <- droplevels(factor(meta_fit_1per$GRID_ID))
}


report_object(meta_fit_1per, "meta_fit_1per (1 row per SURVEY_ID)")

log_line("Rows after 1-per-survey selection: ", nrow(meta_fit_1per))
log_line("Surveys retained:                  ", dplyr::n_distinct(meta_fit_1per$SURVEY_ID))
if ("REPLICATE_INDEX" %in% names(meta_fit_1per)) {
  log_line("REPLICATE_INDEX distribution (selected rows):")
  print(table(meta_fit_1per$REPLICATE_INDEX, useNA = "ifany"))
  cat("\n")
}

y <- meta_fit_1per[[cfg$response_variable]]
log_line("Response summary (", cfg$response_variable, "):")
print(summary(y))
log_line("Mean: ", mean(y), " | Var: ", var(y), " | Var/Mean: ", var(y) / mean(y))
log_line("Prop zero: ", mean(y == 0), "\n")

#### 30 BASELINE MODEL ----------------------------------------------------------
cat("\n====================\n30) BASELINE MODEL\n====================\n")

fam_rich <- mgcv::nb()

k_year  <- safe_k(meta_fit_1per$YEAR, 10)
k_month <- min(12, safe_k(meta_fit_1per$MONTH, 12))
log_line("k_year: ", k_year, " | k_month: ", k_month, "\n")

knots_list <- list(MONTH = c(0.5, 12.5))

spatial_term <- if (cfg$spatial_mode == "none") {
  "1"
} else if (cfg$spatial_mode == "grid") {
  "factor(GRID_ID)"
} else if (cfg$spatial_mode == "smooth") {
  sprintf("s(EASTING, NORTHING, bs='tp', k=%d)", cfg$k_space)
} else {
  stop("Unknown spatial_mode")
}

base_formula <- paste(
  cfg$response_variable, "~",
  spatial_term, "+",
  sprintf("s(YEAR, k=%d)", k_year), "+",
  sprintf("s(MONTH, bs='cc', k=%d)", k_month), "+",
  "factor(METHOD) +",
  "s(depth_m, k=6) +",
  "s(shore_m, k=6) +",
  "factor(salinity_zone) +",
  "factor(habitat_group)"
)

log_line("BASE FORMULA:\n", base_formula, "\n")

log_line("Spatial control mode: ", cfg$spatial_mode)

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

if (cfg$spatial_mode == "smooth") {
  report_spatial_smooth_diagnostics(
    model_base,
    label = paste0(
      "BASELINE | taxa=", cfg$taxa_mode,
      " | response=", cfg$response_variable,
      " | k=", cfg$k_space
    )
  )
}

base_aic <- AIC(model_base)
log_line("BASELINE AIC: ", base_aic, "\n")
log_line("BASELINE METRICS:")
print(model_metrics(model_base))
cat("\n")

#### 40 LAND COVER SCALE MODELS -----------------------------------------------------------
cat("\n====================\n40) LAND COVER SCALE MODELS\n====================\n")

fit_lcscale_model <- function(vars, lcscale_name) {
  vars <- intersect(vars, names(meta_fit_1per))
  if (length(vars) == 0) return(NULL)

  terms <- paste(vapply(vars, function(v) build_term_screen(meta_fit_1per, v), character(1)), collapse = " + ")
  f <- as.formula(paste(base_formula, "+", terms))

  m <- tryCatch(
    suppressWarnings(
      mgcv::bam(
        f,
        data     = meta_fit_1per,
        family   = fam_rich,
        method   = cfg$method_fit,
        select   = TRUE,
        discrete = cfg$discrete,
        knots    = knots_list
      )
    ),
    error = function(e) {
      log_line("LAND COVER SCALE MODEL FAILED: ", lcscale_name, " | ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(m)) return(NULL)

  met <- model_metrics(m) |>
    mutate(
      lcscale = lcscale_name,
      n_terms = length(vars),
      deltaAIC_vs_base = AIC(m) - base_aic
    )
  list(model = m, metrics = met)
}

fam_ws   <- fit_lcscale_model(preds_ws,   "ws")
fam_buf  <- fit_lcscale_model(preds_buf,  "buf")
fam_rip  <- fit_lcscale_model(preds_rip,  "rip")

lcscale_metrics <- dplyr::bind_rows(
  if (!is.null(fam_ws))   fam_ws$metrics   else NULL,
  if (!is.null(fam_buf))  fam_buf$metrics  else NULL,
  if (!is.null(fam_rip))  fam_rip$metrics  else NULL
) |> arrange(AIC)

log_line("LC SCALE MODEL METRICS (lower AIC = better)")
print(lcscale_metrics)
cat("\n")

# Save LC Scale models
if (is_primary_run) {
  if (!is.null(fam_ws))  saveRDS(fam_ws$model,  file.path(rds_dir_run, paste0(script_name, "_model_lcscale_ws.rds")))
  if (!is.null(fam_buf)) saveRDS(fam_buf$model, file.path(rds_dir_run, paste0(script_name, "_model_lcscale_buf.rds")))
  if (!is.null(fam_rip)) saveRDS(fam_rip$model, file.path(rds_dir_run, paste0(script_name, "_model_lcscale_rip.rds")))
}

#### 50 WITHIN-SCALE SCREENING (AIC-ONLY, STABLE) ------------------------------
cat("\n====================\n50) WITHIN-SCALE SCREENING (AIC-ONLY)\n====================\n")

# This is intentionally the pre-error stable approach:
# - Fit baseline + one candidate
# - Return ONLY AIC (no prediction / no bio effect calculation here)
# This avoids the GRID_ID/predict(newdata=...) fragility entirely.
fit_addone_aic <- function(v) {
  if (!v %in% names(meta_fit_1per)) return(NULL)
  term <- build_term_screen(meta_fit_1per, v)
  f <- as.formula(paste(base_formula, "+", term))

  m <- tryCatch(
    suppressWarnings(
      mgcv::bam(
        f,
        data     = meta_fit_1per,
        family   = fam_rich,
        method   = cfg$method_fit,
        discrete = cfg$discrete,
        knots    = knots_list
      )
    ),
    error = function(e) NULL
  )
  if (is.null(m)) return(NULL)
  data.frame(variable = v, AIC = AIC(m), stringsAsFactors = FALSE)
}

apply_screen <- function(x, FUN) {
  if (isTRUE(cfg$use_parallel)) {
    future.apply::future_lapply(x, FUN, future.seed = TRUE)
  } else {
    lapply(x, FUN)
  }
}

pick_best_scale_per_base <- function(vars, lcscale_label) {
  vars <- intersect(vars, names(meta_fit_1per))
  if (length(vars) == 0) return(list(best = character(0), table = data.frame(), best_tbl = data.frame()))

  map_df <- dplyr::bind_rows(lapply(vars, parse_base_scale))

  aic_list <- apply_screen(map_df$var, fit_addone_aic)
  aic_tbl  <- dplyr::bind_rows(aic_list)

  if (is.null(aic_tbl) || nrow(aic_tbl) == 0) {
    return(list(best = character(0), table = data.frame(), best_tbl = data.frame()))
  }

  aic_tbl <- dplyr::left_join(aic_tbl, map_df, by = c("variable" = "var"))
  aic_tbl$lcscale <- lcscale_label
  aic_tbl$deltaAIC_improve <- base_aic - aic_tbl$AIC

  best_tbl <- aic_tbl |>
    dplyr::group_by(base) |>
    dplyr::slice_min(order_by = AIC, n = 1, with_ties = FALSE) |>
    dplyr::ungroup() |>
    dplyr::arrange(AIC)

  list(best = best_tbl$variable, table = aic_tbl, best_tbl = best_tbl)
}

ws_sel  <- pick_best_scale_per_base(preds_ws,  "ws")
buf_sel <- pick_best_scale_per_base(preds_buf, "buf")
rip_sel <- pick_best_scale_per_base(preds_rip, "rip")

cat("TOP 10 WS (best per base)\n");  print(head(ws_sel$best_tbl, 10));  cat("\n")
cat("TOP 10 BUF (best per base)\n"); print(head(buf_sel$best_tbl, 10)); cat("\n")
cat("TOP 10 RIP (best per base)\n"); print(head(rip_sel$best_tbl, 10)); cat("\n")

all_scale_aic <- dplyr::bind_rows(ws_sel$table, buf_sel$table, rip_sel$table)

#### 60 SCALE COMPETITION + FINAL MODEL -----------------------------------------
cat("\n====================\n60) SCALE COMPETITION + FINAL MODEL\n====================\n")

cand_ws   <- intersect(preds_ws, names(meta_fit_1per))
cand_rip  <- rip_sel$best_tbl |> dplyr::pull(variable) |> intersect(names(meta_fit_1per))
cand_buf  <- buf_sel$best_tbl |> dplyr::pull(variable) |> intersect(names(meta_fit_1per))

landcover_ws_tbl <- ws_sel$table  |>
  dplyr::filter(variable %in% cand_ws) |>
  dplyr::mutate(lcscale = "ws")

landcover_rip_tbl <- rip_sel$best_tbl |>
  dplyr::mutate(lcscale = "rip")

landcover_buf_tbl <- buf_sel$best_tbl |>
  dplyr::mutate(lcscale = "buf")

scale_comp_tbl <- dplyr::bind_rows(landcover_ws_tbl, landcover_rip_tbl, landcover_buf_tbl) |>
  dplyr::mutate(deltaAIC_improve = base_aic - AIC) |>
  dplyr::group_by(base) |>
  dplyr::mutate(
    delta = AIC - min(AIC, na.rm = TRUE),
    w = exp(-0.5 * delta),
    w = w / sum(w, na.rm = TRUE)
  ) |>
  dplyr::ungroup()

scale_winners <- scale_comp_tbl |>
  dplyr::group_by(base) |>
  dplyr::slice_max(order_by = w, n = 1, with_ties = FALSE) |>
  dplyr::ungroup() |>
  dplyr::arrange(AIC)

cand_landcover_winners <- unique(scale_winners$variable)
cand_preds_final <- unique(cand_landcover_winners)

plot_vars <- unique(c(cand_ws, cand_rip, cand_buf))

log_line("Final candidate set (winner scale per base): ", length(cand_preds_final))
log_line("Counts: landcover_winners=", length(cand_landcover_winners))
cat("\n")

extra_terms <- vapply(cand_preds_final, function(v) build_term_final(meta_fit_1per, v), character(1))
extra_terms <- extra_terms[nzchar(extra_terms)]
full_formula <- as.formula(paste(base_formula, "+", paste(extra_terms, collapse = " + ")))

model_full <- suppressWarnings(
  mgcv::bam(
    full_formula,
    data     = meta_fit_1per,
    family   = fam_rich,
    method   = cfg$method_fit,
    select   = TRUE,
    discrete = cfg$discrete,
    knots    = knots_list
  )
)

cat("\nMODEL FIT DIAGNOSTICS\n")
cat("Converged: ", model_full$converged, "\n", sep = "")

if (!is.null(model_full$outer.info)) {
  cat("Outer iterations: ", model_full$outer.info$iter, "\n", sep = "")
}

cat("\n")

if (cfg$spatial_mode == "smooth") {
  sm_base <- tryCatch(summary(model_base)$s.table, error = function(e) NULL)
  sm_full <- tryCatch(summary(model_full)$s.table, error = function(e) NULL)

  cat("\nSPATIAL SMOOTH SUMMARY LINE\n")
  cat("k = ", cfg$k_space, "\n", sep = "")

  if (!is.null(sm_base)) {
    cat("Baseline smooth table:\n")
    print(as.data.frame(sm_base))
  }
  if (!is.null(sm_full)) {
    cat("Final-model smooth table:\n")
    print(as.data.frame(sm_full))
  }
}

if (cfg$spatial_mode == "smooth") {
  report_spatial_smooth_diagnostics(
    model_full,
    label = paste0(
      "FINAL MODEL | taxa=", cfg$taxa_mode,
      " | response=", cfg$response_variable,
      " | k=", cfg$k_space
    )
  )
}

cat("MODEL_FULL METRICS\n")
print(model_metrics(model_full))
cat("\nMODEL_FULL AIC: ", AIC(model_full), "\n", sep = "")
cat("MODEL_FULL ΔAIC vs BASE: ", AIC(model_full) - base_aic, "\n\n", sep = "")

res <- residuals(model_full)
cat("Residuals summary:\n")
print(summary(res))
cat("\n")

if (is_primary_run) {
  saveRDS(model_base, file.path(rds_dir_run, paste0(script_name, "_model_base_1per.rds")))
  saveRDS(model_full, file.path(rds_dir_run, paste0(script_name, "_model_full_shrink_1per.rds")))
}

s_tab <- tryCatch(summary(model_full)$s.table, error = function(e) NULL)
p_tab <- tryCatch(summary(model_full)$p.table, error = function(e) NULL)

s_df <- if (!is.null(s_tab)) data.frame(term = rownames(s_tab), s_tab, check.names = FALSE, stringsAsFactors = FALSE) else NULL
p_df <- if (!is.null(p_tab)) data.frame(term = rownames(p_tab), p_tab, check.names = FALSE, stringsAsFactors = FALSE) else NULL

#### 70 SUMMARY TABLES + FIGURES ------------------------------------------------
cat("\n====================\n70) SUMMARY OUTPUTS\n====================\n")

cat("\nDATA CHECKPOINT\n")
cat("preds_ws_n: ", length(preds_ws), "\n", sep = "")
cat("preds_rip_n: ", length(preds_rip), "\n", sep = "")
cat("preds_buf_n: ", length(preds_buf), "\n", sep = "")
cat("n_scale_aic_rows: ", nrow(all_scale_aic), "\n", sep = "")
cat("n_scale_winners_rows: ", nrow(scale_winners), "\n", sep = "")
if (is.data.frame(s_df)) cat("n_smooth_table_rows: ", nrow(s_df), "\n", sep = "")
if (is.data.frame(p_df)) cat("n_param_table_rows: ", nrow(p_df), "\n", sep = "")
cat("\n")

lcscale_support <- all_scale_aic |>
  dplyr::filter(lcscale %in% c("ws", "rip", "buf")) |>
  dplyr::group_by(base, lcscale) |>
  dplyr::summarise(AIC = min(AIC, na.rm = TRUE), .groups = "drop") |>
  dplyr::group_by(base) |>
  dplyr::mutate(
    delta = AIC - min(AIC, na.rm = TRUE),
    w = exp(-0.5 * delta),
    w = w / sum(w, na.rm = TRUE)
  ) |>
  dplyr::ungroup()

lcscale_sum <- lcscale_support |>
  dplyr::group_by(lcscale) |>
  dplyr::summarise(weight_sum = sum(w, na.rm = TRUE), .groups = "drop") |>
  dplyr::mutate(weight_prop = weight_sum / sum(weight_sum, na.rm = TRUE)) |>
  dplyr::arrange(desc(weight_prop))

cat("LC SCALE SUPPORT (sum of Akaike weights)\n")
print(lcscale_sum)
cat("\n")

scale_levels <- c("buf", "rip", "ws")
scale_labels <- c(buf = "Local scale", rip = "Riparian scale", ws = "Catchment scale")

best_overall <- dplyr::bind_rows(
  ws_sel$best_tbl,
  rip_sel$best_tbl,
  buf_sel$best_tbl
)

imp_df <- best_overall |>
  dplyr::mutate(
    deltaAIC_improve = base_aic - AIC,
    label_scale = gsub("_", " ", variable)
  ) |>
  dplyr::arrange(desc(deltaAIC_improve))

tabs <- list(
  "lcscale_model_metrics"    = lcscale_metrics,
  "scale_aic_ws"             = ws_sel$table,
  "scale_aic_buf"            = buf_sel$table,
  "scale_aic_rip"            = rip_sel$table,
  "scale_aic_all"            = all_scale_aic,
  "best_overall_bestscale"   = best_overall,
  "lcscale_support_by_base"  = lcscale_support,
  "lcscale_support_summary"  = lcscale_sum,
  "importance_ranked"        = imp_df
)

if (is.data.frame(s_df)) tabs[["model_full_smooth_table"]] <- s_df
if (is.data.frame(p_df)) tabs[["model_full_param_table"]]  <- p_df

tab_prefix <- paste0(cfg$taxa_mode, "_", response_tag(cfg$response_variable), "_", run_label, "_")

tabs_named <- stats::setNames(
  tabs,
  paste0(tab_prefix, names(tabs))
)

if (is_primary_run) {
  all_tabs_primary <- c(all_tabs_primary, tabs_named)
} else {
  all_tabs_sens <- c(all_tabs_sens, tabs_named)
}

if (length(cfg$spatial_modes) > 1) {
  woodland_spatial_compare <- dplyr::bind_rows(
    woodland_spatial_compare,
    imp_df |>
      dplyr::filter(stringr::str_detect(variable, "anc|nfi_broadleaf|nfi_conifer")) |>
      dplyr::mutate(
        taxa = cfg$taxa_mode,
        response_variable = cfg$response_variable,
        run_label = spatial_tag(cfg$spatial_mode, cfg$k_space),
        woodland_type = dplyr::case_when(
          stringr::str_detect(variable, "anc") ~ "Ancient woodland",
          stringr::str_detect(variable, "nfi_broadleaf") ~ "Broadleaf woodland",
          stringr::str_detect(variable, "nfi_conifer") ~ "Conifer woodland",
          TRUE ~ "Other"
        )
      ) |>
      dplyr::select(
        taxa, response_variable, run_label, woodland_type, variable, base, scale,
        AIC, deltaAIC_improve, label_scale
      )
  )
}

cat("TOP 12 IMPORTANT BASE VARIABLES (best scale per base)\n")
print(head(imp_df, 12))
cat("\n")

cat("\n====================\nFINAL RUN SUMMARY\n====================\n")

cat("Spatial mode: ", cfg$spatial_mode, "\n", sep = "")
cat("Taxon group: ", cfg$taxa_mode, "\n", sep = "")
cat("Baseline AIC: ", round(base_aic, 2), "\n", sep = "")

cat("\nLAND-COVER SCALE MODEL METRICS\n")
print(lcscale_metrics)

cat("\nLC SCALE SUPPORT (sum of Akaike weights)\n")
print(lcscale_sum)

cat("\nTOP 15 PREDICTORS BY ΔAIC IMPROVEMENT\n")
print(
  imp_df |>
    dplyr::select(variable, base, scale, deltaAIC_improve) |>
    dplyr::slice_max(order_by = deltaAIC_improve, n = 15, with_ties = FALSE)
)

cat("\nWOODLAND PREDICTORS ONLY\n")
print(
  imp_df |>
    dplyr::filter(stringr::str_detect(variable, "anc|nfi_broadleaf|nfi_conifer")) |>
    dplyr::select(variable, base, scale, deltaAIC_improve) |>
    dplyr::arrange(dplyr::desc(deltaAIC_improve))
)

cat("\nBEST SCALE WINNERS (TOP 10 BY AIC)\n")
print(
  scale_winners |>
    dplyr::select(variable, base, lcscale, AIC, deltaAIC_improve, w) |>
    dplyr::arrange(AIC) |>
    head(10)
)

cat("\nMODEL_FULL SUMMARY METRICS\n")
print(model_metrics(model_full))
cat("MODEL_FULL AIC: ", round(AIC(model_full), 2), "\n", sep = "")
cat("MODEL_FULL ΔAIC vs BASE: ", round(AIC(model_full) - base_aic, 2), "\n", sep = "")
cat("\n")

#### FIGURE: STATISTICAL SUPPORT vs ECOLOGICAL IMPORTANCE -----------------------
cat("\nCreating scatterplot data for statistical support vs ecological importance...\n")

bio_effect_from_scale_model <- function(model, v, cap_abs = NULL, probs = c(0.05, 0.95)) {
  mf <- as.data.frame(model.frame(model))

  if (!v %in% names(mf)) {
    return(tibble::tibble(
      variable = v,
      delta_rich_mean = NA_real_,
      delta_rich_median = NA_real_,
      pct_change_median = NA_real_,
      y_plot = NA_real_,
      capped = NA,
      note = "not in model frame"
    ))
  }

  x <- mf[[v]]

  if (!is.numeric(x) || all(is.na(x))) {
    return(tibble::tibble(
      variable = v,
      delta_rich_mean = NA_real_,
      delta_rich_median = NA_real_,
      pct_change_median = NA_real_,
      y_plot = NA_real_,
      capped = NA,
      note = "non-numeric or all NA"
    ))
  }

  qs <- stats::quantile(x, probs = probs, na.rm = TRUE, names = FALSE)

  lo_df <- mf
  hi_df <- mf

  lo_df[[v]] <- qs[1]
  hi_df[[v]] <- qs[2]

  p_lo <- as.numeric(predict(model, newdata = lo_df, type = "response"))
  p_hi <- as.numeric(predict(model, newdata = hi_df, type = "response"))

  delta <- p_hi - p_lo
  med_lo <- stats::median(p_lo, na.rm = TRUE)
  med_hi <- stats::median(p_hi, na.rm = TRUE)
  med_delta <- stats::median(delta, na.rm = TRUE)
  pct_med <- 100 * (med_hi - med_lo) / max(med_lo, 1e-6)

  if (is.null(cap_abs) || !is.finite(cap_abs)) {
    y_plot <- med_delta
    capped <- FALSE
  } else {
    y_plot <- max(-cap_abs, min(cap_abs, med_delta))
    capped <- is.finite(med_delta) && (y_plot != med_delta)
  }

  tibble::tibble(
    variable = v,
    delta_rich_mean = mean(delta, na.rm = TRUE),
    delta_rich_median = med_delta,
    pct_change_median = pct_med,
    y_plot = y_plot,
    capped = capped,
    note = paste0(
      "95th vs 5th percentile: ",
      signif(qs[1], 4), " \u2192 ", signif(qs[2], 4)
    )
  )
}

calc_effects_for_vars <- function(model_obj, vars, cap_abs = NULL, probs = c(0.05, 0.95)) {
  if (is.null(model_obj) || length(vars) == 0) return(NULL)

  out <- lapply(vars, function(v) {
    bio_effect_from_scale_model(
      model = model_obj,
      v = v,
      cap_abs = cap_abs,
      probs = probs
    )
  })

  dplyr::bind_rows(out)
}

bio_tbl <- dplyr::bind_rows(
  if (!is.null(fam_ws))  calc_effects_for_vars(fam_ws$model,  cand_ws,  cap_abs = NULL) else NULL,
  if (!is.null(fam_rip)) calc_effects_for_vars(fam_rip$model, cand_rip, cap_abs = NULL) else NULL,
  if (!is.null(fam_buf)) calc_effects_for_vars(fam_buf$model, cand_buf, cap_abs = NULL) else NULL
)

plot_df <- dplyr::bind_rows(
  ws_sel$table |>
    dplyr::filter(variable %in% cand_ws) |>
    dplyr::mutate(lcscale = "ws", deltaAIC_improve = base_aic - AIC),
  rip_sel$best_tbl |>
    dplyr::filter(variable %in% cand_rip) |>
    dplyr::mutate(lcscale = "rip", deltaAIC_improve = base_aic - AIC),
  buf_sel$best_tbl |>
    dplyr::filter(variable %in% cand_buf) |>
    dplyr::mutate(lcscale = "buf", deltaAIC_improve = base_aic - AIC)
) |>
  dplyr::left_join(bio_tbl, by = "variable") |>
  dplyr::mutate(
    lcscale = factor(lcscale, levels = c("buf", "rip", "ws")),
    lcscale_plot = dplyr::recode(
      as.character(lcscale),
      buf = "Local scale",
      rip = "Riparian scale",
      ws  = "Catchment scale"
    ),
    lcscale_plot = factor(lcscale_plot, levels = c("Catchment scale", "Riparian scale", "Local scale")),
    land_class = dplyr::case_when(
      stringr::str_detect(variable, "anc") ~ "Ancient woodland",
      stringr::str_detect(variable, "nfi_broadleaf") ~ "Broadleaf woodland",
      stringr::str_detect(variable, "nfi_conifer")   ~ "Conifer woodland",
      stringr::str_detect(variable, "lcm_arable")    ~ "Arable",
      stringr::str_detect(variable, "lcm_impgrass")  ~ "Improved grassland",
      stringr::str_detect(variable, "lcm_sngrass")   ~ "Semi-natural grassland",
      stringr::str_detect(variable, "lcm_suburb")    ~ "Suburban",
      stringr::str_detect(variable, "lcm_urb")       ~ "Urban",
      stringr::str_detect(variable, "lcm_fwater")    ~ "Freshwater",
      stringr::str_detect(variable, "lcm_upland")    ~ "Upland",
      stringr::str_detect(variable, "lcm_peatland")  ~ "Peatland",
      TRUE                                           ~ "Other"
    ),
    land_class = factor(land_class, levels = panel_levels)
  ) |>
  dplyr::filter(
    lcscale %in% c("buf", "rip", "ws"),
    !is.na(land_class),
    is.finite(deltaAIC_improve),
    is.finite(y_plot)
  )

if (cfg$response_variable == "SPP_RICH") {
  if (is.null(scaleplot_data_by_run[[run_label]])) {
    scaleplot_data_by_run[[run_label]] <- list()
  }
  scaleplot_data_by_run[[run_label]][[cfg$taxa_mode]] <- plot_df
}

if (cfg$taxa_mode == "fish" && cfg$response_variable %in% c(
  "SPP_RICH_UKconcern",
  "SPP_RICH_estuary_resident",
  "SPP_RICH_migratory_estuary",
  "SPP_RICH_commercial"
)) {
  if (is.null(fishsubset_scaleplot_data_by_run[[run_label]])) {
    fishsubset_scaleplot_data_by_run[[run_label]] <- list()
  }
  fishsubset_scaleplot_data_by_run[[run_label]][[cfg$response_variable]] <- plot_df
}

cat("\nPLOT DEBUG\n")
cat("Taxa: ", cfg$taxa_mode, "\n", sep = "")
cat("Rows in bio_tbl: ", nrow(bio_tbl), "\n", sep = "")
cat("Rows in plot_df: ", nrow(plot_df), "\n", sep = "")
cat("Finite y_plot: ", sum(is.finite(plot_df$y_plot)), "\n", sep = "")
cat("Finite deltaAIC_improve: ", sum(is.finite(plot_df$deltaAIC_improve)), "\n\n", sep = "")

#### 75 EXPORT TABLES TO ONE EXCEL WORKBOOK ------------------------------------
cat("\n====================\n75) EXPORT TABLES\n====================\n")

#### 80 OPTIONAL EFFECT PLOTS (ON-SCREEN ONLY) ---------------------------------
cat("\n====================\n80) OPTIONAL EFFECT PLOTS\n====================\n")

if (requireNamespace("gratia", quietly = TRUE)) {
  eff_dir <- file.path(fig_dir_run, "effectsplots")
  dir.create(eff_dir, showWarnings = FALSE, recursive = TRUE)

  smooth_names <- tryCatch(gratia::smooths(model_full), error = function(e) character(0))
  if (length(smooth_names) > 0) {
    p_all <- tryCatch(gratia::draw(model_full), error = function(e) NULL)
    if (!is.null(p_all)) {
      eff_all_path <- file.path(eff_dir, paste0(script_name, "_effectsplot.png"))
      ggplot2::ggsave(eff_all_path, p_all, width = 14.5, height = 10.5, dpi = 400, bg = "white")
      cat("Saved: ", eff_all_path, "\n", sep = "")
    }
  }
}

#### 99 END ---------------------------------------------------------------------
cat("========================================\n")
cat("RUN END: ", as.character(Sys.time()), "\n", sep = "")
cat("========================================\n")

  }, finally = {
    sink(type = "message")
    sink(type = "output")
  })

  }
  }
  }
}

close(zz_combined)
cat("Saved combined report: ", combined_report_path, "\n", sep = "")

combined_report_parts <- split_text_file_into_n_parts(
  input_path = combined_report_path,
  n_parts = cfg$report_n_parts,
  output_dir = file.path(cfg$report_dir, "split_reports"),
  suffix_sep = "_"
)

if (length(scaleplot_data_by_run) > 0) {
  for (run_label in names(scaleplot_data_by_run)) {

    fig_dir_run <- if (run_label == paste0("k", cfg$k_space_primary)) {
      cfg$fig_dir
    } else {
      file.path(cfg$fig_dir_sens, paste0(cfg$primary_spatial_mode, "_", run_label))
    }

    dir.create(fig_dir_run, showWarnings = FALSE, recursive = TRUE)

    save_alltaxa_scaleplot(
      scaleplot_data_list = scaleplot_data_by_run[[run_label]],
      fig_dir = fig_dir_run,
      alltaxa_name_base = alltaxa_plot_name_base,
      run_label = run_label
    )
  }
}

if (length(fishsubset_scaleplot_data_by_run) > 0) {
  for (run_label in names(fishsubset_scaleplot_data_by_run)) {

    fig_dir_run <- if (run_label == paste0("k", cfg$k_space_primary)) {
      cfg$fig_dir
    } else {
      file.path(cfg$fig_dir_sens, paste0(cfg$primary_spatial_mode, "_", run_label))
    }

    dir.create(fig_dir_run, showWarnings = FALSE, recursive = TRUE)

    save_fishsubset_scaleplot(
      scaleplot_data_list = fishsubset_scaleplot_data_by_run[[run_label]],
      fig_dir = fig_dir_run,
      alltaxa_name_base = fishsubset_plot_name_base,
      run_label = run_label
    )
  }
}

if (length(cfg$spatial_modes) > 1) {

  woodland_spatial_compare_wide <- woodland_spatial_compare |>
    dplyr::select(taxa, response_variable, run_label, woodland_type, variable, deltaAIC_improve) |>
    tidyr::pivot_wider(
      names_from = run_label,
      values_from = deltaAIC_improve
    )

  woodland_compare_wide_path <- file.path(
    cfg$out_dir,
    paste0(alltaxa_plot_name_base, "_woodland_spatial_compare_wide.csv")
  )

  readr::write_csv(woodland_spatial_compare_wide, woodland_compare_wide_path)

  cat("Saved woodland spatial comparison wide table: ", woodland_compare_wide_path, "\n", sep = "")
}

combined_xlsx_path_main <- file.path(
  cfg$out_dir,
  paste0(alltaxa_plot_name_base, "_outputs.xlsx")
)

combined_xlsx_path_sens <- file.path(
  cfg$out_dir_sens,
  paste0(alltaxa_plot_name_base, "_outputs.xlsx")
)

if (length(all_tabs_primary) > 0) {
  write_xlsx_tables(combined_xlsx_path_main, all_tabs_primary)
  cat("Saved primary outputs workbook: ", combined_xlsx_path_main, "\n", sep = "")
}

if (length(all_tabs_sens) > 0) {
  write_xlsx_tables(combined_xlsx_path_sens, all_tabs_sens)
  cat("Saved sensitivity outputs workbook: ", combined_xlsx_path_sens, "\n", sep = "")
}
