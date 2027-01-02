# Funnel Plot (`FunnelPlot` -> `meta_analysis_funnel_plot`)
# Ported from jaspMetaAnalysis PR #506 (`funnelplot.R`, `funnelplot-tables.R`, `funnelplot-figures.R`).

FunnelPlotOptions <- jaspNg::jasp_options(
  effect_size                                = jaspNg::opt_var(default = NULL),
  effect_size_standard_error                 = jaspNg::opt_var(default = NULL),
  study_label                                = jaspNg::opt_var(default = NULL),
  split                                      = jaspNg::opt_var(default = NULL),
  funnel_under_h0                            = jaspNg::opt_bool(default = FALSE, alias = "funnelUnderH0"),
  funnel_under_h0_parameters_fixed_mu        = jaspNg::opt_number(default = 0.0, alias = "funnelUnderH0ParametersFixedMu"),
  funnel_under_h0_parameters_fixed_tau       = jaspNg::opt_number(default = 0.0, min = 0, alias = "funnelUnderH0ParametersFixedTau"),
  funnel_under_h0_fill_colors                = jaspNg::opt_bool(default = FALSE, alias = "funnelUnderH0FillColors"),
  funnel_under_h0_line_type                  = jaspNg::opt_enum(c("none", "solid", "dashed", "dotted"), default = "solid", alias = "funnelUnderH0LineType"),
  funnel_under_h1                            = jaspNg::opt_bool(default = TRUE, alias = "funnelUnderH1"),
  funnel_under_h1_parameters                 = jaspNg::opt_enum(c("estimated", "fixed"), default = "estimated", alias = "funnelUnderH1Parameters"),
  funnel_under_h1_include_heterogeneity      = jaspNg::opt_bool(default = FALSE, alias = "funnelUnderH1IncludeHeterogeneity"),
  funnel_under_h1_estimates_table            = jaspNg::opt_bool(default = FALSE, alias = "funnelUnderH1EstimatesTable"),
  funnel_under_h1_parameters_fixed_mu        = jaspNg::opt_number(default = 0.0, alias = "funnelUnderH1ParametersFixedMu"),
  funnel_under_h1_parameters_fixed_tau       = jaspNg::opt_number(default = 0.0, min = 0, alias = "funnelUnderH1ParametersFixedTau"),
  funnel_under_h1_fill_colors                = jaspNg::opt_bool(default = TRUE, alias = "funnelUnderH1FillColors"),
  funnel_under_h1_line_type                  = jaspNg::opt_enum(c("none", "solid", "dashed", "dotted"), default = "none", alias = "funnelUnderH1LineType"),
  funnel_under_h1_power_enhancement          = jaspNg::opt_bool(default = FALSE, alias = "funnelUnderH1PowerEnhancement"),
  funnel_under_h1_power_enhancement_breaks   = jaspNg::opt_string(default = "(0.15, 0.30, 0.50, 0.70, 0.90)", alias = "funnelUnderH1PowerEnhancementBreaks"),
  estimates_mapping_label                    = jaspNg::opt_enum(c("all", "none", "outsideH0", "outsideH1"), default = "none"),
  estimates_mapping_color                    = jaspNg::opt_var(default = NULL),
  estimates_mapping_shape                    = jaspNg::opt_var(default = NULL),
  estimates_legend_position                  = jaspNg::opt_enum(MA_OPT_LEGEND_POS_CHOICES, default = "right"),
  estimates_mapping_label_offset             = jaspNg::opt_number(default = 0.10),
  color_palette                              = jaspNg::opt_enum(MA_OPT_PALETTE_CHOICES, default = "colorblind"),
  method                                     = jaspNg::opt_enum(MA_OPT_METHOD_CHOICES, default = "restrictedML"),
  funnel_prediction_interval                 = jaspNg::opt_string(default = "(0.90, 0.95, 0.99)"),
  invert_colors                              = jaspNg::opt_bool(default = FALSE),
  funnel_plot_asymmetry_tests                = jaspNg::opt_bool(default = FALSE),
  funnel_plot_asymmetry_tests_meta_regression     = jaspNg::opt_bool(default = TRUE),
  funnel_plot_asymmetry_tests_weighted_regression = jaspNg::opt_bool(default = FALSE),
  funnel_plot_asymmetry_tests_rank_correlation    = jaspNg::opt_bool(default = FALSE),
  trim_and_fill                              = jaspNg::opt_bool(default = FALSE),
  trim_and_fill_estimator                    = jaspNg::opt_enum(c("L0", "R0", "Q0"), default = "L0"),
  trim_and_fill_include_heterogeneity        = jaspNg::opt_bool(default = FALSE),
  trim_and_fill_estimates_table              = jaspNg::opt_bool(default = FALSE),
  trim_and_fill_fill_colors                  = jaspNg::opt_bool(default = TRUE),
  trim_and_fill_line_type                    = jaspNg::opt_enum(c("none", "solid", "dashed", "dotted"), default = "none"),
  fail_safe_n                                = jaspNg::opt_bool(default = FALSE, alias = "failSafeN"),
  fail_safe_n_rosenthal                      = jaspNg::opt_bool(default = TRUE, alias = "failSafeNRosenthal"),
  fail_safe_n_orwin                          = jaspNg::opt_bool(default = FALSE, alias = "failSafeNOrwin"),
  fail_safe_n_rosenberg                      = jaspNg::opt_bool(default = FALSE, alias = "failSafeNRosenberg"),
  fail_safe_n_general                        = jaspNg::opt_bool(default = FALSE, alias = "failSafeNGeneral"),
  fail_safe_n_general_exact                  = jaspNg::opt_bool(default = FALSE, alias = "failSafeNGeneralExact"),
  fail_safe_n_alpha                          = jaspNg::opt_number(default = 0.05, min = 1e-5, max = 1, alias = "failSafeNAlpha"),
  fail_safe_n_target                         = jaspNg::opt_number(default = 0.10, alias = "failSafeNTarget")
)

fp_fit_rma_step <- jaspNg::jasp_step(cache = "auto", max_rows = 500000L) %jasp%
  function(view, es_col, se_col, split_col, split_level, method_code) {
    df <- view$to_data_frame(include_row_id = TRUE)
    yi <- ma_to_numeric(df[[es_col]])
    sei <- ma_to_numeric(df[[se_col]])
    rids <- as.integer(df[["__row_id"]])

    keep <- is.finite(yi) & is.finite(sei) & sei > 0
    if (ma_nonempty_str(split_col) && !is.null(split_level)) {
      sv <- as.character(df[[split_col]])
      keep <- keep & !is.na(sv) & sv == as.character(split_level)
    }

    yi_k <- yi[keep]
    sei_k <- sei[keep]
    rids_k <- rids[keep]
    if (length(yi_k) < 2L) {
      return(list(fit = NULL, error = "At least 2 valid observations are required.",
                  yi = yi_k, sei = sei_k, row_ids = rids_k, keep_idx = which(keep)))
    }

    fit <- tryCatch(
      metafor::rma(yi = yi_k, sei = sei_k, method = method_code),
      error = function(e) e
    )
    if (inherits(fit, "error")) {
      return(list(fit = NULL, error = conditionMessage(fit),
                  yi = yi_k, sei = sei_k, row_ids = rids_k, keep_idx = which(keep)))
    }

    tau_est <- NA_real_; tau_l <- NA_real_; tau_u <- NA_real_; tau_p <- NA_real_
    if (!(method_code %in% c("EE", "FE"))) {
      ci_r <- tryCatch(as.data.frame(stats::confint(fit)$random), error = function(e) NULL)
      if (!is.null(ci_r) && nrow(ci_r) >= 2L) {
        tau_est <- as.numeric(ci_r[2L, "estimate"])
        tau_l   <- as.numeric(ci_r[2L, "ci.lb"])
        tau_u   <- as.numeric(ci_r[2L, "ci.ub"])
      } else {
        tau_est <- sqrt(max(0, as.numeric(fit$tau2)))
      }
      tau_p <- as.numeric(fit$QEp)
    }

    list(
      fit      = ma_strip_env(fit),
      error    = NULL,
      k        = as.integer(fit$k),
      mu_est   = as.numeric(fit$b[1L]),
      mu_l     = as.numeric(fit$ci.lb[1L]),
      mu_u     = as.numeric(fit$ci.ub[1L]),
      mu_p     = as.numeric(fit$pval[1L]),
      tau_est  = tau_est,
      tau_l    = tau_l,
      tau_u    = tau_u,
      tau_p    = tau_p,
      yi       = yi_k,
      sei      = sei_k,
      row_ids  = rids_k,
      keep_idx = which(keep)
    )
  }

fp_trimfill_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(fit_res, estimator, method_code) {
    if (is.null(fit_res$fit)) return(list(error = fit_res$error %||% "Model not available."))
    tf <- tryCatch(
      metafor::trimfill(fit_res$fit, estimator = estimator),
      error = function(e) e
    )
    if (inherits(tf, "error")) return(list(error = conditionMessage(tf)))

    tau_est <- NA_real_; tau_l <- NA_real_; tau_u <- NA_real_; tau_p <- NA_real_
    if (!(method_code %in% c("EE", "FE"))) {
      ci_r <- tryCatch(as.data.frame(stats::confint(tf)$random), error = function(e) NULL)
      if (!is.null(ci_r) && nrow(ci_r) >= 2L) {
        tau_est <- as.numeric(ci_r[2L, "estimate"])
        tau_l   <- as.numeric(ci_r[2L, "ci.lb"])
        tau_u   <- as.numeric(ci_r[2L, "ci.ub"])
      } else {
        tau_est <- sqrt(max(0, as.numeric(tf$tau2)))
      }
      tau_p <- as.numeric(tf$QEp)
    }

    filled <- isTRUE(tf$k0 > 0L) && !is.null(tf$fill)
    imp_df <- if (filled && any(tf$fill)) {
      data.frame(yi = as.numeric(tf$yi[tf$fill]), sei = sqrt(as.numeric(tf$vi[tf$fill])))
    } else {
      data.frame(yi = numeric(0), sei = numeric(0))
    }

    list(
      error     = NULL,
      k_obs     = as.integer(tf$k - tf$k0),
      missing_k = as.integer(tf$k0),
      missing_p = if (identical(estimator, "R0")) as.numeric(tf$p.k0 %||% NA_real_) else NA_real_,
      mu_est    = as.numeric(tf$b[1L]),
      mu_l      = as.numeric(tf$ci.lb[1L]),
      mu_u      = as.numeric(tf$ci.ub[1L]),
      mu_p      = as.numeric(tf$pval[1L]),
      tau_est   = tau_est,
      tau_l     = tau_l,
      tau_u     = tau_u,
      tau_p     = tau_p,
      imputed   = imp_df
    )
  }

fp_asymmetry_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(fit_res, do_meta_reg, do_egger, do_begg) {
    if (is.null(fit_res$fit)) return(list(error = fit_res$error))
    out <- list(error = NULL)
    if (isTRUE(do_meta_reg)) {
      out$meta_reg <- tryCatch({
        r <- metafor::regtest(fit_res$fit)
        list(k = as.integer(r$fit$k), z = as.numeric(r$zval), p = as.numeric(r$pval),
             est = as.numeric(r$est), l_ci = as.numeric(r$ci.lb), u_ci = as.numeric(r$ci.ub), error = NULL)
      }, error = function(e) list(error = conditionMessage(e)))
    }
    if (isTRUE(do_egger)) {
      out$egger <- tryCatch({
        r <- metafor::regtest(fit_res$fit, model = "lm")
        list(k = as.integer(stats::nobs(r$fit)), t = as.numeric(r$zval), df = as.integer(r$dfs),
             p = as.numeric(r$pval), est = as.numeric(r$est), l_ci = as.numeric(r$ci.lb), u_ci = as.numeric(r$ci.ub), error = NULL)
      }, error = function(e) list(error = conditionMessage(e)))
    }
    if (isTRUE(do_begg)) {
      out$begg <- tryCatch({
        r <- metafor::ranktest(fit_res$fit)
        list(k = as.integer(fit_res$k), tau = as.numeric(r$tau), p = as.numeric(r$pval), error = NULL)
      }, error = function(e) list(error = conditionMessage(e)))
    }
    out
  }

fp_fsn_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(yi, sei, method_code, do_ros, do_orw, do_rosb, do_gen, exact, alpha, target) {
    run_one <- function(tp) {
      args <- list(x = yi, sei = sei, type = tp, method = method_code, exact = isTRUE(exact))
      if (tp %in% c("Rosenthal", "Rosenberg", "General")) args$alpha <- alpha
      if (tp %in% c("Orwin", "General")) args$target <- target
      tryCatch(as.integer(do.call(metafor::fsn, args)$fsnum), error = function(e) NA_integer_)
    }
    list(
      k         = as.integer(length(yi)),
      rosenthal = if (isTRUE(do_ros))  run_one("Rosenthal") else NA_integer_,
      orwin     = if (isTRUE(do_orw))  run_one("Orwin")     else NA_integer_,
      rosenberg = if (isTRUE(do_rosb)) run_one("Rosenberg") else NA_integer_,
      general   = if (isTRUE(do_gen))  run_one("General")   else NA_integer_
    )
  }

#' Funnel Plot analysis (`FunnelPlot`).
#' @export
meta_analysis_funnel_plot <- jaspNg::jasp_analysis(
  "FunnelPlot",
  options    = FunnelPlotOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  if (!ma_nonempty_str(opts$effect_size) || !ma_nonempty_str(opts$effect_size_standard_error)) {
    return(report)
  }

  method_code <- ma_method_to_metafor(opts$method)
  is_re <- !(method_code %in% c("EE", "FE"))
  has_split <- ma_nonempty_str(opts$split) && opts$split %in% data$columns

  # Core columns for cached model fitting
  fit_cols <- unique(c(opts$effect_size, opts$effect_size_standard_error, if (has_split) opts$split))
  fit_view <- data$select(fit_cols)

  # Optional display/mapping columns (changes here do NOT invalidate fit CAS!)
  extra_cols <- unique(c(
    if (ma_nonempty_str(opts$study_label) && opts$study_label %in% data$columns) opts$study_label,
    if (ma_nonempty_str(opts$estimates_mapping_color) && opts$estimates_mapping_color %in% data$columns) opts$estimates_mapping_color,
    if (ma_nonempty_str(opts$estimates_mapping_shape) && opts$estimates_mapping_shape %in% data$columns) opts$estimates_mapping_shape
  ))
  extra_df <- if (length(extra_cols) > 0L) data$select(extra_cols)$to_data_frame(include_row_id = FALSE) else NULL

  split_levels <- if (has_split) {
    jaspNg::jasp_factor_levels(fit_view$to_data_frame(include_row_id = FALSE)[[opts$split]])
  } else {
    list(NULL)
  }

  # Loop OUTSIDE jasp_step across splits
  fit_list <- list()
  for (idx in seq_along(split_levels)) {
    lv <- split_levels[[idx]]
    key <- if (is.null(lv)) "full" else as.character(lv)
    fit_list[[key]] <- fp_fit_rma_step(fit_view, opts$effect_size, opts$effect_size_standard_error,
                                       if (has_split) opts$split else "", lv, method_code)
  }

  ci_levels <- ma_parse_num_vec(opts$funnel_prediction_interval, default = c(0.90, 0.95, 0.99))
  ci_levels <- ci_levels[ci_levels > 0 & ci_levels < 1]
  if (length(ci_levels) == 0L) ci_levels <- c(0.90, 0.95, 0.99)
  es_lbl <- "Effect Size"
  se_lbl <- "Standard Error"

  # 1. Main Funnel Plots
  for (key in names(fit_list)) {
    fr <- fit_list[[key]]
    if (length(fr$yi) == 0L) next
    st_df <- data.frame(yi = fr$yi, sei = fr$sei, `_row_id` = fr$row_ids, check.names = FALSE, stringsAsFactors = FALSE)
    if (!is.null(extra_df)) {
      if (ma_nonempty_str(opts$study_label) && opts$study_label %in% names(extra_df)) {
        st_df$label <- as.character(extra_df[[opts$study_label]][fr$keep_idx])
      }
      if (ma_nonempty_str(opts$estimates_mapping_color) && opts$estimates_mapping_color %in% names(extra_df)) {
        st_df$group <- ma_to_factor(extra_df[[opts$estimates_mapping_color]][fr$keep_idx])
      }
      if (ma_nonempty_str(opts$estimates_mapping_shape) && opts$estimates_mapping_shape %in% names(extra_df)) {
        st_df$shape_grp <- ma_to_factor(extra_df[[opts$estimates_mapping_shape]][fr$keep_idx])
      }
    }

    funnels <- list()
    if (isTRUE(opts$funnel_under_h0)) {
      funnels[[length(funnels) + 1L]] <- list(
        mu        = opts$funnel_under_h0_parameters_fixed_mu,
        tau       = opts$funnel_under_h0_parameters_fixed_tau,
        levels    = ci_levels,
        fill      = isTRUE(opts$funnel_under_h0_fill_colors),
        line_type = opts$funnel_under_h0_line_type,
        name      = "H0"
      )
    }
    h1_mu <- opts$funnel_under_h1_parameters_fixed_mu
    h1_tau <- opts$funnel_under_h1_parameters_fixed_tau
    if (isTRUE(opts$funnel_under_h1)) {
      if (identical(opts$funnel_under_h1_parameters, "estimated") && !is.null(fr$fit)) {
        h1_mu  <- fr$mu_est
        h1_tau <- if (isTRUE(opts$funnel_under_h1_include_heterogeneity) && is_re && ma_is_finite_scalar(fr$tau_est)) fr$tau_est else 0
      }
      funnels[[length(funnels) + 1L]] <- list(
        mu        = h1_mu,
        tau       = h1_tau,
        levels    = ci_levels,
        fill      = isTRUE(opts$funnel_under_h1_fill_colors),
        line_type = opts$funnel_under_h1_line_type,
        name      = "H1"
      )
    }

    # Optional label filtering (outsideH0 / outsideH1)
    show_lbl <- !identical(opts$estimates_mapping_label, "none") && "label" %in% names(st_df)
    if (show_lbl && opts$estimates_mapping_label %in% c("outsideH0", "outsideH1")) {
      z_max <- stats::qnorm(0.5 + max(ci_levels) / 2)
      ref_mu  <- if (opts$estimates_mapping_label == "outsideH0") opts$funnel_under_h0_parameters_fixed_mu else h1_mu
      ref_tau <- if (opts$estimates_mapping_label == "outsideH0") opts$funnel_under_h0_parameters_fixed_tau else h1_tau
      outside <- abs(st_df$yi - ref_mu) > z_max * sqrt(ref_tau^2 + st_df$sei^2)
      st_df$label[!outside] <- ""
    }

    # Optional sunset power enhancement bands + right-hand Power axis under H1
    pb_df <- NULL
    pt_df <- NULL
    if (isTRUE(opts$funnel_under_h1) && isTRUE(opts$funnel_under_h1_power_enhancement) && abs(h1_mu) > 1e-8) {
      pbreaks <- sort(unique(ma_parse_num_vec(opts$funnel_under_h1_power_enhancement_breaks, default = c(0.15, 0.30, 0.50, 0.70, 0.90))))
      pbreaks <- pbreaks[pbreaks > 0.05 & pbreaks < 1]
      if (length(pbreaks) >= 1L) {
        max_se_plot <- max(c(0.1, st_df$sei), na.rm = TRUE) * 1.06
        z_a <- stats::qnorm(0.975)
        pwr_of_se <- function(se_val) {
          if (se_val <= 1e-12) return(1.0)
          stats::pnorm(abs(h1_mu) / se_val - z_a) + stats::pnorm(-abs(h1_mu) / se_val - z_a)
        }
        se_for_p <- function(pwr) {
          tryCatch(
            stats::uniroot(function(s) pwr_of_se(s) - pwr, interval = c(1e-7, max(100, max_se_plot * 100)))$root,
            error = function(e) abs(h1_mu) / (z_a + stats::qnorm(pwr))
          )
        }
        # Descending power breaks => ascending SE thresholds (small SE = high power at top)
        p_desc <- sort(pbreaks, decreasing = TRUE)
        se_thr <- vapply(p_desc, se_for_p, numeric(1L))
        # Build contiguous bands spanning [0, max_se_plot]
        edges <- c(0.0, se_thr, Inf)
        n_bands <- length(edges) - 1L
        # Classic sunset RdYlGn palette (high power green -> medium yellow -> low power red)
        rdylgn_stops <- c("#006837", "#31a354", "#a1d99b", "#ffffbf", "#fdae61", "#d7191c", "#a50026")
        pal_fn <- grDevices::colorRampPalette(rdylgn_stops)
        band_cols <- pal_fn(n_bands)

        pb_all <- data.frame(
          se_lo      = edges[-length(edges)],
          se_hi      = pmin(edges[-1L], max_se_plot),
          fill_color = band_cols,
          stringsAsFactors = FALSE
        )
        pb_df <- pb_all[pb_all$se_lo < max_se_plot & pb_all$se_hi > pb_all$se_lo, , drop = FALSE]

        # Right-hand Power axis ticks at 100%, each in-range break, and bottom SE power
        in_rng <- is.finite(se_thr) & se_thr > 1e-4 & se_thr < max_se_plot * 0.96
        bot_pwr <- round(100 * pwr_of_se(max_se_plot))
        pt_df <- data.frame(
          se    = c(0.0, se_thr[in_rng], max_se_plot),
          label = c("100%", paste0(round(100 * p_desc[in_rng]), "%"), paste0(bot_pwr, "%")),
          stringsAsFactors = FALSE
        )
      }
    }

    p_title <- if (has_split) sprintf("Funnel Plot (%s: %s)", ma_display_name(data, opts$split), key) else "Funnel Plot"
    p_id    <- if (has_split) ma_slug_id(key, prefix = "funnel_plot") else "funnel_plot"
    spec <- ma_plot_funnel(
      studies_df   = st_df,
      funnels      = funnels,
      power_bands  = pb_df,
      power_ticks  = pt_df,
      effect_label = es_lbl,
      se_label     = se_lbl,
      color_title  = if (ma_nonempty_str(opts$estimates_mapping_color)) ma_display_name(data, opts$estimates_mapping_color) else NULL,
      shape_title  = if (ma_nonempty_str(opts$estimates_mapping_shape)) ma_display_name(data, opts$estimates_mapping_shape) else NULL,
      legend_pos   = opts$estimates_legend_position,
      palette      = opts$color_palette,
      show_labels  = show_lbl
    )
    report$plot(id = p_id, title = p_title, spec = spec)
  }

  # 2. H1 Estimates Table
  if (isTRUE(opts$funnel_under_h1) && identical(opts$funnel_under_h1_parameters, "estimated") &&
      isTRUE(opts$funnel_under_h1_estimates_table)) {
    cols <- list()
    if (has_split) cols[[length(cols) + 1L]] <- jaspNg::jasp_col("split", ma_display_name(data, opts$split), "string")
    cols <- c(cols, list(
      jaspNg::jasp_col("k",      "Estimates",    "int"),
      jaspNg::jasp_col("mu_est", "Estimate",     "number", overtitle = "Estimate \u03bc"),
      jaspNg::jasp_col("mu_l",   "Lower 95% CI", "number", overtitle = "Estimate \u03bc"),
      jaspNg::jasp_col("mu_u",   "Upper 95% CI", "number", overtitle = "Estimate \u03bc"),
      jaspNg::jasp_col("mu_p",   "p",            "pvalue", overtitle = "Estimate \u03bc")
    ))
    if (is_re) {
      cols <- c(cols, list(
        jaspNg::jasp_col("tau_est", "Estimate",     "number", overtitle = "Estimate \u03c4"),
        jaspNg::jasp_col("tau_l",   "Lower 95% CI", "number", overtitle = "Estimate \u03c4"),
        jaspNg::jasp_col("tau_u",   "Upper 95% CI", "number", overtitle = "Estimate \u03c4"),
        jaspNg::jasp_col("tau_p",   "p",            "pvalue", overtitle = "Estimate \u03c4")
      ))
    }
    rows_h1 <- lapply(names(fit_list), function(key) {
      fr <- fit_list[[key]]
      r <- list(k = fr$k, mu_est = fr$mu_est, mu_l = fr$mu_l, mu_u = fr$mu_u, mu_p = fr$mu_p)
      if (has_split) r <- c(list(split = key), r)
      if (is_re) r <- c(r, list(tau_est = fr$tau_est, tau_l = fr$tau_l, tau_u = fr$tau_u, tau_p = fr$tau_p))
      r
    })
    report$table(id = "h1_estimates", title = "H\u2081 Funnel Parameter Estimates", columns = cols, rows = rows_h1)
  }

  # 3. Funnel Plot Asymmetry Tests
  if (isTRUE(opts$funnel_plot_asymmetry_tests)) {
    asym_res <- lapply(names(fit_list), function(key) {
      fp_asymmetry_step(
        fit_list[[key]],
        opts$funnel_plot_asymmetry_tests_meta_regression,
        opts$funnel_plot_asymmetry_tests_weighted_regression,
        opts$funnel_plot_asymmetry_tests_rank_correlation
      )
    })
    names(asym_res) <- names(fit_list)

    if (isTRUE(opts$funnel_plot_asymmetry_tests_meta_regression)) {
      cols <- list()
      if (has_split) cols[[length(cols) + 1L]] <- jaspNg::jasp_col("split", ma_display_name(data, opts$split), "string")
      cols <- c(cols, list(
        jaspNg::jasp_col("k",    "Estimates",    "int"),
        jaspNg::jasp_col("z",    "z",            "number", overtitle = "Asymmetry Test"),
        jaspNg::jasp_col("p",    "p",            "pvalue", overtitle = "Asymmetry Test"),
        jaspNg::jasp_col("est",  "Estimate",     "number", overtitle = "Limit Estimate \u03bc"),
        jaspNg::jasp_col("l_ci", "Lower 95% CI", "number", overtitle = "Limit Estimate \u03bc"),
        jaspNg::jasp_col("u_ci", "Upper 95% CI", "number", overtitle = "Limit Estimate \u03bc")
      ))
      rows_mr <- lapply(names(asym_res), function(key) {
        m <- asym_res[[key]]$meta_reg
        r <- list(k = m$k, z = m$z, p = m$p, est = m$est, l_ci = m$l_ci, u_ci = m$u_ci)
        if (has_split) r <- c(list(split = key), r)
        r
      })
      report$table(id = "asymmetry_meta_regression", title = "Meta-Regression Test for Funnel Plot Asymmetry", columns = cols, rows = rows_mr)
    }

    if (isTRUE(opts$funnel_plot_asymmetry_tests_weighted_regression)) {
      cols <- list()
      if (has_split) cols[[length(cols) + 1L]] <- jaspNg::jasp_col("split", ma_display_name(data, opts$split), "string")
      cols <- c(cols, list(
        jaspNg::jasp_col("k",    "Estimates",    "int"),
        jaspNg::jasp_col("t",    "t",            "number", overtitle = "Asymmetry Test"),
        jaspNg::jasp_col("df",   "df",           "int",    overtitle = "Asymmetry Test"),
        jaspNg::jasp_col("p",    "p",            "pvalue", overtitle = "Asymmetry Test"),
        jaspNg::jasp_col("est",  "Estimate",     "number", overtitle = "Limit Estimate \u03bc"),
        jaspNg::jasp_col("l_ci", "Lower 95% CI", "number", overtitle = "Limit Estimate \u03bc"),
        jaspNg::jasp_col("u_ci", "Upper 95% CI", "number", overtitle = "Limit Estimate \u03bc")
      ))
      rows_eg <- lapply(names(asym_res), function(key) {
        m <- asym_res[[key]]$egger
        r <- list(k = m$k, t = m$t, df = m$df, p = m$p, est = m$est, l_ci = m$l_ci, u_ci = m$u_ci)
        if (has_split) r <- c(list(split = key), r)
        r
      })
      report$table(id = "asymmetry_weighted_regression", title = "Weighted Regression Test for Funnel Plot Asymmetry (Egger's Test)", columns = cols, rows = rows_eg)
    }

    if (isTRUE(opts$funnel_plot_asymmetry_tests_rank_correlation)) {
      cols <- list()
      if (has_split) cols[[length(cols) + 1L]] <- jaspNg::jasp_col("split", ma_display_name(data, opts$split), "string")
      cols <- c(cols, list(
        jaspNg::jasp_col("k",   "Estimates", "int"),
        jaspNg::jasp_col("tau", "\u03c4",    "number"),
        jaspNg::jasp_col("p",   "p",         "pvalue")
      ))
      rows_bg <- lapply(names(asym_res), function(key) {
        m <- asym_res[[key]]$begg
        r <- list(k = m$k, tau = m$tau, p = m$p)
        if (has_split) r <- c(list(split = key), r)
        r
      })
      report$table(id = "asymmetry_rank_correlation", title = "Rank Correlation Test for Funnel Plot Asymmetry (Begg's Test)", columns = cols, rows = rows_bg)
    }
  }

  # 4. Trim and Fill
  if (isTRUE(opts$trim_and_fill)) {
    tf_list <- lapply(names(fit_list), function(key) {
      fp_trimfill_step(fit_list[[key]], opts$trim_and_fill_estimator, method_code)
    })
    names(tf_list) <- names(fit_list)

    for (key in names(tf_list)) {
      tf <- tf_list[[key]]
      fr <- fit_list[[key]]
      if (!is.null(tf$error) || length(fr$yi) == 0L) next
      st_df <- data.frame(yi = fr$yi, sei = fr$sei, `_row_id` = fr$row_ids, check.names = FALSE)
      tf_tau <- if (isTRUE(opts$trim_and_fill_include_heterogeneity) && is_re && ma_is_finite_scalar(tf$tau_est)) tf$tau_est else 0
      tf_funnels <- list(list(
        mu        = tf$mu_est,
        tau       = tf_tau,
        levels    = ci_levels,
        fill      = isTRUE(opts$trim_and_fill_fill_colors),
        line_type = opts$trim_and_fill_line_type,
        name      = "TrimFill"
      ))
      spec_tf <- ma_plot_funnel(
        studies_df   = st_df,
        funnels      = tf_funnels,
        imputed_df   = tf$imputed,
        effect_label = es_lbl,
        se_label     = se_lbl,
        legend_pos   = opts$estimates_legend_position,
        palette      = opts$color_palette
      )
      p_title <- if (has_split) sprintf("Trim and Fill Funnel Plot (%s: %s)", ma_display_name(data, opts$split), key) else "Trim and Fill Funnel Plot"
      p_id    <- if (has_split) ma_slug_id(key, prefix = "trim_fill_plot") else "trim_fill_plot"
      report$plot(id = p_id, title = p_title, spec = spec_tf)
    }

    if (isTRUE(opts$trim_and_fill_estimates_table)) {
      cols <- list()
      if (has_split) cols[[length(cols) + 1L]] <- jaspNg::jasp_col("split", ma_display_name(data, opts$split), "string")
      cols <- c(cols, list(
        jaspNg::jasp_col("k",         "Estimates",         "int"),
        jaspNg::jasp_col("missing_k", "Missing Estimates", "int", overtitle = "Trim and Fill")
      ))
      if (identical(opts$trim_and_fill_estimator, "R0")) {
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col("missing_p", "p", "pvalue", overtitle = "Trim and Fill")
      }
      cols <- c(cols, list(
        jaspNg::jasp_col("mu_est", "Estimate",     "number", overtitle = "Adjusted Estimate \u03bc"),
        jaspNg::jasp_col("mu_l",   "Lower 95% CI", "number", overtitle = "Adjusted Estimate \u03bc"),
        jaspNg::jasp_col("mu_u",   "Upper 95% CI", "number", overtitle = "Adjusted Estimate \u03bc"),
        jaspNg::jasp_col("mu_p",   "p",            "pvalue", overtitle = "Adjusted Estimate \u03bc")
      ))
      if (is_re) {
        cols <- c(cols, list(
          jaspNg::jasp_col("tau_est", "Estimate",     "number", overtitle = "Adjusted Estimate \u03c4"),
          jaspNg::jasp_col("tau_l",   "Lower 95% CI", "number", overtitle = "Adjusted Estimate \u03c4"),
          jaspNg::jasp_col("tau_u",   "Upper 95% CI", "number", overtitle = "Adjusted Estimate \u03c4"),
          jaspNg::jasp_col("tau_p",   "p",            "pvalue", overtitle = "Adjusted Estimate \u03c4")
        ))
      }
      rows_tf <- lapply(names(tf_list), function(key) {
        tf <- tf_list[[key]]
        r <- list(k = tf$k_obs, missing_k = tf$missing_k, mu_est = tf$mu_est, mu_l = tf$mu_l, mu_u = tf$mu_u, mu_p = tf$mu_p)
        if (identical(opts$trim_and_fill_estimator, "R0")) r$missing_p <- tf$missing_p
        if (has_split) r <- c(list(split = key), r)
        if (is_re) r <- c(r, list(tau_est = tf$tau_est, tau_l = tf$tau_l, tau_u = tf$tau_u, tau_p = tf$tau_p))
        r
      })
      report$table(id = "trim_fill_estimates", title = "Trim and Fill Parameter Estimates", columns = cols, rows = rows_tf)
    }
  }

  # 5. Fail-Safe N
  if (isTRUE(opts$fail_safe_n)) {
    cols <- list()
    if (has_split) cols[[length(cols) + 1L]] <- jaspNg::jasp_col("split", ma_display_name(data, opts$split), "string")
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("k", "Estimates", "int")
    if (isTRUE(opts$fail_safe_n_rosenthal)) cols[[length(cols) + 1L]] <- jaspNg::jasp_col("rosenthal", "Rosenthal", "int", overtitle = "Fail-Safe N")
    if (isTRUE(opts$fail_safe_n_orwin))     cols[[length(cols) + 1L]] <- jaspNg::jasp_col("orwin",     "Orwin",     "int", overtitle = "Fail-Safe N")
    if (isTRUE(opts$fail_safe_n_rosenberg)) cols[[length(cols) + 1L]] <- jaspNg::jasp_col("rosenberg", "Rosenberg", "int", overtitle = "Fail-Safe N")
    if (isTRUE(opts$fail_safe_n_general))   cols[[length(cols) + 1L]] <- jaspNg::jasp_col("general",   "General",   "int", overtitle = "Fail-Safe N")

    rows_fsn <- lapply(names(fit_list), function(key) {
      fr <- fit_list[[key]]
      fs <- fp_fsn_step(
        fr$yi, fr$sei, method_code,
        opts$fail_safe_n_rosenthal, opts$fail_safe_n_orwin,
        opts$fail_safe_n_rosenberg, opts$fail_safe_n_general,
        opts$fail_safe_n_general_exact, opts$fail_safe_n_alpha, opts$fail_safe_n_target
      )
      r <- list(k = fs$k)
      if (has_split) r <- c(list(split = key), r)
      if (isTRUE(opts$fail_safe_n_rosenthal)) r$rosenthal <- if (is.na(fs$rosenthal)) NULL else fs$rosenthal
      if (isTRUE(opts$fail_safe_n_orwin))     r$orwin     <- if (is.na(fs$orwin)) NULL else fs$orwin
      if (isTRUE(opts$fail_safe_n_rosenberg)) r$rosenberg <- if (is.na(fs$rosenberg)) NULL else fs$rosenberg
      if (isTRUE(opts$fail_safe_n_general))   r$general   <- if (is.na(fs$general)) NULL else fs$general
      r
    })
    report$table(id = "fail_safe_n_table", title = "Fail-Safe N Summary Table", columns = cols, rows = rows_fsn)
  }

  report
}
