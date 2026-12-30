# Classical Prediction Model Performance Meta-Analysis
# (`ClassicalPredictionPerformance` -> `meta_analysis_classical_prediction_performance`)
# Ported from jaspMetaAnalysis PR #506 (`classicalpredictionperformance.R`,
# `predictionperformance-validation.R`, `predictionperformance-output.R`,
# `predictionperformance-funnel.R`) using `metamisc::valmeta` and `metamisc::fat`.

ClassicalPredictionPerformanceOptions <- jaspNg::jasp_options(
  # Data inputs (PredictionPerformanceData.qml)
  effect_size                                              = jaspNg::opt_var(default = NULL),
  effect_size_se                                           = jaspNg::opt_var(default = NULL),
  effect_size_ci                                           = jaspNg::opt_pairs(default = list()),
  number_of_participants                                   = jaspNg::opt_var(default = NULL),
  number_of_observed_events                                = jaspNg::opt_var(default = NULL),
  number_of_expected_events                                = jaspNg::opt_var(default = NULL),
  study_label                                              = jaspNg::opt_var(default = NULL),
  measure                                                  = jaspNg::opt_enum(c("oeRatio", "cStatistic"), default = "oeRatio"),
  # Inference (PredictionPerformanceInference.qml)
  method                                                   = jaspNg::opt_enum(
    c("fixedEffects", "maximumLikelihood", "restrictedML", "derSimonianLaird",
      "hedges", "hunterSchmidt", "sidikJonkman", "empiricalBayes", "pauleMandel"),
    default = "restrictedML"
  ),
  within_study_variation                                   = jaspNg::opt_enum(
    c("normal/log", "normal/logit", "normal/identity", "poisson/log"),
    default = "normal/log"
  ),
  prior_and_posterior_plot                                 = jaspNg::opt_bool(default = FALSE),
  forest_plot                                              = jaspNg::opt_bool(default = FALSE),
  forest_plot_labels                                       = jaspNg::opt_bool(default = TRUE),
  forest_plot_estimates                                    = jaspNg::opt_bool(default = TRUE),
  export_computed_effect_size                              = jaspNg::opt_bool(default = FALSE),
  export_computed_effect_size_oe_ratio_column_name         = jaspNg::opt_string(default = ""),
  export_computed_effect_size_oe_ratio_l_ci_column_name    = jaspNg::opt_string(default = "", alias = "exportComputedEffectSizeOeRatioLCiColumnName"),
  export_computed_effect_size_oe_ratio_u_ci_column_name    = jaspNg::opt_string(default = "", alias = "exportComputedEffectSizeOeRatioUCiColumnName"),
  export_computed_effect_size_c_statistic_column_name      = jaspNg::opt_string(default = ""),
  export_computed_effect_size_c_statistic_l_ci_column_name = jaspNg::opt_string(default = "", alias = "exportComputedEffectSizeCStatisticLCiColumnName"),
  export_computed_effect_size_c_statistic_u_ci_column_name = jaspNg::opt_string(default = "", alias = "exportComputedEffectSizeCStatisticUCiColumnName"),
  funnel_plot_asymmetry_test                               = jaspNg::opt_bool(default = FALSE),
  funnel_plot_asymmetry_test_egger_unweighted              = jaspNg::opt_bool(default = TRUE),
  funnel_plot_asymmetry_test_egger_multiplicative_overdispersion = jaspNg::opt_bool(default = FALSE),
  funnel_plot_asymmetry_test_macaskill                     = jaspNg::opt_bool(default = FALSE),
  funnel_plot_asymmetry_test_macaskill_pooled              = jaspNg::opt_bool(default = FALSE),
  funnel_plot_asymmetry_test_peters                        = jaspNg::opt_bool(default = FALSE),
  funnel_plot_asymmetry_test_debray                        = jaspNg::opt_bool(default = FALSE),
  funnel_plot_asymmetry_test_plot                          = jaspNg::opt_bool(default = FALSE)
)

# ── 1. Helpers ────────────────────────────────────────────────────────────────

.cpp_extract_ci_pair <- function(ci_opt) {
  if (is.null(ci_opt) || length(ci_opt) == 0L) return(character(0))
  p1 <- ci_opt[[1L]]
  if (is.list(p1)) p1 <- unlist(p1, use.names = FALSE)
  p1 <- as.character(p1)
  p1 <- p1[!is.na(p1) & nzchar(p1)]
  if (length(p1) == 2L) p1 else character(0)
}

.cpp_is_ready <- function(opts, ci_pair) {
  has_es <- ma_nonempty_str(opts$effect_size)
  has_se <- ma_nonempty_str(opts$effect_size_se)
  has_ci <- length(ci_pair) == 2L
  has_n  <- ma_nonempty_str(opts$number_of_participants)
  has_o  <- ma_nonempty_str(opts$number_of_observed_events)
  has_e  <- ma_nonempty_str(opts$number_of_expected_events)

  if (has_es && has_se) return(TRUE)
  if (has_es && has_ci) return(TRUE)
  if (identical(opts$measure, "cStatistic") && has_es && has_n && has_o) return(TRUE)
  if (identical(opts$measure, "oeRatio") && has_o && has_e) return(TRUE)
  FALSE
}

.cpp_normalize_link <- function(measure, link) {
  lk <- as.character(link %||% "")[1L]
  if (identical(measure, "oeRatio")) {
    if (lk %in% c("normal/log", "normal/identity", "poisson/log")) lk else "normal/log"
  } else {
    if (lk %in% c("normal/logit", "normal/identity")) lk else "normal/logit"
  }
}

.cpp_fat_label <- function(code) {
  switch(
    code,
    "E-UW"  = "Egger (unweighted)",
    "E-FIV" = "Egger (multiplicative overdispersion)",
    "M-FIV" = "Macaskill",
    "M-FPV" = "Macaskill (pooled)",
    "P-FPV" = "Peters",
    "D-FIV" = "Debray",
    code
  )
}

.cpp_backtransform_study <- function(vals, model_link) {
  v <- as.numeric(vals)
  if (identical(model_link, "normal/logit")) {
    stats::plogis(v)
  } else if (model_link %in% c("normal/log", "poisson/log")) {
    exp(v)
  } else {
    v
  }
}

# ── 2. Cached Steps ───────────────────────────────────────────────────────────

cpp_valmeta_fit_step <- jaspNg::jasp_step(cache = "auto", max_rows = 500000L) %jasp%
  function(view, fit_opts) {
    df <- view$to_data_frame(include_row_id = TRUE)
    rids <- as.integer(df[["__row_id"]])
    df[["__row_id"]] <- NULL

    get_num <- function(col) {
      if (!ma_nonempty_str(col) || !(col %in% names(df))) return(NULL)
      ma_to_numeric(df[[col]])
    }

    es_v   <- get_num(fit_opts$effect_size)
    se_v   <- get_num(fit_opts$effect_size_se)
    cilb_v <- get_num(fit_opts$ci_lb)
    ciub_v <- get_num(fit_opts$ci_ub)
    n_v    <- get_num(fit_opts$number_of_participants)
    o_v    <- get_num(fit_opts$number_of_observed_events)
    e_v    <- get_num(fit_opts$number_of_expected_events)
    slab_v <- if (ma_nonempty_str(fit_opts$study_label) && fit_opts$study_label %in% names(df)) {
      as.character(df[[fit_opts$study_label]])
    } else {
      NULL
    }

    # Validation matching .metamiscCheckData
    num_list <- Filter(Negate(is.null), list(es = es_v, se = se_v, cilb = cilb_v, ciub = ciub_v, N = n_v, O = o_v, E = e_v))
    for (nm in names(num_list)) {
      v <- num_list[[nm]]
      if (any(is.infinite(v))) {
        return(list(error = sprintf("Input variable contains infinite values (%s).", nm)))
      }
      if (any(v < 0, na.rm = TRUE)) {
        return(list(error = sprintf("Input variable contains negative values (%s).", nm)))
      }
    }
    if (!is.null(se_v) && any(se_v <= 0, na.rm = TRUE)) {
      return(list(error = "Standard errors must be strictly positive."))
    }
    if (!is.null(n_v) && any(n_v <= 0, na.rm = TRUE)) {
      return(list(error = "Number of participants must be strictly positive."))
    }
    if (nrow(df) < 2L) {
      return(list(error = "At least two studies are required."))
    }

    is_c <- identical(fit_opts$measure, "cStatistic")
    meas_arg <- if (is_c) "cstat" else "OE"
    link_use <- .cpp_normalize_link(fit_opts$measure, fit_opts$within_study_variation)
    method_mf <- ma_method_to_metafor(fit_opts$method, "metaAnalysis")

    pars_arg <- if (is_c) list(model.cstat = link_use) else list(model.oe = link_use)

    val_args <- list(
      measure = meas_arg,
      method  = method_mf,
      pars    = pars_arg
    )
    if (is_c) {
      if (!is.null(es_v))   val_args$cstat      <- es_v
      if (!is.null(se_v))   val_args$cstat.se   <- se_v
      if (!is.null(cilb_v)) val_args$cstat.cilb <- cilb_v
      if (!is.null(ciub_v)) val_args$cstat.ciub <- ciub_v
    } else {
      if (!is.null(es_v))   val_args$OE         <- es_v
      if (!is.null(se_v))   val_args$OE.se      <- se_v
      if (!is.null(cilb_v)) val_args$OE.cilb    <- cilb_v
      if (!is.null(ciub_v)) val_args$OE.ciub    <- ciub_v
    }
    if (!is.null(n_v))    val_args$N    <- n_v
    if (!is.null(o_v))    val_args$O    <- o_v
    if (!is.null(e_v))    val_args$E    <- e_v
    if (!is.null(slab_v)) val_args$slab <- slab_v

    fit <- tryCatch(
      suppressWarnings(do.call(metamisc::valmeta, val_args)),
      error = function(e) e
    )
    if (inherits(fit, "error")) {
      return(list(error = sprintf("metamisc package failed with the following error: '%s'", conditionMessage(fit))))
    }

    dat_m <- as.data.frame(fit$data)
    use_blup <- identical(link_use, "poisson/log") && !identical(method_mf, "FE") &&
      all(c("theta.blup", "theta.se.blup") %in% names(dat_m))
    theta_col    <- if (use_blup) "theta.blup" else "theta"
    theta_se_col <- if (use_blup) "theta.se.blup" else "theta.se"

    yi_bt     <- .cpp_backtransform_study(dat_m[["theta"]], fit$model)
    yi_lci_bt <- .cpp_backtransform_study(dat_m[["theta.cilb"]], fit$model)
    yi_uci_bt <- .cpp_backtransform_study(dat_m[["theta.ciub"]], fit$model)

    study_labels <- if (!is.null(fit$slab) && length(fit$slab) == nrow(dat_m)) {
      as.character(fit$slab)
    } else if (!is.null(slab_v) && length(slab_v) == nrow(dat_m)) {
      slab_v
    } else {
      sprintf("Study %d", seq_len(nrow(dat_m)))
    }

    # Study weights from underlying metafor fit if available
    wts <- tryCatch(as.numeric(stats::weights(fit$fit)), error = function(e) NULL)
    if (is.null(wts) || length(wts) != nrow(dat_m)) {
      se_tmp <- as.numeric(dat_m[[theta_se_col]])
      wts <- ifelse(is.finite(se_tmp) & se_tmp > 0, 1 / se_tmp^2, 1)
    }

    list(
      error        = NULL,
      est          = as.numeric(fit$est),
      ci_lb        = as.numeric(fit$ci.lb),
      ci_ub        = as.numeric(fit$ci.ub),
      pi_lb        = as.numeric(fit$pi.lb),
      pi_ub        = as.numeric(fit$pi.ub),
      numstudies   = as.integer(fit$numstudies),
      model_link   = as.character(fit$model),
      method_mf    = method_mf,
      theta        = as.numeric(dat_m[[theta_col]]),
      theta_se     = as.numeric(dat_m[[theta_se_col]]),
      yi_bt        = yi_bt,
      yi_lci_bt    = yi_lci_bt,
      yi_uci_bt    = yi_uci_bt,
      study_labels = study_labels,
      weights      = wts,
      row_ids      = rids
    )
  }

cpp_fat_fit_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(theta, theta_se, method_code, n_total, d_total) {
    if (method_code %in% c("M-FIV", "M-FPV", "P-FPV") && is.null(n_total)) {
      return(list(error = "The number of participants must be specified.", method = method_code))
    }
    if (method_code %in% c("M-FPV", "P-FPV", "D-FIV") && is.null(d_total)) {
      return(list(error = "The number of observed events must be specified.", method = method_code))
    }

    args <- list(b = theta, b.se = theta_se, method = method_code)
    if (method_code %in% c("M-FIV", "M-FPV", "P-FPV")) args$n.total <- n_total
    if (method_code %in% c("M-FPV", "P-FPV", "D-FIV")) args$d.total <- d_total

    fit <- tryCatch(suppressWarnings(do.call(metamisc::fat, args)), error = function(e) e)
    if (inherits(fit, "error")) {
      return(list(error = conditionMessage(fit), method = method_code))
    }
    if (is.null(fit$pval) || is.na(fit$pval)) {
      return(list(error = "The regression model could not be estimated.", method = method_code))
    }

    # Build regression line & 90% confidence band for plot (matching .metamiscFitFunnelAsymmetryggPlot)
    plot_data <- NULL
    if (!is.null(fit$model) && !is.null(fit$model$data) && !(method_code %in% c("M-FPV"))) {
      md <- fit$model$data
      x_obs <- as.numeric(md[, "y"]) # effect size on x-axis
      y_obs <- as.numeric(md[, "x"]) # precision/SE/N/1/O on y-axis
      ok <- is.finite(x_obs) & is.finite(y_obs)
      if (sum(ok) >= 2L) {
        y_rng <- if (method_code %in% c("E-UW", "E-FIV")) c(0, max(y_obs[ok]) * 1.05) else range(y_obs[ok])
        y_grid <- seq(y_rng[1L], y_rng[2L], length.out = 100L)
        nd <- data.frame(x = y_grid)
        pr <- tryCatch(stats::predict(fit$model, newdata = nd, se.fit = TRUE), error = function(e) NULL)
        if (!is.null(pr)) {
          crit <- stats::qt(0.95, df = fit$df) # 90% CI matching confint.level = 0.1
          plot_data <- list(
            pts = data.frame(effect = x_obs[ok], yval = y_obs[ok]),
            band = data.frame(
              yval = y_grid,
              mean = as.numeric(pr$fit),
              lo   = as.numeric(pr$fit - crit * pr$se.fit),
              hi   = as.numeric(pr$fit + crit * pr$se.fit)
            ),
            ref_x = as.numeric(fit$fema$b[1L])
          )
        }
      }
    }

    list(
      error     = NULL,
      method    = method_code,
      tval      = as.numeric(fit$tval),
      df        = as.integer(fit$df),
      pval      = as.numeric(fit$pval),
      plot_data = plot_data
    )
  }

# ── 3. Vega-Lite v6 FAT Funnel Asymmetry Plot Builder ─────────────────────────

.cpp_plot_fat_vl6 <- function(fat_res, row_ids = NULL) {
  pd <- fat_res$plot_data
  if (is.null(pd)) return(NULL)
  mc <- fat_res$method
  rev_y <- mc %in% c("E-UW", "E-FIV", "P-FPV", "D-FIV")
  y_lbl <- switch(
    mc,
    "E-UW"  = "Standard Error",
    "E-FIV" = "Standard Error",
    "M-FIV" = "Sample Size",
    "P-FPV" = "1 / Sample Size",
    "D-FIV" = "1 / Total Events",
    "Precision"
  )

  pts <- pd$pts
  if (!is.null(row_ids) && length(row_ids) == nrow(pts)) pts[["_row_id"]] <- as.integer(row_ids)
  band <- pd$band[order(pd$band$yval), , drop = FALSE]

  x_scale <- jaspGraphsNg::vl_scale(zero = FALSE)
  y_scale <- if (isTRUE(rev_y)) jaspGraphsNg::vl_scale(reverse = TRUE, zero = mc %in% c("E-UW", "E-FIV")) else jaspGraphsNg::vl_scale(zero = FALSE)
  x_enc <- jaspGraphsNg::vl_q("effect", title = "Effect Size (analysis scale)", scale = x_scale)
  y_enc <- jaspGraphsNg::vl_q("yval", title = y_lbl, scale = y_scale)

  layers <- list(
    # Horizontal CI band (pre-sorted by yval, NO order/line on mark_area!)
    jaspGraphsNg::vl_chart(band) |>
      jaspGraphsNg::vl_mark_area(orient = "horizontal", opacity = 0.22, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        y  = y_enc,
        x  = jaspGraphsNg::vl_q("lo", title = "Effect Size (analysis scale)", scale = x_scale),
        x2 = jaspGraphsNg::vl_field("hi")
      ),
    # Regression mean line
    jaspGraphsNg::vl_chart(band) |>
      jaspGraphsNg::vl_mark_line(strokeDash = c(5, 4), strokeWidth = 1.8, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        y     = y_enc,
        x     = jaspGraphsNg::vl_q("mean", title = "Effect Size (analysis scale)", scale = x_scale),
        order = jaspGraphsNg::vl_q("yval")
      )
  )

  if (ma_is_finite_scalar(pd$ref_x)) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(ref_x = pd$ref_x)) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 1.3, opacity = 0.75, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("ref_x", title = "Effect Size (analysis scale)", scale = x_scale))
  }

  has_rid <- "_row_id" %in% names(pts)
  pt_layer <- jaspGraphsNg::vl_chart(pts) |>
    jaspGraphsNg::vl_mark_circle(size = 65, clip = TRUE)
  if (has_rid) pt_layer <- jaspGraphsNg::vl_params(pt_layer, jaspGraphsNg::vl_select_points())
  pt_args <- list(
    x = x_enc, y = y_enc,
    tooltip = list(
      jaspGraphsNg::vl_tooltip("effect:Q", title = "Effect Size", format = ".3f"),
      jaspGraphsNg::vl_tooltip("yval:Q", title = y_lbl, format = ".4f")
    )
  )
  if (has_rid) pt_args$opacity <- jaspGraphsNg::vl_cond("jasp_select", 0.9, 0.25)
  layers[[length(layers) + 1L]] <- do.call(jaspGraphsNg::vl_encode, c(list(pt_layer), pt_args))

  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = 440L, height = 320L, title = .cpp_fat_label(mc))
}

# ── 4. Main Analysis Entry Point ──────────────────────────────────────────────

#' Classical Prediction Model Performance Meta-Analysis (`ClassicalPredictionPerformance`).
#' @export
meta_analysis_classical_prediction_performance <- jaspNg::jasp_analysis(
  "ClassicalPredictionPerformance",
  options    = ClassicalPredictionPerformanceOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  ci_pair <- .cpp_extract_ci_pair(opts$effect_size_ci)
  if (!.cpp_is_ready(opts, ci_pair)) {
    return(report)
  }

  model_cols <- unique(c(
    opts$effect_size, opts$effect_size_se, ci_pair,
    opts$number_of_participants, opts$number_of_observed_events,
    opts$number_of_expected_events, opts$study_label
  ))
  model_cols <- intersect(model_cols[!is.na(model_cols) & nzchar(model_cols)], data$columns)
  model_view <- data$select(model_cols)

  fit_opts <- list(
    measure                   = opts$measure,
    method                    = opts$method,
    within_study_variation    = opts$within_study_variation,
    effect_size               = opts$effect_size %||% "",
    effect_size_se            = opts$effect_size_se %||% "",
    ci_lb                     = if (length(ci_pair) == 2L) ci_pair[1L] else "",
    ci_ub                     = if (length(ci_pair) == 2L) ci_pair[2L] else "",
    number_of_participants    = opts$number_of_participants %||% "",
    number_of_observed_events = opts$number_of_observed_events %||% "",
    number_of_expected_events = opts$number_of_expected_events %||% "",
    study_label               = opts$study_label %||% ""
  )

  fit_res <- cpp_valmeta_fit_step(model_view, fit_opts)

  if (!is.null(fit_res$error)) {
    report$callout(id = "valmeta_error", title = "Prediction Performance Meta-Analysis Failed",
                   content = fit_res$error, level = "error")
    return(report)
  }

  # 1) Summary Table
  sum_title <- if (identical(opts$measure, "oeRatio")) {
    "Observed-Expected Ratio Meta-Analysis Summary"
  } else {
    "Concordance Statistic Meta-Analysis Summary"
  }
  sum_cols <- list(
    jaspNg::jasp_col("estimate", "Mean",  "number"),
    jaspNg::jasp_col("lowerCI",  "Lower", "number", overtitle = "95% CI"),
    jaspNg::jasp_col("upperCI",  "Upper", "number", overtitle = "95% CI"),
    jaspNg::jasp_col("lowerPI",  "Lower", "number", overtitle = "95% PI"),
    jaspNg::jasp_col("upperPI",  "Upper", "number", overtitle = "95% PI")
  )
  sum_df <- data.frame(
    estimate = fit_res$est,
    lowerCI  = fit_res$ci_lb,
    upperCI  = fit_res$ci_ub,
    lowerPI  = fit_res$pi_lb,
    upperPI  = fit_res$pi_ub
  )
  report$table(
    id        = "summary_table",
    title     = sum_title,
    columns   = sum_cols,
    rows      = ma_df_to_rows(sum_df, vapply(sum_cols, `[[`, character(1L), "key")),
    footnotes = c(
      sprintf("Based on %d studies.", fit_res$numstudies),
      sprintf("The model was estimated using %s method with %s link function.", opts$method, fit_res$model_link)
    )
  )

  # 2) Forest Plot (native Vega-Lite v6 via ma_plot_forest)
  if (isTRUE(opts$forest_plot)) {
    n_st <- length(fit_res$yi_bt)
    st_lbls <- if (isTRUE(opts$forest_plot_labels)) {
      fit_res$study_labels
    } else {
      sprintf(" ", seq_len(n_st))
    }
    if (!isTRUE(opts$forest_plot_labels)) {
      st_lbls <- vapply(seq_len(n_st), function(i) paste(rep("\u200b", i), collapse = ""), character(1L))
    }
    rows_df <- rbind(
      data.frame(
        label     = st_lbls,
        est       = fit_res$yi_bt,
        l_ci      = fit_res$yi_lci_bt,
        u_ci      = fit_res$yi_uci_bt,
        l_pi      = rep(NA_real_, n_st),
        u_pi      = rep(NA_real_, n_st),
        weight    = fit_res$weights,
        kind      = rep("study", n_st),
        `_row_id` = if (length(fit_res$row_ids) == n_st) fit_res$row_ids else rep(NA_integer_, n_st),
        check.names = FALSE,
        stringsAsFactors = FALSE
      ),
      data.frame(
        label     = "Summary Estimate",
        est       = fit_res$est,
        l_ci      = fit_res$ci_lb,
        u_ci      = fit_res$ci_ub,
        l_pi      = fit_res$pi_lb,
        u_pi      = fit_res$pi_ub,
        weight    = NA_real_,
        kind      = "estimate",
        `_row_id` = NA_integer_,
        check.names = FALSE,
        stringsAsFactors = FALSE
      )
    )
    eff_lbl <- if (identical(opts$measure, "oeRatio")) "Observed-Expected Ratio" else "Concordance Statistic"
    ref_x <- if (identical(opts$measure, "oeRatio")) 1.0 else 0.5
    fp_spec <- ma_plot_forest(
      rows_df         = rows_df,
      effect_label    = eff_lbl,
      digits          = 2L,
      show_weights    = FALSE,
      show_right_text = isTRUE(opts$forest_plot_estimates),
      ref_lines       = ref_x,
      title           = "Forest Plot"
    )
    report$plot(id = "forest_plot", title = "Forest Plot", spec = fp_spec)
  }

  # 3) Export Computed Effect Sizes
  if (isTRUE(opts$export_computed_effect_size)) {
    is_oe <- identical(opts$measure, "oeRatio")
    col_est <- if (is_oe) opts$export_computed_effect_size_oe_ratio_column_name else opts$export_computed_effect_size_c_statistic_column_name
    col_lci <- if (is_oe) opts$export_computed_effect_size_oe_ratio_l_ci_column_name else opts$export_computed_effect_size_c_statistic_l_ci_column_name
    col_uci <- if (is_oe) opts$export_computed_effect_size_oe_ratio_u_ci_column_name else opts$export_computed_effect_size_c_statistic_u_ci_column_name

    if (ma_nonempty_str(col_est)) {
      report$output_column(key = "computed_est", name = col_est, values = fit_res$yi_bt,
                           target = data, column_type = "scale", row_ids = fit_res$row_ids)
    }
    if (ma_nonempty_str(col_lci)) {
      report$output_column(key = "computed_lci", name = col_lci, values = fit_res$yi_lci_bt,
                           target = data, column_type = "scale", row_ids = fit_res$row_ids)
    }
    if (ma_nonempty_str(col_uci)) {
      report$output_column(key = "computed_uci", name = col_uci, values = fit_res$yi_uci_bt,
                           target = data, column_type = "scale", row_ids = fit_res$row_ids)
    }
  }

  # 4) Funnel Plot Asymmetry Tests & Plots (loop OUTSIDE cached step per FAT method!)
  if (isTRUE(opts$funnel_plot_asymmetry_test)) {
    active_methods <- c(
      if (isTRUE(opts$funnel_plot_asymmetry_test_egger_unweighted))                   "E-UW",
      if (isTRUE(opts$funnel_plot_asymmetry_test_egger_multiplicative_overdispersion)) "E-FIV",
      if (isTRUE(opts$funnel_plot_asymmetry_test_macaskill))                          "M-FIV",
      if (isTRUE(opts$funnel_plot_asymmetry_test_macaskill_pooled))                   "M-FPV",
      if (isTRUE(opts$funnel_plot_asymmetry_test_peters))                             "P-FPV",
      if (isTRUE(opts$funnel_plot_asymmetry_test_debray))                             "D-FIV"
    )

    df_aux <- if (length(active_methods) > 0L) model_view$to_data_frame(include_row_id = FALSE) else NULL
    n_vec <- if (ma_nonempty_str(opts$number_of_participants) && !is.null(df_aux) && opts$number_of_participants %in% names(df_aux)) {
      ma_to_numeric(df_aux[[opts$number_of_participants]])
    } else {
      NULL
    }
    o_vec <- if (ma_nonempty_str(opts$number_of_observed_events) && !is.null(df_aux) && opts$number_of_observed_events %in% names(df_aux)) {
      ma_to_numeric(df_aux[[opts$number_of_observed_events]])
    } else {
      NULL
    }

    fat_results <- list()
    fat_rows <- list()
    fat_fns  <- character(0)

    for (mc in active_methods) {
      fr <- cpp_fat_fit_step(fit_res$theta, fit_res$theta_se, mc, n_vec, o_vec)
      fat_results[[mc]] <- fr
      if (!is.null(fr$error)) {
        fat_rows[[length(fat_rows) + 1L]] <- data.frame(
          method = .cpp_fat_label(mc), t = NA_real_, df = NA_integer_, p = NA_real_,
          stringsAsFactors = FALSE
        )
        fat_fns <- c(fat_fns, sprintf("The %s test failed with the following error: %s", .cpp_fat_label(mc), fr$error))
      } else {
        fat_rows[[length(fat_rows) + 1L]] <- data.frame(
          method = .cpp_fat_label(mc), t = fr$tval, df = fr$df, p = fr$pval,
          stringsAsFactors = FALSE
        )
      }
    }

    fat_df <- ma_safe_rbind(fat_rows)
    fat_cols <- list(
      jaspNg::jasp_col("method", "Method",      "string"),
      jaspNg::jasp_col("t",      "t-statistic", "number"),
      jaspNg::jasp_col("df",     "df",          "int"),
      jaspNg::jasp_col("p",      "p",           "pvalue")
    )
    report$table(
      id        = "funnel_test_table",
      title     = "Funnel Plot Asymmetry Tests",
      columns   = fat_cols,
      rows      = ma_df_to_rows(fat_df, vapply(fat_cols, `[[`, character(1L), "key")),
      footnotes = unique(fat_fns)
    )

    if (isTRUE(opts$funnel_plot_asymmetry_test_plot) && length(fat_results) > 0L) {
      p_sec <- jaspNg::jasp_report()
      for (mc in names(fat_results)) {
        fr <- fat_results[[mc]]
        if (!is.null(fr$error) || is.null(fr$plot_data)) next
        ps <- .cpp_plot_fat_vl6(fr, row_ids = fit_res$row_ids)
        if (!is.null(ps)) {
          p_sec$plot(id = ma_slug_id(mc, prefix = "fat_plot"), title = .cpp_fat_label(mc), spec = ps)
        }
      }
      if (length(p_sec$.nodes) > 0L) {
        report$section(id = "funnel_test_plots", title = "Funnel Plot Asymmetry Plots", children = p_sec$.nodes)
      }
    }
  }

  report
}
