# Bayesian Prediction Performance (`BayesianPredictionPerformance` -> `meta_analysis_bayesian_prediction_performance`)
# Ported from jaspMetaAnalysis PR #506 (`bayesianpredictionperformance.R` + `predictionperformance-*.R`)
# using `metamisc::valmeta(..., method = "BAYES")` with `runjags::runjags.options(method = "rjags")`
# (100% in-process JAGS via `rjags 5-6`, zero external `jags` subprocesses).

BayesianPredictionPerformanceOptions <- jaspNg::jasp_options(
  # PredictionPerformanceData.qml
  effect_size               = jaspNg::opt_var(default = NULL),
  effect_size_se            = jaspNg::opt_var(default = NULL),
  effect_size_ci            = jaspNg::opt_pairs(default = list()),
  number_of_participants    = jaspNg::opt_var(default = NULL),
  number_of_observed_events = jaspNg::opt_var(default = NULL),
  number_of_expected_events = jaspNg::opt_var(default = NULL),
  study_label               = jaspNg::opt_var(default = NULL),
  measure                   = jaspNg::opt_enum(c("oeRatio", "cStatistic"), default = "oeRatio"),
  # PredictionPerformanceInference.qml
  method                    = jaspNg::opt_enum(MA_OPT_METHOD_CHOICES, default = "restrictedML"),
  within_study_variation    = jaspNg::opt_enum(
    c("normal/log", "normal/identity", "poisson/log", "normal/logit"),
    default = "normal/log"
  ),
  prior_and_posterior_plot  = jaspNg::opt_bool(default = FALSE),
  forest_plot               = jaspNg::opt_bool(default = FALSE),
  forest_plot_labels        = jaspNg::opt_bool(default = TRUE),
  forest_plot_estimates     = jaspNg::opt_bool(default = TRUE),
  export_computed_effect_size = jaspNg::opt_bool(default = FALSE),
  export_computed_effect_size_oe_ratio_column_name = jaspNg::opt_string(
    default = "", alias = "exportComputedEffectSizeOeRatioColumnName"
  ),
  export_computed_effect_size_oe_ratio_l_ci_column_name = jaspNg::opt_string(
    default = "", alias = "exportComputedEffectSizeOeRatioLCiColumnName"
  ),
  export_computed_effect_size_oe_ratio_u_ci_column_name = jaspNg::opt_string(
    default = "", alias = "exportComputedEffectSizeOeRatioUCiColumnName"
  ),
  export_computed_effect_size_c_statistic_column_name = jaspNg::opt_string(
    default = "", alias = "exportComputedEffectSizeCStatisticColumnName"
  ),
  export_computed_effect_size_c_statistic_l_ci_column_name = jaspNg::opt_string(
    default = "", alias = "exportComputedEffectSizeCStatisticLCiColumnName"
  ),
  export_computed_effect_size_c_statistic_u_ci_column_name = jaspNg::opt_string(
    default = "", alias = "exportComputedEffectSizeCStatisticUCiColumnName"
  ),
  funnel_plot_asymmetry_test = jaspNg::opt_bool(default = FALSE),
  funnel_plot_asymmetry_test_egger_unweighted = jaspNg::opt_bool(default = TRUE),
  funnel_plot_asymmetry_test_egger_multiplicative_overdispersion = jaspNg::opt_bool(default = FALSE),
  funnel_plot_asymmetry_test_macaskill        = jaspNg::opt_bool(default = FALSE),
  funnel_plot_asymmetry_test_macaskill_pooled = jaspNg::opt_bool(default = FALSE),
  funnel_plot_asymmetry_test_peters           = jaspNg::opt_bool(default = FALSE),
  funnel_plot_asymmetry_test_debray           = jaspNg::opt_bool(default = FALSE),
  funnel_plot_asymmetry_test_plot             = jaspNg::opt_bool(default = FALSE),
  # PredictionPerformancePriors.qml
  mu_normal_prior_mean      = jaspNg::opt_number(default = 0),
  mu_normal_prior_sd        = jaspNg::opt_number(default = 10, min = 0),
  tau_prior                 = jaspNg::opt_enum(c("uniformPrior", "tPrior"), default = "uniformPrior"),
  tau_uniform_prior_min     = jaspNg::opt_number(default = 0, min = 0),
  tau_uniform_prior_max     = jaspNg::opt_number(default = 2, min = 0),
  tau_t_prior_location      = jaspNg::opt_number(default = 0, alias = "tauTPriorLocation"),
  tau_t_prior_scale         = jaspNg::opt_number(default = 1.5, min = 0, alias = "tauTPriorScale"),
  tau_t_prior_df            = jaspNg::opt_int(default = 3L, min = 1L, alias = "tauTPriorDf"),
  tau_t_prior_min           = jaspNg::opt_number(default = 0, min = 0, alias = "tauTPriorMin"),
  tau_t_prior_max           = jaspNg::opt_number(default = 10, min = 0, alias = "tauTPriorMax"),
  # BayesianPredictionPerformance.qml Diagnostics & Advanced
  diagnostics_rm_plot          = jaspNg::opt_bool(default = FALSE),
  diagnostics_ac_plot          = jaspNg::opt_bool(default = FALSE),
  diagnostics_gelman_rubin_plot = jaspNg::opt_bool(default = FALSE),
  adapt                     = jaspNg::opt_int(default = 1000L, min = 10L),
  burnin                    = jaspNg::opt_int(default = 4000L, min = 10L),
  sample                    = jaspNg::opt_int(default = 10000L, min = 10L),
  chains                    = jaspNg::opt_int(default = 4L, min = 1L)
)

.p3_pp_fit_opts <- function(opts) {
  keys <- c(
    "effect_size", "effect_size_se", "effect_size_ci",
    "number_of_participants", "number_of_observed_events", "number_of_expected_events",
    "measure", "within_study_variation",
    "mu_normal_prior_mean", "mu_normal_prior_sd",
    "tau_prior", "tau_uniform_prior_min", "tau_uniform_prior_max",
    "tau_t_prior_location", "tau_t_prior_scale", "tau_t_prior_df", "tau_t_prior_min", "tau_t_prior_max",
    "adapt", "burnin", "sample", "chains"
  )
  raw <- as.list(opts)
  raw[intersect(keys, names(raw))]
}

p3_predperf_bayes_fit_step <- jaspNg::jasp_step(function(view, opts_plain) {
  df <- view$to_data_frame(include_row_id = TRUE)
  rids <- as.integer(df[["__row_id"]])

  get_num <- function(col) {
    if (ma_nonempty_str(col) && col %in% names(df)) ma_to_numeric(df[[col]]) else NULL
  }
  ci_pair <- ma_extract_pair_cols(opts_plain$effect_size_ci)
  es  <- get_num(opts_plain$effect_size)
  se  <- get_num(opts_plain$effect_size_se)
  lb  <- if (length(ci_pair) == 2L) get_num(ci_pair[1L]) else NULL
  ub  <- if (length(ci_pair) == 2L) get_num(ci_pair[2L]) else NULL
  nv  <- get_num(opts_plain$number_of_participants)
  ov  <- get_num(opts_plain$number_of_observed_events)
  ev  <- get_num(opts_plain$number_of_expected_events)

  n_all <- nrow(df)
  comp <- rep(FALSE, n_all)
  if (!is.null(es) && !is.null(se)) comp <- comp | (is.finite(es) & is.finite(se))
  if (!is.null(es) && !is.null(lb) && !is.null(ub)) comp <- comp | (is.finite(es) & is.finite(lb) & is.finite(ub))
  if (identical(opts_plain$measure, "cStatistic") && !is.null(es) && !is.null(nv) && !is.null(ov)) {
    comp <- comp | (is.finite(es) & is.finite(nv) & is.finite(ov))
  }
  if (identical(opts_plain$measure, "oeRatio") && !is.null(ov) && !is.null(ev)) {
    comp <- comp | (is.finite(ov) & is.finite(ev))
  }
  if (sum(comp) < 2L) return(list(error = "At least 2 studies with valid prediction performance inputs are required."))

  sub_v <- function(v) if (is.null(v)) NULL else v[comp]
  es <- sub_v(es); se <- sub_v(se); lb <- sub_v(lb); ub <- sub_v(ub)
  nv <- sub_v(nv); ov <- sub_v(ov); ev <- sub_v(ev)
  rids_c <- rids[comp]

  is_cs <- identical(opts_plain$measure, "cStatistic")
  wsv <- as.character(opts_plain$within_study_variation %||% if (is_cs) "normal/logit" else "normal/log")[1L]
  if (is_cs && !(wsv %in% c("normal/logit", "normal/identity"))) wsv <- "normal/logit"
  if (!is_cs && !(wsv %in% c("normal/log", "normal/identity", "poisson/log"))) wsv <- "normal/log"

  pars <- list()
  if (is_cs) pars$model.cstat <- wsv else pars$model.oe <- wsv
  pars$hp.mu.mean <- as.numeric(opts_plain$mu_normal_prior_mean %||% 0)
  pars$hp.mu.var  <- as.numeric(opts_plain$mu_normal_prior_sd %||% 10)^2
  if (identical(opts_plain$tau_prior, "tPrior")) {
    pars$hp.tau.dist  <- "dhalft"
    pars$hp.tau.mean  <- as.numeric(opts_plain$tau_t_prior_location %||% 0)
    pars$hp.tau.sigma <- as.numeric(opts_plain$tau_t_prior_scale %||% 1.5)
    pars$hp.tau.df    <- as.integer(opts_plain$tau_t_prior_df %||% 3L)
    pars$hp.tau.min   <- as.numeric(opts_plain$tau_t_prior_min %||% 0)
    pars$hp.tau.max   <- as.numeric(opts_plain$tau_t_prior_max %||% 10)
  } else {
    pars$hp.tau.dist <- "dunif"
    pars$hp.tau.min  <- as.numeric(opts_plain$tau_uniform_prior_min %||% 0)
    pars$hp.tau.max  <- as.numeric(opts_plain$tau_uniform_prior_max %||% 2)
  }

  res <- tryCatch(
    .p3_with_inprocess_jags({
      fit <- suppressMessages(suppressWarnings(metamisc::valmeta(
        measure    = if (is_cs) "cstat" else "OE",
        cstat      = if (is_cs) es else NULL,
        cstat.se   = if (is_cs) se else NULL,
        cstat.cilb = if (is_cs) lb else NULL,
        cstat.ciub = if (is_cs) ub else NULL,
        OE         = if (!is_cs) es else NULL,
        OE.se      = if (!is_cs) se else NULL,
        OE.cilb    = if (!is_cs) lb else NULL,
        OE.ciub    = if (!is_cs) ub else NULL,
        N          = nv,
        O          = ov,
        E          = ev,
        method     = "BAYES",
        pars       = pars,
        adapt      = as.integer(opts_plain$adapt %||% 1000L),
        burnin     = as.integer(opts_plain$burnin %||% 4000L),
        sample     = as.integer(opts_plain$sample %||% 10000L),
        n.chains   = as.integer(opts_plain$chains %||% 4L),
        verbose    = FALSE
      )))

      # Back-transform study-level estimates for forest & export
      d_fit <- as.data.frame(fit$data)
      theta      <- as.numeric(d_fit[["theta"]])
      theta_se   <- as.numeric(d_fit[["theta.se"]])
      theta_cilb <- as.numeric(d_fit[["theta.cilb"]])
      theta_ciub <- as.numeric(d_fit[["theta.ciub"]])

      inv_fn <- if (identical(fit$model, "normal/logit")) {
        function(z) 1 / (1 + exp(-z))
      } else if (fit$model %in% c("normal/log", "poisson/log")) {
        exp
      } else {
        function(z) z
      }

      draws_arr <- jaspBayesNg::jb_extract_draws_array(fit$fit)

      list(
        error       = NULL,
        est         = as.numeric(fit$est),
        ci_lb       = as.numeric(fit$ci.lb),
        ci_ub       = as.numeric(fit$ci.ub),
        pi_lb       = as.numeric(fit$pi.lb),
        pi_ub       = as.numeric(fit$pi.ub),
        numstudies  = as.integer(fit$numstudies),
        model       = as.character(fit$model)[1L],
        theta       = theta,
        theta_se    = theta_se,
        yi          = inv_fn(theta),
        yi_lci      = inv_fn(theta_cilb),
        yi_uci      = inv_fn(theta_ciub),
        n_vec       = nv,
        o_vec       = ov,
        row_ids     = rids_c,
        comp_mask   = comp,
        draws       = draws_arr,
        jags_method = as.character(fit$fit$method %||% "rjags")[1L]
      )
    }),
    error = function(e) list(error = conditionMessage(e))
  )
  res
}, cache = "auto")

.p3_pp_fat_plot <- function(fat_fit, method_label) {
  xval <- as.numeric(fat_fit$model$data[, "y"])
  yval <- as.numeric(fat_fit$model$data[, "x"])
  ok <- is.finite(xval) & is.finite(yval)
  pts <- data.frame(effect = xval[ok], yval = yval[ok])
  yr <- range(pts$yval)
  yg <- seq(min(0, yr[1L]), yr[2L] * 1.05, length.out = 60L)
  pr <- stats::predict(fat_fit$model, newdata = data.frame(x = yg), se.fit = TRUE)
  tcrit <- stats::qt(0.95, df = max(1L, as.integer(fat_fit$df)))
  band <- data.frame(
    yval = yg,
    mean = as.numeric(pr$fit),
    lo   = as.numeric(pr$fit - tcrit * pr$se.fit),
    hi   = as.numeric(pr$fit + tcrit * pr$se.fit)
  )
  ref_x <- if (!is.null(fat_fit$fema) && ma_is_finite_scalar(fat_fit$fema$b)) as.numeric(fat_fit$fema$b) else NA_real_
  .cpp_plot_fat_vl6(list(
    method    = fat_fit$method,
    plot_data = list(pts = pts, band = band, ref_x = ref_x)
  )) |> jaspGraphsNg::vl_properties(title = paste0("Funnel Asymmetry: ", method_label))
}

#' Bayesian Prediction Performance (`BayesianPredictionPerformance`).
#' @export
meta_analysis_bayesian_prediction_performance <- jaspNg::jasp_analysis(
  "BayesianPredictionPerformance",
  options    = BayesianPredictionPerformanceOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  ci_pair <- ma_extract_pair_cols(opts$effect_size_ci)
  has_es <- ma_nonempty_str(opts$effect_size) && opts$effect_size %in% data$columns
  has_se <- ma_nonempty_str(opts$effect_size_se) && opts$effect_size_se %in% data$columns
  has_ci <- length(ci_pair) == 2L && all(ci_pair %in% data$columns)
  has_n  <- ma_nonempty_str(opts$number_of_participants) && opts$number_of_participants %in% data$columns
  has_o  <- ma_nonempty_str(opts$number_of_observed_events) && opts$number_of_observed_events %in% data$columns
  has_e  <- ma_nonempty_str(opts$number_of_expected_events) && opts$number_of_expected_events %in% data$columns

  ready <- (has_es && has_se) ||
    (has_es && has_ci) ||
    (identical(opts$measure, "cStatistic") && has_es && has_n && has_o) ||
    (identical(opts$measure, "oeRatio") && has_o && has_e)
  if (!ready) return(report)

  model_cols <- intersect(unique(c(
    if (has_es) opts$effect_size,
    if (has_se) opts$effect_size_se,
    if (has_ci) ci_pair,
    if (has_n)  opts$number_of_participants,
    if (has_o)  opts$number_of_observed_events,
    if (has_e)  opts$number_of_expected_events
  )), data$columns)
  model_view <- data$select(model_cols)
  fit_opts <- .p3_pp_fit_opts(opts)

  fit <- p3_predperf_bayes_fit_step(model_view, fit_opts)
  if (!is.null(fit$error)) {
    report$callout("fit_error", sprintf("metamisc failed: %s", fit$error), level = "error", title = "Bayesian Prediction Performance Error")
    return(report)
  }

  is_cs <- identical(opts$measure, "cStatistic")
  meas_title <- if (is_cs) "Concordance Statistic Meta-Analysis" else "Observed-Expected Ratio Meta-Analysis"
  meas_axis  <- if (is_cs) "Concordance Statistic" else "Observed-Expected Ratio"

  # 1. Summary Table
  sum_df <- data.frame(
    estimate = fit$est, lower_ci = fit$ci_lb, upper_ci = fit$ci_ub,
    lower_pi = fit$pi_lb, upper_pi = fit$pi_ub
  )
  report$table(
    id      = "summary_table",
    title   = paste(meas_title, "Summary"),
    columns = list(
      jaspNg::jasp_col("estimate", "Mean",  "number"),
      jaspNg::jasp_col("lower_ci", "Lower", "number", overtitle = "95% CI"),
      jaspNg::jasp_col("upper_ci", "Upper", "number", overtitle = "95% CI"),
      jaspNg::jasp_col("lower_pi", "Lower", "number", overtitle = "95% PI"),
      jaspNg::jasp_col("upper_pi", "Upper", "number", overtitle = "95% PI")
    ),
    rows = sum_df,
    footnotes = c(
      sprintf("Based on %d studies.", fit$numstudies),
      sprintf("The model was estimated using MCMC (%s) with %s link function.", fit$jags_method, fit$model)
    )
  )

  # 2. Study Labels + Forest Plot
  study_labels <- paste("Study", seq_len(fit$numstudies))
  if (ma_nonempty_str(opts$study_label) && opts$study_label %in% data$columns) {
    lbl_df <- data$select(opts$study_label)$to_data_frame(include_row_id = TRUE)
    idx_m <- match(fit$row_ids, as.integer(lbl_df[["__row_id"]]))
    cand <- as.character(lbl_df[[opts$study_label]][idx_m])
    study_labels <- ifelse(is.na(cand) | !nzchar(cand), study_labels, cand)
  }

  if (isTRUE(opts$forest_plot)) {
    st_lbls <- if (isTRUE(opts$forest_plot_labels)) {
      make.unique(as.character(study_labels), sep = " ")
    } else {
      vapply(seq_len(fit$numstudies), function(i) paste(rep("\u200b", i), collapse = ""), character(1L))
    }
    ref_v <- if (is_cs) 0.5 else 1.0
    pooled_arg <- if (all(is.finite(c(fit$est, fit$ci_lb, fit$ci_ub)))) {
      list(
        label      = "Summary Estimate",
        estimate   = fit$est,
        ci_lower   = fit$ci_lb,
        ci_upper   = fit$ci_ub,
        pred_lower = fit$pi_lb,
        pred_upper = fit$pi_ub
      )
    } else {
      NULL
    }
    fp <- jaspGraphsNg::jg_forest_plot(
      labels          = st_lbls,
      estimates       = fit$yi,
      ci_lower        = fit$yi_lci,
      ci_upper        = fit$yi_uci,
      zero_line       = TRUE,
      reference_value = ref_v,
      value_label     = meas_axis,
      label_title     = "",
      interval_label  = "95% CI",
      weights         = 1 / pmax(fit$theta_se^2, 1e-8),
      pooled          = pooled_arg,
      annotate        = isTRUE(opts$forest_plot_estimates)
    ) |> jaspGraphsNg::vl_properties(title = "Forest Plot")
    report$plot("forest_plot", "Forest Plot", fp)
  }

  # 3. Prior and Posterior Plots (from JAGS draws array: mu.tobs vs prior_mu, bsTau vs prior_bsTau)
  if (isTRUE(opts$prior_and_posterior_plot) && !is.null(fit$draws)) {
    cn <- dimnames(fit$draws)[[3L]]
    pp_sec <- jaspNg::jasp_report()

    emit_jags_pp <- function(post_col, prior_col, x_lbl, id, ttl) {
      if (!(post_col %in% cn)) return(invisible(NULL))
      post_v <- as.numeric(fit$draws[, , post_col])
      post_v <- post_v[is.finite(post_v)]
      if (length(post_v) < 2L) return(invisible(NULL))
      rr <- range(post_v)
      spn <- max(diff(rr), 0.2)
      xg <- seq(rr[1L] - 0.15 * spn, rr[2L] + 0.15 * spn, length.out = 180L)
      if (identical(post_col, "bsTau")) xg <- seq(max(0, rr[1L]), rr[2L] + 0.15 * spn, length.out = 180L)
      pd <- .p3_kde_on_grid(post_v, xg)
      prd <- if (prior_col %in% cn) {
        pv <- as.numeric(fit$draws[, , prior_col])
        pv <- pv[is.finite(pv)]
        if (length(pv) >= 2L) .p3_kde_on_grid(pv, xg) else NULL
      } else {
        NULL
      }
      sp <- ma_plot_prior_posterior(
        x = xg, prior_density = prd, posterior_density = pd,
        point_est = mean(post_v),
        ci_lb = unname(stats::quantile(post_v, 0.025, names = FALSE)),
        ci_ub = unname(stats::quantile(post_v, 0.975, names = FALSE)),
        x_label = x_lbl, title = ttl
      )
      pp_sec$plot(id, ttl, sp)
    }

    emit_jags_pp("mu.tobs", "prior_mu",    "Pooled Parameter (\u03bc)", "pp_mu",  "Prior and Posterior: \u03bc")
    emit_jags_pp("bsTau",   "prior_bsTau", "Between-Study SD (\u03c4)", "pp_tau", "Prior and Posterior: \u03c4")
    .p3_flush_section(report, "prior_posterior", "Prior and Posterior Plots", pp_sec)
  }

  # 4. Optional Computed Column Export
  if (isTRUE(opts$export_computed_effect_size)) {
    n_total <- length(fit$comp_mask)
    expand_v <- function(vals) {
      out <- rep(NA_real_, n_total)
      out[fit$comp_mask] <- vals
      out
    }
    col_est <- if (is_cs) opts$export_computed_effect_size_c_statistic_column_name else opts$export_computed_effect_size_oe_ratio_column_name
    col_lci <- if (is_cs) opts$export_computed_effect_size_c_statistic_l_ci_column_name else opts$export_computed_effect_size_oe_ratio_l_ci_column_name
    col_uci <- if (is_cs) opts$export_computed_effect_size_c_statistic_u_ci_column_name else opts$export_computed_effect_size_oe_ratio_u_ci_column_name
    if (ma_nonempty_str(col_est)) jaspNg::jasp_emit_output_column(report, data, "est", col_est, expand_v(fit$yi), column_type = "scale")
    if (ma_nonempty_str(col_lci)) jaspNg::jasp_emit_output_column(report, data, "lci", col_lci, expand_v(fit$yi_lci), column_type = "scale")
    if (ma_nonempty_str(col_uci)) jaspNg::jasp_emit_output_column(report, data, "uci", col_uci, expand_v(fit$yi_uci), column_type = "scale")
  }

  # 5. Funnel Plot Asymmetry Tests & Plots
  if (isTRUE(opts$funnel_plot_asymmetry_test)) {
    fat_specs <- list(
      if (isTRUE(opts$funnel_plot_asymmetry_test_egger_unweighted)) list(code = "E-UW",  label = "Egger (unweighted)"),
      if (isTRUE(opts$funnel_plot_asymmetry_test_egger_multiplicative_overdispersion)) list(code = "E-FIV", label = "Egger (multiplicative overdispersion)"),
      if (isTRUE(opts$funnel_plot_asymmetry_test_macaskill))        list(code = "M-FIV", label = "Macaskill"),
      if (isTRUE(opts$funnel_plot_asymmetry_test_macaskill_pooled)) list(code = "M-FPV", label = "Macaskill (pooled)"),
      if (isTRUE(opts$funnel_plot_asymmetry_test_peters))           list(code = "P-FPV", label = "Peters"),
      if (isTRUE(opts$funnel_plot_asymmetry_test_debray))           list(code = "D-FIV", label = "Debray")
    )
    fat_specs <- Filter(Negate(is.null), fat_specs)

    if (length(fat_specs) > 0L) {
      fat_rows <- list(); fat_notes <- character(0); fat_fits <- list()
      for (fs in fat_specs) {
        ff <- tryCatch({
          if (fs$code %in% c("M-FIV", "M-FPV", "P-FPV") && is.null(fit$n_vec)) stop("Number of participants must be specified.")
          if (fs$code %in% c("M-FPV", "P-FPV", "D-FIV") && is.null(fit$o_vec)) stop("Number of observed events must be specified.")
          res_f <- metamisc::fat(
            b = fit$theta, b.se = fit$theta_se, method = fs$code,
            n.total = fit$n_vec, d.total = fit$o_vec
          )
          if (is.na(res_f$pval)) stop("Regression model could not be estimated.")
          res_f
        }, error = function(e) list(error = conditionMessage(e)))

        if (!is.null(ff$error)) {
          fat_rows[[length(fat_rows) + 1L]] <- data.frame(method = fs$label, t = NA_real_, df = NA_integer_, p = NA_real_, stringsAsFactors = FALSE)
          fat_notes <- c(fat_notes, sprintf("The %s test failed: %s", fs$label, ff$error))
        } else {
          fat_fits[[fs$code]] <- list(fit = ff, label = fs$label)
          fat_rows[[length(fat_rows) + 1L]] <- data.frame(
            method = fs$label, t = as.numeric(ff$tval), df = as.integer(ff$df), p = as.numeric(ff$pval), stringsAsFactors = FALSE
          )
        }
      }
      fat_df <- ma_safe_rbind(fat_rows)
      report$table(
        id        = "funnel_asymmetry_tests",
        title     = "Funnel Plot Asymmetry Tests",
        columns   = list(
          jaspNg::jasp_col("method", "Method",      "string"),
          jaspNg::jasp_col("t",      "t-statistic", "number"),
          jaspNg::jasp_col("df",     "df",          "int"),
          jaspNg::jasp_col("p",      "p",           "pvalue")
        ),
        rows      = fat_df,
        footnotes = fat_notes
      )

      if (isTRUE(opts$funnel_plot_asymmetry_test_plot) && length(fat_fits) > 0L) {
        fp_sec <- jaspNg::jasp_report()
        for (cd in names(fat_fits)) {
          sp <- tryCatch(.p3_pp_fat_plot(fat_fits[[cd]]$fit, fat_fits[[cd]]$label), error = function(e) NULL)
          if (!is.null(sp)) fp_sec$plot(ma_slug_id(c("fat", cd), "p"), fat_fits[[cd]]$label, sp)
        }
        .p3_flush_section(report, "funnel_asymmetry_plots", "Funnel Plot Asymmetry Plots", fp_sec)
      }
    }
  }

  # 6. MCMC Diagnostics Plots (Running Means, Autocorrelation, Gelman-Rubin)
  want_diag <- isTRUE(opts$diagnostics_rm_plot) || isTRUE(opts$diagnostics_ac_plot) || isTRUE(opts$diagnostics_gelman_rubin_plot)
  if (want_diag && !is.null(fit$draws)) {
    diag_sec <- jaspNg::jasp_report()
    cn <- dimnames(fit$draws)[[3L]]
    diag_pars <- intersect(c("mu.tobs", "bsTau"), cn)
    par_lbls <- c(mu.tobs = "\u03bc", bsTau = "\u03c4")
    nc <- dim(fit$draws)[2L]

    for (dp in diag_pars) {
      lbl <- unname(par_lbls[dp])
      cmat <- matrix(fit$draws[, , dp], nrow = dim(fit$draws)[1L], ncol = nc)

      if (isTRUE(opts$diagnostics_rm_plot)) {
        ni <- nrow(cmat)
        # Subsample cleanly to <= 200 points for crisp rendering
        idx <- unique(as.integer(round(seq(1, ni, length.out = min(ni, 200L)))))
        rm_rows <- lapply(seq_len(nc), function(j) {
          rm_v <- cumsum(cmat[, j]) / seq_len(ni)
          data.frame(iter = idx, rmean = rm_v[idx], chain = paste("Chain", j), stringsAsFactors = FALSE)
        })
        rm_df <- do.call(rbind, rm_rows)
        ch_lvls <- paste("Chain", seq_len(nc))
        ttl <- paste0("Running Means: ", lbl)
        sp_rm <- jaspGraphsNg::jg_curve_with_bands(
          df = rm_df, x = "iter", y = "rmean", group = "chain",
          x_label = "Iteration", y_label = paste0("Running Mean (", lbl, ")"),
          group_label = "Chain", group_order = ch_lvls, width = 460L, height = 280L
        ) |> jaspGraphsNg::vl_properties(title = ttl)
        diag_sec$plot(ma_slug_id(c("rm", dp), "p"), ttl, sp_rm)
      }

      if (isTRUE(opts$diagnostics_ac_plot)) {
        ttl <- paste0("Autocorrelation: ", lbl)
        sp_ac <- .p3_plot_mcmc_acf(cmat, lbl, max_lag = 25L, title = ttl)
        if (!is.null(sp_ac)) diag_sec$plot(ma_slug_id(c("ac", dp), "p"), ttl, sp_ac)
      }

      if (isTRUE(opts$diagnostics_gelman_rubin_plot) && nc >= 2L && nrow(cmat) >= 60L) {
        ni <- nrow(cmat)
        n_start <- min(ni, max(50L, as.integer(floor(ni * 0.25))))
        grid_n <- unique(as.integer(round(seq(n_start, ni, length.out = 20L))))
        grid_n <- grid_n[grid_n >= 20L]
        med_v <- rep(NA_real_, length(grid_n))
        hi_v  <- rep(NA_real_, length(grid_n))
        for (gi in seq_along(grid_n)) {
          k_end <- grid_n[gi]
          ml_sub <- coda::as.mcmc.list(lapply(seq_len(nc), function(j) coda::mcmc(cmat[seq_len(k_end), j])))
          gd <- tryCatch(coda::gelman.diag(ml_sub, autoburnin = FALSE)$psrf, error = function(e) NULL)
          if (!is.null(gd) && nrow(gd) >= 1L && ncol(gd) >= 2L) {
            med_v[gi] <- as.numeric(gd[1L, 1L])
            hi_v[gi]  <- as.numeric(gd[1L, 2L])
          }
        }
        gr_df <- rbind(
          data.frame(iter = as.numeric(grid_n), psrf = med_v, stat = "Median", stringsAsFactors = FALSE),
          data.frame(iter = as.numeric(grid_n), psrf = hi_v,  stat = "97.5%",  stringsAsFactors = FALSE)
        )
        gr_df <- gr_df[is.finite(gr_df$psrf), , drop = FALSE]
        if (nrow(gr_df) > 0L) {
          ttl <- paste0("Gelman-Rubin: ", lbl)
          sp_gr <- jaspGraphsNg::jg_curve_with_bands(
            df = gr_df, x = "iter", y = "psrf", group = "stat", hlines = 1.0,
            x_label = "Last Iteration in Chain", y_label = "Shrink Factor",
            group_label = "Statistic", group_order = c("Median", "97.5%"),
            width = 460L, height = 280L
          ) |> jaspGraphsNg::vl_properties(title = ttl)
          diag_sec$plot(ma_slug_id(c("gr", dp), "p"), ttl, sp_gr)
        }
      }
    }
    .p3_flush_section(report, "mcmc_diagnostics", "MCMC Diagnostics", diag_sec)
  }

  report
}
