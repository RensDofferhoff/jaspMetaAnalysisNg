# Bayesian Meta-Analysis (Deprecated / metaBMA)
# (`BayesianMetaAnalysisDeprecated` -> `meta_analysis_bayesian_meta_analysis_deprecated`)
# Ported from jaspMetaAnalysis PR #506 (`bayesianmetaanalysisdeprecated*.R`) using `metaBMA >= 0.6.3`.
# Strictly in-process (`cores = 1L, refresh = 0L`), zero Stan external pointers stored in CAS.

BayesianMetaAnalysisDeprecatedOptions <- jaspNg::jasp_options(
  # Data
  effect_size            = jaspNg::opt_var(default = NULL),
  effect_size_se         = jaspNg::opt_var(default = NULL),
  effect_size_ci         = jaspNg::opt_pairs(default = list()),
  study_label            = jaspNg::opt_var(default = NULL),
  # Inference
  model                  = jaspNg::opt_enum(c("fixed", "random", "averaging", "constrainedRandom"), default = "averaging"),
  constrained_random_direction = jaspNg::opt_enum(c("positive", "negative"), default = "positive"),
  model_probability      = jaspNg::opt_bool(default = FALSE),
  effect_size_per_study  = jaspNg::opt_bool(default = FALSE),
  bayes_factor_type      = jaspNg::opt_enum(c("BF10", "BF01", "LogBF10"), default = "BF10"),
  # Plots
  forest_plot            = jaspNg::opt_bool(default = TRUE),
  forest_plot_effect     = jaspNg::opt_enum(c("observed", "estimated", "both"), default = "observed"),
  forest_plot_label      = jaspNg::opt_bool(default = TRUE),
  forest_plot_order      = jaspNg::opt_enum(
    c("yearAscending", "yearDescending", "effectSizeAscending", "effectSizeDescending"),
    default = "yearDescending"
  ),
  forest_plot_row_order  = jaspNg::opt_enum(c("ascending", "descending", "rowOrder"), default = "rowOrder"),
  cumulative_forest_plot       = jaspNg::opt_bool(default = FALSE),
  cumulative_forest_plot_prior = jaspNg::opt_bool(default = FALSE),
  prior_posterior              = jaspNg::opt_bool(default = FALSE),
  prior_posterior_additional_info  = jaspNg::opt_bool(default = FALSE),
  prior_posterior_fixed_and_random = jaspNg::opt_bool(default = FALSE),
  prior_posterior_ci           = jaspNg::opt_bool(default = FALSE),
  bf_sequential_plot           = jaspNg::opt_bool(default = FALSE),
  model_probability_sequential_plot = jaspNg::opt_bool(default = FALSE),
  # Priors
  prior_effect_size            = jaspNg::opt_enum(c("cauchy", "normal", "t"), default = "cauchy"),
  cauchy_location              = jaspNg::opt_number(default = 0),
  cauchy_scale                 = jaspNg::opt_number(default = 0.707, min = 0),
  normal_mean                  = jaspNg::opt_number(default = 0),
  normal_sd                    = jaspNg::opt_number(default = 0.707, min = 0),
  t_location                   = jaspNg::opt_number(default = 0, alias = "tLocation"),
  t_scale                      = jaspNg::opt_number(default = 0.707, min = 0, alias = "tScale"),
  t_df                         = jaspNg::opt_int(default = 1L, min = 1L, alias = "tDf"),
  truncation_lower_bound       = jaspNg::opt_bool(default = FALSE),
  truncation_lower_bound_value = jaspNg::opt_number(default = 0),
  truncation_upper_bound       = jaspNg::opt_bool(default = FALSE),
  truncation_upper_bound_value = jaspNg::opt_number(default = 0),
  prior_standard_error         = jaspNg::opt_enum(c("inverseGamma", "halfT"), default = "inverseGamma"),
  inverse_gamma_shape          = jaspNg::opt_number(default = 1, min = 0),
  inverse_gamma_scale          = jaspNg::opt_number(default = 0.15, min = 0),
  half_t_scale                 = jaspNg::opt_number(default = 0.707, min = 0, alias = "halfTScale"),
  half_t_df                    = jaspNg::opt_int(default = 1L, min = 1L, alias = "halfTDf"),
  prior_plot                   = jaspNg::opt_bool(default = FALSE),
  # Advanced
  prior_model_probability_fixed_null         = jaspNg::opt_number(default = 0.25, min = 0),
  prior_model_probability_fixed_alternative  = jaspNg::opt_number(default = 0.25, min = 0),
  prior_model_probability_random_null        = jaspNg::opt_number(default = 0.25, min = 0),
  prior_model_probability_random_alternative = jaspNg::opt_number(default = 0.25, min = 0),
  samples                = jaspNg::opt_int(default = 2000L, min = 50L),
  chains                 = jaspNg::opt_int(default = 4L, min = 1L, max = 10L),
  set_seed               = jaspNg::opt_bool(default = FALSE),
  seed                   = jaspNg::opt_int(default = 1L),
  bayes_factor_computation = jaspNg::opt_enum(c("integration", "bridgeSampling"), default = "integration"),
  bridge_sampling_samples  = jaspNg::opt_int(default = 5000L, min = 100L)
)

.p3_mb_build_priors <- function(opts_plain) {
  lo <- if (isTRUE(opts_plain$truncation_lower_bound)) as.numeric(opts_plain$truncation_lower_bound_value) else -Inf
  hi <- if (isTRUE(opts_plain$truncation_upper_bound)) as.numeric(opts_plain$truncation_upper_bound_value) else Inf
  if (identical(opts_plain$model, "constrainedRandom")) {
    if (identical(opts_plain$constrained_random_direction, "positive") && lo < 0) lo <- 0
    if (identical(opts_plain$constrained_random_direction, "negative") && hi > 0) hi <- 0
  }
  if (lo >= hi) jaspNg::jasp_validation_error("The prior lower bound must be smaller than the upper bound.")

  pes <- as.character(opts_plain$prior_effect_size %||% "cauchy")[1L]
  if (identical(pes, "cauchy")) {
    fam_es <- "t"; par_es <- c(opts_plain$cauchy_location, opts_plain$cauchy_scale, 1)
  } else if (identical(pes, "normal")) {
    fam_es <- "norm"; par_es <- c(opts_plain$normal_mean, opts_plain$normal_sd)
  } else {
    fam_es <- "t"; par_es <- c(opts_plain$t_location, opts_plain$t_scale, opts_plain$t_df)
  }

  pse <- as.character(opts_plain$prior_standard_error %||% "inverseGamma")[1L]
  if (identical(pse, "inverseGamma")) {
    fam_se <- "invgamma"; par_se <- c(opts_plain$inverse_gamma_shape, opts_plain$inverse_gamma_scale)
  } else {
    fam_se <- "t"; par_se <- c(0, opts_plain$half_t_scale, opts_plain$half_t_df)
  }

  d_prior   <- metaBMA::prior(fam_es, par_es, lo, hi)
  tau_prior <- metaBMA::prior(fam_se, par_se, 0)
  list(d = d_prior, tau = tau_prior, par_es = par_es, par_se = par_se, lo = lo, hi = hi)
}

.p3_mb_extract_ci_pair <- function(ci_opt) {
  if (is.null(ci_opt) || length(ci_opt) == 0L) return(character(0))
  first <- ci_opt[[1L]]
  vals <- as.character(unlist(first, use.names = FALSE))
  vals <- vals[!is.na(vals) & nzchar(vals)]
  if (length(vals) >= 2L) vals[1:2] else character(0)
}

.p3_mb_fit_opts <- function(opts) {
  keys <- c(
    "effect_size", "effect_size_se", "effect_size_ci",
    "model", "constrained_random_direction",
    "prior_effect_size", "cauchy_location", "cauchy_scale",
    "normal_mean", "normal_sd", "t_location", "t_scale", "t_df",
    "truncation_lower_bound", "truncation_lower_bound_value",
    "truncation_upper_bound", "truncation_upper_bound_value",
    "prior_standard_error", "inverse_gamma_shape", "inverse_gamma_scale",
    "half_t_scale", "half_t_df",
    "prior_model_probability_fixed_null", "prior_model_probability_fixed_alternative",
    "prior_model_probability_random_null", "prior_model_probability_random_alternative",
    "samples", "chains", "set_seed", "seed",
    "bayes_factor_computation", "bridge_sampling_samples"
  )
  raw <- as.list(opts)
  raw[intersect(keys, names(raw))]
}

.p3_mb_run_one <- function(y, se, opts_plain) {
  priors <- .p3_mb_build_priors(opts_plain)
  prior_probs <- c(
    as.numeric(opts_plain$prior_model_probability_fixed_null %||% 0.25),
    as.numeric(opts_plain$prior_model_probability_fixed_alternative %||% 0.25),
    as.numeric(opts_plain$prior_model_probability_random_null %||% 0.25),
    as.numeric(opts_plain$prior_model_probability_random_alternative %||% 0.25)
  )
  if (!identical(opts_plain$model, "constrainedRandom") && sum(prior_probs) <= 0) {
    jaspNg::jasp_validation_error("You cannot set all prior model probabilities to zero.")
  }

  iter <- as.integer(opts_plain$samples %||% 2000L)
  chains <- as.integer(opts_plain$chains %||% 4L)
  logml <- if (identical(opts_plain$bayes_factor_computation, "bridgeSampling")) "stan" else "integrate"
  logml_iter <- if (identical(logml, "stan")) as.integer(opts_plain$bridge_sampling_samples %||% 5000L) else 5000L

  res <- ma_with_seed(isTRUE(opts_plain$set_seed), as.integer(opts_plain$seed %||% 1L), {
    if (identical(opts_plain$model, "constrainedRandom")) {
      suppressWarnings(metaBMA::meta_ordered(
        y = y, SE = se, d = priors$d, tau = priors$tau,
        iter = iter, chains = chains, cores = 1L, refresh = 0L
      ))
    } else {
      suppressWarnings(metaBMA::meta_bma(
        y = y, SE = se, prior = prior_probs,
        d = priors$d, tau = priors$tau,
        logml = logml, logml_iter = logml_iter,
        iter = iter, chains = chains, cores = 1L, refresh = 0L
      ))
    }
  })

  # Extract ONLY plain R structures (drop stanfit C++ external pointers!)
  out <- list(
    bma_estimates    = as.matrix(res$estimates),
    prior_models     = as.numeric(res$prior_models),
    posterior_models = as.numeric(res$posterior_models),
    model_names      = names(res$posterior_models),
    bf_mat           = as.matrix(res$BF),
    incl_bf          = if (!is.null(res$inclusion)) as.numeric(res$inclusion$incl.BF) else NA_real_,
    fixed_estimates  = as.matrix(res$meta$fixed$estimates),
    random_estimates = as.matrix(res$meta$random$estimates),
    fixed_bf         = as.matrix(res$meta$fixed$BF),
    random_bf        = as.matrix(res$meta$random$BF),
    random_study_summary = tryCatch(as.matrix(rstan::summary(res$meta$random$stanfit_dstudy)$summary), error = function(e) NULL)
  )
  names(out$prior_models) <- names(res$prior_models)
  names(out$posterior_models) <- names(res$posterior_models)

  # Density curves on compact 250-point grids
  eval_grid <- function(anchor, post_fn, prior_fn, lo_clip = -Inf) {
    xg <- seq(max(lo_clip, anchor - 2.5), anchor + 2.5, length.out = 250L)
    yp <- tryCatch(as.numeric(post_fn(xg)), error = function(e) rep(NA_real_, length(xg)))
    y0 <- tryCatch(as.numeric(prior_fn(xg)), error = function(e) rep(NA_real_, length(xg)))
    list(x = xg, y_post = yp, y_prior = y0)
  }

  anc_main <- if (identical(opts_plain$model, "constrainedRandom")) {
    as.numeric(res$estimates["ordered", "mean"])
  } else {
    as.numeric(res$estimates["averaged", "mean"])
  }
  out$grid_bma    <- eval_grid(anc_main, res$posterior_d, res$meta$fixed$prior_d)
  out$grid_fixed  <- eval_grid(as.numeric(res$meta$fixed$estimates["d", "mean"]), res$meta$fixed$posterior_d, res$meta$fixed$prior_d)
  out$grid_random <- eval_grid(as.numeric(res$meta$random$estimates["d", "mean"]), res$meta$random$posterior_d, res$meta$random$prior_d)
  out$grid_tau    <- eval_grid(as.numeric(res$meta$random$estimates["tau", "mean"]), res$meta$random$posterior_tau, res$meta$random$prior_tau, lo_clip = 0)
  out$at_zero_bma <- c(prior = as.numeric(res$meta$fixed$prior_d(0)), posterior = as.numeric(res$posterior_d(0)))

  if (identical(opts_plain$model, "constrainedRandom") && !is.null(res$meta$ordered)) {
    out$ordered_estimates <- as.matrix(res$meta$ordered$estimates)
    out$ordered_study_summary <- tryCatch(as.matrix(rstan::summary(res$meta$ordered$stanfit_dstudy)$summary), error = function(e) NULL)
    anc_o <- as.numeric(res$meta$ordered$estimates["average_effect", "mean"])
    out$grid_ordered     <- eval_grid(anc_o, res$meta$ordered$posterior_d, res$meta$ordered$prior_d)
    out$grid_ordered_tau <- eval_grid(as.numeric(res$meta$ordered$estimates["tau", "mean"]), res$meta$ordered$posterior_tau, res$meta$ordered$prior_tau, lo_clip = 0)
  }
  out
}

p3_bma_deprecated_fit_step <- jaspNg::jasp_step(function(view, opts_plain) {
  df <- view$to_data_frame(include_row_id = TRUE)
  rids <- as.integer(df[["__row_id"]])
  y <- ma_to_numeric(df[[opts_plain$effect_size]])
  ci_pair <- .p3_mb_extract_ci_pair(opts_plain$effect_size_ci)
  if (ma_nonempty_str(opts_plain$effect_size_se) && opts_plain$effect_size_se %in% names(df)) {
    se <- ma_to_numeric(df[[opts_plain$effect_size_se]])
  } else if (length(ci_pair) == 2L && all(ci_pair %in% names(df))) {
    lb <- ma_to_numeric(df[[ci_pair[1L]]])
    ub <- ma_to_numeric(df[[ci_pair[2L]]])
    if (any(is.finite(lb) & is.finite(ub) & lb >= ub)) {
      return(list(error = "The 95% CI Lower Bound must be smaller than the Upper Bound."))
    }
    se <- (ub - lb) / (2 * stats::qnorm(0.975))
  } else {
    return(list(error = "Specify either Effect Size Standard Error or 95% CI Lower and Upper Bound."))
  }

  ok <- is.finite(y) & is.finite(se) & se > 0
  y <- y[ok]; se <- se[ok]; rids <- rids[ok]
  if (length(y) < 2L) return(list(error = "At least 2 studies with finite effect sizes and positive standard errors are required."))

  res <- tryCatch(.p3_mb_run_one(y, se, opts_plain), error = function(e) list(error = conditionMessage(e)))
  if (!is.null(res$error)) return(res)
  res$y <- y
  res$se <- se
  res$row_ids <- rids
  res$error <- NULL
  res
}, cache = "auto")

p3_bma_deprecated_seq_step <- jaspNg::jasp_step(function(view, opts_plain, full_fit) {
  y <- full_fit$y
  se <- full_fit$se
  n <- length(y)
  priors <- .p3_mb_build_priors(opts_plain)

  # Prior summary at step 1
  xg <- seq(-10, 10, length.out = 20000L)
  pr_w <- pmax(0, as.numeric(priors$d(xg)))
  pr_w[!is.finite(pr_w)] <- 0
  pr_w <- pr_w / sum(pr_w)
  cdf <- cumsum(pr_w)
  prior_mean <- sum(xg * pr_w)
  prior_lo   <- xg[which(cdf >= 0.025)[1L]]
  prior_hi   <- xg[which(cdf >= 0.975)[1L]]

  means <- numeric(n); lowers <- numeric(n); uppers <- numeric(n)
  bfs <- rep(1, n); bfs_het <- rep(1, n)
  pm_list <- vector("list", n)

  means[1L] <- prior_mean; lowers[1L] <- prior_lo; uppers[1L] <- prior_hi
  pm_list[[1L]] <- full_fit$prior_models

  extract_step <- function(obj) {
    mname <- switch(opts_plain$model, constrainedRandom = "ordered", averaging = "averaged", random = "random", "fixed")
    est_row <- obj$bma_estimates[mname, ]
    bf_e <- switch(
      opts_plain$model,
      averaging         = obj$incl_bf,
      fixed             = obj$bf_mat["fixed_H1", "fixed_H0"],
      random            = obj$bf_mat["random_H1", "random_H0"],
      constrainedRandom = obj$bf_mat["ordered", "null"]
    )
    bf_h <- switch(
      opts_plain$model,
      averaging = {
        pm <- obj$posterior_models; pr <- obj$prior_models
        ((pm["random_H0"] + pm["random_H1"]) / (pm["fixed_H0"] + pm["fixed_H1"])) /
          ((pr[3L] + pr[4L]) / (pr[1L] + pr[2L]))
      },
      random            = obj$bf_mat["random_H1", "fixed_H1"],
      constrainedRandom = obj$bf_mat["ordered", "fixed"],
      1
    )
    list(mean = as.numeric(est_row["mean"]), lo = as.numeric(est_row["2.5%"]), hi = as.numeric(est_row["97.5%"]),
         bf = as.numeric(bf_e), bf_het = as.numeric(bf_h), pm = obj$posterior_models)
  }

  if (n >= 3L) {
    for (i in 2:(n - 1L)) {
      sub_fit <- tryCatch(.p3_mb_run_one(y[seq_len(i)], se[seq_len(i)], opts_plain), error = function(e) NULL)
      if (!is.null(sub_fit)) {
        ex <- extract_step(sub_fit)
        means[i] <- ex$mean; lowers[i] <- ex$lo; uppers[i] <- ex$hi
        bfs[i] <- ex$bf; bfs_het[i] <- ex$bf_het; pm_list[[i]] <- ex$pm
      } else {
        means[i] <- NA_real_; lowers[i] <- NA_real_; uppers[i] <- NA_real_
        bfs[i] <- NA_real_; bfs_het[i] <- NA_real_; pm_list[[i]] <- full_fit$prior_models
      }
    }
  }
  ex_n <- extract_step(full_fit)
  means[n] <- ex_n$mean; lowers[n] <- ex_n$lo; uppers[n] <- ex_n$hi
  bfs[n] <- ex_n$bf; bfs_het[n] <- ex_n$bf_het; pm_list[[n]] <- ex_n$pm

  list(mean = means, lower = lowers, upper = uppers, bfs = bfs, bfs_het = bfs_het, pm_list = pm_list)
}, cache = "auto")

#' Bayesian Meta-Analysis (Deprecated / metaBMA) (`BayesianMetaAnalysisDeprecated`).
#' @export
meta_analysis_bayesian_meta_analysis_deprecated <- jaspNg::jasp_analysis(
  "BayesianMetaAnalysisDeprecated",
  options    = BayesianMetaAnalysisDeprecatedOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  ci_pair <- .p3_mb_extract_ci_pair(opts$effect_size_ci)
  has_se <- ma_nonempty_str(opts$effect_size_se) && opts$effect_size_se %in% data$columns
  has_ci <- length(ci_pair) == 2L && all(ci_pair %in% data$columns)
  ready <- ma_nonempty_str(opts$effect_size) && (opts$effect_size %in% data$columns) && (has_se || has_ci)

  fit_opts <- .p3_mb_fit_opts(opts)

  # Optional Prior plot(s) (can render even before data are assigned)
  if (isTRUE(opts$prior_plot)) {
    pr <- .p3_mb_build_priors(fit_opts)
    pr_sec <- jaspNg::jasp_report()
    m0 <- pr$par_es[1L]; s0 <- max(pr$par_es[2L], 0.1)
    xl <- max(pr$lo, m0 - 5 * s0); xr <- min(pr$hi, m0 + 5 * s0)
    if (!is.finite(xl)) xl <- m0 - 5 * s0
    if (!is.finite(xr)) xr <- m0 + 5 * s0
    xg <- seq(xl, xr, length.out = 200L)
    df_p <- data.frame(x = xg, density = as.numeric(pr$d(xg)))
    p_es <- jaspGraphsNg::vl_chart(df_p) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", title = "Effect Size (\u03bc)", scale = jaspGraphsNg::vl_scale(zero = FALSE)),
        y = jaspGraphsNg::vl_q("density", title = "Density", scale = jaspGraphsNg::vl_scale(zero = TRUE)),
        order = jaspGraphsNg::vl_q("x")
      ) |>
      jaspGraphsNg::vl_properties(width = 450L, height = 320L, title = "Prior: Effect Size (\u03bc)")
    pr_sec$plot("prior_es", "Effect Size Prior", p_es)

    if (!identical(opts$model, "fixed")) {
      xt <- seq(0, max(1.5, pr$par_se[2L] * 5), length.out = 200L)
      df_t <- data.frame(x = xt, density = as.numeric(pr$tau(xt)))
      p_tau <- jaspGraphsNg::vl_chart(df_t) |>
        jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", title = "Heterogeneity (\u03c4)", scale = jaspGraphsNg::vl_scale(zero = TRUE)),
          y = jaspGraphsNg::vl_q("density", title = "Density", scale = jaspGraphsNg::vl_scale(zero = TRUE)),
          order = jaspGraphsNg::vl_q("x")
        ) |>
        jaspGraphsNg::vl_properties(width = 450L, height = 320L, title = "Prior: Heterogeneity (\u03c4)")
      pr_sec$plot("prior_tau", "Heterogeneity Prior", p_tau)
    }
    .p3_flush_section(report, "prior_plots", "Prior Distributions", pr_sec)
  }

  if (!ready) return(report)

  model_cols <- intersect(unique(c(opts$effect_size, if (has_se) opts$effect_size_se, if (has_ci) ci_pair)), data$columns)
  model_view <- data$select(model_cols)
  fit <- p3_bma_deprecated_fit_step(model_view, fit_opts)
  if (!is.null(fit$error)) {
    report$callout("fit_error", fit$error, level = "error", title = "Bayesian Meta-Analysis Error")
    return(report)
  }

  bft <- as.character(opts$bayes_factor_type %||% "BF10")[1L]
  bf_hdr <- switch(bft, BF10 = "BF\u2081\u2080", BF01 = "BF\u2080\u2081", LogBF10 = "log(BF\u2081\u2080)", "BF\u2081\u2080")
  recode_bf_vec <- function(v) vapply(as.numeric(v), ma_format_bf, numeric(1L), bf_type = bft)

  # 1. Main Posterior Estimates per Model table
  calc_het_bf <- function() {
    pm <- fit$posterior_models; pr <- fit$prior_models
    as.numeric(((pm["random_H0"] + pm["random_H1"]) / (pm["fixed_H0"] + pm["fixed_H1"])) /
                 ((pr[3L] + pr[4L]) / (pr[1L] + pr[2L])))
  }

  if (identical(opts$model, "averaging")) {
    main_df <- data.frame(
      model     = c("Fixed effects", "Random effects", "Random effects", "Averaged", "Averaged"),
      parameter = c("\u03bc", "\u03bc", "\u03c4", "\u03bc", "\u03c4"),
      mean = c(fit$bma_estimates["fixed", "mean"], fit$bma_estimates["random", "mean"], fit$random_estimates["tau", "mean"], fit$bma_estimates["averaged", "mean"], NA_real_),
      sd   = c(fit$bma_estimates["fixed", "sd"],   fit$bma_estimates["random", "sd"],   fit$random_estimates["tau", "sd"],   fit$bma_estimates["averaged", "sd"],   NA_real_),
      lb   = c(fit$bma_estimates["fixed", "2.5%"], fit$bma_estimates["random", "2.5%"], fit$random_estimates["tau", "2.5%"], fit$bma_estimates["averaged", "2.5%"], NA_real_),
      ub   = c(fit$bma_estimates["fixed", "97.5%"], fit$bma_estimates["random", "97.5%"], fit$random_estimates["tau", "97.5%"], fit$bma_estimates["averaged", "97.5%"], NA_real_),
      bf   = recode_bf_vec(c(fit$bf_mat["fixed_H1", "fixed_H0"], fit$bf_mat["random_H1", "random_H0"], fit$bf_mat["random_H1", "fixed_H1"], fit$incl_bf, calc_het_bf())),
      stringsAsFactors = FALSE
    )
  } else if (identical(opts$model, "random")) {
    main_df <- data.frame(
      model     = c("Random effects", "Random effects"),
      parameter = c("\u03bc", "\u03c4"),
      mean = as.numeric(fit$random_estimates[, "mean"]),
      sd   = as.numeric(fit$random_estimates[, "sd"]),
      lb   = as.numeric(fit$random_estimates[, "2.5%"]),
      ub   = as.numeric(fit$random_estimates[, "97.5%"]),
      bf   = recode_bf_vec(c(fit$bf_mat["random_H1", "random_H0"], fit$bf_mat["random_H1", "fixed_H1"])),
      stringsAsFactors = FALSE
    )
  } else if (identical(opts$model, "fixed")) {
    main_df <- data.frame(
      model     = "Fixed effects",
      parameter = "\u03bc",
      mean = as.numeric(fit$fixed_estimates[1L, "mean"]),
      sd   = as.numeric(fit$fixed_estimates[1L, "sd"]),
      lb   = as.numeric(fit$fixed_estimates[1L, "2.5%"]),
      ub   = as.numeric(fit$fixed_estimates[1L, "97.5%"]),
      bf   = recode_bf_vec(fit$bf_mat["fixed_H1", "fixed_H0"]),
      stringsAsFactors = FALSE
    )
  } else {
    main_df <- data.frame(
      model     = c("Fixed effects", "Ordered effects", "Ordered effects", "Random effects", "Random effects"),
      parameter = c("\u03bc", "\u03bc", "\u03c4", "\u03bc", "\u03c4"),
      mean = c(fit$bma_estimates["fixed", "mean"], fit$ordered_estimates[c("average_effect", "tau"), "mean"], fit$random_estimates[, "mean"]),
      sd   = c(fit$bma_estimates["fixed", "sd"],   fit$ordered_estimates[c("average_effect", "tau"), "sd"],   fit$random_estimates[, "sd"]),
      lb   = c(fit$bma_estimates["fixed", "2.5%"], fit$ordered_estimates[c("average_effect", "tau"), "2.5%"], fit$random_estimates[, "2.5%"]),
      ub   = c(fit$bma_estimates["fixed", "97.5%"], fit$ordered_estimates[c("average_effect", "tau"), "97.5%"], fit$random_estimates[, "97.5%"]),
      bf   = recode_bf_vec(c(fit$bf_mat["fixed", "null"], fit$bf_mat["ordered", "null"], fit$bf_mat["ordered", "fixed"], fit$bf_mat["random", "null"], fit$bf_mat["random", "fixed"])),
      stringsAsFactors = FALSE
    )
  }

  main_cols <- list(
    jaspNg::jasp_col("model",     "",      "string"),
    jaspNg::jasp_col("parameter", "",      "string"),
    jaspNg::jasp_col("mean",      "Mean",  "number"),
    jaspNg::jasp_col("sd",        "SD",    "number"),
    jaspNg::jasp_col("lb",        "Lower", "number", overtitle = "95% Credible Interval"),
    jaspNg::jasp_col("ub",        "Upper", "number", overtitle = "95% Credible Interval"),
    jaspNg::jasp_col("bf",        bf_hdr,  "number")
  )
  report$table(
    id        = "posterior_estimates",
    title     = "Posterior Estimates per Model",
    columns   = main_cols,
    rows      = ma_df_to_rows(main_df, c("model", "parameter", "mean", "sd", "lb", "ub", "bf")),
    footnotes = if (identical(opts$model, "fixed")) "\u03bc is the group-level effect size." else "\u03bc and \u03c4 are the group-level effect size and standard deviation, respectively."
  )

  # 2. Optional Model Probabilities table
  if (isTRUE(opts$model_probability)) {
    if (identical(opts$model, "averaging")) {
      m_lbls <- c("Fixed H\u2080", "Fixed H\u2081", "Random H\u2080", "Random H\u2081")
      pr_v <- fit$prior_models[1:4]; po_v <- fit$posterior_models[c("fixed_H0", "fixed_H1", "random_H0", "random_H1")]
    } else if (identical(opts$model, "fixed")) {
      m_lbls <- c("Fixed H\u2080", "Fixed H\u2081")
      pr_v <- fit$prior_models[1:2]; po_v <- fit$posterior_models[c("fixed_H0", "fixed_H1")]
    } else if (identical(opts$model, "random")) {
      m_lbls <- c("Random H\u2080", "Random H\u2081")
      pr_v <- fit$prior_models[3:4]; po_v <- fit$posterior_models[c("random_H0", "random_H1")]
    } else {
      m_lbls <- c("Fixed H\u2080", "Fixed H\u2081", "Ordered H\u2081", "Random H\u2081")
      pr_v <- fit$prior_models; po_v <- fit$posterior_models
    }
    mp_df <- data.frame(model = m_lbls, prior_prob = as.numeric(pr_v), post_prob = as.numeric(po_v), stringsAsFactors = FALSE)
    report$table(
      id      = "model_probabilities",
      title   = "Model Probabilities",
      columns = list(
        jaspNg::jasp_col("model",      "",          "string"),
        jaspNg::jasp_col("prior_prob", "Prior",     "number"),
        jaspNg::jasp_col("post_prob",  "Posterior", "number")
      ),
      rows = ma_df_to_rows(mp_df, c("model", "prior_prob", "post_prob"))
    )
  }

  # Study labels
  n_st <- length(fit$y)
  study_labels <- paste("Study", seq_len(n_st))
  if (ma_nonempty_str(opts$study_label) && opts$study_label %in% data$columns) {
    lbl_df <- data$select(opts$study_label)$to_data_frame(include_row_id = TRUE)
    idx_m <- match(fit$row_ids, as.integer(lbl_df[["__row_id"]]))
    cand <- as.character(lbl_df[[opts$study_label]][idx_m])
    study_labels <- ifelse(is.na(cand) | !nzchar(cand), study_labels, cand)
  }

  # Study-level random/ordered posterior summaries
  st_sum <- if (identical(opts$model, "constrainedRandom")) fit$ordered_study_summary else fit$random_study_summary
  est_mean <- rep(NA_real_, n_st); est_lo <- rep(NA_real_, n_st); est_hi <- rep(NA_real_, n_st)
  if (!identical(opts$model, "fixed") && !is.null(st_sum) && nrow(st_sum) >= n_st + 2L) {
    est_mean <- as.numeric(st_sum[3:(n_st + 2L), "mean"])
    est_lo   <- as.numeric(st_sum[3:(n_st + 2L), "2.5%"])
    est_hi   <- as.numeric(st_sum[3:(n_st + 2L), "97.5%"])
  }

  # 3. Optional Effect Sizes per Study table
  if (isTRUE(opts$effect_size_per_study)) {
    es_df <- data.frame(
      study = study_labels, observed = fit$y,
      est_mean = est_mean, est_lo = est_lo, est_hi = est_hi,
      stringsAsFactors = FALSE
    )
    es_cols <- list(
      jaspNg::jasp_col("study",    "",         "string"),
      jaspNg::jasp_col("observed", "Observed", "number")
    )
    if (!identical(opts$model, "fixed")) {
      es_cols <- c(es_cols, list(
        jaspNg::jasp_col("est_mean", "Mean",  "number", overtitle = "Estimated"),
        jaspNg::jasp_col("est_lo",   "Lower", "number", overtitle = "Estimated"),
        jaspNg::jasp_col("est_hi",   "Upper", "number", overtitle = "Estimated")
      ))
    }
    report$table(
      id      = "effect_size_per_study",
      title   = "Effect Sizes per Study",
      columns = es_cols,
      rows    = ma_df_to_rows(es_df, vapply(es_cols, `[[`, character(1L), "key"))
    )
  }

  # 4. Prior and Posterior Plots
  if (isTRUE(opts$prior_posterior)) {
    pp_sec <- jaspNg::jasp_report()
    grid_es <- switch(
      opts$model,
      fixed             = fit$grid_fixed,
      random            = fit$grid_random,
      constrainedRandom = fit$grid_ordered %||% fit$grid_bma,
      fit$grid_bma
    )
    mkey <- switch(opts$model, constrainedRandom = "ordered", averaging = "averaged", random = "random", "fixed")
    p_est <- as.numeric(fit$bma_estimates[mkey, "mean"])
    p_lb  <- as.numeric(fit$bma_estimates[mkey, "2.5%"])
    p_ub  <- as.numeric(fit$bma_estimates[mkey, "97.5%"])

    if (isTRUE(opts$prior_posterior_fixed_and_random) && opts$model %in% c("averaging", "constrainedRandom")) {
      d_comb <- rbind(
        data.frame(x = grid_es$x, density = grid_es$y_prior, dist = "Prior", stringsAsFactors = FALSE),
        data.frame(x = fit$grid_fixed$x,  density = fit$grid_fixed$y_post,  dist = "Fixed H1", stringsAsFactors = FALSE),
        data.frame(x = fit$grid_random$x, density = fit$grid_random$y_post, dist = "Random H1", stringsAsFactors = FALSE),
        data.frame(x = grid_es$x, density = grid_es$y_post, dist = if (identical(opts$model, "averaging")) "Averaged H1" else "Ordered H1", stringsAsFactors = FALSE)
      )
      d_comb <- d_comb[is.finite(d_comb$x) & is.finite(d_comb$density), , drop = FALSE]
      lvls <- unique(d_comb$dist)
      col_e <- jaspGraphsNg::vl_n("dist", title = "Distribution", scale = .ma_color_scale(lvls, "colorblind"),
                                  legend = jaspGraphsNg::vl_legend(title = "Distribution", orient = "top"))
      sp_es <- jaspGraphsNg::vl_chart(d_comb) |>
        jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", title = "Effect Size (\u03bc)", scale = jaspGraphsNg::vl_scale(zero = FALSE)),
          y = jaspGraphsNg::vl_q("density", title = "Density", scale = jaspGraphsNg::vl_scale(zero = TRUE)),
          color = col_e, order = jaspGraphsNg::vl_q("x")
        ) |>
        jaspGraphsNg::vl_properties(width = 480L, height = 340L, title = "Prior and Posterior: Effect Size (\u03bc)")
    } else {
      sp_es <- ma_plot_prior_posterior(
        x = grid_es$x, prior_density = grid_es$y_prior, posterior_density = grid_es$y_post,
        point_est = p_est, ci_lb = p_lb, ci_ub = p_ub,
        x_label = "Effect Size (\u03bc)", title = "Prior and Posterior: Effect Size (\u03bc)"
      )
    }
    pp_sec$plot("pp_effect_size", "Effect Size", sp_es)

    if (!identical(opts$model, "fixed")) {
      gt <- if (identical(opts$model, "constrainedRandom") && !is.null(fit$grid_ordered_tau)) fit$grid_ordered_tau else fit$grid_tau
      tau_est <- if (identical(opts$model, "constrainedRandom")) fit$ordered_estimates["tau", ] else fit$random_estimates["tau", ]
      sp_tau <- ma_plot_prior_posterior(
        x = gt$x, prior_density = gt$y_prior, posterior_density = gt$y_post,
        point_est = as.numeric(tau_est["mean"]), ci_lb = as.numeric(tau_est["2.5%"]), ci_ub = as.numeric(tau_est["97.5%"]),
        x_label = "Heterogeneity (\u03c4)", title = "Prior and Posterior: Heterogeneity (\u03c4)"
      )
      pp_sec$plot("pp_heterogeneity", "Heterogeneity", sp_tau)
    }
    .p3_flush_section(report, "prior_posterior_plots", "Prior and Posteriors", pp_sec)
  }

  # 5. Forest Plot
  if (isTRUE(opts$forest_plot)) {
    z95 <- stats::qnorm(0.975)
    obs_lo <- fit$y - z95 * fit$se; obs_hi <- fit$y + z95 * fit$se
    eff_mode <- as.character(opts$forest_plot_effect %||% "observed")[1L]
    if (identical(opts$model, "fixed")) eff_mode <- "observed"

    ord_idx <- seq_len(n_st)
    if (identical(opts$forest_plot_row_order, "ascending"))  ord_idx <- order(fit$y)
    if (identical(opts$forest_plot_row_order, "descending")) ord_idx <- order(fit$y, decreasing = TRUE)

    if (identical(eff_mode, "estimated")) {
      st_df <- data.frame(
        label = study_labels[ord_idx], est = est_mean[ord_idx], l_ci = est_lo[ord_idx], u_ci = est_hi[ord_idx],
        kind = "study", weight = 1 / pmax(fit$se[ord_idx]^2, 1e-8), `_row_id` = fit$row_ids[ord_idx],
        stringsAsFactors = FALSE, check.names = FALSE
      )
    } else if (identical(eff_mode, "both")) {
      st_df <- rbind(
        data.frame(label = paste0(study_labels[ord_idx], " (Obs)"), est = fit$y[ord_idx], l_ci = obs_lo[ord_idx], u_ci = obs_hi[ord_idx],
                   kind = "study", weight = 1 / pmax(fit$se[ord_idx]^2, 1e-8), group = "Observed", `_row_id` = fit$row_ids[ord_idx],
                   stringsAsFactors = FALSE, check.names = FALSE),
        data.frame(label = paste0(study_labels[ord_idx], " (Est)"), est = est_mean[ord_idx], l_ci = est_lo[ord_idx], u_ci = est_hi[ord_idx],
                   kind = "study", weight = 1 / pmax(fit$se[ord_idx]^2, 1e-8), group = "Estimated", `_row_id` = fit$row_ids[ord_idx],
                   stringsAsFactors = FALSE, check.names = FALSE)
      )
    } else {
      st_df <- data.frame(
        label = study_labels[ord_idx], est = fit$y[ord_idx], l_ci = obs_lo[ord_idx], u_ci = obs_hi[ord_idx],
        kind = "study", weight = 1 / pmax(fit$se[ord_idx]^2, 1e-8), `_row_id` = fit$row_ids[ord_idx],
        stringsAsFactors = FALSE, check.names = FALSE
      )
    }

    diam_rows <- list()
    add_diam <- function(lbl, key) {
      r <- fit$bma_estimates[key, ]
      d <- data.frame(label = lbl, est = as.numeric(r["mean"]), l_ci = as.numeric(r["2.5%"]), u_ci = as.numeric(r["97.5%"]),
                      kind = "estimate", weight = NA_real_, `_row_id` = NA_integer_, stringsAsFactors = FALSE, check.names = FALSE)
      if ("group" %in% names(st_df)) d$group <- "Summary"
      d
    }
    if (identical(opts$model, "averaging")) {
      diam_rows <- list(add_diam("Fixed effects", "fixed"), add_diam("Random effects", "random"), add_diam("Averaged", "averaged"))
    } else if (identical(opts$model, "random")) {
      diam_rows <- list(add_diam("Random effects", "random"))
    } else if (identical(opts$model, "fixed")) {
      diam_rows <- list(add_diam("Fixed effects", "fixed"))
    } else {
      diam_rows <- list(add_diam("Fixed effects", "fixed"), add_diam("Ordered effects", "ordered"), add_diam("Random effects", "random"))
    }

    fp_df <- do.call(rbind, c(list(st_df), diam_rows))
    fp_title <- switch(eff_mode, estimated = "Estimated Study Effects", both = "Observed and Estimated Study Effects", "Observed Study Effects")
    fp <- ma_plot_forest(fp_df, effect_label = "Effect Size (\u03bc)", show_right_text = TRUE, title = fp_title)
    report$plot("forest_plot", fp_title, fp)
  }

  # 6. Cumulative Forest & Sequential Plots (cached sequential step!)
  need_seq <- isTRUE(opts$cumulative_forest_plot) || isTRUE(opts$bf_sequential_plot) || isTRUE(opts$model_probability_sequential_plot)
  if (need_seq) {
    seq_res <- p3_bma_deprecated_seq_step(model_view, fit_opts, fit)

    if (isTRUE(opts$cumulative_forest_plot)) {
      c_lbls <- study_labels
      c_lbls[2L] <- paste0(study_labels[1L], " & ", study_labels[2L])
      c_lbls <- paste0("+ ", c_lbls)
      c_lbls[1L] <- "Prior"
      cdf <- data.frame(
        label = c_lbls, est = seq_res$mean, l_ci = seq_res$lower, u_ci = seq_res$upper,
        kind = "study", weight = 1, stringsAsFactors = FALSE
      )
      if (!isTRUE(opts$cumulative_forest_plot_prior)) cdf <- cdf[-1L, , drop = FALSE]
      cfp <- ma_plot_forest(cdf, effect_label = "Overall Effect Size (\u03bc)", show_right_text = TRUE, title = "Cumulative Forest Plot")
      report$plot("cumulative_forest_plot", "Cumulative Forest Plot", cfp)
    }

    if (isTRUE(opts$bf_sequential_plot) || isTRUE(opts$model_probability_sequential_plot)) {
      seq_sec <- jaspNg::jasp_report()
      if (isTRUE(opts$bf_sequential_plot)) {
        bf_es <- seq_res$bfs
        bf_es[!is.finite(bf_es) | bf_es <= 0] <- 1
        sp_seq_es <- jaspGraphsNg::jg_bf_sequential(
          n = seq_len(n_st), bf10 = bf_es, bf_type = bft,
          show_evidence_bands = TRUE, show_pizza = FALSE
        ) |> jaspGraphsNg::vl_properties(title = "Sequential Analysis: Effect Size")
        seq_sec$plot("seq_bf_es", "Bayes Factors (Effect Size)", sp_seq_es)

        if (!identical(opts$model, "fixed")) {
          bf_h <- seq_res$bfs_het
          bf_h[!is.finite(bf_h) | bf_h <= 0] <- 1
          sp_seq_h <- jaspGraphsNg::jg_bf_sequential(
            n = seq_len(n_st), bf10 = bf_h, bf_type = bft,
            show_evidence_bands = TRUE, show_pizza = FALSE
          ) |> jaspGraphsNg::vl_properties(title = "Sequential Analysis: Heterogeneity")
          seq_sec$plot("seq_bf_het", "Bayes Factors (Heterogeneity)", sp_seq_h)
        }
      }

      if (isTRUE(opts$model_probability_sequential_plot)) {
        x_step <- c(0L, seq.int(2L, n_st))
        m_keys <- switch(
          opts$model,
          fixed  = c("fixed_H0", "fixed_H1"),
          random = c("random_H0", "random_H1"),
          c("fixed_H0", "fixed_H1", "random_H0", "random_H1")
        )
        m_nice <- c(fixed_H0 = "Fixed H\u2080", fixed_H1 = "Fixed H\u2081", random_H0 = "Random H\u2080", random_H1 = "Random H\u2081")
        pm_rows <- list()
        for (i in seq_len(n_st)) {
          pm_i <- seq_res$pm_list[[i]]
          for (k_idx in seq_along(m_keys)) {
            mk <- m_keys[k_idx]
            val <- if (!is.null(names(pm_i)) && mk %in% names(pm_i)) as.numeric(pm_i[[mk]]) else as.numeric(pm_i[min(k_idx, length(pm_i))])
            pm_rows[[length(pm_rows) + 1L]] <- data.frame(
              studies = x_step[i], prob = val, model = unname(m_nice[mk]), stringsAsFactors = FALSE
            )
          }
        }
        pm_df <- do.call(rbind, pm_rows)
        mlvls <- unname(m_nice[m_keys])
        col_m <- jaspGraphsNg::vl_n("model", title = "Model", scale = .ma_color_scale(mlvls, "colorblind"),
                                    legend = jaspGraphsNg::vl_legend(title = "Model", orient = "top"))
        x_e <- jaspGraphsNg::vl_q("studies", title = "Studies")
        y_e <- jaspGraphsNg::vl_q("prob", title = "Posterior Model Probability", scale = jaspGraphsNg::vl_scale(domain = I(c(0, 1))))
        sp_pm <- jaspGraphsNg::vl_layer(list(
          jaspGraphsNg::vl_chart(pm_df) |>
            jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
            jaspGraphsNg::vl_encode(x = x_e, y = y_e, color = col_m, order = jaspGraphsNg::vl_q("studies")),
          jaspGraphsNg::vl_chart(pm_df) |>
            jaspGraphsNg::vl_mark_circle(size = 55, clip = TRUE) |>
            jaspGraphsNg::vl_encode(x = x_e, y = y_e, color = col_m)
        )) |>
          jaspGraphsNg::vl_resolve_scale(color = "shared") |>
          jaspGraphsNg::vl_resolve_legend(color = "shared") |>
          jaspGraphsNg::vl_properties(width = 500L, height = 340L, title = "Posterior Model Probabilities")
        seq_sec$plot("seq_pm", "Posterior Model Probabilities", sp_pm)
      }
      .p3_flush_section(report, "sequential_analysis", "Sequential Analysis", seq_sec)
    }
  }

  report
}
