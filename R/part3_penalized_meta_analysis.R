# Penalized Meta-Analysis (`PenalizedMetaAnalysis` -> `meta_analysis_penalized_meta_analysis`)
# Ported from jaspMetaAnalysis PR #506 (`penalizedmetaanalysis.R`) using `pema` + `rstan`.
# Strictly in-process (`cores = 1L, refresh = 0L, mute_stan = TRUE`); zero Stan external pointers stored in CAS.

PenalizedMetaAnalysisOptions <- jaspNg::jasp_options(
  # Variables
  effect_size            = jaspNg::opt_var(default = NULL),
  effect_size_se         = jaspNg::opt_var(default = NULL),
  method                 = jaspNg::opt_enum(c("horseshoe", "lasso"), default = "horseshoe"),
  covariates             = jaspNg::opt_vars(default = character(0)),
  factors                = jaspNg::opt_vars(default = character(0)),
  clustering             = jaspNg::opt_var(default = NULL),
  study_labels           = jaspNg::opt_var(default = NULL),
  # Model
  model_terms            = jaspNg::opt_terms(default = list()),
  model_include_intercept = jaspNg::opt_bool(default = TRUE),
  model_scale_predictors = jaspNg::opt_bool(default = TRUE),
  model_rescale          = jaspNg::opt_list(default = list()),
  covariate              = jaspNg::opt_bool(default = TRUE),
  # Priors
  horseshoe_prior_df     = jaspNg::opt_number(default = 1, min = 1),
  horseshoe_prior_scale  = jaspNg::opt_number(default = 1, min = 0),
  lasso_prior_df         = jaspNg::opt_number(default = 1, min = 1),
  lasso_prior_df_global  = jaspNg::opt_number(default = 1, min = 1),
  lasso_prior_df_slab    = jaspNg::opt_number(default = 4, min = 1),
  lasso_prior_scale_global = jaspNg::opt_number(default = 1, min = 0),
  lasso_prior_scale_slab = jaspNg::opt_number(default = 1, min = 0),
  # Inference
  inference_estimates_table     = jaspNg::opt_bool(default = TRUE),
  inference_heterogeneity_table = jaspNg::opt_bool(default = FALSE),
  inference_heterogeneity_i2    = jaspNg::opt_bool(default = FALSE, alias = "inferenceHeterogeneityI2"),
  posterior_plots_selected_terms = jaspNg::opt_terms(default = list()),
  # MCMC Diagnostics
  scatter_variable_x     = jaspNg::opt_any(default = NULL),
  scatter_variable_y     = jaspNg::opt_any(default = NULL),
  diagnostics_type       = jaspNg::opt_enum(c("trace", "scatter", "histogram", "density", "autocorrelation"), default = "trace"),
  # Advanced MCMC
  mcmc_burnin            = jaspNg::opt_int(default = 2000L, min = 10L),
  mcmc_samples           = jaspNg::opt_int(default = 2000L, min = 10L),
  mcmc_chains            = jaspNg::opt_int(default = 4L, min = 1L, max = 10L),
  mcmc_adapt_delta       = jaspNg::opt_number(default = 0.80, min = 0.05, max = 1),
  mcmc_max_treedepth     = jaspNg::opt_int(default = 15L, min = 5L, max = 100L),
  set_seed               = jaspNg::opt_bool(default = FALSE),
  seed                   = jaspNg::opt_int(default = 1L)
)

.p3_pema_fit_opts <- function(opts) {
  keys <- c(
    "effect_size", "effect_size_se", "method", "covariates", "factors", "clustering",
    "model_terms", "model_include_intercept", "model_scale_predictors",
    "horseshoe_prior_df", "horseshoe_prior_scale",
    "lasso_prior_df", "lasso_prior_df_global", "lasso_prior_df_slab",
    "lasso_prior_scale_global", "lasso_prior_scale_slab",
    "mcmc_burnin", "mcmc_samples", "mcmc_chains", "mcmc_adapt_delta", "mcmc_max_treedepth",
    "set_seed", "seed"
  )
  raw <- as.list(opts)
  out <- raw[intersect(keys, names(raw))]
  if (is.list(out$model_terms)) {
    out$model_terms <- lapply(out$model_terms, function(el) if (is.list(el)) as.list(el) else el)
  }
  out
}

.p3_pema_parse_single_term <- function(val) {
  if (is.null(val) || length(val) == 0L) return(character(0))
  if (is.character(val)) {
    v <- val[nzchar(val)]
    return(v)
  }
  if (is.list(val)) {
    if (!is.null(val$value) && (is.character(val$value) || is.list(val$value))) {
      return(.p3_pema_parse_single_term(val$value))
    }
    if (!is.null(val$variable)) return(as.character(unlist(val$variable, use.names = FALSE)))
    if (!is.null(val$components)) return(as.character(unlist(val$components, use.names = FALSE)))
    first <- val[[1L]]
    if (is.list(first)) return(.p3_pema_parse_single_term(first))
    v <- as.character(unlist(val, use.names = FALSE))
    return(v[nzchar(v)])
  }
  character(0)
}

p3_pema_fit_step <- jaspNg::jasp_step(function(view, opts_plain) {
  df_raw <- view$to_data_frame(include_row_id = FALSE)
  es_col <- opts_plain$effect_size
  se_col <- opts_plain$effect_size_se
  cl_col <- if (ma_nonempty_str(opts_plain$clustering) && opts_plain$clustering %in% names(df_raw)) opts_plain$clustering else NULL
  cov_cols <- intersect(as.character(opts_plain$covariates %||% character(0)), names(df_raw))
  fac_cols <- intersect(as.character(opts_plain$factors %||% character(0)), names(df_raw))
  terms_list <- .p3_extract_terms_list(opts_plain$model_terms)
  if (length(terms_list) == 0L) return(list(error = "At least one predictor needs to be specified."))

  use_cols <- unique(c(es_col, se_col, cov_cols, fac_cols, cl_col))
  df_work <- df_raw[, use_cols, drop = FALSE]
  df_work[[es_col]] <- ma_to_numeric(df_work[[es_col]])
  df_work[[se_col]] <- ma_to_numeric(df_work[[se_col]])
  for (cc in cov_cols) df_work[[cc]] <- ma_to_numeric(df_work[[cc]])
  for (fc in fac_cols) {
    lvls <- jaspNg::jasp_factor_levels(df_work[[fc]])
    df_work[[fc]] <- ma_to_factor(df_work[[fc]], levels = lvls)
  }
  if (!is.null(cl_col)) {
    lvls <- jaspNg::jasp_factor_levels(df_work[[cl_col]])
    df_work[[cl_col]] <- ma_to_factor(df_work[[cl_col]], levels = lvls)
  }

  cc <- stats::complete.cases(df_work)
  n_omitted <- sum(!cc)
  df_clean <- droplevels(df_work[cc, , drop = FALSE])
  if (nrow(df_clean) < 2L) return(list(error = "At least 2 complete studies are required."))
  if (any(!is.finite(df_clean[[es_col]])) || any(!is.finite(df_clean[[se_col]]))) {
    return(list(error = "The input data contains non-finite values."))
  }
  if (any(df_clean[[se_col]] <= 0)) return(list(error = "All effect size standard errors must be strictly positive."))

  alias_map <- ma_alias_map(use_cols, prefix = "v")
  df_safe <- ma_rename_to_safe(df_clean, alias_map)
  df_safe[[".vi_comp"]] <- df_safe[[alias_map$to_safe[[se_col]]]]^2

  safe_es <- alias_map$to_safe[[es_col]]
  rhs <- vapply(terms_list, function(tv) {
    paste(vapply(tv, function(x) alias_map$to_safe[[x]] %||% x, character(1L)), collapse = ":")
  }, character(1L))
  fml_txt <- paste0(safe_es, " ~ ", paste(rhs, collapse = " + "), if (!isTRUE(opts_plain$model_include_intercept)) " - 1" else "")
  fml <- stats::as.formula(fml_txt, env = baseenv())

  pema_method <- if (identical(opts_plain$method, "lasso")) "lasso" else "hs"
  pema_prior <- if (identical(opts_plain$method, "lasso")) {
    c(
      df = opts_plain$lasso_prior_df,
      df_global = opts_plain$lasso_prior_df_global,
      df_slab = opts_plain$lasso_prior_df_slab,
      scale_global = opts_plain$lasso_prior_scale_global,
      scale_slab = opts_plain$lasso_prior_scale_slab
    )
  } else {
    c(
      df = opts_plain$horseshoe_prior_df,
      scale = opts_plain$horseshoe_prior_scale
    )
  }

  seed_val <- if (isTRUE(opts_plain$set_seed)) as.integer(opts_plain$seed %||% 1L) else 1L
  warmup <- as.integer(opts_plain$mcmc_burnin %||% 2000L)
  samples <- as.integer(opts_plain$mcmc_samples %||% 2000L)
  chains <- as.integer(opts_plain$mcmc_chains %||% 4L)

  res <- tryCatch({
    fit <- suppressMessages(suppressWarnings(pema::brma(
      formula     = fml,
      data        = df_safe,
      vi          = ".vi_comp",
      study       = if (!is.null(cl_col)) alias_map$to_safe[[cl_col]] else NULL,
      method      = pema_method,
      prior       = pema_prior,
      standardize = isTRUE(opts_plain$model_scale_predictors),
      mute_stan   = TRUE,
      chains      = chains,
      warmup      = warmup,
      iter        = warmup + samples,
      cores       = 1L,
      refresh     = 0L,
      seed        = seed_val,
      control     = list(
        adapt_delta   = as.numeric(opts_plain$mcmc_adapt_delta %||% 0.80),
        max_treedepth = as.integer(opts_plain$mcmc_max_treedepth %||% 15L)
      )
    )))

    stan_fit <- pema::as.stan(fit)
    stan_sum <- rstan::summary(stan_fit)$summary
    par_names <- rownames(stan_sum)
    keep_diag <- par_names != "sigma"
    min_ess <- suppressWarnings(min(stan_sum[keep_diag, "n_eff"], na.rm = TRUE))
    rhats   <- stan_sum[keep_diag, "Rhat"]
    max_rhat <- if (any(is.infinite(rhats))) Inf else suppressWarnings(max(rhats, na.rm = TRUE))

    coef_mat <- as.matrix(fit$coefficients)
    coef_names <- rownames(coef_mat)
    i2_mat <- tryCatch(as.matrix(pema::I2(fit)), error = function(e) NULL)

    # Extract per-chain 3D draw array ONLY for reported coefficient + heterogeneity parameters
    raw_arr <- as.array(stan_fit)
    avail_p <- dimnames(raw_arr)[[3L]]
    keep_p  <- intersect(unique(c(coef_names, "Intercept", "tau2", "tau2_w", "tau2_b")), avail_p)
    draws_arr <- raw_arr[, , keep_p, drop = FALSE]

    list(
      error         = NULL,
      coefficients  = coef_mat,
      i2            = i2_mat,
      draws         = draws_arr,
      alias_map     = alias_map,
      factor_cols   = fac_cols,
      has_cluster   = !is.null(cl_col),
      n_omitted     = n_omitted,
      n_chains      = chains,
      divergent     = rstan::get_num_divergent(stan_fit),
      low_bfmi      = length(rstan::get_low_bfmi_chains(stan_fit)),
      max_treedepth = rstan::get_num_max_treedepth(stan_fit),
      min_ess       = min_ess,
      max_rhat      = max_rhat
    )
  }, error = function(e) list(error = conditionMessage(e)))

  res
}, cache = "auto")

.p3_pema_match_coef_keys <- function(term_vars, coef_names, alias_map, has_cluster = FALSE) {
  if (length(term_vars) == 0L) return(character(0))
  if (length(term_vars) == 1L && identical(term_vars[1L], "Intercept")) {
    return(intersect("Intercept", coef_names))
  }
  if (length(term_vars) == 1L && identical(term_vars[1L], "Heterogeneity")) {
    return(if (isTRUE(has_cluster)) intersect(c("tau2_w", "tau2_b"), coef_names) else intersect("tau2", coef_names))
  }
  safe_vars <- vapply(term_vars, function(v) alias_map$to_safe[[v]] %||% v, character(1L), USE.NAMES = FALSE)
  is_int <- length(safe_vars) > 1L
  cand <- if (is_int) coef_names[grepl(":", coef_names, fixed = TRUE)] else coef_names[!grepl(":", coef_names, fixed = TRUE)]
  if (!is_int) {
    sv <- safe_vars[1L]
    # Exact match or factor-level suffix (avoid matching v1 against v10)
    cand <- cand[cand == sv | (startsWith(cand, sv) & !grepl("^[0-9]", substring(cand, nchar(sv) + 1L)))]
  } else {
    cand <- cand[vapply(cand, function(cn) {
      parts <- strsplit(cn, ":", fixed = TRUE)[[1L]]
      length(parts) == length(safe_vars) && all(vapply(safe_vars, function(sv) any(parts == sv | startsWith(parts, sv)), logical(1L)))
    }, logical(1L))]
  }
  cand
}

.p3_pema_format_coef_label <- function(cn, alias_map, data, factor_cols) {
  if (identical(cn, "Intercept")) return("Intercept")
  if (identical(cn, "tau2"))      return("\u03c4\u00b2")
  if (identical(cn, "tau2_w"))    return("\u03c4\u00b2 (within)")
  if (identical(cn, "tau2_b"))    return("\u03c4\u00b2 (between)")
  ma_format_coef_names(cn, alias_map = alias_map, data = data, factor_vars = factor_cols)
}

#' Penalized Meta-Analysis (`PenalizedMetaAnalysis`).
#' @export
meta_analysis_penalized_meta_analysis <- jaspNg::jasp_analysis(
  "PenalizedMetaAnalysis",
  options    = PenalizedMetaAnalysisOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  ready <- ma_nonempty_str(opts$effect_size) && (opts$effect_size %in% data$columns) &&
    ma_nonempty_str(opts$effect_size_se) && (opts$effect_size_se %in% data$columns) &&
    length(.p3_extract_terms_list(opts$model_terms)) > 0L
  if (!ready) return(report)

  model_cols <- intersect(unique(c(
    opts$effect_size, opts$effect_size_se,
    opts$covariates, opts$factors,
    if (ma_nonempty_str(opts$clustering)) opts$clustering
  )), data$columns)
  model_view <- data$select(model_cols)
  fit_opts <- .p3_pema_fit_opts(opts)

  fit <- p3_pema_fit_step(model_view, fit_opts)
  if (!is.null(fit$error)) {
    report$callout("fit_error", fit$error, level = "error", title = "Penalized Meta-Analysis Error")
    return(report)
  }

  # 1. Coefficients Table
  if (isTRUE(opts$inference_estimates_table)) {
    cm <- fit$coefficients
    keep <- !(rownames(cm) %in% c("tau2", "tau2_w", "tau2_b"))
    cm <- cm[keep, , drop = FALSE]
    coef_df <- data.frame(
      term     = vapply(rownames(cm), .p3_pema_format_coef_label, character(1L),
                        alias_map = fit$alias_map, data = data, factor_cols = fit$factor_cols, USE.NAMES = FALSE),
      estimate = as.numeric(cm[, "mean"]),
      se       = as.numeric(cm[, "sd"]),
      lower_ci = as.numeric(cm[, "2.5%"]),
      upper_ci = as.numeric(cm[, "97.5%"]),
      rhat     = as.numeric(cm[, "Rhat"]),
      neff     = as.numeric(cm[, "n_eff"]),
      stringsAsFactors = FALSE
    )
    notes <- character(0)
    if (fit$divergent > 0L) {
      notes <- c(notes, sprintf("There were %d divergent transition(s) after warmup. Consider increasing 'Adapt delta'.", fit$divergent))
    }
    if (fit$low_bfmi > 0L) {
      notes <- c(notes, sprintf("Low Bayesian Fraction of Missing Information (BFMI) in %d chain(s).", fit$low_bfmi))
    }
    if (fit$max_treedepth > 0L) {
      notes <- c(notes, sprintf("%d transition(s) exceeded maximum treedepth.", fit$max_treedepth))
    }
    if (is.finite(fit$max_rhat) && fit$max_rhat > 1.01) {
      notes <- c(notes, sprintf("The largest R-hat is %.3f > 1.01. Consider increasing iterations or adapt delta.", fit$max_rhat))
    }
    if (is.nan(fit$min_ess) || (is.finite(fit$min_ess) && fit$min_ess < 100 * fit$n_chains)) {
      notes <- c(notes, sprintf("The smallest ESS is %.1f < %d. Consider increasing iterations.", fit$min_ess, 100L * fit$n_chains))
    }
    if (fit$n_omitted > 0L) {
      notes <- c(notes, sprintf("%d observation(s) were omitted due to missing values.", fit$n_omitted))
    }
    report$table(
      id      = "coefficients",
      title   = "Coefficients",
      columns = list(
        jaspNg::jasp_col("term",     "Term",     "string"),
        jaspNg::jasp_col("estimate", "Estimate", "number"),
        jaspNg::jasp_col("se",       "SE",       "number"),
        jaspNg::jasp_col("lower_ci", "Lower",    "number", overtitle = "95% CI"),
        jaspNg::jasp_col("upper_ci", "Upper",    "number", overtitle = "95% CI"),
        jaspNg::jasp_col("rhat",     "R-hat",    "number"),
        jaspNg::jasp_col("neff",     "ESS",      "number")
      ),
      rows      = ma_df_to_rows(coef_df, c("term", "estimate", "se", "lower_ci", "upper_ci", "rhat", "neff")),
      footnotes = notes
    )
  }

  # 2. Heterogeneity Table
  if (isTRUE(opts$inference_heterogeneity_table)) {
    av <- dimnames(fit$draws)[[3L]]
    h_rows <- list()
    add_het <- function(lbl, vals) {
      v <- as.numeric(vals)
      data.frame(
        term = lbl, estimate = mean(v),
        lower_ci = unname(stats::quantile(v, 0.025, names = FALSE)),
        upper_ci = unname(stats::quantile(v, 0.975, names = FALSE)),
        stringsAsFactors = FALSE
      )
    }
    if (!isTRUE(fit$has_cluster) && "tau2" %in% av) {
      t2 <- as.numeric(fit$draws[, , "tau2"])
      h_rows <- list(add_het("\u03c4\u00b2", t2), add_het("\u03c4", sqrt(pmax(0, t2))))
    } else if (isTRUE(fit$has_cluster)) {
      if ("tau2_w" %in% av) {
        tw <- as.numeric(fit$draws[, , "tau2_w"])
        h_rows[[length(h_rows) + 1L]] <- add_het("\u03c4\u00b2 (within)", tw)
        h_rows[[length(h_rows) + 1L]] <- add_het("\u03c4 (within)", sqrt(pmax(0, tw)))
      }
      if ("tau2_b" %in% av) {
        tb <- as.numeric(fit$draws[, , "tau2_b"])
        h_rows[[length(h_rows) + 1L]] <- add_het("\u03c4\u00b2 (between)", tb)
        h_rows[[length(h_rows) + 1L]] <- add_het("\u03c4 (between)", sqrt(pmax(0, tb)))
      }
    }
    h_df <- ma_safe_rbind(h_rows)
    if (nrow(h_df) > 0L) {
      report$table(
        id      = "heterogeneity",
        title   = "Heterogeneity",
        columns = list(
          jaspNg::jasp_col("term",     "Term",     "string"),
          jaspNg::jasp_col("estimate", "Estimate", "number"),
          jaspNg::jasp_col("lower_ci", "Lower",    "number", overtitle = "95% CI"),
          jaspNg::jasp_col("upper_ci", "Upper",    "number", overtitle = "95% CI")
        ),
        rows = ma_df_to_rows(h_df, c("term", "estimate", "lower_ci", "upper_ci"))
      )
    }

    if (isTRUE(opts$inference_heterogeneity_i2) && !is.null(fit$i2)) {
      i2m <- fit$i2
      i2_rows <- list()
      if (!isTRUE(fit$has_cluster) && "I2" %in% rownames(i2m)) {
        i2_rows[[1L]] <- data.frame(term = "I\u00b2", estimate = i2m["I2", "mean"], lower_ci = i2m["I2", "2.5%"], upper_ci = i2m["I2", "97.5%"], stringsAsFactors = FALSE)
      } else {
        for (rk in intersect(c("I2_w", "I2_b", "I2mat"), rownames(i2m))) {
          lbl <- switch(rk, I2_w = "I\u00b2 (within)", I2_b = "I\u00b2 (between)", "I\u00b2")
          i2_rows[[length(i2_rows) + 1L]] <- data.frame(term = lbl, estimate = i2m[rk, "mean"], lower_ci = i2m[rk, "2.5%"], upper_ci = i2m[rk, "97.5%"], stringsAsFactors = FALSE)
        }
      }
      i2_df <- ma_safe_rbind(i2_rows)
      if (nrow(i2_df) > 0L) {
        report$table(
          id      = "i2_table",
          title   = "I\u00b2",
          columns = list(
            jaspNg::jasp_col("term",     "Term",     "string"),
            jaspNg::jasp_col("estimate", "Estimate", "number"),
            jaspNg::jasp_col("lower_ci", "Lower",    "number", overtitle = "95% CI"),
            jaspNg::jasp_col("upper_ci", "Upper",    "number", overtitle = "95% CI")
          ),
          rows = ma_df_to_rows(i2_df, c("term", "estimate", "lower_ci", "upper_ci"))
        )
      }
    }
  }

  # 3. Posterior Distribution Plots
  sel_post <- .p3_extract_terms_list(opts$posterior_plots_selected_terms)
  if (length(sel_post) > 0L) {
    av <- dimnames(fit$draws)[[3L]]
    matched <- unique(unlist(lapply(sel_post, function(tv) .p3_pema_match_coef_keys(tv, av, fit$alias_map, fit$has_cluster))))
    if (length(matched) > 0L) {
      pp_sec <- jaspNg::jasp_report()
      for (ck in matched) {
        vals <- as.numeric(fit$draws[, , ck])
        lbl <- .p3_pema_format_coef_label(ck, fit$alias_map, data, fit$factor_cols)
        rr <- range(vals, na.rm = TRUE)
        spn <- max(diff(rr), 0.2)
        xg <- seq(rr[1L] - 0.1 * spn, rr[2L] + 0.1 * spn, length.out = 180L)
        sp <- .p3_plot_single_posterior(
          x = xg, posterior_density = .p3_kde_on_grid(vals, xg),
          point_est = mean(vals),
          ci_lb = unname(stats::quantile(vals, 0.025, names = FALSE)),
          ci_ub = unname(stats::quantile(vals, 0.975, names = FALSE)),
          x_label = lbl, title = paste0("Posterior: ", lbl)
        )
        pp_sec$plot(ma_slug_id(c("post", lbl), "p"), paste0("Posterior: ", lbl), sp)
      }
      .p3_flush_section(report, "posterior_plots", "Posterior Distributions", pp_sec)
    }
  }

  # 4. Sampling Diagnostics Plots (trace, scatter, histogram, density, autocorrelation)
  x_vars <- .p3_pema_parse_single_term(opts$scatter_variable_x)
  if (length(x_vars) > 0L) {
    av <- dimnames(fit$draws)[[3L]]
    c1 <- .p3_pema_match_coef_keys(x_vars, av, fit$alias_map, fit$has_cluster)
    dtype <- as.character(opts$diagnostics_type %||% "trace")[1L]
    diag_sec <- jaspNg::jasp_report()

    if (identical(dtype, "scatter")) {
      y_vars <- .p3_pema_parse_single_term(opts$scatter_variable_y)
      c2 <- .p3_pema_match_coef_keys(y_vars, av, fit$alias_map, fit$has_cluster)
      for (k1 in c1) {
        for (k2 in c2) {
          l1 <- .p3_pema_format_coef_label(k1, fit$alias_map, data, fit$factor_cols)
          l2 <- .p3_pema_format_coef_label(k2, fit$alias_map, data, fit$factor_cols)
          sc_df <- data.frame(x = as.numeric(fit$draws[, , k1]), y = as.numeric(fit$draws[, , k2]))
          ttl <- paste0("Scatter: ", l1, " vs ", l2)
          sp <- jaspGraphsNg::vl_chart(sc_df) |>
            jaspGraphsNg::vl_mark_circle(size = 28, opacity = 0.55, clip = TRUE) |>
            jaspGraphsNg::vl_encode(
              x = jaspGraphsNg::vl_q("x", title = l1, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
              y = jaspGraphsNg::vl_q("y", title = l2, scale = jaspGraphsNg::vl_scale(zero = FALSE))
            ) |>
            jaspGraphsNg::vl_properties(width = 440L, height = 320L, title = ttl)
          diag_sec$plot(ma_slug_id(c("diag_scat", l1, l2), "p"), ttl, sp)
        }
      }
    } else {
      for (k1 in c1) {
        l1 <- .p3_pema_format_coef_label(k1, fit$alias_map, data, fit$factor_cols)
        cmat <- matrix(fit$draws[, , k1], nrow = dim(fit$draws)[1L], ncol = dim(fit$draws)[2L])
        sp <- NULL
        if (identical(dtype, "trace")) {
          ttl <- paste0("Traceplot: ", l1)
          sp <- .p3_plot_mcmc_trace(cmat, l1, ttl)
        } else if (identical(dtype, "density")) {
          ttl <- paste0("Density: ", l1)
          sp <- .p3_plot_mcmc_density(cmat, l1, ttl)
        } else if (identical(dtype, "autocorrelation")) {
          ttl <- paste0("Autocorrelation: ", l1)
          sp <- .p3_plot_mcmc_acf(cmat, l1, max_lag = 25L, title = ttl)
        } else if (identical(dtype, "histogram")) {
          ttl <- paste0("Histogram: ", l1)
          vals <- as.numeric(cmat)
          vals <- vals[is.finite(vals)]
          if (length(vals) >= 2L) {
            brks <- pretty(range(vals), n = 20L)
            if (length(brks) < 2L) brks <- c(vals[1L] - 0.5, vals[1L] + 0.5)
            nb <- length(brks) - 1L
            idx_b <- pmin(nb, pmax(1L, findInterval(vals, brks, rightmost.closed = TRUE)))
            cnts <- tabulate(idx_b, nbins = nb)
            hdf <- data.frame(bin_start = brks[-length(brks)], bin_end = brks[-1L], count = as.numeric(cnts))
            sp <- jaspGraphsNg::vl_chart(hdf) |>
              jaspGraphsNg::vl_mark_bar(clip = TRUE) |>
              jaspGraphsNg::vl_encode(
                x  = jaspGraphsNg::vl_q("bin_start", title = l1, bin = list(binned = TRUE)),
                x2 = jaspGraphsNg::vl_field("bin_end"),
                y  = jaspGraphsNg::vl_q("count", title = "Count")
              ) |>
              jaspGraphsNg::vl_properties(width = 460L, height = 300L, title = ttl)
          }
        }
        if (!is.null(sp)) diag_sec$plot(ma_slug_id(c("diag", dtype, l1), "p"), ttl, sp)
      }
    }
    .p3_flush_section(report, "diagnostics", "Sampling Diagnostics", diag_sec)
  }

  report
}
