# Shared RoBMA 5.0.0 + BayesTools 0.5.0 engine, QML schemas, prior builders,
# cached fitting steps, APA table emitters, and theme-free Vega-Lite v6 plots
# for `BayesianMetaAnalysis` (NoBMA), `BayesianBinomialMetaAnalysis` (BiBMA),
# and `RobustBayesianMetaAnalysis` (RoBMA).
#
# Strict invariants:
# - 100% in-process JAGS via `rjags 5-6` (`parallel = FALSE`, `max_cores = 1L`,
#   `native_threads = 1L`, `runjags.options(method = "rjags")`).
# - Explicit S3 dispatch to `RoBMA:::summary.brma`, `RoBMA:::predict.brma`, and
#   `BayesTools:::print.prior` so co-loaded `pema`/`metaBMA` never clobber dispatch.
# - Full D11 `_end` token aliasing + decoding; zero raw tokens or safe aliases leaked.
# - Zero `ggplot2` / `jaspBase` / `jaspGraphs`; all plots are pure Vega-Lite v6.

# ── 1. In-Process Guard & Safe S3 Dispatchers ─────────────────────────────────

.p3_has_rows <- function(x) {
  !is.null(x) && (is.matrix(x) || is.data.frame(x)) && isTRUE(nrow(x) > 0L)
}

.p3_flush_section <- function(report, id, title, sub_report) {
  if (!is.null(sub_report) && length(sub_report$.nodes) > 0L) {
    report$section(id, title, sub_report$.nodes)
  }
  invisible(report)
}

.p3_with_inprocess_jags <- function(expr) {
  old_robma <- tryCatch(
    list(
      max_cores      = RoBMA::RoBMA.options("max_cores")[[1L]],
      native_threads = RoBMA::RoBMA.options("native_threads")[[1L]],
      silent         = RoBMA::RoBMA.options("silent")[[1L]]
    ),
    error = function(e) NULL
  )
  old_runjags <- tryCatch(
    list(
      method        = runjags::runjags.options("method")[[1L]],
      inits.warning = runjags::runjags.options("inits.warning")[[1L]],
      silent.jags   = runjags::runjags.options("silent.jags")[[1L]]
    ),
    error = function(e) NULL
  )
  on.exit({
    if (!is.null(old_robma)) {
      try(RoBMA::RoBMA.options(
        max_cores      = old_robma$max_cores,
        native_threads = old_robma$native_threads,
        silent         = old_robma$silent
      ), silent = TRUE)
    }
    if (!is.null(old_runjags)) {
      try(runjags::runjags.options(
        method        = old_runjags$method,
        inits.warning = old_runjags$inits.warning,
        silent.jags   = old_runjags$silent.jags
      ), silent = TRUE)
    }
  }, add = TRUE)

  RoBMA::RoBMA.options(max_cores = 1L, native_threads = 1L, silent = TRUE)
  runjags::runjags.options(method = "rjags", inits.warning = FALSE, silent.jags = TRUE)
  force(expr)
}

.p3_robma_summary <- function(object, ...) {
  fn <- utils::getS3method("summary", "brma", envir = asNamespace("RoBMA"))
  fn(object, ...)
}

.p3_robma_predict <- function(object, ...) {
  fn <- utils::getS3method("predict", "brma", envir = asNamespace("RoBMA"))
  fn(object, ...)
}

.p3_bt_print_prior <- function(prior, short_name = FALSE) {
  fn <- utils::getS3method("print", "prior", envir = asNamespace("BayesTools"))
  fn(prior, short_name = isTRUE(short_name), silent = TRUE)
}

# ── 2. Safe Literal / Term / Prior Expression Parsers ─────────────────────────

.p3_eval_num <- function(x, default = NA_real_) {
  if (is.null(x) || length(x) == 0L) return(default)
  if (is.numeric(x)) {
    v <- as.numeric(x)[1L]
    return(if (is.na(v)) default else v)
  }
  txt <- trimws(as.character(x)[1L])
  if (!nzchar(txt)) return(default)
  txt <- gsub("(?i)\\binf\\b", "Inf", txt, perl = TRUE)
  safe_env <- new.env(parent = emptyenv())
  safe_env$`+`   <- base::`+`
  safe_env$`-`   <- base::`-`
  safe_env$`*`   <- base::`*`
  safe_env$`/`   <- base::`/`
  safe_env$`^`   <- base::`^`
  safe_env$`(`   <- base::`(`
  safe_env$sqrt  <- base::sqrt
  safe_env$log   <- base::log
  safe_env$exp   <- base::exp
  safe_env$pi       <- base::pi
  safe_env[["Inf"]] <- Inf
  val <- tryCatch(eval(parse(text = txt), envir = safe_env), error = function(e) NA_real_)
  if (is.numeric(val) && length(val) == 1L && !is.na(val)) as.numeric(val) else default
}

.p3_eval_num_vec <- function(x, msg = "The priors for publication bias were set incorrectly.") {
  if (is.numeric(x)) {
    if (anyNA(x)) jaspNg::jasp_validation_error(msg)
    return(as.numeric(x))
  }
  txt <- paste(as.character(x), collapse = ",")
  txt <- trimws(txt)
  txt <- sub("^c\\s*\\(", "", txt, perl = TRUE)
  txt <- gsub("[()\\[\\]]", "", txt, perl = TRUE)
  parts <- trimws(strsplit(txt, ",", fixed = TRUE)[[1L]])
  parts <- parts[nzchar(parts)]
  if (length(parts) == 0L) jaspNg::jasp_validation_error(msg)
  vals <- vapply(parts, .p3_eval_num, numeric(1L), default = NA_real_)
  if (anyNA(vals)) jaspNg::jasp_validation_error(msg)
  unname(vals)
}

.p3_extract_terms_list <- function(raw_terms) {
  if (is.null(raw_terms) || length(raw_terms) == 0L) return(list())
  out <- list()
  for (it in raw_terms) {
    if (is.character(it)) {
      v <- it[nzchar(it)]
      if (length(v) > 0L) out[[length(out) + 1L]] <- as.character(v)
    } else if (is.list(it)) {
      cand <- it$components %||% it$variable %||% it$value %||% unlist(it, use.names = FALSE)
      cand <- as.character(unlist(cand, use.names = FALSE))
      cand <- cand[!is.na(cand) & nzchar(cand)]
      if (length(cand) > 0L) out[[length(out) + 1L]] <- cand
    }
  }
  out
}

.p3_parse_prior_term_vars <- function(val) {
  if (is.null(val) || length(val) == 0L) return(character(0))
  if (is.list(val)) val <- unlist(val, use.names = FALSE)
  v <- as.character(val)
  if (length(v) == 1L) {
    v <- strsplit(v, " \\* | \u273b | \ufe61 |:", perl = TRUE)[[1L]]
  }
  v <- trimws(v)
  v[nzchar(v)]
}

# ── 3. Shared RoBMA 5.0.0 QML Option Schema Fragments ─────────────────────────

P3_COCHRANE_SUBFIELDS <- c(
  "general", "acuteRespiratoryInfections", "airways", "anaesthesia", "backAndNeck",
  "boneJointAndMuscleTrauma", "breastCancer", "colorectal", "commonMentalDisorders",
  "consumersAndCommunication", "cysticFibrosisAndGeneticDisorders",
  "dementiaAndCognitiveImprovement", "developmentalPsychosocialAndLearningProblems",
  "drugsAndAlcohol", "effectivePracticeAndOrganisationOfCare", "emergencyAndCriticalCare",
  "ent", "epilepsy", "eyesAndVision", "fertilityRegulation", "gut",
  "gynaecologicalNeuroOncologyAndOrphanCancer", "gynaecologyAndFertility",
  "haematology", "heart", "heartVascular", "hepatoBiliary", "hivAids",
  "hypertension", "incontinence", "infectiousDiseases", "inflammatoryBowelDisease",
  "injuries", "kidneyAndTransplant", "lungCancer", "metabolicAndEndocrineDisorders",
  "methodology", "movementDisorders", "multipleSclerosisAndRareDiseasesOfTheCNS",
  "musculoskeletal", "neonatal", "neuromuscular", "oralHealth",
  "painPalliativeAndSupportiveCare", "pregnancyAndChildbirth", "publicHealth",
  "schizophrenia", "sexuallyTransmittedInfections", "skin", "stroke",
  "tobaccoAddiction", "upperGiAndPancreaticDiseases", "urology", "vascular",
  "work", "wounds"
)

P3_DEFAULT_PRIORS_EFFECT_NORMAL <- list(
  list(type = "normal", mu = "0", sigma = "1", truncationLower = "-Inf", truncationUpper = "Inf", priorWeight = "1")
)
P3_DEFAULT_PRIORS_EFFECT_BINOMIAL <- list(
  list(type = "t", mu = "0", sigma = "0.58", nu = "4", truncationLower = "-Inf", truncationUpper = "Inf", priorWeight = "1")
)
P3_DEFAULT_PRIORS_NULL_SPIKE <- list(
  list(type = "spike", x0 = "0", priorWeight = "1")
)
P3_DEFAULT_PRIORS_HET_NORMAL <- list(
  list(type = "invgamma", alpha = "1", beta = "0.15", truncationLower = "0", truncationUpper = "Inf", priorWeight = "1")
)
P3_DEFAULT_PRIORS_HET_BINOMIAL <- list(
  list(type = "invgamma", alpha = "1.77", beta = "0.55", truncationLower = "0", truncationUpper = "Inf", priorWeight = "1")
)
P3_DEFAULT_PRIORS_BASELINE <- list(
  list(type = "beta", alpha = "1", beta = "1", truncationLower = "0", truncationUpper = "1")
)
P3_DEFAULT_PRIORS_SELMODELS <- list(
  list(type = "twoSided", pValues = "(.05)",            alpha = "(1,1)",     priorWeight = "1/12"),
  list(type = "twoSided", pValues = "(.05, .10)",       alpha = "(1,1,1)",   priorWeight = "1/12"),
  list(type = "oneSided", pValues = "(.05)",            alpha = "(1,1)",     priorWeight = "1/12"),
  list(type = "oneSided", pValues = "(.025, .05)",      alpha = "(1,1,1)",   priorWeight = "1/12"),
  list(type = "oneSided", pValues = "(.05, .50)",       alpha = "(1,1,1)",   priorWeight = "1/12"),
  list(type = "oneSided", pValues = "(.025, .05, .10)", alpha = "(1,1,1,1)", priorWeight = "1/12")
)
P3_DEFAULT_PRIORS_SELMODELS_NULL <- list(list(type = "none", priorWeight = "1"))
P3_DEFAULT_PRIORS_PET <- list(
  list(type = "cauchy", x0 = "0", theta = "1", truncationLower = "0", truncationUpper = "Inf", priorWeight = "1/4")
)
P3_DEFAULT_PRIORS_PEESE <- list(
  list(type = "cauchy", x0 = "0", theta = "5", truncationLower = "0", truncationUpper = "Inf", priorWeight = "1/4")
)

p3_robma_shared_options <- function(analysis_type = c("NoBMA", "BiBMA", "RoBMA")) {
  analysis_type <- match.arg(analysis_type)
  is_robma <- identical(analysis_type, "RoBMA")
  is_bibma <- identical(analysis_type, "BiBMA")

  c(
    list(
      predictors                                  = jaspNg::opt_vars(default = character(0)),
      study_level_multilevel                      = jaspNg::opt_var(default = NULL),
      subgroup                                    = jaspNg::opt_var(default = NULL),
      bayesian_model_averaging_effect_size        = jaspNg::opt_bool(default = TRUE),
      bayesian_model_averaging_heterogeneity      = jaspNg::opt_bool(default = TRUE),
      bayesian_model_averaging_moderations        = jaspNg::opt_bool(default = TRUE),
      prior_distributions_effect_size_and_heterogeneity = jaspNg::opt_enum(
        c("default", "medicine", "custom"), default = "default"
      ),
      prior_distributions_effect_size_and_heterogeneity_medicine_subfield = jaspNg::opt_enum(
        P3_COCHRANE_SUBFIELDS, default = "general"
      ),
      prior_distributions_scale                   = jaspNg::opt_number(default = 1.0, min = 0),
      show_model_specification                    = jaspNg::opt_bool(default = FALSE),
      # Model section
      effect_size_model_terms                     = jaspNg::opt_terms(default = list()),
      # Custom priors
      priors_effect                               = jaspNg::opt_list(
        default = if (is_bibma) P3_DEFAULT_PRIORS_EFFECT_BINOMIAL else P3_DEFAULT_PRIORS_EFFECT_NORMAL
      ),
      priors_effect_null                          = jaspNg::opt_list(default = P3_DEFAULT_PRIORS_NULL_SPIKE),
      priors_heterogeneity                        = jaspNg::opt_list(
        default = if (is_bibma) P3_DEFAULT_PRIORS_HET_BINOMIAL else P3_DEFAULT_PRIORS_HET_NORMAL
      ),
      priors_heterogeneity_null                   = jaspNg::opt_list(default = P3_DEFAULT_PRIORS_NULL_SPIKE),
      priors_moderators                           = jaspNg::opt_list(default = list()),
      priors_moderators_null                      = jaspNg::opt_list(default = list()),
      # Inference / Statistics section
      heterogeneity_tau                           = jaspNg::opt_bool(default = TRUE),
      heterogeneity_tau2                          = jaspNg::opt_bool(default = TRUE),
      heterogeneity_i2                            = jaspNg::opt_bool(default = FALSE, alias = "heterogeneityI2"),
      heterogeneity_h2                            = jaspNg::opt_bool(default = FALSE, alias = "heterogeneityH2"),
      metaregression_term_tests                   = jaspNg::opt_bool(default = TRUE),
      metaregression_coefficient_estimates        = jaspNg::opt_bool(default = TRUE),
      metaregression_standardized_coefficient_estimates = jaspNg::opt_bool(default = FALSE),
      confidence_intervals                        = jaspNg::opt_bool(default = TRUE),
      confidence_intervals_level                  = jaspNg::opt_ci(default = 0.95),
      prediction_intervals                        = jaspNg::opt_bool(default = TRUE),
      conditional_estimates                       = jaspNg::opt_bool(default = FALSE),
      transform_effect_size                       = jaspNg::opt_enum(MA_OPT_TRANSFORM_CHOICES, default = "none"),
      publication_bias_adjustment_weightfunction_estimates = jaspNg::opt_bool(default = FALSE),
      publication_bias_adjustment_pet_peese_estimates      = jaspNg::opt_bool(default = FALSE),
      bayes_factor_type                           = jaspNg::opt_enum(c("BF10", "BF01", "LogBF10"), default = "BF10"),
      # Estimated Marginal Means section
      estimated_marginal_means_effect_size_selected_variables    = jaspNg::opt_terms(default = list()),
      estimated_marginal_means_effect_size                       = jaspNg::opt_bool(default = TRUE),
      estimated_marginal_means_effect_size_add_adjusted_estimate = jaspNg::opt_bool(default = FALSE),
      estimated_marginal_means_effect_size_test_against0         = jaspNg::opt_bool(
        default = FALSE, alias = "estimatedMarginalMeansEffectSizeTestAgainst0"
      ),
      # Prior and Posterior Plots section
      prior_and_posterior_plot_effect_size                       = jaspNg::opt_bool(default = FALSE),
      prior_and_posterior_plot_heterogeneity                     = jaspNg::opt_bool(default = FALSE),
      prior_and_posterior_plot_moderation                        = jaspNg::opt_bool(default = FALSE),
      prior_and_posterior_plot_moderation_estimated_marginal_means = jaspNg::opt_bool(default = FALSE),
      prior_and_posterior_plot_weight_function                   = jaspNg::opt_bool(default = FALSE),
      prior_and_posterior_plot_weight_function_rescale_x_axis    = jaspNg::opt_bool(default = TRUE),
      prior_and_posterior_plot_pet_peese                         = jaspNg::opt_bool(default = FALSE),
      prior_and_posterior_plot_type                              = jaspNg::opt_enum(c("averaged", "conditional"), default = "averaged"),
      prior_and_posterior_plot_include_prior_distribution        = jaspNg::opt_bool(default = TRUE),
      # Diagnostics section
      mcmc_diagnostics_overview_table                            = jaspNg::opt_bool(default = FALSE),
      mcmc_diagnostics_plot_effect_size                          = jaspNg::opt_bool(default = FALSE),
      mcmc_diagnostics_plot_heterogeneity                        = jaspNg::opt_bool(default = FALSE),
      mcmc_diagnostics_plot_moderation                           = jaspNg::opt_bool(default = FALSE),
      mcmc_diagnostics_plot_weights                              = jaspNg::opt_bool(default = FALSE),
      mcmc_diagnostics_plot_pet                                  = jaspNg::opt_bool(default = FALSE),
      mcmc_diagnostics_plot_peese                                = jaspNg::opt_bool(default = FALSE),
      mcmc_diagnostics_plot_type_trace                           = jaspNg::opt_bool(default = TRUE),
      mcmc_diagnostics_plot_type_autocorrelation                 = jaspNg::opt_bool(default = FALSE),
      mcmc_diagnostics_plot_type_posterior_samples_density       = jaspNg::opt_bool(default = FALSE),
      # Advanced section
      show_robma_r_code                          = jaspNg::opt_bool(default = FALSE, alias = "showRoBMARCode"),
      include_full_dataset_in_subgroup_analysis  = jaspNg::opt_bool(default = FALSE),
      shorten_prior_name                         = jaspNg::opt_bool(default = FALSE),
      advanced_mcmc_adaptation                   = jaspNg::opt_int(default = if (is_robma) 3500L else 2000L, min = 10L),
      advanced_mcmc_burnin                       = jaspNg::opt_int(default = if (is_robma) 4500L else 2000L, min = 10L),
      advanced_mcmc_samples                      = jaspNg::opt_int(default = if (is_robma) 10000L else 5000L, min = 10L),
      advanced_mcmc_chains                       = jaspNg::opt_int(default = 3L, min = 1L),
      advanced_mcmc_thin                         = jaspNg::opt_int(default = 1L, min = 1L),
      set_seed                                   = jaspNg::opt_bool(default = FALSE),
      seed                                       = jaspNg::opt_int(default = 1L),
      autofit                                    = jaspNg::opt_bool(default = FALSE),
      advanced_autofit_r_hat                     = jaspNg::opt_bool(default = TRUE, alias = "advancedAutofitRHat"),
      advanced_autofit_r_hat_target              = jaspNg::opt_number(default = 1.05, min = 1, alias = "advancedAutofitRHatTarget"),
      advanced_autofit_ess                       = jaspNg::opt_bool(default = TRUE),
      advanced_autofit_ess_target                = jaspNg::opt_number(default = 500, min = 1),
      advanced_autofit_mcmc_error                = jaspNg::opt_bool(default = FALSE),
      advanced_autofit_mcmc_error_target         = jaspNg::opt_number(default = 0.001, min = 0),
      advanced_autofit_mcmc_error_sd             = jaspNg::opt_bool(default = FALSE),
      advanced_autofit_mcmc_error_sd_target      = jaspNg::opt_number(default = 0.01, min = 0),
      advanced_autofit_maximum_fitting_time      = jaspNg::opt_bool(default = FALSE),
      advanced_autofit_maximum_fitting_time_target      = jaspNg::opt_int(default = 1L, min = 0L),
      advanced_autofit_maximum_fitting_time_target_unit = jaspNg::opt_enum(c("hours", "mins", "secs"), default = "hours"),
      advanced_autofit_extend_samples            = jaspNg::opt_int(default = 5000L, min = 10L)
    ),
    ma_opts_forest_section(),
    ma_opts_bubble_section()
  )
}

# ── 4. RoBMA 5.0.0 Predicates, Term Helpers, and Prior Builders ───────────────

.p3_robma_has_pubbias <- function(opts, analysis_type) {
  identical(analysis_type, "RoBMA") && !identical(opts$publication_bias_adjustment %||% "none", "none")
}

.p3_robma_fit_fn_name <- function(opts, analysis_type) {
  switch(
    analysis_type,
    RoBMA = if (.p3_robma_has_pubbias(opts, analysis_type)) "RoBMA" else "BMA",
    NoBMA = "BMA",
    BiBMA = "BMA.glmm",
    "BMA"
  )
}

.p3_robma_measure <- function(opts, analysis_type) {
  if (identical(analysis_type, "BiBMA")) return("OR")
  switch(
    as.character(opts$effect_size_measure %||% "SMD")[1L],
    SMD      = "SMD",
    fishersZ = "ZCOR",
    logOR    = "OR",
    logRR    = "RR",
    logHR    = "HR",
    RD       = "RD",
    general  = "GEN",
    "SMD"
  )
}

.p3_robma_has_bias_type <- function(opts, analysis_type, type) {
  if (!.p3_robma_has_pubbias(opts, analysis_type)) return(FALSE)
  adj <- as.character(opts$publication_bias_adjustment %||% "PSMA")[1L]
  if (!identical(adj, "custom")) {
    return(switch(
      type,
      weightfunction = adj %in% c("PSMA", "original"),
      pet            = adj %in% c("PSMA", "PP"),
      peese          = adj %in% c("PSMA", "PP"),
      FALSE
    ))
  }
  key <- switch(
    type,
    weightfunction = "priors_bias_selection_models",
    pet            = "priors_bias_pet",
    peese          = "priors_bias_peese"
  )
  rows <- opts[[key]] %||% list()
  if (isTRUE(opts$bayesian_model_averaging_publication_bias)) {
    rows <- c(rows, opts[[paste0(key, "_null")]] %||% list())
  }
  any(vapply(rows, function(r) !identical(as.character(r$type %||% "none")[1L], "none"), logical(1L)))
}

.p3_robma_is_metaregression <- function(opts) {
  length(.p3_extract_terms_list(opts$effect_size_model_terms)) > 0L
}

.p3_robma_check_hierarchy <- function(terms_list, data = NULL) {
  if (length(terms_list) == 0L) return(invisible(NULL))
  is_present <- function(vars) {
    any(vapply(terms_list, function(t) length(t) == length(vars) && setequal(t, vars), logical(1L)))
  }
  for (t in terms_list[lengths(terms_list) > 1L]) {
    lower <- unlist(lapply(seq_len(length(t) - 1L), function(k) utils::combn(t, k, simplify = FALSE)), recursive = FALSE)
    missing_t <- lower[!vapply(lower, is_present, logical(1L))]
    if (length(missing_t) > 0L) {
      fmt_t <- function(v) paste(vapply(v, function(x) ma_display_name(data, x), character(1L)), collapse = " \u273b ")
      jaspNg::jasp_validation_error(sprintf(
        "The Bayesian meta-regression requires the lower-order terms of each interaction. Add %s to the model terms of the interaction %s.",
        paste(vapply(missing_t, fmt_t, character(1L)), collapse = ", "),
        fmt_t(t)
      ))
    }
  }
  invisible(NULL)
}

.p3_robma_make_formula <- function(terms_list, alias_map = NULL) {
  if (length(terms_list) == 0L) return(NULL)
  rhs <- vapply(terms_list, function(tv) {
    mapped <- if (!is.null(alias_map)) {
      vapply(tv, function(x) alias_map$to_safe[[x]] %||% x, character(1L), USE.NAMES = FALSE)
    } else {
      tv
    }
    paste(mapped, collapse = ":")
  }, character(1L))
  stats::as.formula(paste("~", paste(rhs, collapse = " + ")), env = baseenv())
}

.p3_robma_prior_object <- function(row, type = "continuous", null = FALSE) {
  tp <- as.character(row$type %||% "none")[1L]
  pw <- .p3_eval_num(row$priorWeight %||% row$prior_weight %||% 1, default = 1)
  if (!is.finite(pw) || pw <= 0) pw <- 1

  if (identical(tp, "none")) {
    if (isTRUE(null) && type %in% c("weightfunction", "pet", "peese")) {
      return(RoBMA::prior_none(prior_weights = pw))
    }
    return(NULL)
  }

  if (identical(type, "weightfunction")) {
    side <- if (tp %in% c("twoSided", "twoSidedFixed")) "two-sided" else "one-sided"
    steps <- .p3_eval_num_vec(row$pValues %||% row$p_values)
    w_obj <- if (tp %in% c("twoSided", "oneSided")) {
      RoBMA::wf_cumulative(alpha = .p3_eval_num_vec(row$alpha))
    } else {
      RoBMA::wf_fixed(omega = .p3_eval_num_vec(row$omega))
    }
    return(RoBMA::prior_weightfunction(side = side, steps = steps, weights = w_obj, prior_weights = pw))
  }

  dist_name <- switch(tp, gammaAB = "gamma", gammaK0 = "gamma", spike0 = "spike", tp)
  params <- switch(
    tp,
    normal    = list(mean = .p3_eval_num(row$mu, 0), sd = .p3_eval_num(row$sigma, 1)),
    mnormal   = list(mean = 0, sd = .p3_eval_num(row$sigma, 0.25)),
    t         = list(location = .p3_eval_num(row$mu, 0), scale = .p3_eval_num(row$sigma, 1), df = .p3_eval_num(row$nu, 2)),
    mt        = list(location = 0, scale = .p3_eval_num(row$sigma, 0.25), df = .p3_eval_num(row$nu, 2)),
    cauchy    = list(location = .p3_eval_num(row$x0, 0), scale = .p3_eval_num(row$theta, 1)),
    gammaAB   = list(shape = .p3_eval_num(row$alpha, 1), rate = .p3_eval_num(row$beta, 0.15)),
    gammaK0   = list(shape = .p3_eval_num(row$k, 1), rate = 1 / .p3_eval_num(row$theta, 1)),
    invgamma  = list(shape = .p3_eval_num(row$alpha, 1), scale = .p3_eval_num(row$beta, 0.15)),
    lognormal = list(meanlog = .p3_eval_num(row$mu, 0), sdlog = .p3_eval_num(row$sigma, 1)),
    beta      = list(alpha = .p3_eval_num(row$alpha, 1), beta = .p3_eval_num(row$beta, 1)),
    uniform   = list(a = .p3_eval_num(row$a, 0), b = .p3_eval_num(row$b, 1)),
    spike     = list(location = .p3_eval_num(row$x0, 0)),
    spike0    = list(location = 0),
    list(mean = 0, sd = 1)
  )

  args <- list(distribution = dist_name, parameters = params)
  if (!(dist_name %in% c("spike", "uniform", "mnormal", "mt"))) {
    def_lo <- if (dist_name %in% c("gamma", "invgamma", "lognormal", "beta") || type %in% c("pet", "peese")) 0 else -Inf
    def_hi <- if (identical(dist_name, "beta")) 1 else Inf
    args$truncation <- list(
      lower = .p3_eval_num(row$truncationLower %||% row$truncation_lower, def_lo),
      upper = .p3_eval_num(row$truncationUpper %||% row$truncation_upper, def_hi)
    )
  }
  if (!identical(type, "baseline")) args$prior_weights <- pw
  if (identical(type, "factor")) args$contrast <- as.character(row$contrast %||% "meandif")[1L]

  ctor <- switch(
    type,
    continuous = RoBMA::prior,
    baseline   = RoBMA::prior,
    factor     = RoBMA::prior_factor,
    pet        = RoBMA::prior_PET,
    peese      = RoBMA::prior_PEESE,
    RoBMA::prior
  )
  do.call(ctor, args)
}

.p3_robma_build_priors <- function(opts_plain, analysis_type, alias_map, nominal_flags, formula_obj) {
  priors <- list()
  is_custom <- identical(as.character(opts_plain$prior_distributions_effect_size_and_heterogeneity %||% "default")[1L], "custom")
  is_metareg <- !is.null(formula_obj)
  term_labels <- if (is_metareg) attr(stats::terms(formula_obj), "term.labels") else character(0)

  safe_nom <- character(0)
  if (length(nominal_flags) > 0L) {
    nom_orig <- names(nominal_flags)[isTRUE_vec <- vapply(nominal_flags, isTRUE, logical(1L))]
    safe_nom <- vapply(nom_orig, function(x) alias_map$to_safe[[x]] %||% x, character(1L), USE.NAMES = FALSE)
  }

  build_list <- function(rows, types, null = FALSE) {
    if (length(rows) == 0L) return(NULL)
    tps <- rep_len(types, length(rows))
    objs <- lapply(seq_along(rows), function(i) .p3_robma_prior_object(rows[[i]], type = tps[i], null = null))
    objs <- Filter(Negate(is.null), objs)
    if (length(objs) == 0L) NULL else objs
  }

  find_mod_row <- function(rows, safe_term) {
    target_vars <- strsplit(safe_term, ":", fixed = TRUE)[[1L]]
    for (r in rows) {
      raw_vars <- .p3_parse_prior_term_vars(r$value)
      mapped <- vapply(raw_vars, function(x) alias_map$to_safe[[x]] %||% x, character(1L), USE.NAMES = FALSE)
      if (length(mapped) == length(target_vars) && setequal(mapped, target_vars)) return(r)
    }
    NULL
  }

  term_contrast <- function(safe_term) {
    vars <- strsplit(safe_term, ":", fixed = TRUE)[[1L]]
    facs <- intersect(vars, safe_nom)
    if (length(facs) == 0L) return("meandif")
    cvec <- vapply(facs, function(f) {
      r <- find_mod_row(opts_plain$priors_moderators %||% list(), f)
      as.character(r$contrast %||% "meandif")[1L]
    }, character(1L))
    if ("meandif" %in% cvec) return("meandif")
    if ("orthonormal" %in% cvec) return("orthonormal")
    if ("treatment" %in% cvec) return("treatment")
    "independent"
  }

  build_mod_priors <- function(null = FALSE) {
    rows <- if (null) (opts_plain$priors_moderators_null %||% list()) else (opts_plain$priors_moderators %||% list())
    out <- list()
    for (tl in term_labels) {
      vars <- strsplit(tl, ":", fixed = TRUE)[[1L]]
      is_fac <- any(vars %in% safe_nom)
      r <- find_mod_row(rows, tl)
      if (is.null(r)) {
        r <- if (null) {
          if (is_fac) list(type = "spike0", priorWeight = "1") else list(type = "spike", x0 = "0", priorWeight = "1")
        } else {
          if (is_fac) list(type = "mnormal", sigma = "0.25", priorWeight = "1") else list(type = "normal", mu = "0", sigma = "0.25", priorWeight = "1")
        }
      }
      if (is_fac) r$contrast <- term_contrast(tl)
      out[tl] <- list(.p3_robma_prior_object(r, type = if (is_fac) "factor" else "continuous", null = null))
    }
    out
  }

  if (is_custom) {
    priors["prior_effect"]        <- list(build_list(opts_plain$priors_effect %||% list(), "continuous", FALSE))
    priors["prior_heterogeneity"] <- list(build_list(opts_plain$priors_heterogeneity %||% list(), "continuous", FALSE))
    if (is_metareg) priors[["prior_mods"]] <- build_mod_priors(FALSE)
  } else {
    if (identical(as.character(opts_plain$prior_distributions_effect_size_and_heterogeneity %||% "default")[1L], "medicine")) {
      sf <- as.character(opts_plain$prior_distributions_effect_size_and_heterogeneity_medicine_subfield %||% "general")[1L]
      priors[["prior_informed_field"]]    <- "medicine"
      priors[["prior_informed_subfield"]] <- if (identical(sf, "general")) "Cochrane" else sf
    }
    sc <- suppressWarnings(as.numeric(opts_plain$prior_distributions_scale %||% 1)[1L])
    if (is.finite(sc) && sc > 0 && abs(sc - 1) > 1e-12) priors[["rescale_priors"]] <- sc
  }

  if (!isTRUE(opts_plain$bayesian_model_averaging_effect_size)) {
    priors["prior_effect_null"] <- list(NULL)
  } else if (is_custom) {
    priors["prior_effect_null"] <- list(build_list(opts_plain$priors_effect_null %||% list(), "continuous", TRUE))
  }

  if (!isTRUE(opts_plain$bayesian_model_averaging_heterogeneity)) {
    priors["prior_heterogeneity_null"] <- list(NULL)
  } else if (is_custom) {
    priors["prior_heterogeneity_null"] <- list(build_list(opts_plain$priors_heterogeneity_null %||% list(), "continuous", TRUE))
  }

  if (is_metareg) {
    if (!isTRUE(opts_plain$bayesian_model_averaging_moderations)) {
      null_mods <- stats::setNames(vector("list", length(term_labels)), term_labels)
      priors[["prior_mods_null"]] <- null_mods
    } else if (is_custom) {
      priors[["prior_mods_null"]] <- build_mod_priors(TRUE)
    }
  }

  if (.p3_robma_has_pubbias(opts_plain, analysis_type)) {
    adj <- as.character(opts_plain$publication_bias_adjustment %||% "PSMA")[1L]
    if (identical(adj, "custom")) {
      b_rows <- c(
        opts_plain$priors_bias_selection_models %||% list(),
        opts_plain$priors_bias_pet %||% list(),
        opts_plain$priors_bias_peese %||% list()
      )
      b_types <- c(
        rep("weightfunction", length(opts_plain$priors_bias_selection_models %||% list())),
        rep("pet",            length(opts_plain$priors_bias_pet %||% list())),
        rep("peese",          length(opts_plain$priors_bias_peese %||% list()))
      )
      priors["prior_bias"] <- list(build_list(b_rows, b_types, FALSE))
    } else {
      priors[["model_type"]] <- switch(adj, PSMA = "PSMA", PP = "PP", original = "2w", "PSMA")
    }
    if (!isTRUE(opts_plain$bayesian_model_averaging_publication_bias)) {
      priors["prior_bias_null"] <- list(NULL)
    } else if (identical(adj, "custom")) {
      bn_rows <- c(
        opts_plain$priors_bias_selection_models_null %||% list(),
        opts_plain$priors_bias_pet_null %||% list(),
        opts_plain$priors_bias_peese_null %||% list()
      )
      bn_types <- c(
        rep("weightfunction", length(opts_plain$priors_bias_selection_models_null %||% list())),
        rep("pet",            length(opts_plain$priors_bias_pet_null %||% list())),
        rep("peese",          length(opts_plain$priors_bias_peese_null %||% list()))
      )
      priors["prior_bias_null"] <- list(build_list(bn_rows, bn_types, TRUE))
    }
  }

  if (identical(analysis_type, "BiBMA") && is_custom && length(opts_plain$priors_baseline %||% list()) > 0L) {
    priors[["prior_baserate"]] <- .p3_robma_prior_object(opts_plain$priors_baseline[[1L]], type = "baseline", null = FALSE)
  }

  # Validate non-empty custom components
  is_omitted <- function(nm) (nm %in% names(priors)) && is.null(priors[[nm]])
  if (is_custom) {
    if (is_omitted("prior_effect") && is_omitted("prior_effect_null")) {
      jaspNg::jasp_validation_error("At least one prior distribution for the Effect component has to be specified.")
    }
    if (is_omitted("prior_heterogeneity") && is_omitted("prior_heterogeneity_null")) {
      jaspNg::jasp_validation_error("At least one prior distribution for the Heterogeneity component has to be specified.")
    }
  }
  if (.p3_robma_has_pubbias(opts_plain, analysis_type) && identical(opts_plain$publication_bias_adjustment, "custom")) {
    if (is_omitted("prior_bias") && is_omitted("prior_bias_null")) {
      jaspNg::jasp_validation_error("At least one prior distribution for the Publication Bias component has to be specified.")
    }
  }

  priors
}

.p3_robma_is_centered <- function(opts) {
  if (!.p3_robma_is_metaregression(opts)) return(FALSE)
  if (!identical(as.character(opts$prior_distributions_effect_size_and_heterogeneity %||% "default")[1L], "custom")) return(TRUE)
  mods <- opts$priors_moderators %||% list()
  contrasts <- vapply(mods, function(r) as.character(r$contrast %||% "meandif")[1L], character(1L))
  !any(contrasts %in% c("treatment", "independent"))
}

.p3_robma_component_label <- function(comp, opts) {
  switch(
    tolower(as.character(comp)[1L]),
    effectsize = ,
    effect     = if (.p3_robma_is_metaregression(opts) && .p3_robma_is_centered(opts)) {
      "Adjusted effect"
    } else if (.p3_robma_is_metaregression(opts)) {
      "Effect intercept"
    } else {
      "Pooled effect"
    },
    heterogeneity    = "Heterogeneity",
    bias             = ,
    "publication bias" = "Publication bias",
    baseline         = "Base rate",
    as.character(comp)[1L]
  )
}

.p3_robma_decode_var_name <- function(var_name, alias_map, data = NULL, is_metareg = FALSE) {
  vn <- as.character(var_name)[1L]
  if (vn %in% c("intrcpt", "intercept", "mu")) return(if (is_metareg) "Intercept" else vn)
  if (identical(vn, "tau")) return("\u03c4")
  if (identical(vn, "rho")) return("\u03c1")
  if (grepl("^omega\\[[0-9.]+,[0-9.]+\\]$", vn)) return(vn)
  if (vn %in% c("PET", "PEESE")) return(vn)

  term_part <- sub("\\[.*$", "", vn)
  lvl_part  <- substring(vn, nchar(term_part) + 1L)
  lvl_disp  <- if (nzchar(lvl_part)) sub("^\\[(.*)\\]$", " (\\1)", lvl_part) else ""

  parts <- strsplit(term_part, ":", fixed = TRUE)[[1L]]
  dec_parts <- vapply(parts, function(p) {
    orig <- if (!is.null(alias_map$to_orig[[p]])) alias_map$to_orig[[p]] else p
    ma_display_name(data, orig)
  }, character(1L), USE.NAMES = FALSE)
  paste0(paste(dec_parts, collapse = " \u273b "), lvl_disp)
}

# ── 5. Fit-Only Option Extraction & Cached RoBMA Scope Fit Step ───────────────

p3_robma_fit_only_opts <- function(opts, analysis_type) {
  keys <- c(
    "effect_size", "effect_size_standard_error", "effect_size_measure",
    "successes_group1", "successes_group2", "sample_size_group1", "sample_size_group2",
    "predictors", "study_level_multilevel", "subgroup",
    "effect_size_model_terms",
    "bayesian_model_averaging_effect_size",
    "bayesian_model_averaging_heterogeneity",
    "bayesian_model_averaging_moderations",
    "bayesian_model_averaging_publication_bias",
    "prior_distributions_effect_size_and_heterogeneity",
    "prior_distributions_effect_size_and_heterogeneity_medicine_subfield",
    "prior_distributions_scale",
    "publication_bias_adjustment",
    "model_expected_direction_of_the_effect",
    "priors_effect", "priors_effect_null",
    "priors_heterogeneity", "priors_heterogeneity_null",
    "priors_moderators", "priors_moderators_null",
    "priors_bias_selection_models", "priors_bias_selection_models_null",
    "priors_bias_pet", "priors_bias_pet_null",
    "priors_bias_peese", "priors_bias_peese_null",
    "priors_baseline",
    "advanced_mcmc_adaptation", "advanced_mcmc_burnin", "advanced_mcmc_samples",
    "advanced_mcmc_chains", "advanced_mcmc_thin",
    "autofit", "advanced_autofit_r_hat", "advanced_autofit_r_hat_target",
    "advanced_autofit_ess", "advanced_autofit_ess_target",
    "advanced_autofit_mcmc_error", "advanced_autofit_mcmc_error_target",
    "advanced_autofit_mcmc_error_sd", "advanced_autofit_mcmc_error_sd_target",
    "advanced_autofit_maximum_fitting_time",
    "advanced_autofit_maximum_fitting_time_target",
    "advanced_autofit_maximum_fitting_time_target_unit",
    "advanced_autofit_extend_samples",
    "set_seed", "seed"
  )
  raw <- as.list(opts)
  out <- raw[intersect(keys, names(raw))]
  # Normalize nested list rows into plain lists for deterministic CAS hashing
  list_keys <- c(
    "effect_size_model_terms",
    "priors_effect", "priors_effect_null",
    "priors_heterogeneity", "priors_heterogeneity_null",
    "priors_moderators", "priors_moderators_null",
    "priors_bias_selection_models", "priors_bias_selection_models_null",
    "priors_bias_pet", "priors_bias_pet_null",
    "priors_bias_peese", "priors_bias_peese_null",
    "priors_baseline"
  )
  for (lk in intersect(list_keys, names(out))) {
    if (is.list(out[[lk]])) out[[lk]] <- lapply(out[[lk]], function(el) if (is.list(el)) as.list(el) else el)
  }
  out$analysis_type <- analysis_type
  out
}

.p3_robma_prepare_data <- function(view, opts_plain, analysis_type, sg_col = "", sg_level = NULL, nominal_flags = logical(0)) {
  df_full <- view$to_data_frame(include_row_id = TRUE)
  rids <- as.integer(df_full[["__row_id"]])

  if (nzchar(sg_col) && !is.null(sg_level) && sg_col %in% names(df_full)) {
    keep_sg <- !is.na(df_full[[sg_col]]) & as.character(df_full[[sg_col]]) == as.character(sg_level)
    df_full <- df_full[keep_sg, , drop = FALSE]
    rids <- rids[keep_sg]
  }

  pred_cols <- intersect(as.character(opts_plain$predictors %||% character(0)), names(df_full))
  ml_col <- if (ma_nonempty_str(opts_plain$study_level_multilevel) && opts_plain$study_level_multilevel %in% names(df_full)) {
    opts_plain$study_level_multilevel
  } else {
    NULL
  }

  req_cols <- if (identical(analysis_type, "BiBMA")) {
    c(opts_plain$successes_group1, opts_plain$successes_group2,
      opts_plain$sample_size_group1, opts_plain$sample_size_group2)
  } else {
    c(opts_plain$effect_size, opts_plain$effect_size_standard_error)
  }
  req_cols <- intersect(req_cols, names(df_full))
  use_cols <- unique(c(req_cols, pred_cols, ml_col))

  # Convert numeric & factor types cleanly preserving exact factor level order
  df_work <- df_full[, use_cols, drop = FALSE]
  for (rc in req_cols) df_work[[rc]] <- ma_to_numeric(df_work[[rc]])
  for (pc in pred_cols) {
    if (isTRUE(nominal_flags[[pc]])) {
      lvls <- jaspNg::jasp_factor_levels(df_work[[pc]])
      df_work[[pc]] <- ma_to_factor(df_work[[pc]], levels = lvls)
    } else {
      df_work[[pc]] <- ma_to_numeric(df_work[[pc]])
    }
  }
  if (!is.null(ml_col)) {
    lvls <- jaspNg::jasp_factor_levels(df_work[[ml_col]])
    df_work[[ml_col]] <- ma_to_factor(df_work[[ml_col]], levels = lvls)
  }

  # Listwise omission of NAs across model columns
  cc <- stats::complete.cases(df_work)
  n_omitted <- sum(!cc)
  df_clean <- df_work[cc, , drop = FALSE]
  rids_clean <- rids[cc]
  df_clean <- droplevels(df_clean)

  # Validation checks matching classic PR #506
  if (nrow(df_clean) < 2L) {
    return(list(error = "At least 2 complete studies are required to estimate the model."))
  }
  for (rc in req_cols) {
    if (any(!is.finite(df_clean[[rc]]))) {
      return(list(error = "The input data contains non-finite values."))
    }
  }
  if (identical(analysis_type, "BiBMA")) {
    n1 <- df_clean[[opts_plain$sample_size_group1]]
    n2 <- df_clean[[opts_plain$sample_size_group2]]
    x1 <- df_clean[[opts_plain$successes_group1]]
    x2 <- df_clean[[opts_plain$successes_group2]]
    if (any(n1 <= 0) || any(n2 <= 0)) {
      return(list(error = "There must be at least one observation in each group."))
    }
    if (any(x1 < 0) || any(x2 < 0) || any(x1 > n1) || any(x2 > n2)) {
      return(list(error = "Successes must be between 0 and the group sample size."))
    }
  } else {
    sei <- df_clean[[opts_plain$effect_size_standard_error]]
    if (any(sei <= 0)) {
      return(list(error = "All effect size standard errors must be strictly positive."))
    }
  }

  alias_map <- ma_alias_map(use_cols, prefix = "v")
  df_safe <- ma_rename_to_safe(df_clean, alias_map)

  list(
    error      = NULL,
    df_safe    = df_safe,
    alias_map  = alias_map,
    row_ids    = rids_clean,
    n_omitted  = n_omitted,
    n_studies  = nrow(df_safe)
  )
}

.p3_robma_build_call_args <- function(prep, opts_plain, analysis_type, nominal_flags, only_priors = FALSE) {
  am <- prep$alias_map
  args <- list()
  if (identical(analysis_type, "BiBMA")) {
    args$ai  <- as.name(am$to_safe[[opts_plain$successes_group1]])
    args$n1i <- as.name(am$to_safe[[opts_plain$sample_size_group1]])
    args$ci  <- as.name(am$to_safe[[opts_plain$successes_group2]])
    args$n2i <- as.name(am$to_safe[[opts_plain$sample_size_group2]])
  } else {
    args$yi  <- as.name(am$to_safe[[opts_plain$effect_size]])
    args$sei <- as.name(am$to_safe[[opts_plain$effect_size_standard_error]])
  }

  terms_list <- .p3_extract_terms_list(opts_plain$effect_size_model_terms)
  formula_obj <- .p3_robma_make_formula(terms_list, alias_map = am)
  if (!is.null(formula_obj)) args$mods <- formula_obj

  if (ma_nonempty_str(opts_plain$study_level_multilevel) &&
      !is.null(am$to_safe[[opts_plain$study_level_multilevel]])) {
    args$cluster <- as.name(am$to_safe[[opts_plain$study_level_multilevel]])
  }

  args$data    <- prep$df_safe
  args$measure <- .p3_robma_measure(opts_plain, analysis_type)

  fn_name <- .p3_robma_fit_fn_name(opts_plain, analysis_type)
  if (identical(fn_name, "RoBMA")) {
    args$effect_direction <- as.character(opts_plain$model_expected_direction_of_the_effect %||% "detect")[1L]
  }

  priors <- .p3_robma_build_priors(opts_plain, analysis_type, am, nominal_flags, formula_obj)
  args <- c(args, priors)

  if (isTRUE(only_priors)) {
    args$only_priors <- TRUE
    return(list(fn_name = fn_name, args = args, formula_obj = formula_obj))
  }

  args$chains   <- as.integer(opts_plain$advanced_mcmc_chains %||% 3L)
  args$adapt    <- as.integer(opts_plain$advanced_mcmc_adaptation %||% 2000L)
  args$burnin   <- as.integer(opts_plain$advanced_mcmc_burnin %||% 2000L)
  args$sample   <- as.integer(opts_plain$advanced_mcmc_samples %||% 5000L)
  args$thin     <- as.integer(opts_plain$advanced_mcmc_thin %||% 1L)
  args$autofit  <- isTRUE(opts_plain$autofit)
  args$parallel <- FALSE
  args$silent   <- TRUE

  if (isTRUE(opts_plain$autofit)) {
    args$autofit_control <- RoBMA::set_autofit_control(
      max_Rhat      = if (isTRUE(opts_plain$advanced_autofit_r_hat)) opts_plain$advanced_autofit_r_hat_target else NULL,
      min_ESS       = if (isTRUE(opts_plain$advanced_autofit_ess)) opts_plain$advanced_autofit_ess_target else NULL,
      max_error     = if (isTRUE(opts_plain$advanced_autofit_mcmc_error)) opts_plain$advanced_autofit_mcmc_error_target else NULL,
      max_SD_error  = if (isTRUE(opts_plain$advanced_autofit_mcmc_error_sd)) opts_plain$advanced_autofit_mcmc_error_sd_target else NULL,
      max_time      = if (isTRUE(opts_plain$advanced_autofit_maximum_fitting_time)) {
        list(
          time = opts_plain$advanced_autofit_maximum_fitting_time_target,
          unit = opts_plain$advanced_autofit_maximum_fitting_time_target_unit
        )
      } else {
        NULL
      },
      sample_extend = as.integer(opts_plain$advanced_autofit_extend_samples %||% 5000L)
    )
  }

  if (isTRUE(opts_plain$set_seed)) {
    args$seed <- as.integer(opts_plain$seed %||% 1L)
  }

  list(fn_name = fn_name, args = args, formula_obj = formula_obj)
}

p3_robma_priors_step <- jaspNg::jasp_step(function(view, opts_plain, analysis_type, nominal_flags) {
  prep <- .p3_robma_prepare_data(view, opts_plain, analysis_type, "", NULL, nominal_flags)
  if (!is.null(prep$error)) return(list(error = prep$error))

  res <- tryCatch(
    .p3_with_inprocess_jags({
      spec <- .p3_robma_build_call_args(prep, opts_plain, analysis_type, nominal_flags, only_priors = TRUE)
      fn <- getExportedValue("RoBMA", spec$fn_name)
      obj <- do.call(fn, spec$args)
      list(
        error       = NULL,
        priors      = obj$priors,
        alias_map   = prep$alias_map,
        formula_obj = spec$formula_obj
      )
    }),
    error = function(e) list(error = conditionMessage(e))
  )
  res
}, cache = "auto")

p3_robma_fit_scope_step <- jaspNg::jasp_step(function(view, opts_plain, analysis_type,
                                                      sg_col = "", sg_level = NULL,
                                                      nominal_flags = logical(0)) {
  prep <- .p3_robma_prepare_data(view, opts_plain, analysis_type, sg_col, sg_level, nominal_flags)
  if (!is.null(prep$error)) {
    return(list(
      error    = prep$error,
      subgroup = if (is.null(sg_level)) "Full dataset" else as.character(sg_level)
    ))
  }

  res <- tryCatch(
    .p3_with_inprocess_jags({
      spec <- .p3_robma_build_call_args(prep, opts_plain, analysis_type, nominal_flags, only_priors = FALSE)
      fn <- getExportedValue("RoBMA", spec$fn_name)
      fit <- suppressWarnings(do.call(fn, spec$args))
      list(
        error       = NULL,
        fit         = fit,
        df_safe     = prep$df_safe,
        alias_map   = prep$alias_map,
        row_ids     = prep$row_ids,
        n_omitted   = prep$n_omitted,
        n_studies   = prep$n_studies,
        subgroup    = if (is.null(sg_level)) "Full dataset" else as.character(sg_level),
        formula_obj = spec$formula_obj
      )
    }),
    error = function(e) {
      list(
        error    = conditionMessage(e),
        subgroup = if (is.null(sg_level)) "Full dataset" else as.character(sg_level)
      )
    }
  )
  res
}, cache = "auto")

# ── 6. Summary Extraction Helpers (Post-Fit, 100% CAS Warm-Hit Safe!) ─────────

.p3_robma_probs <- function(opts) {
  lv <- ma_ci_level(opts$confidence_intervals_level %||% 0.95)
  0.5 + c(-1, 1) * lv / 2
}

.p3_robma_bf_title <- function(opts) {
  switch(
    as.character(opts$bayes_factor_type %||% "BF10")[1L],
    BF10    = "Inclusion BF",
    BF01    = "Exclusion BF",
    LogBF10 = "log(Inclusion BF)",
    "Inclusion BF"
  )
}

.p3_robma_bf_bound <- function(bf_vec) {
  b <- attr(bf_vec, "bound_operator")
  if (is.null(b)) return(rep("", length(bf_vec)))
  ifelse(is.na(b), "", as.character(b))
}

.p3_robma_has_large_bf <- function(bf_vec, opts) {
  bft <- as.character(opts$bayes_factor_type %||% "BF10")[1L]
  vals <- as.numeric(bf_vec)
  lbf <- switch(bft, BF10 = suppressWarnings(log(vals)), BF01 = suppressWarnings(-log(vals)), LogBF10 = vals, suppressWarnings(log(vals)))
  any(is.finite(lbf) & abs(lbf) > log(100))
}

.p3_robma_summarize_draws <- function(draws, probs) {
  d <- as.numeric(draws)
  d <- d[is.finite(d)]
  if (length(d) == 0L) return(c(mean = NA_real_, median = NA_real_, l_ci = NA_real_, u_ci = NA_real_))
  c(
    mean   = mean(d),
    median = stats::median(d),
    l_ci   = unname(stats::quantile(d, probs[1L], names = FALSE)),
    u_ci   = unname(stats::quantile(d, probs[2L], names = FALSE))
  )
}

.p3_robma_compute_pooled <- function(fit, opts, conditional = FALSE) {
  probs <- .p3_robma_probs(opts)
  est <- tryCatch({
    pe <- RoBMA::pooled_effect(fit, probs = probs, conditional = conditional)
    s <- summary(pe)
    list(
      par    = "Pooled effect",
      mean   = as.numeric(s[1L, "Mean"]),
      median = as.numeric(s[1L, "Median"]),
      l_ci   = as.numeric(s[1L, 3L]),
      u_ci   = as.numeric(s[1L, 4L]),
      l_pi   = as.numeric(s[1L, 5L]),
      u_pi   = as.numeric(s[1L, 6L]),
      from_samples = FALSE
    )
  }, error = function(e) NULL)

  if (is.null(est)) {
    est <- tryCatch({
      ma_with_seed(TRUE, if (isTRUE(opts$set_seed)) as.integer(opts$seed %||% 1L) else 1L, {
        loc_draws  <- .p3_robma_predict(fit, newdata = TRUE, type = "terms",    bias_adjusted = TRUE, conditional = conditional, quiet = TRUE)
        pred_draws <- .p3_robma_predict(fit, newdata = TRUE, type = "estimate", bias_adjusted = TRUE, conditional = conditional, quiet = TRUE)
        ls <- .p3_robma_summarize_draws(as.vector(loc_draws), probs)
        ps <- .p3_robma_summarize_draws(as.vector(pred_draws), probs)
        list(
          par = "Pooled effect",
          mean = ls[["mean"]], median = ls[["median"]],
          l_ci = ls[["l_ci"]], u_ci = ls[["u_ci"]],
          l_pi = ps[["l_ci"]], u_pi = ps[["u_ci"]],
          from_samples = TRUE
        )
      })
    }, error = function(e) list(error = conditionMessage(e)))
  }

  if (!is.null(est$error)) return(est)
  tf <- as.character(opts$transform_effect_size %||% "none")[1L]
  if (!identical(tf, "none")) {
    for (k in c("mean", "median", "l_ci", "u_ci", "l_pi", "u_pi")) {
      est[[k]] <- ma_apply_transform(est[[k]], tf)
    }
  }
  est
}

.p3_robma_compute_intercept <- function(fit, opts, conditional = FALSE) {
  probs <- .p3_robma_probs(opts)
  s <- tryCatch(
    .p3_robma_summary(
      fit,
      probs = c(probs[1L], 0.5, probs[2L]),
      standardized_coefficients = TRUE,
      conditional = conditional
    )[[if (conditional) "estimates_mods_conditional" else "estimates_mods"]],
    error = function(e) NULL
  )
  if (is.null(s) || !("intercept" %in% rownames(s)) || !is.finite(s["intercept", "Mean"])) {
    return(list(error = "No posterior samples remain after conditioning."))
  }
  est <- list(
    par    = .p3_robma_component_label("effect", opts),
    mean   = as.numeric(s["intercept", "Mean"]),
    median = as.numeric(s["intercept", 4L]),
    l_ci   = as.numeric(s["intercept", 3L]),
    u_ci   = as.numeric(s["intercept", 5L]),
    l_pi   = NA_real_,
    u_pi   = NA_real_
  )
  tf <- as.character(opts$transform_effect_size %||% "none")[1L]
  if (!identical(tf, "none")) {
    for (k in c("mean", "median", "l_ci", "u_ci")) {
      est[[k]] <- ma_apply_transform(est[[k]], tf)
    }
  }
  est
}

.p3_robma_compute_heterogeneity <- function(fit, opts, conditional = FALSE) {
  probs <- .p3_robma_probs(opts)
  if (!conditional) {
    sh <- tryCatch(RoBMA::summary_heterogeneity(fit, probs = probs)$estimates, error = function(e) NULL)
    if (is.null(sh) || nrow(sh) == 0L) return(NULL)
    return(data.frame(
      mean   = as.numeric(sh[["Mean"]]),
      median = as.numeric(sh[["Median"]]),
      l_ci   = as.numeric(sh[[3L]]),
      u_ci   = as.numeric(sh[[4L]]),
      row.names = rownames(sh)
    ))
  }
  tau_draws <- tryCatch(as.vector(RoBMA::pooled_heterogeneity(fit, conditional = TRUE)), error = function(e) numeric(0))
  if (length(tau_draws) == 0L) return(NULL)
  s_tau  <- .p3_robma_summarize_draws(tau_draws, probs)
  s_tau2 <- .p3_robma_summarize_draws(tau_draws^2, probs)
  df <- data.frame(
    mean   = c(s_tau[["mean"]],   s_tau2[["mean"]]),
    median = c(s_tau[["median"]], s_tau2[["median"]]),
    l_ci   = c(s_tau[["l_ci"]],   s_tau2[["l_ci"]]),
    u_ci   = c(s_tau[["u_ci"]],   s_tau2[["u_ci"]]),
    row.names = c("tau", "tau2")
  )
  if (ma_nonempty_str(opts$study_level_multilevel)) {
    sc <- tryCatch(
      .p3_robma_summary(fit, probs = c(probs[1L], 0.5, probs[2L]), conditional = TRUE)$estimates_conditional,
      error = function(e) NULL
    )
    if (!is.null(sc) && "rho" %in% rownames(sc)) {
      df["rho", ] <- c(as.numeric(sc["rho", "Mean"]), as.numeric(sc["rho", 4L]), as.numeric(sc["rho", 3L]), as.numeric(sc["rho", 5L]))
    }
  }
  df
}

# ── 7. Native Vega-Lite v6 Plot Builders for RoBMA 5.0.0 ──────────────────────

.p3_eval_prior_mixture_density <- function(prior_list, x_grid) {
  if (is.null(prior_list) || length(prior_list) == 0L) return(NULL)
  pw <- attr(prior_list, "prior_weights")
  if (is.null(pw) || length(pw) != length(prior_list)) pw <- rep(1, length(prior_list))
  pw <- as.numeric(pw)
  pw <- pw / sum(pw)
  dens <- numeric(length(x_grid))
  has_cont <- FALSE
  for (i in seq_along(prior_list)) {
    p <- prior_list[[i]]
    if (is.null(p) || BayesTools::is.prior.point(p) || BayesTools::is.prior.none(p)) next
    d_i <- tryCatch(as.numeric(BayesTools::pdf(p, x_grid)), error = function(e) rep(NA_real_, length(x_grid)))
    if (length(d_i) == length(x_grid) && any(is.finite(d_i))) {
      d_i[!is.finite(d_i)] <- 0
      dens <- dens + pw[i] * d_i
      has_cont <- TRUE
    }
  }
  if (!has_cont) NULL else dens
}

.p3_kde_on_grid <- function(draws, x_grid) {
  d <- as.numeric(draws)
  d <- d[is.finite(d)]
  if (length(d) < 2L || stats::sd(d) <= 1e-12) {
    # Point-mass or near-degenerate posterior: sharp Gaussian bump for visual clarity
    m <- if (length(d) > 0L) mean(d) else 0
    s <- max(diff(range(x_grid)) * 0.015, 1e-4)
    return(stats::dnorm(x_grid, mean = m, sd = s))
  }
  kde <- tryCatch(
    stats::density(d, from = min(x_grid), to = max(x_grid), n = length(x_grid)),
    error = function(e) NULL
  )
  if (is.null(kde)) return(rep(0, length(x_grid)))
  stats::approx(kde$x, kde$y, xout = x_grid, rule = 2)$y
}

.p3_plot_single_posterior <- function(x, posterior_density,
                                      point_est = NULL, ci_lb = NULL, ci_ub = NULL,
                                      x_label = "Parameter", title = NULL) {
  df <- data.frame(x = as.numeric(x), density = as.numeric(posterior_density), stringsAsFactors = FALSE)
  df <- df[is.finite(df$x) & is.finite(df$density), , drop = FALSE]
  if (nrow(df) == 0L) df <- data.frame(x = c(-1, 1), density = c(0, 0))

  x_enc <- jaspGraphsNg::vl_q("x", title = x_label, scale = jaspGraphsNg::vl_scale(zero = FALSE))
  y_enc <- jaspGraphsNg::vl_q("density", title = "Density", scale = jaspGraphsNg::vl_scale(zero = TRUE))

  layers <- list(
    jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_area(opacity = 0.16, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc),
    jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, order = jaspGraphsNg::vl_q("x"))
  )

  if (ma_is_finite_scalar(point_est) && ma_is_finite_scalar(ci_lb) && ma_is_finite_scalar(ci_ub)) {
    y_bar <- max(df$density, na.rm = TRUE) * 1.06
    ci_df <- data.frame(est = point_est, lo = ci_lb, hi = ci_ub, y = y_bar)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ci_df) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 2.2, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x  = jaspGraphsNg::vl_q("lo", title = x_label, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
        x2 = jaspGraphsNg::vl_field("hi"),
        y  = jaspGraphsNg::vl_q("y", title = "Density", scale = jaspGraphsNg::vl_scale(zero = TRUE))
      )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ci_df) |>
      jaspGraphsNg::vl_mark_circle(size = 75, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("est", title = x_label, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
        y = jaspGraphsNg::vl_q("y", title = "Density", scale = jaspGraphsNg::vl_scale(zero = TRUE))
      )
  }

  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = 480L, height = 340L, title = title)
}

.p3_plot_robma_prior_posterior <- function(fit, param_key, x_label,
                                           conditional = FALSE,
                                           include_prior = TRUE,
                                           probs = c(0.025, 0.975),
                                           title = NULL) {
  mp <- tryCatch(
    BayesTools::as_mixed_posteriors(model = fit$fit, parameters = param_key),
    error = function(e) NULL
  )
  if (is.null(mp) || !(param_key %in% names(mp))) return(NULL)
  raw_post <- mp[[param_key]]
  draws <- as.numeric(raw_post)
  draws <- draws[is.finite(draws)]
  if (length(draws) == 0L) return(NULL)

  if (isTRUE(conditional)) {
    nz <- draws[abs(draws) > 1e-12]
    if (length(nz) >= 2L) draws <- nz
  }

  r <- range(draws, na.rm = TRUE)
  span <- diff(r)
  if (!is.finite(span) || span <= 1e-8) span <- max(0.5, abs(r[1L]) * 0.4 + 0.5)
  x_lo <- r[1L] - 0.15 * span
  x_hi <- r[2L] + 0.15 * span
  if (identical(param_key, "tau")) x_lo <- max(0, x_lo)
  x_grid <- seq(x_lo, x_hi, length.out = 200L)

  # Separate spike at 0 from continuous mass for averaged distributions
  spike_prop <- if (!isTRUE(conditional)) mean(abs(draws) <= 1e-12) else 0
  cont_draws <- if (spike_prop > 0 && spike_prop < 1) draws[abs(draws) > 1e-12] else draws
  post_dens <- (1 - if (spike_prop < 1) spike_prop else 0) * .p3_kde_on_grid(cont_draws, x_grid)

  prior_dens <- NULL
  if (isTRUE(include_prior)) {
    pl <- attr(raw_post, "prior_list")
    if (!is.null(pl)) {
      if (isTRUE(conditional)) {
        # Re-normalize over non-point priors
        keep_idx <- which(!vapply(pl, function(p) BayesTools::is.prior.point(p) || BayesTools::is.prior.none(p), logical(1L)))
        if (length(keep_idx) > 0L) {
          pl_c <- pl[keep_idx]
          pw <- attr(pl, "prior_weights")
          if (!is.null(pw) && length(pw) == length(pl)) attr(pl_c, "prior_weights") <- pw[keep_idx]
          prior_dens <- .p3_eval_prior_mixture_density(pl_c, x_grid)
        }
      } else {
        prior_dens <- .p3_eval_prior_mixture_density(pl, x_grid)
      }
    }
  }

  if (is.null(prior_dens)) {
    return(.p3_plot_single_posterior(
      x                 = x_grid,
      posterior_density = post_dens,
      point_est         = mean(draws),
      ci_lb             = unname(stats::quantile(draws, probs[1L], names = FALSE)),
      ci_ub             = unname(stats::quantile(draws, probs[2L], names = FALSE)),
      x_label           = x_label,
      title             = title
    ))
  }

  ma_plot_prior_posterior(
    x                 = x_grid,
    prior_density     = prior_dens,
    posterior_density = post_dens,
    point_est         = mean(draws),
    ci_lb             = unname(stats::quantile(draws, probs[1L], names = FALSE)),
    ci_ub             = unname(stats::quantile(draws, probs[2L], names = FALSE)),
    x_label           = x_label,
    title             = title
  )
}

.p3_plot_robma_pet_peese <- function(fit, include_prior = TRUE, probs = c(0.025, 0.975), title = "PET-PEESE") {
  arr <- tryCatch(RoBMA::as_draws_array(fit), error = function(e) NULL)
  if (is.null(arr)) return(NULL)
  vnames <- dimnames(arr)[[3L]]
  mu_col <- intersect(c("mu", "mu_intercept"), vnames)
  if (length(mu_col) == 0L) return(NULL)
  mu_d <- as.numeric(arr[, , mu_col[1L]])
  pet_d   <- if ("PET" %in% vnames) as.numeric(arr[, , "PET"]) else rep(0, length(mu_d))
  peese_d <- if ("PEESE" %in% vnames) as.numeric(arr[, , "PEESE"]) else rep(0, length(mu_d))

  # Respect effect direction sign
  edir <- as.character(attr(fit$data, "effect_direction") %||% "positive")[1L]
  sgn <- if (identical(edir, "negative")) -1 else 1

  yi  <- as.numeric(fit$data$outcome$y %||% fit$data$yi %||% numeric(0))
  sei <- as.numeric(fit$data$outcome$se %||% fit$data$sei %||% numeric(0))
  ok  <- is.finite(yi) & is.finite(sei) & sei > 0
  yi <- yi[ok]; sei <- sei[ok]
  max_se <- if (length(sei) > 0L) max(sei) * 1.05 else 0.5
  se_grid <- seq(0, max_se, length.out = 80L)

  pred_mat <- outer(mu_d, rep(1, length(se_grid))) +
    sgn * outer(pet_d, se_grid) +
    sgn * outer(peese_d, se_grid^2)

  reg_df <- data.frame(
    x      = se_grid,
    y      = colMeans(pred_mat, na.rm = TRUE),
    lower  = apply(pred_mat, 2L, stats::quantile, probs = probs[1L], na.rm = TRUE, names = FALSE),
    upper  = apply(pred_mat, 2L, stats::quantile, probs = probs[2L], na.rm = TRUE, names = FALSE),
    series = "Posterior",
    stringsAsFactors = FALSE
  )

  x_enc <- jaspGraphsNg::vl_q("x", title = "Standard Error", scale = jaspGraphsNg::vl_scale(zero = TRUE))
  y_enc <- jaspGraphsNg::vl_q("y", title = "Effect Size", scale = jaspGraphsNg::vl_scale(zero = FALSE))

  has_multi <- isTRUE(include_prior)
  col_enc <- if (has_multi) {
    jaspGraphsNg::vl_n(
      "series",
      title  = "Curve",
      scale  = .ma_color_scale(c("Prior", "Posterior"), "colorblind"),
      legend = jaspGraphsNg::vl_legend(title = "Curve", orient = "top")
    )
  } else {
    NULL
  }

  area_l <- jaspGraphsNg::vl_chart(reg_df) |>
    jaspGraphsNg::vl_mark_area(opacity = 0.22, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x  = x_enc,
      y  = jaspGraphsNg::vl_q("lower", title = "Effect Size", scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      y2 = jaspGraphsNg::vl_field("upper")
    )
  if (has_multi) area_l <- jaspGraphsNg::vl_encode(area_l, color = col_enc)
  layers <- list(area_l)

  line_df <- reg_df[, c("x", "y", "series")]
  if (has_multi) {
    prior_df <- data.frame(x = se_grid, y = rep(0, length(se_grid)), series = "Prior", stringsAsFactors = FALSE)
    line_df <- rbind(prior_df, line_df)
  }

  line_l <- jaspGraphsNg::vl_chart(line_df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, order = jaspGraphsNg::vl_q("x"))
  if (has_multi) line_l <- jaspGraphsNg::vl_encode(line_l, color = col_enc)
  layers[[length(layers) + 1L]] <- line_l

  if (length(yi) > 0L) {
    obs_df <- data.frame(x = sei, y = yi)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(obs_df) |>
      jaspGraphsNg::vl_mark_circle(size = 55, opacity = 0.72, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = x_enc, y = y_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("x:Q", title = "Standard Error", format = ".3f"),
          jaspGraphsNg::vl_tooltip("y:Q", title = "Effect Size", format = ".3f")
        )
      )
  }

  spec <- jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = 480L, height = 340L, title = title)
  if (has_multi) {
    spec <- spec |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  spec
}

.p3_plot_mcmc_trace <- function(chain_mat, param_label, title = NULL) {
  # chain_mat: matrix [n_iter x n_chains]
  m <- as.matrix(chain_mat)
  nc <- ncol(m)
  ni <- nrow(m)
  if (ni == 0L || nc == 0L) return(NULL)
  chains_list <- lapply(seq_len(nc), function(j) as.numeric(m[, j]))
  names(chains_list) <- paste("Chain", seq_len(nc))
  spec <- jaspGraphsNg::jg_trace_plot(
    chains          = chains_list,
    parameter_label = param_label,
    x_label         = "Iteration",
    width           = 460L,
    height          = 280L
  )
  if (!is.null(title) && nzchar(title)) spec <- jaspGraphsNg::vl_properties(spec, title = title)
  spec
}

.p3_plot_mcmc_acf <- function(chain_mat, param_label, max_lag = 25L, title = NULL) {
  m <- as.matrix(chain_mat)
  nc <- ncol(m)
  ni <- nrow(m)
  if (ni < 4L || nc == 0L) return(NULL)
  lag_max <- min(as.integer(max_lag), ni - 2L)
  if (lag_max < 1L) return(NULL)

  rows <- list()
  for (j in seq_len(nc)) {
    v <- as.numeric(m[, j])
    if (stats::sd(v, na.rm = TRUE) <= 1e-12) {
      ac <- c(1, rep(0, lag_max))
    } else {
      ac <- as.numeric(stats::acf(v, lag.max = lag_max, plot = FALSE, na.action = stats::na.pass)$acf)
      ac[!is.finite(ac)] <- 0
    }
    rows[[j]] <- data.frame(
      lag   = seq.int(0L, length(ac) - 1L),
      acf   = ac,
      chain = paste("Chain", j),
      stringsAsFactors = FALSE
    )
  }
  df <- do.call(rbind, rows)
  x_enc <- jaspGraphsNg::vl_q("lag", title = "Lag")
  y_enc <- jaspGraphsNg::vl_q("acf", title = paste0("Autocorrelation (", param_label, ")"),
                             scale = jaspGraphsNg::vl_scale(domain = I(c(-1, 1))))

  l_line <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 1.8, clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, order = jaspGraphsNg::vl_q("lag"))
  l_pt <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_circle(size = 30, clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = x_enc, y = y_enc)

  if (nc >= 2L) {
    ch_lvls <- paste("Chain", seq_len(nc))
    col_enc <- jaspGraphsNg::vl_n(
      "chain",
      title  = "Chain",
      scale  = .ma_color_scale(ch_lvls, "colorblind"),
      legend = jaspGraphsNg::vl_legend(title = "Chain", orient = "top")
    )
    l_line <- jaspGraphsNg::vl_encode(l_line, color = col_enc)
    l_pt   <- jaspGraphsNg::vl_encode(l_pt, color = col_enc)
  }

  spec <- jaspGraphsNg::vl_layer(list(
    jaspGraphsNg::vl_chart(data.frame(y0 = 0)) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), opacity = 0.5, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y0", title = paste0("Autocorrelation (", param_label, ")"),
                                                     scale = jaspGraphsNg::vl_scale(domain = I(c(-1, 1))))),
    l_line, l_pt
  )) |>
    jaspGraphsNg::vl_properties(width = 460L, height = 280L, title = title)
  if (nc >= 2L) {
    spec <- spec |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  spec
}

.p3_plot_mcmc_density <- function(chain_mat, param_label, title = NULL) {
  m <- as.matrix(chain_mat)
  nc <- ncol(m)
  ni <- nrow(m)
  if (ni < 2L || nc == 0L) return(NULL)
  all_v <- as.numeric(m)
  all_v <- all_v[is.finite(all_v)]
  if (length(all_v) < 2L) return(NULL)
  r <- range(all_v)
  span <- diff(r)
  if (!is.finite(span) || span <= 1e-8) span <- 1
  xg <- seq(r[1L] - 0.1 * span, r[2L] + 0.1 * span, length.out = 160L)

  rows <- lapply(seq_len(nc), function(j) {
    data.frame(
      x       = xg,
      density = .p3_kde_on_grid(m[, j], xg),
      chain   = paste("Chain", j),
      stringsAsFactors = FALSE
    )
  })
  df <- do.call(rbind, rows)
  sp <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 1.8, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_q("x", title = param_label, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      y     = jaspGraphsNg::vl_q("density", title = "Density", scale = jaspGraphsNg::vl_scale(zero = TRUE)),
      order = jaspGraphsNg::vl_q("x")
    ) |>
    jaspGraphsNg::vl_properties(width = 460L, height = 280L, title = title)
  if (nc >= 2L) {
    ch_lvls <- paste("Chain", seq_len(nc))
    col_enc <- jaspGraphsNg::vl_n(
      "chain",
      title  = "Chain",
      scale  = .ma_color_scale(ch_lvls, "colorblind"),
      legend = jaspGraphsNg::vl_legend(title = "Chain", orient = "top")
    )
    sp <- jaspGraphsNg::vl_encode(sp, color = col_enc)
  }
  sp
}

# ── 8. Shared RoBMA 5.0.0 Report Emitter (NoBMA / BiBMA / RoBMA) ─────────────

.p3_robma_make_r_code <- function(data, opts, analysis_type) {
  fn_name <- .p3_robma_fit_fn_name(opts, analysis_type)
  parts <- character(0)
  if (identical(analysis_type, "BiBMA")) {
    parts <- c(
      sprintf('ai = "%s"',  ma_display_name(data, opts$successes_group1)),
      sprintf('n1i = "%s"', ma_display_name(data, opts$sample_size_group1)),
      sprintf('ci = "%s"',  ma_display_name(data, opts$successes_group2)),
      sprintf('n2i = "%s"', ma_display_name(data, opts$sample_size_group2))
    )
  } else {
    parts <- c(
      sprintf('yi = "%s"',  ma_display_name(data, opts$effect_size)),
      sprintf('sei = "%s"', ma_display_name(data, opts$effect_size_standard_error))
    )
  }
  terms_list <- .p3_extract_terms_list(opts$effect_size_model_terms)
  if (length(terms_list) > 0L) {
    t_str <- vapply(terms_list, function(tv) {
      paste(vapply(tv, function(v) ma_bt(ma_display_name(data, v)), character(1L)), collapse = ":")
    }, character(1L))
    parts <- c(parts, sprintf("mods = ~ %s", paste(t_str, collapse = " + ")))
  }
  if (ma_nonempty_str(opts$study_level_multilevel)) {
    parts <- c(parts, sprintf('cluster = "%s"', ma_display_name(data, opts$study_level_multilevel)))
  }
  parts <- c(
    parts,
    "data = dataset",
    sprintf('measure = "%s"', .p3_robma_measure(opts, analysis_type))
  )
  if (identical(fn_name, "RoBMA")) {
    parts <- c(parts, sprintf('effect_direction = "%s"', opts$model_expected_direction_of_the_effect %||% "detect"))
    adj <- as.character(opts$publication_bias_adjustment %||% "PSMA")[1L]
    if (!identical(adj, "custom")) {
      mt <- switch(adj, PSMA = "PSMA", PP = "PP", original = "2w", "PSMA")
      parts <- c(parts, sprintf('model_type = "%s"', mt))
    }
  }
  parts <- c(
    parts,
    sprintf("chains = %dL", as.integer(opts$advanced_mcmc_chains %||% 3L)),
    sprintf("adapt = %dL",  as.integer(opts$advanced_mcmc_adaptation %||% 2000L)),
    sprintf("burnin = %dL", as.integer(opts$advanced_mcmc_burnin %||% 2000L)),
    sprintf("sample = %dL", as.integer(opts$advanced_mcmc_samples %||% 5000L)),
    sprintf("thin = %dL",   as.integer(opts$advanced_mcmc_thin %||% 1L)),
    sprintf("autofit = %s", if (isTRUE(opts$autofit)) "TRUE" else "FALSE"),
    "parallel = FALSE"
  )
  if (isTRUE(opts$set_seed)) parts <- c(parts, sprintf("seed = %dL", as.integer(opts$seed %||% 1L)))
  paste0("library(RoBMA)\n\nfit <- RoBMA::", fn_name, "(\n  ", paste(parts, collapse = ",\n  "), "\n)")
}

p3_run_robma_analysis <- function(data, opts, analysis_type = c("NoBMA", "BiBMA", "RoBMA")) {
  analysis_type <- match.arg(analysis_type)
  report <- jaspNg::jasp_report()

  # Readiness check
  ready <- if (identical(analysis_type, "BiBMA")) {
    ma_nonempty_str(opts$successes_group1) && ma_nonempty_str(opts$successes_group2) &&
      ma_nonempty_str(opts$sample_size_group1) && ma_nonempty_str(opts$sample_size_group2)
  } else {
    ma_nonempty_str(opts$effect_size) && ma_nonempty_str(opts$effect_size_standard_error)
  }
  if (!ready) return(report)

  terms_list <- .p3_extract_terms_list(opts$effect_size_model_terms)
  .p3_robma_check_hierarchy(terms_list, data = data)

  pred_cols <- intersect(as.character(opts$predictors %||% character(0)), data$columns)
  has_sg <- ma_nonempty_str(opts$subgroup) && opts$subgroup %in% data$columns
  ml_col <- if (ma_nonempty_str(opts$study_level_multilevel) && opts$study_level_multilevel %in% data$columns) {
    opts$study_level_multilevel
  } else {
    NULL
  }
  req_cols <- if (identical(analysis_type, "BiBMA")) {
    c(opts$successes_group1, opts$successes_group2, opts$sample_size_group1, opts$sample_size_group2)
  } else {
    c(opts$effect_size, opts$effect_size_standard_error)
  }
  model_cols <- intersect(unique(c(req_cols, pred_cols, ml_col, if (has_sg) opts$subgroup)), data$columns)
  model_view <- data$select(model_cols)
  df_meta <- model_view$to_data_frame(include_row_id = TRUE)
  nominal_flags <- if (length(pred_cols) > 0L) {
    stats::setNames(
      vapply(pred_cols, function(p) ma_is_nominal_col(df_meta, p, opts, "predictors"), logical(1L)),
      pred_cols
    )
  } else {
    logical(0)
  }

  fit_opts <- p3_robma_fit_only_opts(opts, analysis_type)
  is_metareg <- length(terms_list) > 0L

  # 1. Optional Model Specification tables (fast `only_priors = TRUE`)
  if (isTRUE(opts$show_model_specification)) {
    pr_res <- p3_robma_priors_step(model_view, fit_opts, analysis_type, nominal_flags)
    spec_sec <- jaspNg::jasp_report()
    if (!is.null(pr_res$error)) {
      spec_sec$callout("spec_error", pr_res$error, level = "error", title = "Model Specification Error")
    } else {
      pr <- pr_res$priors
      comps <- list(
        effect        = if (is_metareg) pr$mods$intercept else pr$outcome$mu,
        heterogeneity = pr$outcome$tau,
        bias          = pr$outcome$bias
      )
      comps <- Filter(Negate(is.null), comps)
      comp_df <- do.call(rbind, lapply(names(comps), function(cn) {
        p <- comps[[cn]]
        alt <- attr(p, "components") == "alternative"
        pw  <- attr(p, "prior_weights") %||% rep(1, length(p))
        data.frame(
          component  = .p3_robma_component_label(cn, opts),
          models     = sprintf("%d/%d", sum(alt), length(p)),
          prior_prob = sum(pw[alt]) / sum(pw),
          stringsAsFactors = FALSE
        )
      }))
      spec_sec$table(
        id      = "model_components",
        title   = "Model Components",
        columns = list(
          jaspNg::jasp_col("component",  "",       "string"),
          jaspNg::jasp_col("models",     "Models", "string"),
          jaspNg::jasp_col("prior_prob", "P(M)",   "number")
        ),
        rows = ma_df_to_rows(comp_df, c("component", "models", "prior_prob"))
      )

      for (is_null in c(FALSE, TRUE)) {
        cp <- lapply(comps, function(p) {
          sel <- (attr(p, "components") == "alternative") != is_null
          vapply(p[sel], .p3_bt_print_prior, character(1L), short_name = isTRUE(opts$shorten_prior_name), USE.NAMES = FALSE)
        })
        if (!is_null && !is.null(pr$outcome$pi)) {
          cp$baseline <- .p3_bt_print_prior(pr$outcome$pi, short_name = isTRUE(opts$shorten_prior_name))
        }
        cp <- cp[lengths(cp) > 0L]
        if (length(cp) > 0L) {
          max_len <- max(lengths(cp))
          cp_df <- as.data.frame(lapply(cp, function(v) c(v, rep("", max_len - length(v)))), stringsAsFactors = FALSE)
          t_cols <- lapply(names(cp_df), function(cn) jaspNg::jasp_col(cn, .p3_robma_component_label(cn, opts), "string"))
          spec_sec$table(
            id      = if (is_null) "priors_null" else "priors_alt",
            title   = if (is_null) "Prior Distributions (Null)" else "Prior Distributions (Alternative)",
            columns = t_cols,
            rows    = ma_df_to_rows(cp_df, names(cp_df))
          )
        }
      }

      if (is_metareg) {
        mod_pr <- pr$mods[names(pr$mods) != "intercept"]
        if (length(mod_pr) > 0L) {
          mod_df <- do.call(rbind, lapply(names(mod_pr), function(tn) {
            p <- mod_pr[[tn]]
            alt <- attr(p, "components") == "alternative"
            data.frame(
              term        = .p3_robma_decode_var_name(tn, pr_res$alias_map, data, TRUE),
              alternative = paste(vapply(p[alt],  .p3_bt_print_prior, character(1L), short_name = isTRUE(opts$shorten_prior_name)), collapse = ", "),
              null        = paste(vapply(p[!alt], .p3_bt_print_prior, character(1L), short_name = isTRUE(opts$shorten_prior_name)), collapse = ", "),
              stringsAsFactors = FALSE
            )
          }))
          spec_sec$table(
            id      = "priors_moderators",
            title   = "Prior Distributions Moderators",
            columns = list(
              jaspNg::jasp_col("term",        "",            "string"),
              jaspNg::jasp_col("alternative", "Alternative", "string"),
              jaspNg::jasp_col("null",        "Null",        "string")
            ),
            rows = ma_df_to_rows(mod_df, c("term", "alternative", "null"))
          )
        }
      }
    }
    .p3_flush_section(report, "model_specification", "Model Specification", spec_sec)
  }

  # 2. Fit scopes (loop OUTSIDE cached step!)
  scope_fits <- list()
  if (!has_sg || isTRUE(opts$include_full_dataset_in_subgroup_analysis)) {
    scope_fits[["__full"]] <- p3_robma_fit_scope_step(
      model_view, fit_opts, analysis_type, "", NULL, nominal_flags
    )
  }
  if (has_sg) {
    sg_lvls <- jaspNg::jasp_factor_levels(df_meta[[opts$subgroup]])
    for (lv in sg_lvls) {
      scope_fits[[paste0("sg_", lv)]] <- p3_robma_fit_scope_step(
        model_view, fit_opts, analysis_type, opts$subgroup, lv, nominal_flags
      )
    }
  }

  # Abort cleanly if single scope failed
  if (length(scope_fits) == 1L && !is.null(scope_fits[[1L]]$error)) {
    report$callout("fit_error", scope_fits[[1L]]$error, level = "error", title = "Model Estimation Error")
    return(report)
  }

  valid_fits <- Filter(function(x) is.null(x$error) && !is.null(x$fit), scope_fits)
  failed_fits <- Filter(function(x) !is.null(x$error), scope_fits)
  if (length(valid_fits) == 0L) {
    report$callout("fit_error", paste(vapply(failed_fits, function(x) x$error, character(1L)), collapse = "; "),
                   level = "error", title = "Model Estimation Error")
    return(report)
  }

  bft <- as.character(opts$bayes_factor_type %||% "BF10")[1L]
  probs <- .p3_robma_probs(opts)
  ci_lvl <- ma_ci_level(opts$confidence_intervals_level %||% 0.95)
  pct <- round(100 * ci_lvl, 1)
  pct_str <- if (abs(pct - round(pct)) < 1e-6) sprintf("%d%%", as.integer(round(pct))) else sprintf("%.1f%%", pct)
  bf_title <- .p3_robma_bf_title(opts)

  # 3. Model Summary Section: Meta-Analytic Tests + Meta-Analytic Estimates (+ Conditional)
  sum_sec <- jaspNg::jasp_report()

  # 3a. Meta-Analytic Tests
  test_rows <- list()
  test_notes <- character(0)
  for (sf in scope_fits) {
    if (!is.null(sf$error)) {
      test_notes <- c(test_notes, sprintf("The model for subgroup '%s' failed: %s", sf$subgroup, sf$error))
      next
    }
    s_inc <- .p3_robma_summary(sf$fit, logBF = identical(bft, "LogBF10"), BF01 = identical(bft, "BF01"))$inclusion_components
    if (.p3_has_rows(s_inc)) {
      bnds <- .p3_robma_bf_bound(s_inc[["inclusion_BF"]])
      df_t <- data.frame(
        test       = vapply(rownames(s_inc), .p3_robma_component_label, character(1L), opts = opts, USE.NAMES = FALSE),
        subgroup   = sf$subgroup,
        prior_prob = as.numeric(s_inc[["prior_prob"]]),
        post_prob  = as.numeric(s_inc[["post_prob"]]),
        bf         = as.numeric(s_inc[["inclusion_BF"]]),
        stringsAsFactors = FALSE
      )
      test_rows[[length(test_rows) + 1L]] <- df_t
      if (any(nzchar(bnds))) {
        idx <- which(nzchar(bnds))
        test_notes <- c(test_notes, sprintf(
          "The posterior samples did not visit both hypotheses; the Bayes factor is bounded by the number of posterior samples (%s).",
          paste(sprintf("%s: %s %.3g", df_t$test[idx], bnds[idx], df_t$bf[idx]), collapse = "; ")
        ))
      }
      w_inc <- attr(s_inc, "warnings")
      if (length(w_inc) > 0L) test_notes <- c(test_notes, unique(as.character(w_inc)))
    }
    if (length(sf$fit$fit$warnings) > 0L) {
      test_notes <- c(test_notes, unique(as.character(sf$fit$fit$warnings)))
    }
  }
  test_df <- ma_safe_rbind(test_rows)
  if (nrow(test_df) > 0L && .p3_robma_has_large_bf(test_df$bf, opts)) {
    test_notes <- c(test_notes, "Large Bayes factors (BF > 100 or BF < 1/100) might be computationally unstable. Consider increasing chains and posterior samples.")
  }
  t_cols <- list(jaspNg::jasp_col("test", "", "string"))
  if (has_sg) t_cols[[length(t_cols) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
  t_cols <- c(t_cols, list(
    jaspNg::jasp_col("prior_prob", "P(M)",      "number"),
    jaspNg::jasp_col("post_prob",  "P(M|data)", "number"),
    jaspNg::jasp_col("bf",         bf_title,    "number")
  ))
  sum_sec$table(
    id        = "meta_analytic_tests",
    title     = "Meta-Analytic Tests",
    columns   = t_cols,
    rows      = ma_df_to_rows(test_df, vapply(t_cols, `[[`, character(1L), "key")),
    footnotes = unique(test_notes)
  )

  # 3b. Meta-Analytic Estimates (Averaged + Optional Conditional)
  emit_pooled_table <- function(conditional = FALSE) {
    est_rows <- list()
    est_notes <- character(0)
    from_samples_any <- FALSE

    for (sf in valid_fits) {
      pe <- .p3_robma_compute_pooled(sf$fit, opts, conditional = conditional)
      if (!is.null(pe$error)) {
        est_notes <- c(est_notes, sprintf("The pooled effect is not available: %s", pe$error))
      } else {
        if (isTRUE(pe$from_samples)) from_samples_any <- TRUE
        est_rows[[length(est_rows) + 1L]] <- data.frame(
          par = pe$par, subgroup = sf$subgroup,
          mean = pe$mean, median = pe$median,
          l_ci = pe$l_ci, u_ci = pe$u_ci,
          l_pi = pe$l_pi, u_pi = pe$u_pi,
          stringsAsFactors = FALSE
        )
      }
      if (is_metareg) {
        ie <- .p3_robma_compute_intercept(sf$fit, opts, conditional = conditional)
        if (!is.null(ie$error)) {
          est_notes <- c(est_notes, sprintf("The %s is not available: %s", tolower(.p3_robma_component_label("effect", opts)), ie$error))
        } else {
          est_rows[[length(est_rows) + 1L]] <- data.frame(
            par = ie$par, subgroup = sf$subgroup,
            mean = ie$mean, median = ie$median,
            l_ci = ie$l_ci, u_ci = ie$u_ci,
            l_pi = NA_real_, u_pi = NA_real_,
            stringsAsFactors = FALSE
          )
        }
      }
      het_specs <- list(
        if (isTRUE(opts$heterogeneity_tau))  c("tau",  "\u03c4"),
        if (isTRUE(opts$heterogeneity_tau) && !is.null(ml_col)) c("rho", "\u03c1"),
        if (isTRUE(opts$heterogeneity_tau2)) c("tau2", "\u03c4\u00b2"),
        if (isTRUE(opts$heterogeneity_i2))   c("I2",   "I\u00b2"),
        if (isTRUE(opts$heterogeneity_h2))   c("H2",   "H\u00b2")
      )
      het_specs <- Filter(Negate(is.null), het_specs)
      if (length(het_specs) > 0L) {
        het_df <- .p3_robma_compute_heterogeneity(sf$fit, opts, conditional = conditional)
        if (!is.null(het_df)) {
          for (hs in het_specs) {
            if (hs[1L] %in% rownames(het_df)) {
              est_rows[[length(est_rows) + 1L]] <- data.frame(
                par = hs[2L], subgroup = sf$subgroup,
                mean = het_df[hs[1L], "mean"], median = het_df[hs[1L], "median"],
                l_ci = het_df[hs[1L], "l_ci"], u_ci = het_df[hs[1L], "u_ci"],
                l_pi = NA_real_, u_pi = NA_real_,
                stringsAsFactors = FALSE
              )
            }
          }
        }
      }
    }

    df_e <- ma_safe_rbind(est_rows)
    tf_lbl <- ma_transform_label(opts$transform_effect_size)
    if (!is.null(tf_lbl)) est_notes <- c(est_notes, sprintf("Effect size estimates are transformed using: %s.", tf_lbl))
    if (is_metareg && isTRUE(opts$prediction_intervals)) {
      est_notes <- c(est_notes, "The prediction interval is available only for the pooled effect, which averages predictions across observed moderator levels.")
    }
    if (isTRUE(opts$prediction_intervals) && isTRUE(from_samples_any)) {
      est_notes <- c(est_notes, "The prediction interval of the pooled effect is summarized from posterior predictive samples.")
    }
    if (conditional) {
      est_notes <- c(est_notes, "Conditional estimates are based on models assuming the presence of a given component.")
      if (isTRUE(opts$heterogeneity_i2) || isTRUE(opts$heterogeneity_h2)) {
        est_notes <- c(est_notes, "I\u00b2 and H\u00b2 are available only for the model-averaged estimates.")
      }
    }

    e_cols <- list(jaspNg::jasp_col("par", "", "string"))
    if (has_sg) e_cols[[length(e_cols) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
    e_cols <- c(e_cols, list(
      jaspNg::jasp_col("mean",   "Mean",   "number"),
      jaspNg::jasp_col("median", "Median", "number")
    ))
    if (isTRUE(opts$confidence_intervals)) {
      ot_ci <- paste(pct_str, "CI")
      e_cols <- c(e_cols, list(
        jaspNg::jasp_col("l_ci", "Lower", "number", overtitle = ot_ci),
        jaspNg::jasp_col("u_ci", "Upper", "number", overtitle = ot_ci)
      ))
    }
    if (isTRUE(opts$prediction_intervals)) {
      ot_pi <- paste(pct_str, "PI")
      e_cols <- c(e_cols, list(
        jaspNg::jasp_col("l_pi", "Lower", "number", overtitle = ot_pi),
        jaspNg::jasp_col("u_pi", "Upper", "number", overtitle = ot_pi)
      ))
    }

    sum_sec$table(
      id        = if (conditional) "conditional_estimates" else "pooled_estimates",
      title     = if (conditional) "Conditional Meta-Analytic Estimates" else "Meta-Analytic Estimates",
      columns   = e_cols,
      rows      = ma_df_to_rows(df_e, vapply(e_cols, `[[`, character(1L), "key")),
      footnotes = unique(est_notes)
    )
  }

  emit_pooled_table(FALSE)
  if (isTRUE(opts$conditional_estimates)) emit_pooled_table(TRUE)
  .p3_flush_section(report, "model_summary", "Model Summary", sum_sec)

  # 4. Meta-Regression Summary Section
  if (is_metareg) {
    mr_sec <- jaspNg::jasp_report()

    if (isTRUE(opts$metaregression_term_tests) && isTRUE(opts$bayesian_model_averaging_moderations)) {
      tt_rows <- list()
      for (sf in valid_fits) {
        sm <- .p3_robma_summary(sf$fit, logBF = identical(bft, "LogBF10"), BF01 = identical(bft, "BF01"))$inclusion_mods
        if (.p3_has_rows(sm)) {
          tt_rows[[length(tt_rows) + 1L]] <- data.frame(
            term       = vapply(rownames(sm), .p3_robma_decode_var_name, character(1L),
                                alias_map = sf$alias_map, data = data, is_metareg = TRUE, USE.NAMES = FALSE),
            subgroup   = sf$subgroup,
            prior_prob = as.numeric(sm[["prior_prob"]]),
            post_prob  = as.numeric(sm[["post_prob"]]),
            bf         = as.numeric(sm[["inclusion_BF"]]),
            stringsAsFactors = FALSE
          )
        }
      }
      tt_df <- ma_safe_rbind(tt_rows)
      if (nrow(tt_df) > 0L) {
        tt_cols <- list(jaspNg::jasp_col("term", "", "string"))
        if (has_sg) tt_cols[[length(tt_cols) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
        tt_cols <- c(tt_cols, list(
          jaspNg::jasp_col("prior_prob", "P(M)",      "number"),
          jaspNg::jasp_col("post_prob",  "P(M|data)", "number"),
          jaspNg::jasp_col("bf",         bf_title,    "number")
        ))
        mr_sec$table(
          id      = "metaregression_term_tests",
          title   = "Effect Size Meta-Regression Terms Tests",
          columns = tt_cols,
          rows    = ma_df_to_rows(tt_df, vapply(tt_cols, `[[`, character(1L), "key"))
        )
      }
    }

    emit_coef_table <- function(standardized = FALSE, conditional = FALSE) {
      c_rows <- list()
      for (sf in valid_fits) {
        sc <- .p3_robma_summary(
          sf$fit,
          probs = c(probs[1L], 0.5, probs[2L]),
          standardized_coefficients = standardized,
          conditional = conditional
        )[[if (conditional) "estimates_mods_conditional" else "estimates_mods"]]
        if (.p3_has_rows(sc)) {
          c_rows[[length(c_rows) + 1L]] <- data.frame(
            name     = vapply(rownames(sc), .p3_robma_decode_var_name, character(1L),
                              alias_map = sf$alias_map, data = data, is_metareg = TRUE, USE.NAMES = FALSE),
            subgroup = sf$subgroup,
            mean     = as.numeric(sc[["Mean"]]),
            median   = as.numeric(sc[[4L]]),
            l_ci     = as.numeric(sc[[3L]]),
            u_ci     = as.numeric(sc[[5L]]),
            stringsAsFactors = FALSE
          )
        }
      }
      c_df <- ma_safe_rbind(c_rows)
      if (nrow(c_df) == 0L) return(invisible(NULL))
      c_cols <- list(jaspNg::jasp_col("name", "", "string"))
      if (has_sg) c_cols[[length(c_cols) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
      c_cols <- c(c_cols, list(
        jaspNg::jasp_col("mean",   "Mean",   "number"),
        jaspNg::jasp_col("median", "Median", "number")
      ))
      if (isTRUE(opts$confidence_intervals)) {
        ot_ci <- paste(pct_str, "CI")
        c_cols <- c(c_cols, list(
          jaspNg::jasp_col("l_ci", "Lower", "number", overtitle = ot_ci),
          jaspNg::jasp_col("u_ci", "Upper", "number", overtitle = ot_ci)
        ))
      }
      tid <- paste0(
        "metareg_coefs",
        if (standardized) "_std" else "",
        if (conditional) "_cond" else ""
      )
      ttitle <- if (standardized && conditional) {
        "Conditional Standardized Effect Size Meta-Regression Coefficients"
      } else if (standardized) {
        "Standardized Effect Size Meta-Regression Coefficients"
      } else if (conditional) {
        "Conditional Effect Size Meta-Regression Coefficients"
      } else {
        "Effect Size Meta-Regression Coefficients"
      }
      mr_sec$table(
        id        = tid,
        title     = ttitle,
        columns   = c_cols,
        rows      = ma_df_to_rows(c_df, vapply(c_cols, `[[`, character(1L), "key")),
        footnotes = if (conditional) "Conditional estimates are based on models assuming the presence of a given component." else character(0)
      )
    }

    if (isTRUE(opts$metaregression_coefficient_estimates)) {
      emit_coef_table(FALSE, FALSE)
      if (isTRUE(opts$conditional_estimates)) emit_coef_table(FALSE, TRUE)
    }
    if (isTRUE(opts$metaregression_standardized_coefficient_estimates)) {
      emit_coef_table(TRUE, FALSE)
      if (isTRUE(opts$conditional_estimates)) emit_coef_table(TRUE, TRUE)
    }
    .p3_flush_section(report, "metaregression_summary", "Meta-Regression Summary", mr_sec)
  }

  # 5. Publication Bias Adjustment Tables (RoBMA only)
  has_wf <- .p3_robma_has_bias_type(opts, analysis_type, "weightfunction")
  has_pp <- .p3_robma_has_bias_type(opts, analysis_type, "pet") || .p3_robma_has_bias_type(opts, analysis_type, "peese")

  if (isTRUE(opts$publication_bias_adjustment_weightfunction_estimates) && has_wf) {
    wf_sec <- jaspNg::jasp_report()
    for (cond in c(FALSE, if (isTRUE(opts$conditional_estimates)) TRUE)) {
      w_rows <- list()
      for (sf in valid_fits) {
        sb <- .p3_robma_summary(sf$fit, probs = c(probs[1L], 0.5, probs[2L]), conditional = cond)[[
          if (cond) "estimates_bias_conditional" else "estimates_bias"
        ]]
        if (.p3_has_rows(sb)) {
          keep <- grepl("^omega\\[", rownames(sb))
          if (any(keep)) {
            sb <- sb[keep, , drop = FALSE]
            w_rows[[length(w_rows) + 1L]] <- data.frame(
              par      = sub("^omega\\[(.*)\\]$", "\\1", rownames(sb)),
              subgroup = sf$subgroup,
              mean     = as.numeric(sb[["Mean"]]),
              median   = as.numeric(sb[[4L]]),
              l_ci     = as.numeric(sb[[3L]]),
              u_ci     = as.numeric(sb[[5L]]),
              stringsAsFactors = FALSE
            )
          }
        }
      }
      w_df <- ma_safe_rbind(w_rows)
      if (nrow(w_df) > 0L) {
        w_cols <- list(jaspNg::jasp_col("par", "p-Values Interval", "string"))
        if (has_sg) w_cols[[length(w_cols) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
        w_cols <- c(w_cols, list(
          jaspNg::jasp_col("mean",   "Mean",   "number"),
          jaspNg::jasp_col("median", "Median", "number")
        ))
        if (isTRUE(opts$confidence_intervals)) {
          ot_ci <- paste(pct_str, "CI")
          w_cols <- c(w_cols, list(
            jaspNg::jasp_col("l_ci", "Lower", "number", overtitle = ot_ci),
            jaspNg::jasp_col("u_ci", "Upper", "number", overtitle = ot_ci)
          ))
        }
        wf_sec$table(
          id        = if (cond) "weight_function_cond" else "weight_function",
          title     = if (cond) "Conditional Weight Function Estimates" else "Weight Function Estimates",
          columns   = w_cols,
          rows      = ma_df_to_rows(w_df, vapply(w_cols, `[[`, character(1L), "key")),
          footnotes = c(
            "The p-value intervals of the weights correspond to one-sided p-values.",
            if (cond) "Conditional estimates are based on models assuming the presence of a given component."
          )
        )
      }
    }
    .p3_flush_section(report, "weight_function_summary", "Weight Function Summary", wf_sec)
  }

  if (isTRUE(opts$publication_bias_adjustment_pet_peese_estimates) && has_pp) {
    pp_sec <- jaspNg::jasp_report()
    for (cond in c(FALSE, if (isTRUE(opts$conditional_estimates)) TRUE)) {
      p_rows <- list()
      for (sf in valid_fits) {
        sb <- .p3_robma_summary(sf$fit, probs = c(probs[1L], 0.5, probs[2L]), conditional = cond)[[
          if (cond) "estimates_bias_conditional" else "estimates_bias"
        ]]
        if (.p3_has_rows(sb)) {
          keep <- rownames(sb) %in% c("PET", "PEESE")
          if (any(keep)) {
            sb <- sb[keep, , drop = FALSE]
            p_rows[[length(p_rows) + 1L]] <- data.frame(
              par      = rownames(sb),
              subgroup = sf$subgroup,
              mean     = as.numeric(sb[["Mean"]]),
              median   = as.numeric(sb[[4L]]),
              l_ci     = as.numeric(sb[[3L]]),
              u_ci     = as.numeric(sb[[5L]]),
              stringsAsFactors = FALSE
            )
          }
        }
      }
      p_df <- ma_safe_rbind(p_rows)
      if (nrow(p_df) > 0L) {
        p_cols <- list(jaspNg::jasp_col("par", "", "string"))
        if (has_sg) p_cols[[length(p_cols) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
        p_cols <- c(p_cols, list(
          jaspNg::jasp_col("mean",   "Mean",   "number"),
          jaspNg::jasp_col("median", "Median", "number")
        ))
        if (isTRUE(opts$confidence_intervals)) {
          ot_ci <- paste(pct_str, "CI")
          p_cols <- c(p_cols, list(
            jaspNg::jasp_col("l_ci", "Lower", "number", overtitle = ot_ci),
            jaspNg::jasp_col("u_ci", "Upper", "number", overtitle = ot_ci)
          ))
        }
        pp_sec$table(
          id        = if (cond) "pet_peese_cond" else "pet_peese",
          title     = if (cond) "Conditional Bias Coefficient Estimates" else "Bias Coefficient Estimates",
          columns   = p_cols,
          rows      = ma_df_to_rows(p_df, vapply(p_cols, `[[`, character(1L), "key")),
          footnotes = c(
            if (!identical(as.character(opts$transform_effect_size %||% "none")[1L], "none")) "The coefficients are not transformed.",
            if (cond) "Conditional estimates are based on models assuming the presence of a given component."
          )
        )
      }
    }
    .p3_flush_section(report, "pet_peese_summary", "PET-PEESE Summary", pp_sec)
  }

  # 6. Lazy Marginal Means computation (shared by EMM tables, Moderation EMM plot, Forest EMM)
  emm_selected <- .p3_extract_terms_list(opts$estimated_marginal_means_effect_size_selected_variables)
  need_emm <- is_metareg && (
    (isTRUE(opts$estimated_marginal_means_effect_size) &&
      (length(emm_selected) > 0L || isTRUE(opts$estimated_marginal_means_effect_size_add_adjusted_estimate))) ||
    (isTRUE(opts$prior_and_posterior_plot_moderation) && isTRUE(opts$prior_and_posterior_plot_moderation_estimated_marginal_means)) ||
    (isTRUE(opts$forest_plot_estimated_marginal_means) &&
      (length(opts$forest_plot_estimated_marginal_means_selected_variables %||% character(0)) > 0L ||
        isTRUE(opts$forest_plot_estimated_marginal_means_adjusted_effect_size_estimate)))
  )
  mm_map <- list()
  if (need_emm) {
    for (nm in names(valid_fits)) {
      mm_map[[nm]] <- tryCatch(RoBMA::marginal_means(valid_fits[[nm]]$fit), error = function(e) NULL)
    }
  }

  # 6b. Emit EMM tables
  if (is_metareg && isTRUE(opts$estimated_marginal_means_effect_size) &&
      (length(emm_selected) > 0L || isTRUE(opts$estimated_marginal_means_effect_size_add_adjusted_estimate))) {
    emm_sec <- jaspNg::jasp_report()
    test0 <- isTRUE(opts$estimated_marginal_means_effect_size_test_against0) &&
      (isTRUE(opts$bayesian_model_averaging_moderations) || isTRUE(opts$bayesian_model_averaging_effect_size))
    tf <- as.character(opts$transform_effect_size %||% "none")[1L]

    emit_emm_for_var <- function(orig_vars, label_title, cond = FALSE) {
      e_rows <- list()
      for (nm in names(valid_fits)) {
        mm <- mm_map[[nm]]
        if (is.null(mm)) next
        sf <- valid_fits[[nm]]
        ms <- tryCatch(
          summary(mm, type = if (cond) "conditional" else "averaged",
                  probs = c(probs[1L], 0.5, probs[2L]),
                  logBF = identical(bft, "LogBF10"), BF01 = identical(bft, "BF01")),
          error = function(e) NULL
        )
        if (!.p3_has_rows(ms)) next
        rns <- rownames(ms)
        if (length(orig_vars) == 0L) {
          sel <- rns == "intercept"
          lvls_out <- rep("Adjusted", sum(sel))
        } else {
          safe_v <- paste(vapply(orig_vars, function(v) sf$alias_map$to_safe[[v]] %||% v, character(1L)), collapse = ":")
          sel <- startsWith(rns, paste0(safe_v, "["))
          lvls_out <- substr(rns[sel], nchar(safe_v) + 2L, nchar(rns[sel]) - 1L)
        }
        if (!any(sel)) next
        sub_m <- ms[sel, , drop = FALSE]
        df_r <- data.frame(
          level    = lvls_out,
          subgroup = sf$subgroup,
          mean     = as.numeric(sub_m[["Mean"]]),
          median   = as.numeric(sub_m[[4L]]),
          l_ci     = as.numeric(sub_m[[3L]]),
          u_ci     = as.numeric(sub_m[[5L]]),
          bf       = if ("inclusion_BF" %in% colnames(sub_m)) as.numeric(sub_m[["inclusion_BF"]]) else NA_real_,
          stringsAsFactors = FALSE
        )
        if (!identical(tf, "none")) {
          for (k in c("mean", "median", "l_ci", "u_ci")) df_r[[k]] <- ma_apply_transform(df_r[[k]], tf)
        }
        e_rows[[length(e_rows) + 1L]] <- df_r
      }
      e_df <- ma_safe_rbind(e_rows)
      if (nrow(e_df) == 0L) return(invisible(NULL))
      cols <- list()
      if (length(orig_vars) > 0L) cols[[length(cols) + 1L]] <- jaspNg::jasp_col("level", "Level", "string")
      if (has_sg) cols[[length(cols) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
      cols <- c(cols, list(
        jaspNg::jasp_col("mean",   "Mean",   "number"),
        jaspNg::jasp_col("median", "Median", "number")
      ))
      if (isTRUE(opts$confidence_intervals)) {
        ot_ci <- paste(pct_str, "CI")
        cols <- c(cols, list(
          jaspNg::jasp_col("l_ci", "Lower", "number", overtitle = ot_ci),
          jaspNg::jasp_col("u_ci", "Upper", "number", overtitle = ot_ci)
        ))
      }
      if (test0) cols[[length(cols) + 1L]] <- jaspNg::jasp_col("bf", bf_title, "number")
      tid <- ma_slug_id(c("emm", label_title, if (cond) "cond" else "avg"), prefix = "t")
      emm_sec$table(
        id      = tid,
        title   = paste0(if (cond) "Conditional " else "", "Estimated Marginal Means: ", label_title),
        columns = cols,
        rows    = ma_df_to_rows(e_df, vapply(cols, `[[`, character(1L), "key"))
      )
    }

    if (isTRUE(opts$estimated_marginal_means_effect_size_add_adjusted_estimate)) {
      adj_lbl <- if (.p3_robma_is_centered(opts)) "Adjusted Estimate" else "Intercept Estimate"
      emit_emm_for_var(character(0), adj_lbl, FALSE)
      if (isTRUE(opts$conditional_estimates)) emit_emm_for_var(character(0), adj_lbl, TRUE)
    }
    for (tv in emm_selected) {
      lbl <- paste(vapply(tv, function(v) ma_display_name(data, v), character(1L)), collapse = " \u273b ")
      emit_emm_for_var(tv, lbl, FALSE)
      if (isTRUE(opts$conditional_estimates)) emit_emm_for_var(tv, lbl, TRUE)
    }
    .p3_flush_section(report, "estimated_marginal_means", "Estimated Marginal Means Summary", emm_sec)
  }

  # 7. Prior and Posterior Plots (Native Vega-Lite v6)
  want_pp_plots <- isTRUE(opts$prior_and_posterior_plot_effect_size) ||
    isTRUE(opts$prior_and_posterior_plot_heterogeneity) ||
    (is_metareg && isTRUE(opts$prior_and_posterior_plot_moderation)) ||
    (has_wf && isTRUE(opts$prior_and_posterior_plot_weight_function)) ||
    (has_pp && !is_metareg && isTRUE(opts$prior_and_posterior_plot_pet_peese))

  if (want_pp_plots) {
    pp_sec <- jaspNg::jasp_report()
    is_cond_plot <- identical(as.character(opts$prior_and_posterior_plot_type %||% "averaged")[1L], "conditional")
    inc_prior <- isTRUE(opts$prior_and_posterior_plot_include_prior_distribution)

    for (nm in names(valid_fits)) {
      sf <- valid_fits[[nm]]
      sg_suffix <- if (has_sg) paste0(" (", sf$subgroup, ")") else ""

      if (isTRUE(opts$prior_and_posterior_plot_effect_size)) {
        pk <- if (is_metareg) "mu_intercept" else "mu"
        xl <- if (is_metareg) .p3_robma_component_label("effect", opts) else "Pooled Effect"
        ttl <- paste0(if (is_cond_plot) "Conditional " else "", xl, sg_suffix)
        sp <- .p3_plot_robma_prior_posterior(sf$fit, pk, xl, is_cond_plot, inc_prior, probs, ttl)
        if (!is.null(sp)) pp_sec$plot(ma_slug_id(c("pp_effect", nm), "p"), ttl, sp)
      }

      if (isTRUE(opts$prior_and_posterior_plot_heterogeneity)) {
        ttl <- paste0(if (is_cond_plot) "Conditional " else "", "Heterogeneity (\u03c4)", sg_suffix)
        sp <- .p3_plot_robma_prior_posterior(sf$fit, "tau", "Heterogeneity (\u03c4)", is_cond_plot, inc_prior, probs, ttl)
        if (!is.null(sp)) pp_sec$plot(ma_slug_id(c("pp_tau", nm), "p"), ttl, sp)
      }

      if (is_metareg && isTRUE(opts$prior_and_posterior_plot_moderation)) {
        t_labels <- attr(stats::terms(sf$formula_obj), "term.labels")
        for (tl in t_labels) {
          disp_tl <- .p3_robma_decode_var_name(tl, sf$alias_map, data, TRUE)
          if (isTRUE(opts$prior_and_posterior_plot_moderation_estimated_marginal_means) && !is.null(mm_map[[nm]])) {
            mm_obj <- mm_map[[nm]]
            mm_key <- paste0("mu_", tl)
            mm_grp <- mm_obj$inference[[if (is_cond_plot) "conditional" else "averaged"]][[mm_key]]
            if (is.list(mm_grp) && length(mm_grp) > 0L) {
              # Plot overlaid KDEs for all levels of this moderator
              all_d <- unlist(lapply(mm_grp, as.numeric), use.names = FALSE)
              all_d <- all_d[is.finite(all_d)]
              if (length(all_d) >= 2L) {
                rr <- range(all_d)
                spn <- max(diff(rr), 0.5)
                xg <- seq(rr[1L] - 0.15 * spn, rr[2L] + 0.15 * spn, length.out = 160L)
                lv_names <- names(mm_grp) %||% paste0("Level ", seq_along(mm_grp))
                df_mm <- do.call(rbind, lapply(seq_along(mm_grp), function(k) {
                  data.frame(x = xg, density = .p3_kde_on_grid(mm_grp[[k]], xg), level = lv_names[k], stringsAsFactors = FALSE)
                }))
                ttl <- paste0("Estimated Marginal Means: ", disp_tl, sg_suffix)
                col_e <- jaspGraphsNg::vl_n("level", title = disp_tl, scale = .ma_color_scale(lv_names, "colorblind"),
                                            legend = jaspGraphsNg::vl_legend(title = disp_tl, orient = "top"))
                sp <- jaspGraphsNg::vl_chart(df_mm) |>
                  jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
                  jaspGraphsNg::vl_encode(
                    x = jaspGraphsNg::vl_q("x", title = "Estimated Marginal Mean", scale = jaspGraphsNg::vl_scale(zero = FALSE)),
                    y = jaspGraphsNg::vl_q("density", title = "Density", scale = jaspGraphsNg::vl_scale(zero = TRUE)),
                    color = col_e,
                    order = jaspGraphsNg::vl_q("x")
                  ) |>
                  jaspGraphsNg::vl_properties(width = 480L, height = 340L, title = ttl)
                pp_sec$plot(ma_slug_id(c("pp_mod_emm", disp_tl, nm), "p"), ttl, sp)
              }
            }
          } else {
            pk <- paste0("mu_", tl)
            ttl <- paste0(if (is_cond_plot) "Conditional " else "", "Moderation: ", disp_tl, sg_suffix)
            sp <- .p3_plot_robma_prior_posterior(sf$fit, pk, disp_tl, is_cond_plot, inc_prior, probs, ttl)
            if (!is.null(sp)) pp_sec$plot(ma_slug_id(c("pp_mod", disp_tl, nm), "p"), ttl, sp)
          }
        }
      }

      if (has_wf && isTRUE(opts$prior_and_posterior_plot_weight_function)) {
        sb <- .p3_robma_summary(sf$fit, probs = c(probs[1L], 0.5, probs[2L]), conditional = FALSE)$estimates_bias
        if (!is.null(sb) && any(grepl("^omega\\[", rownames(sb)))) {
          sb_w <- sb[grepl("^omega\\[", rownames(sb)), , drop = FALSE]
          lo_p <- as.numeric(sub("^omega\\[([^,]+),.*$", "\\1", rownames(sb_w)))
          hi_p <- as.numeric(sub("^omega\\[[^,]+,([^]]+)\\]$", "\\1", rownames(sb_w)))
          wf_df <- data.frame(
            p_lo  = lo_p,
            p_hi  = hi_p,
            omega = as.numeric(sb_w[["Mean"]]),
            l_ci  = as.numeric(sb_w[[3L]]),
            u_ci  = as.numeric(sb_w[[5L]]),
            stringsAsFactors = FALSE
          )
          ttl <- paste0("Weight Function", sg_suffix)
          sp <- ma_plot_weight_function(
            wf_df,
            rescale_x = isTRUE(opts$prior_and_posterior_plot_weight_function_rescale_x_axis),
            show_ci   = TRUE,
            title     = ttl
          )
          pp_sec$plot(ma_slug_id(c("pp_wf", nm), "p"), ttl, sp)
        }
      }

      if (has_pp && !is_metareg && isTRUE(opts$prior_and_posterior_plot_pet_peese)) {
        ttl <- paste0("PET-PEESE", sg_suffix)
        sp <- .p3_plot_robma_pet_peese(sf$fit, include_prior = inc_prior, probs = probs, title = ttl)
        if (!is.null(sp)) pp_sec$plot(ma_slug_id(c("pp_petpeese", nm), "p"), ttl, sp)
      }
    }
    .p3_flush_section(report, "prior_posterior_plots", "Prior and Posterior Plots", pp_sec)
  }

  # 8. Forest Plot (when any forest section enabled)
  want_forest <- isTRUE(opts$forest_plot_study_information) ||
    isTRUE(opts$forest_plot_model_information) ||
    (is_metareg && isTRUE(opts$forest_plot_estimated_marginal_means))
  if (want_forest) {
    tf <- as.character(opts$transform_effect_size %||% "none")[1L]
    z_crit <- stats::qnorm(0.5 + ci_lvl / 2)
    f_rows <- list()
    for (nm in names(valid_fits)) {
      sf <- valid_fits[[nm]]
      sg_tag <- if (has_sg) paste0(" [", sf$subgroup, "]") else ""
      if (isTRUE(opts$forest_plot_study_information)) {
        if (identical(analysis_type, "BiBMA")) {
          a <- sf$df_safe[[sf$alias_map$to_safe[[opts$successes_group1]]]]
          n1 <- sf$df_safe[[sf$alias_map$to_safe[[opts$sample_size_group1]]]]
          c_ <- sf$df_safe[[sf$alias_map$to_safe[[opts$successes_group2]]]]
          n2 <- sf$df_safe[[sf$alias_map$to_safe[[opts$sample_size_group2]]]]
          es <- metafor::escalc(measure = "OR", ai = a, bi = pmax(0, n1 - a), ci = c_, di = pmax(0, n2 - c_))
          yi <- as.numeric(es$yi); sei <- sqrt(as.numeric(es$vi))
        } else {
          yi  <- as.numeric(sf$df_safe[[sf$alias_map$to_safe[[opts$effect_size]]]])
          sei <- as.numeric(sf$df_safe[[sf$alias_map$to_safe[[opts$effect_size_standard_error]]]])
        }
        l_ci <- yi - z_crit * sei
        u_ci <- yi + z_crit * sei
        if (!identical(tf, "none")) {
          yi <- ma_apply_transform(yi, tf); l_ci <- ma_apply_transform(l_ci, tf); u_ci <- ma_apply_transform(u_ci, tf)
        }
        s_lbls <- paste0("Study ", seq_along(yi), sg_tag)
        sel_info <- opts$forest_plot_study_information_selected_variables %||% character(0)
        if (length(sel_info) > 0L && sel_info[1L] %in% data$columns) {
          lbl_col <- data$select(sel_info[1L])$to_data_frame(include_row_id = TRUE)
          idx_m <- match(sf$row_ids, as.integer(lbl_col[["__row_id"]]))
          cand <- as.character(lbl_col[[sel_info[1L]]][idx_m])
          if (!all(is.na(cand))) s_lbls <- paste0(ifelse(is.na(cand), paste0("Study ", seq_along(yi)), cand), sg_tag)
        }
        f_rows[[length(f_rows) + 1L]] <- data.frame(
          label = s_lbls, est = yi, l_ci = l_ci, u_ci = u_ci,
          l_pi = NA_real_, u_pi = NA_real_, kind = "study",
          weight = 1 / pmax(sei^2, 1e-8), `_row_id` = sf$row_ids,
          stringsAsFactors = FALSE, check.names = FALSE
        )
      }
      if (isTRUE(opts$forest_plot_model_information) && isTRUE(opts$forest_plot_effect_size_pooled_estimate)) {
        pe <- .p3_robma_compute_pooled(sf$fit, opts, conditional = isTRUE(opts$forest_plot_conditional_estimates))
        if (is.null(pe$error)) {
          f_rows[[length(f_rows) + 1L]] <- data.frame(
            label = paste0(if (isTRUE(opts$forest_plot_conditional_estimates)) "Conditional " else "", "Pooled Effect", sg_tag),
            est = pe$mean, l_ci = pe$l_ci, u_ci = pe$u_ci,
            l_pi = if (isTRUE(opts$forest_plot_prediction_intervals)) pe$l_pi else NA_real_,
            u_pi = if (isTRUE(opts$forest_plot_prediction_intervals)) pe$u_pi else NA_real_,
            kind = "estimate", weight = NA_real_, `_row_id` = NA_integer_,
            stringsAsFactors = FALSE, check.names = FALSE
          )
        }
      }
    }
    fdf <- ma_safe_rbind(f_rows)
    if (nrow(fdf) > 0L) {
      xlim <- if (isTRUE(opts$forest_plot_auxiliary_set_x_axis_limit)) {
        c(opts$forest_plot_auxiliary_set_x_axis_limit_lower, opts$forest_plot_auxiliary_set_x_axis_limit_upper)
      } else {
        NULL
      }
      ticks <- if (isTRUE(opts$forest_plot_auxiliary_set_x_axis_ticks)) {
        ma_parse_num_vec(opts$forest_plot_auxiliary_set_x_axis_ticks_values)
      } else {
        NULL
      }
      refs <- c(
        if (isTRUE(opts$forest_plot_auxiliary_add_vertical_line)) opts$forest_plot_auxiliary_add_vertical_line_value else 0,
        if (isTRUE(opts$forest_plot_auxiliary_add_vertical_line2)) opts$forest_plot_auxiliary_add_vertical_line_value2
      )
      fp <- ma_plot_forest(
        rows_df         = fdf,
        effect_label    = opts$forest_plot_auxiliary_effect_label %||% "Effect Size",
        digits          = as.integer(opts$forest_plot_auxiliary_digits %||% 2L),
        show_weights    = FALSE,
        show_right_text = isTRUE(opts$forest_plot_estimates_and_confidence_intervals),
        ref_lines       = refs,
        xlim            = xlim,
        ticks           = ticks,
        title           = "Forest Plot"
      )
      report$plot("forest_plot", "Forest Plot", fp)
    }
  }

  # 9. Bubble Plot (when selected moderator variable present)
  b_var <- opts$bubble_plot_selected_variable
  if (is_metareg && ma_nonempty_str(b_var) && b_var %in% pred_cols) {
    sf <- valid_fits[[1L]]
    safe_x <- sf$alias_map$to_safe[[b_var]]
    is_cat <- isTRUE(nominal_flags[[b_var]])
    x_disp <- ma_display_name(data, b_var)
    tf <- as.character(opts$transform_effect_size %||% "none")[1L]

    # Build newdata holding other moderators at reference/mean
    x_vals <- if (is_cat) {
      lv <- levels(sf$df_safe[[safe_x]])
      factor(lv, levels = lv)
    } else {
      xr <- range(sf$df_safe[[safe_x]], na.rm = TRUE)
      seq(xr[1L], xr[2L], length.out = 51L)
    }
    nd <- data.frame(x_tmp = x_vals)
    names(nd) <- safe_x
    for (pc in setdiff(pred_cols, b_var)) {
      sp_c <- sf$alias_map$to_safe[[pc]]
      if (isTRUE(nominal_flags[[pc]])) {
        lv <- levels(sf$df_safe[[sp_c]])
        nd[[sp_c]] <- factor(rep(lv[1L], nrow(nd)), levels = lv)
      } else {
        nd[[sp_c]] <- rep(mean(sf$df_safe[[sp_c]], na.rm = TRUE), nrow(nd))
      }
    }
    pr <- tryCatch(.p3_robma_predict(sf$fit, newdata = nd, type = "terms", bias_adjusted = TRUE, quiet = TRUE), error = function(e) NULL)
    if (!is.null(pr) && is.matrix(pr) && ncol(pr) == nrow(nd)) {
      pred_df <- data.frame(
        x    = if (is_cat) as.character(x_vals) else as.numeric(x_vals),
        pred = colMeans(pr, na.rm = TRUE),
        l_ci = apply(pr, 2L, stats::quantile, probs = probs[1L], na.rm = TRUE, names = FALSE),
        u_ci = apply(pr, 2L, stats::quantile, probs = probs[2L], na.rm = TRUE, names = FALSE),
        stringsAsFactors = FALSE
      )
      if (!identical(tf, "none")) {
        for (k in c("pred", "l_ci", "u_ci")) pred_df[[k]] <- ma_apply_transform(pred_df[[k]], tf)
      }
      st_y <- if (identical(analysis_type, "BiBMA")) {
        a <- sf$df_safe[[sf$alias_map$to_safe[[opts$successes_group1]]]]
        n1 <- sf$df_safe[[sf$alias_map$to_safe[[opts$sample_size_group1]]]]
        c_ <- sf$df_safe[[sf$alias_map$to_safe[[opts$successes_group2]]]]
        n2 <- sf$df_safe[[sf$alias_map$to_safe[[opts$sample_size_group2]]]]
        as.numeric(metafor::escalc(measure = "OR", ai = a, bi = pmax(0, n1 - a), ci = c_, di = pmax(0, n2 - c_))$yi)
      } else {
        as.numeric(sf$df_safe[[sf$alias_map$to_safe[[opts$effect_size]]]])
      }
      st_w <- if (identical(analysis_type, "BiBMA")) {
        sf$df_safe[[sf$alias_map$to_safe[[opts$sample_size_group1]]]] + sf$df_safe[[sf$alias_map$to_safe[[opts$sample_size_group2]]]]
      } else {
        1 / pmax(as.numeric(sf$df_safe[[sf$alias_map$to_safe[[opts$effect_size_standard_error]]]])^2, 1e-8)
      }
      if (!identical(tf, "none")) st_y <- ma_apply_transform(st_y, tf)
      st_df <- data.frame(
        x = if (is_cat) as.character(sf$df_safe[[safe_x]]) else as.numeric(sf$df_safe[[safe_x]]),
        y = st_y, weight = st_w, `_row_id` = sf$row_ids,
        stringsAsFactors = FALSE, check.names = FALSE
      )
      bp <- ma_plot_bubble(
        studies_df     = st_df,
        pred_df        = pred_df,
        x_label        = x_disp,
        y_label        = "Effect Size",
        is_categorical = is_cat,
        x_order        = if (is_cat) levels(sf$df_safe[[safe_x]]) else NULL,
        show_bubbles   = isTRUE(opts$bubble_plot_bubbles),
        show_ci        = isTRUE(opts$bubble_plot_confidence_intervals),
        show_pi        = FALSE,
        palette        = opts$color_palette %||% "colorblind",
        legend_pos     = opts$bubble_plot_legend_position %||% "right",
        title          = paste0("Bubble Plot: ", x_disp)
      )
      report$plot(ma_slug_id(c("bubble", x_disp), "p"), paste0("Bubble Plot: ", x_disp), bp)
    }
  }

  # 10. MCMC Diagnostics Section (Table + Trace / Autocorrelation / Density Plots)
  want_diag <- isTRUE(opts$mcmc_diagnostics_overview_table) ||
    isTRUE(opts$mcmc_diagnostics_plot_effect_size) ||
    isTRUE(opts$mcmc_diagnostics_plot_heterogeneity) ||
    (is_metareg && isTRUE(opts$mcmc_diagnostics_plot_moderation)) ||
    (has_wf && isTRUE(opts$mcmc_diagnostics_plot_weights)) ||
    (.p3_robma_has_bias_type(opts, analysis_type, "pet") && isTRUE(opts$mcmc_diagnostics_plot_pet)) ||
    (.p3_robma_has_bias_type(opts, analysis_type, "peese") && isTRUE(opts$mcmc_diagnostics_plot_peese))

  if (want_diag) {
    diag_sec <- jaspNg::jasp_report()

    if (isTRUE(opts$mcmc_diagnostics_overview_table)) {
      d_rows <- list()
      for (sf in valid_fits) {
        sd_all <- .p3_robma_summary(sf$fit, include_mcmc_diagnostics = TRUE)
        for (tb in c("estimates", "estimates_mods", "estimates_bias")) {
          mat <- sd_all[[tb]]
          if (.p3_has_rows(mat)) {
            d_rows[[length(d_rows) + 1L]] <- data.frame(
              par           = vapply(rownames(mat), .p3_robma_decode_var_name, character(1L),
                                     alias_map = sf$alias_map, data = data, is_metareg = is_metareg, USE.NAMES = FALSE),
              subgroup      = sf$subgroup,
              mcmc_error    = as.numeric(mat[["MCMC_error"]]),
              mcmc_sd_error = as.numeric(mat[["MCMC_SD_error"]]),
              ess           = suppressWarnings(as.integer(round(as.numeric(mat[["ESS"]])))),
              r_hat         = as.numeric(mat[["R_hat"]]),
              stringsAsFactors = FALSE
            )
          }
        }
      }
      d_df <- ma_safe_rbind(d_rows)
      d_cols <- list(jaspNg::jasp_col("par", "", "string"))
      if (has_sg) d_cols[[length(d_cols) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
      d_cols <- c(d_cols, list(
        jaspNg::jasp_col("mcmc_error",    "MCMC error",    "number"),
        jaspNg::jasp_col("mcmc_sd_error", "MCMC error/SD", "number"),
        jaspNg::jasp_col("ess",           "ESS",           "int"),
        jaspNg::jasp_col("r_hat",         "R-hat",         "number")
      ))
      diag_sec$table(
        id      = "diagnostics_summary",
        title   = "Diagnostics Summary",
        columns = d_cols,
        rows    = ma_df_to_rows(d_df, vapply(d_cols, `[[`, character(1L), "key"))
      )
    }

    want_trace <- isTRUE(opts$mcmc_diagnostics_plot_type_trace)
    want_acf   <- isTRUE(opts$mcmc_diagnostics_plot_type_autocorrelation)
    want_dens  <- isTRUE(opts$mcmc_diagnostics_plot_type_posterior_samples_density)

    if (want_trace || want_acf || want_dens) {
      for (nm in names(valid_fits)) {
        sf <- valid_fits[[nm]]
        arr <- tryCatch(RoBMA::as_draws_array(sf$fit), error = function(e) NULL)
        if (is.null(arr)) next
        vnames <- dimnames(arr)[[3L]]
        sg_suf <- if (has_sg) paste0(" (", sf$subgroup, ")") else ""

        targets <- list()
        if (isTRUE(opts$mcmc_diagnostics_plot_effect_size)) {
          k <- intersect(c("mu", "mu_intercept"), vnames)
          if (length(k) > 0L) targets[[length(targets) + 1L]] <- list(var = k[1L], slug = "mu", lbl = if (is_metareg) "Intercept" else "\u03bc")
        }
        if (isTRUE(opts$mcmc_diagnostics_plot_heterogeneity) && "tau" %in% vnames) {
          targets[[length(targets) + 1L]] <- list(var = "tau", slug = "tau", lbl = "\u03c4")
        }
        if (is_metareg && isTRUE(opts$mcmc_diagnostics_plot_moderation)) {
          mod_vars <- grep("^mu_", vnames, value = TRUE)
          mod_vars <- mod_vars[!grepl("_indicator$|^mu_intercept$", mod_vars)]
          for (mv in mod_vars) {
            base_nm <- sub("^mu_", "", mv)
            dec_lbl <- .p3_robma_decode_var_name(base_nm, sf$alias_map, data, TRUE)
            targets[[length(targets) + 1L]] <- list(var = mv, slug = paste0("mod_", dec_lbl), lbl = dec_lbl)
          }
        }
        if (has_wf && isTRUE(opts$mcmc_diagnostics_plot_weights)) {
          w_vars <- grep("^omega\\[", vnames, value = TRUE)
          for (wv in w_vars) targets[[length(targets) + 1L]] <- list(var = wv, slug = wv, lbl = wv)
        }
        if (.p3_robma_has_bias_type(opts, analysis_type, "pet") && isTRUE(opts$mcmc_diagnostics_plot_pet) && "PET" %in% vnames) {
          targets[[length(targets) + 1L]] <- list(var = "PET", slug = "pet", lbl = "PET")
        }
        if (.p3_robma_has_bias_type(opts, analysis_type, "peese") && isTRUE(opts$mcmc_diagnostics_plot_peese) && "PEESE" %in% vnames) {
          targets[[length(targets) + 1L]] <- list(var = "PEESE", slug = "peese", lbl = "PEESE")
        }

        for (tg in targets) {
          cmat <- matrix(arr[, , tg$var], nrow = dim(arr)[1L], ncol = dim(arr)[2L])
          if (want_trace) {
            ttl <- paste0("Trace Plot: ", tg$lbl, sg_suf)
            sp <- .p3_plot_mcmc_trace(cmat, tg$lbl, ttl)
            if (!is.null(sp)) diag_sec$plot(ma_slug_id(c("diag_trace", tg$slug, nm), "p"), ttl, sp)
          }
          if (want_acf) {
            ttl <- paste0("Autocorrelation Plot: ", tg$lbl, sg_suf)
            sp <- .p3_plot_mcmc_acf(cmat, tg$lbl, max_lag = 25L, title = ttl)
            if (!is.null(sp)) diag_sec$plot(ma_slug_id(c("diag_acf", tg$slug, nm), "p"), ttl, sp)
          }
          if (want_dens) {
            ttl <- paste0("Density Plot: ", tg$lbl, sg_suf)
            sp <- .p3_plot_mcmc_density(cmat, tg$lbl, ttl)
            if (!is.null(sp)) diag_sec$plot(ma_slug_id(c("diag_dens", tg$slug, nm), "p"), ttl, sp)
          }
        }
      }
    }
    .p3_flush_section(report, "diagnostics", "MCMC Diagnostics", diag_sec)
  }

  # 11. Optional RoBMA R Code display
  if (isTRUE(opts$show_robma_r_code)) {
    report$code(
      id       = "robma_r_code",
      content  = .p3_robma_make_r_code(data, opts, analysis_type),
      language = "r",
      title    = "RoBMA R Code"
    )
  }

  report
}
