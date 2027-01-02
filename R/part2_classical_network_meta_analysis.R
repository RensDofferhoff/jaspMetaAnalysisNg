# Classical Network Meta-Analysis
# (`ClassicalNetworkMetaAnalysis` -> `meta_analysis_classical_network_meta_analysis`)
# Ported from jaspMetaAnalysis PR #506 (`classicalnetworkmetaanalysis*.R`) using
# `netmeta >= 3.7-0`, `meta`, and `metafor` with theme-free Vega-Lite v6 plots
# (network geometry graph, forest plots, rankogram, net heat matrix, comparison-adjusted funnel).
# ZERO `ggplot2`, ZERO `jaspBase`, ZERO `jaspGraphs`, ZERO graphics device leaks.

NMA_INTERACTION_ITEM_SCHEMA <- jaspNg::jasp_options(
  value   = jaspNg::opt_any(default = ""),
  include = jaspNg::opt_bool(default = FALSE)
)

ClassicalNetworkMetaAnalysisOptions <- do.call(
  jaspNg::jasp_options,
  c(
    list(
      # VariablesForm (ClassicalNetworkMetaAnalysis.qml)
      outcome_type                    = jaspNg::opt_enum(c("binary", "continuous", "incidenceRate", "effectSizeAndStandardError"), default = "effectSizeAndStandardError"),
      effect_size_measure             = jaspNg::opt_enum(c("general", "OR", "RR", "RD", "ASD", "MD", "SMD", "ROM", "IRR", "IRD", "IRSD", "ZCOR", "HR"), default = "general"),
      arm_effect_size_measure         = jaspNg::opt_enum(c("general", "MN", "MNLN", "PR", "PLN", "PLO", "IR", "IRLN"), default = "general"),
      effect_size                     = jaspNg::opt_var(default = NULL),
      effect_size_standard_error      = jaspNg::opt_var(default = NULL),
      treatment1                      = jaspNg::opt_var(default = NULL),
      treatment2                      = jaspNg::opt_var(default = NULL),
      treatment                       = jaspNg::opt_var(default = NULL),
      events_arm                      = jaspNg::opt_var(default = NULL),
      mean_arm                        = jaspNg::opt_var(default = NULL),
      standard_deviation_arm          = jaspNg::opt_var(default = NULL),
      sample_size_arm                 = jaspNg::opt_var(default = NULL),
      person_time_arm                 = jaspNg::opt_var(default = NULL),
      effect_size_arm                 = jaspNg::opt_var(default = NULL),
      effect_size_standard_error_arm  = jaspNg::opt_var(default = NULL),
      study_id                        = jaspNg::opt_var(default = NULL),
      pooling_method                  = jaspNg::opt_enum(c("inverseVariance", "mantelHaenszel", "nonCentralHypergeometric", "penalizedLogisticRegression"), default = "inverseVariance"),
      method                          = jaspNg::opt_enum(MA_OPT_METHOD_CHOICES, default = "derSimonianLaird"),
      fixed_effect_test               = jaspNg::opt_enum(c("z", "t"), default = "z"),
      component_variables             = jaspNg::opt_vars(default = character(0)),
      predictors                      = jaspNg::opt_var(default = NULL),
      subgroup                        = jaspNg::opt_var(default = NULL),

      # Data format & model (ClassicalNetworkMetaAnalysis.qml)
      data_format                     = jaspNg::opt_enum(c("contrastBased", "armBased"), default = "contrastBased"),
      input_summary                   = jaspNg::opt_bool(default = FALSE),
      reference_treatment             = jaspNg::opt_string(default = ""),
      beneficial_effect               = jaspNg::opt_enum(c("negative", "positive"), default = "negative"),
      network_model                   = jaspNg::opt_string(default = "standard"),
      metaregression_assumption       = jaspNg::opt_enum(c("independent", "common"), default = "independent"),
      component_specification         = jaspNg::opt_enum(c("splitNames", "indicators"), default = "splitNames"),
      component_separator             = jaspNg::opt_string(default = "+"),
      component_inactive_treatment    = jaspNg::opt_string(default = ""),
      component_interactions          = jaspNg::opt_list(default = list(), item_schema = NMA_INTERACTION_ITEM_SCHEMA),

      # NMA-specific Statistics options (ClassicalMetaAnalysisStatistics.qml)
      treatment_effects               = jaspNg::opt_bool(default = TRUE),
      treatment_effects_comparisons   = jaspNg::opt_enum(c("versusReference", "allPairwise"), default = "versusReference"),
      league_table                    = jaspNg::opt_bool(default = FALSE),
      league_table_order              = jaspNg::opt_enum(c("treatmentOrder", "ranking"), default = "treatmentOrder"),
      league_table_direct_estimates   = jaspNg::opt_bool(default = TRUE),
      league_table_confidence_intervals = jaspNg::opt_bool(default = TRUE),
      component_effects               = jaspNg::opt_bool(default = TRUE),

      # Ranking (NetworkMetaAnalysisRanking.qml)
      ranking_table                   = jaspNg::opt_bool(default = FALSE),
      ranking_p_score                 = jaspNg::opt_bool(default = TRUE, alias = "rankingPScore"),
      ranking_sucra                   = jaspNg::opt_bool(default = TRUE),
      ranking_probability_of_being_best = jaspNg::opt_bool(default = TRUE),
      ranking_mean_rank               = jaspNg::opt_bool(default = TRUE),
      ranking_median_rank             = jaspNg::opt_bool(default = TRUE),
      rankogram                       = jaspNg::opt_bool(default = FALSE),
      rankogram_cumulative            = jaspNg::opt_bool(default = FALSE),

      # Forest plot (NetworkMetaAnalysisForestPlot.qml + ForestPlotSettings.qml)
      forest_plot                     = jaspNg::opt_bool(default = FALSE),
      forest_plot_comparisons         = jaspNg::opt_enum(c("versusReference", "allPairwise"), default = "versusReference"),
      forest_plot_order               = jaspNg::opt_enum(c("treatmentOrder", "effectSize", "ranking"), default = "treatmentOrder"),
      component_forest_plot           = jaspNg::opt_bool(default = FALSE),

      # Network plot (NetworkMetaAnalysisNetworkPlot.qml)
      network_plot                    = jaspNg::opt_bool(default = TRUE),
      network_plot_layout             = jaspNg::opt_enum(c("circle", "optimal", "stress"), default = "circle"),
      network_plot_edge_width         = jaspNg::opt_enum(c("numberOfStudies", "inverseStandardError", "equal"), default = "numberOfStudies"),
      network_plot_node_size          = jaspNg::opt_enum(c("equal", "numberOfStudies", "sampleSize"), default = "equal"),
      network_plot_number_of_studies  = jaspNg::opt_bool(default = FALSE),
      network_plot_multi_arm_studies  = jaspNg::opt_bool(default = FALSE),
      network_plot_size_nodes         = jaspNg::opt_number(default = 1.0, min = 0),
      network_plot_size_edges         = jaspNg::opt_number(default = 1.0, min = 0),
      network_plot_size_text          = jaspNg::opt_number(default = 1.0, min = 0),

      # Inconsistency (NetworkMetaAnalysisInconsistency.qml)
      design_decomposition            = jaspNg::opt_bool(default = FALSE),
      net_heat_plot                   = jaspNg::opt_bool(default = FALSE),
      direct_indirect_evidence        = jaspNg::opt_bool(default = FALSE),
      direct_indirect_evidence_method = jaspNg::opt_enum(c("backCalculation", "sidde"), default = "backCalculation"),
      direct_indirect_evidence_show   = jaspNg::opt_enum(c("all", "both", "withDirect"), default = "all"),
      direct_indirect_evidence_forest_plot = jaspNg::opt_bool(default = FALSE),

      # Small-study effects (NetworkMetaAnalysisSmallStudyEffects.qml)
      funnel_plot                     = jaspNg::opt_bool(default = FALSE),
      funnel_plot_pseudo_confidence_intervals = jaspNg::opt_bool(default = TRUE),
      funnel_plot_asymmetry_tests_weighted_regression = jaspNg::opt_bool(default = FALSE),
      funnel_plot_asymmetry_tests_rank_correlation    = jaspNg::opt_bool(default = FALSE),
      funnel_plot_asymmetry_tests_thompson_sharp      = jaspNg::opt_bool(default = FALSE),
      funnel_plot_treatment_order     = jaspNg::opt_enum(c("referenceFirst", "custom"), default = "referenceFirst"),
      funnel_plot_treatment_order_custom = jaspNg::opt_any(default = character(0)),

      # Evidence structure (NetworkMetaAnalysisEvidence.qml)
      direct_evidence_proportion      = jaspNg::opt_bool(default = FALSE),
      contribution_matrix             = jaspNg::opt_bool(default = FALSE),
      contribution_matrix_method      = jaspNg::opt_enum(c("shortestPath", "randomWalk", "pseudoinverse"), default = "shortestPath"),
      study_impact                    = jaspNg::opt_bool(default = FALSE),
      pairwise_meta_analyses          = jaspNg::opt_bool(default = FALSE),

      # Advanced (NetworkMetaAnalysisAdvanced.qml)
      show_netmeta_r_code             = jaspNg::opt_bool(default = FALSE, alias = "showNetmetaRCode"),
      include_full_dataset_in_subgroup_analysis = jaspNg::opt_bool(default = FALSE),
      advanced_multi_arm_tolerance    = jaspNg::opt_number(default = 0.001, min = 0),
      league_table_decimals           = jaspNg::opt_int(default = 2L, min = 0L, max = 10L),
      ranking_number_of_simulations   = jaspNg::opt_int(default = 1000L, min = 100L, max = 100000L),
      set_seed                        = jaspNg::opt_bool(default = FALSE),
      seed                            = jaspNg::opt_int(default = 1L),
      fix_parameters_tau2             = jaspNg::opt_bool(default = FALSE),
      fix_parameters_tau2_value       = jaspNg::opt_formula(default = 1.0, min = 0),
      advanced_add                    = jaspNg::opt_number(default = 0.5, min = 0),
      advanced_to                     = jaspNg::opt_enum(c("all", "onlyZero", "ifAnyZero", "none"), default = "onlyZero"),
      advanced_drop_studies_with_no_cases_or_events = jaspNg::opt_enum(c("yes", "no"), default = "yes")
    ),
    ma_opts_statistics_section(default_i2 = TRUE),
    ma_opts_forest_section()
  )
)

# ── 1. Option & Readiness Helpers ─────────────────────────────────────────────

.nma_is_arm <- function(opts) identical(opts$data_format, "armBased")
.nma_is_comp <- function(opts) identical(opts$network_model, "component")
.nma_comp_mode <- function(opts) {
  if (.nma_is_arm(opts) && identical(opts$component_specification, "indicators")) "indicators" else "splitNames"
}

.nma_pooling <- function(opts) {
  if (.nma_is_arm(opts) && identical(opts$outcome_type, "binary") && identical(opts$effect_size_measure, "OR")) {
    as.character(opts$pooling_method %||% "inverseVariance")[1L]
  } else {
    "inverseVariance"
  }
}

.nma_is_count_based <- function(opts) !identical(.nma_pooling(opts), "inverseVariance")

.nma_is_random <- function(opts) {
  !identical(opts$method, "equalEffects") && !(.nma_pooling(opts) %in% c("mantelHaenszel", "nonCentralHypergeometric"))
}

.nma_method_tau <- function(opts) {
  switch(
    as.character(opts$method %||% "derSimonianLaird")[1L],
    restrictedML      = "REML",
    maximumLikelihood = "ML",
    derSimonianLaird  = "DL",
    "DL"
  )
}

.nma_small_values <- function(opts) {
  if (identical(opts$beneficial_effect, "negative")) "desirable" else "undesirable"
}

.nma_eff_measure <- function(opts) {
  if (.nma_is_arm(opts) && identical(opts$outcome_type, "effectSizeAndStandardError")) {
    mp <- c(MN = "MD", MNLN = "ROM", PR = "RD", PLN = "RR", PLO = "OR", IR = "IRD", IRLN = "IRR", general = "general")
    return(unname(mp[as.character(opts$arm_effect_size_measure %||% "general")[1L]]))
  }
  as.character(opts$effect_size_measure %||% "general")[1L]
}

.nma_arm_outcome_cols <- function(opts) {
  switch(
    as.character(opts$outcome_type %||% "effectSizeAndStandardError")[1L],
    binary                     = c(opts$events_arm, opts$sample_size_arm),
    continuous                 = c(opts$mean_arm, opts$standard_deviation_arm, opts$sample_size_arm),
    incidenceRate              = c(opts$events_arm, opts$person_time_arm),
    effectSizeAndStandardError = c(opts$effect_size_arm, opts$effect_size_standard_error_arm),
    character(0)
  )
}

.nma_is_ready <- function(opts) {
  if (!ma_nonempty_str(opts$study_id)) return(FALSE)
  if (.nma_is_comp(opts) && identical(.nma_comp_mode(opts), "indicators") &&
      length(opts$component_variables %||% character(0)) == 0L) {
    return(FALSE)
  }
  req <- if (.nma_is_arm(opts)) {
    c(opts$treatment, .nma_arm_outcome_cols(opts))
  } else {
    c(opts$effect_size, opts$effect_size_standard_error, opts$treatment1, opts$treatment2)
  }
  length(req) > 0L && all(vapply(req, ma_nonempty_str, logical(1L)))
}

.nma_uses_predictor <- function(opts) {
  ma_nonempty_str(opts$predictors) && !.nma_is_comp(opts) && !.nma_is_count_based(opts)
}

.nma_eff_elem <- function(fit) if (isTRUE(fit$random)) "random" else "common"
.nma_is_random_fit <- function(fit) !is.null(fit) && isTRUE(fit$random) && !inherits(fit, "netmetabin")
.nma_is_test_fit <- function(fit) .nma_is_random_fit(fit) && identical(fit$method.random.ci, "t-dist") && isTRUE(fit$df.Q > 0)
.nma_has_pi <- function(fit) .nma_is_random_fit(fit) && !inherits(fit, "netcomb") && isTRUE(fit$df.Q >= 2)
.nma_sep <- function(fit) fit$sep.trts %||% ":"

.nma_comp_pairs <- function(comparisons, treatments, sep = ":") {
  cands <- expand.grid(first = treatments, second = treatments, stringsAsFactors = FALSE)
  cands <- cands[cands$first != cands$second, , drop = FALSE]
  idx <- match(comparisons, paste(cands$first, cands$second, sep = sep))
  data.frame(first = cands$first[idx], second = cands$second[idx], stringsAsFactors = FALSE)
}

.nma_comp_labels <- function(comparisons, treatments, sep = ":", reference = NULL) {
  pairs <- .nma_comp_pairs(comparisons, treatments, sep)
  unm <- is.na(pairs$first)
  if (!is.null(reference)) {
    sw <- !unm & pairs$first == reference
    f0 <- pairs$first
    pairs$first[sw] <- pairs$second[sw]
    pairs$second[sw] <- f0[sw]
  }
  lbls <- sprintf("%s vs. %s", pairs$first, pairs$second)
  lbls[unm] <- gsub(sep, " vs. ", comparisons[unm], fixed = TRUE)
  lbls
}

.nma_capture_call <- function(expr) {
  warns <- character(0)
  res <- jaspNg::jasp_with_sandbox_guards(
    tryCatch(
      withCallingHandlers(
        expr,
        warning = function(w) {
          warns <<- c(warns, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) list(.nma_err = conditionMessage(e))
    ),
    single_core = FALSE, null_device = FALSE, quiet = TRUE
  )
  list(value = res, warnings = unique(warns))
}

.nma_extract_custom_order <- function(x) {
  if (is.null(x)) return(character(0))
  v <- if (is.list(x) && "value" %in% names(x)) unlist(x$value, use.names = FALSE) else unlist(x, use.names = FALSE)
  v <- as.character(v)
  v[!is.na(v) & nzchar(v)]
}

.nma_extract_comp_interactions <- function(opts_list) {
  rows <- opts_list$component_interactions %||% list()
  out <- character(0)
  for (r in rows) {
    rl <- as.list(r)
    if (isTRUE(rl$include)) {
      v <- paste(as.character(unlist(rl$value, use.names = FALSE)), collapse = ":")
      if (nzchar(v)) out <- c(out, v)
    }
  }
  out
}

.nma_estimable_contrasts <- function(fit) {
  C_mat <- fit$C.matrix
  X_mat <- fit$X.matrix
  if (is.null(C_mat) || is.null(X_mat)) {
    trts <- fit$trts
    m <- matrix(TRUE, length(trts), length(trts), dimnames = list(trts, trts))
    return(m)
  }
  sv <- svd(X_mat)
  rs <- sv$v[, sv$d > 1e-10 * max(sv$d), drop = FALSE]
  resid_proj <- diag(ncol(X_mat)) - tcrossprod(rs)
  dist_m <- as.matrix(stats::dist(C_mat %*% resid_proj))
  size_m <- as.matrix(stats::dist(C_mat))
  dist_m <= 1e-8 * pmax(1, size_m)
}

.nma_mask_not_estimable <- function(fit, estimable) {
  for (el in c("common", "random")) {
    for (nm in c("TE", "seTE", "lower", "upper", "statistic", "pval")) {
      val <- fit[[paste0(nm, ".", el)]]
      if (is.null(val)) next
      val[!estimable[rownames(val), colnames(val)]] <- NA_real_
      fit[[paste0(nm, ".", el)]] <- val
    }
  }
  fit
}

# ── 2. Cached Fitting & Follow-Up Computation Steps ───────────────────────────

nma_fit_scope_step <- jaspNg::jasp_step(cache = "auto", max_rows = 500000L) %jasp%
  function(view, fit_opts, sg_col, sg_level, col_disp_map) {
    df_full <- view$to_data_frame(include_row_id = FALSE)

    keep_sg <- rep(TRUE, nrow(df_full))
    sg_lbl <- "Full dataset"
    is_full <- TRUE
    if (ma_nonempty_str(sg_col) && !is.null(sg_level) && sg_col %in% names(df_full)) {
      sv <- as.character(df_full[[sg_col]])
      keep_sg <- !is.na(sv) & sv == as.character(sg_level)
      sg_lbl <- as.character(sg_level)
      is_full <- FALSE
    }

    df <- df_full[keep_sg, , drop = FALSE]

    # Complete-case filtering across required modeling columns
    is_arm <- identical(fit_opts$data_format, "armBased")
    is_comp <- identical(fit_opts$network_model, "component")
    comp_mode <- if (is_arm && identical(fit_opts$component_specification, "indicators")) "indicators" else "splitNames"
    pooling <- if (is_arm && identical(fit_opts$outcome_type, "binary") && identical(fit_opts$effect_size_measure, "OR")) {
      fit_opts$pooling_method
    } else {
      "inverseVariance"
    }
    is_count <- !identical(pooling, "inverseVariance")

    num_cols <- if (is_arm) {
      switch(
        fit_opts$outcome_type,
        binary                     = c(fit_opts$events_arm, fit_opts$sample_size_arm),
        continuous                 = c(fit_opts$mean_arm, fit_opts$standard_deviation_arm, fit_opts$sample_size_arm),
        incidenceRate              = c(fit_opts$events_arm, fit_opts$person_time_arm),
        effectSizeAndStandardError = c(fit_opts$effect_size_arm, fit_opts$effect_size_standard_error_arm)
      )
    } else {
      c(fit_opts$effect_size, fit_opts$effect_size_standard_error)
    }
    trt_cols <- if (is_arm) fit_opts$treatment else c(fit_opts$treatment1, fit_opts$treatment2)
    req_cols <- unique(c(
      fit_opts$study_id, trt_cols, num_cols,
      if (is_comp && identical(comp_mode, "indicators")) fit_opts$component_variables,
      if (ma_nonempty_str(fit_opts$predictors) && !is_comp && !is_count) fit_opts$predictors
    ))
    req_cols <- intersect(req_cols, names(df))

    for (nc in intersect(num_cols, names(df))) df[[nc]] <- ma_to_numeric(df[[nc]])
    if (is_comp && identical(comp_mode, "indicators")) {
      for (cv in intersect(fit_opts$component_variables, names(df))) df[[cv]] <- ma_to_numeric(df[[cv]])
    }

    cc_mask <- stats::complete.cases(df[, req_cols, drop = FALSE])
    n_omitted <- as.integer(sum(!cc_mask))
    df <- droplevels(df[cc_mask, , drop = FALSE])
    if (nrow(df) < 2L) {
      return(list(error = "Fewer than two complete observations.", subgroup = sg_lbl, full = is_full,
                  n_omitted = n_omitted, fit = NULL, std_fit = NULL))
    }

    # Basic validation matching .nmaCheckErrors
    if (identical(fit_opts$method, "randomEffects") && !identical(pooling, "penalizedLogisticRegression")) {
      return(list(error = "Random Effects (dispersion) is only available for penalized logistic regression.",
                  subgroup = sg_lbl, full = is_full, n_omitted = n_omitted, fit = NULL, std_fit = NULL))
    }

    for (nc in num_cols) {
      if (any(!is.finite(df[[nc]]))) {
        return(list(error = sprintf("Variable '%s' contains infinite values.", col_disp_map[[nc]] %||% nc),
                    subgroup = sg_lbl, full = is_full, n_omitted = n_omitted, fit = NULL, std_fit = NULL))
      }
    }

    studs <- as.character(df[[fit_opts$study_id]])
    if (!is_arm) {
      if (any(df[[fit_opts$effect_size_standard_error]] <= 0)) {
        return(list(error = "Standard errors must be strictly positive.",
                    subgroup = sg_lbl, full = is_full, n_omitted = n_omitted, fit = NULL, std_fit = NULL))
      }
      t1 <- as.character(df[[fit_opts$treatment1]])
      t2 <- as.character(df[[fit_opts$treatment2]])
      if (length(unique(c(t1, t2))) < 2L) {
        return(list(error = "The network meta-analysis requires at least two different treatments.",
                    subgroup = sg_lbl, full = is_full, n_omitted = n_omitted, fit = NULL, std_fit = NULL))
      }
      if (any(t1 == t2)) {
        return(list(error = "The two treatments of a comparison must differ.",
                    subgroup = sg_lbl, full = is_full, n_omitted = n_omitted, fit = NULL, std_fit = NULL))
      }
    } else {
      t_vec <- as.character(df[[fit_opts$treatment]])
      if (length(unique(t_vec)) < 2L) {
        return(list(error = "The network meta-analysis requires at least two different treatments.",
                    subgroup = sg_lbl, full = is_full, n_omitted = n_omitted, fit = NULL, std_fit = NULL))
      }
      if (anyDuplicated(data.frame(s = studs, t = t_vec))) {
        return(list(error = "Each treatment can appear in a study only once.",
                    subgroup = sg_lbl, full = is_full, n_omitted = n_omitted, fit = NULL, std_fit = NULL))
      }
      if (identical(fit_opts$outcome_type, "binary")) {
        ev <- df[[fit_opts$events_arm]]; nn <- df[[fit_opts$sample_size_arm]]
        if (any(ev < 0) || any(nn <= 0) || any(ev > nn)) {
          return(list(error = "Binary arm events must be non-negative and not exceed positive sample sizes.",
                      subgroup = sg_lbl, full = is_full, n_omitted = n_omitted, fit = NULL, std_fit = NULL))
        }
      }
    }

    # Check study-level predictor constancy
    if (ma_nonempty_str(fit_opts$predictors) && !is_comp && !is_count && fit_opts$predictors %in% names(df)) {
      pv <- as.character(df[[fit_opts$predictors]])
      if (any(tapply(pv, studs, function(x) length(unique(x)) > 1L))) {
        return(list(error = sprintf("The predictor '%s' is not constant within studies.", col_disp_map[[fit_opts$predictors]] %||% fit_opts$predictors),
                    subgroup = sg_lbl, full = is_full, n_omitted = n_omitted, fit = NULL, std_fit = NULL))
      }
    }

    eff_sm <- .nma_eff_measure(fit_opts)
    sm_arg <- if (identical(eff_sm, "general")) list() else list(sm = eff_sm)
    ci_lvl <- ma_ci_level(fit_opts$confidence_intervals_level %||% 0.95)
    is_rnd <- .nma_is_random(fit_opts)

    pw <- NULL
    all_warns <- character(0)
    if (is_arm) {
      pw_args <- list(treat = as.character(df[[fit_opts$treatment]]), studlab = studs)
      if (identical(fit_opts$outcome_type, "binary")) {
        pw_args$event <- df[[fit_opts$events_arm]]
        pw_args$n     <- df[[fit_opts$sample_size_arm]]
      } else if (identical(fit_opts$outcome_type, "continuous")) {
        pw_args$mean <- df[[fit_opts$mean_arm]]
        pw_args$sd   <- df[[fit_opts$standard_deviation_arm]]
        pw_args$n    <- df[[fit_opts$sample_size_arm]]
      } else if (identical(fit_opts$outcome_type, "incidenceRate")) {
        pw_args$event <- df[[fit_opts$events_arm]]
        pw_args$time  <- df[[fit_opts$person_time_arm]]
      } else {
        pw_args$TE   <- df[[fit_opts$effect_size_arm]]
        pw_args$seTE <- df[[fit_opts$effect_size_standard_error_arm]]
      }
      pw_args <- c(pw_args, sm_arg)
      if (fit_opts$outcome_type %in% c("binary", "incidenceRate")) {
        pw_args$incr        <- if (identical(fit_opts$advanced_to, "none")) 0 else as.numeric(fit_opts$advanced_add)
        pw_args$method.incr <- ma_to_metafor_zero_rule(fit_opts$advanced_to)
        pw_args$allstudies  <- identical(fit_opts$advanced_drop_studies_with_no_cases_or_events, "no")
      }
      cap_pw <- .nma_capture_call(do.call(meta::pairwise, pw_args))
      all_warns <- c(all_warns, cap_pw$warnings)
      if (is.list(cap_pw$value) && !is.null(cap_pw$value$.nma_err)) {
        return(list(error = cap_pw$value$.nma_err, subgroup = sg_lbl, full = is_full,
                    n_omitted = n_omitted, fit = NULL, std_fit = NULL, warnings = all_warns))
      }
      pw <- cap_pw$value
    }

    # Retained treatments & connection check
    ret_trts <- if (!is_arm) {
      unique(c(as.character(df[[fit_opts$treatment1]]), as.character(df[[fit_opts$treatment2]])))
    } else if (identical(pooling, "inverseVariance")) {
      ok_p <- is.finite(pw$TE) & is.finite(pw$seTE) & pw$seTE > 0
      unique(as.character(c(pw$treat1[ok_p], pw$treat2[ok_p])))
    } else if (identical(pooling, "penalizedLogisticRegression")) {
      unique(as.character(c(pw$treat1, pw$treat2)))
    } else {
      sevs <- tapply(pw$event1 + pw$event2, as.character(pw$studlab), sum)
      ok_p <- sevs[as.character(pw$studlab)] > 0
      unique(as.character(c(pw$treat1[ok_p], pw$treat2[ok_p])))
    }

    ref_use <- if (ma_nonempty_str(fit_opts$reference_treatment) && fit_opts$reference_treatment %in% ret_trts) {
      fit_opts$reference_treatment
    } else {
      NULL
    }

    conn_cap <- if (!is_arm) {
      .nma_capture_call(netmeta::netconnection(
        treat1 = as.character(df[[fit_opts$treatment1]]),
        treat2 = as.character(df[[fit_opts$treatment2]]),
        studlab = studs
      ))
    } else {
      .nma_capture_call(if (is_count) netmeta::netconnection(pw, drop.NA = FALSE) else netmeta::netconnection(pw))
    }
    conn <- if (is.list(conn_cap$value) && !is.null(conn_cap$value$.nma_err)) NULL else conn_cap$value
    is_disconn <- !is.null(conn) && isTRUE(conn$n.subnets > 1L)

    build_model_args <- function(netmetabin, ref_g) {
      a <- list(common = !is_rnd, random = is_rnd, level.ma = ci_lvl,
                tol.multiarm = as.numeric(fit_opts$advanced_multi_arm_tolerance),
                backtransf = FALSE)
      if (!is.null(ref_g)) a$reference.group <- ref_g
      if (netmetabin) {
        a$prediction <- FALSE
      } else if (is_rnd) {
        a$method.tau <- .nma_method_tau(fit_opts)
        a$method.random.ci <- if (identical(fit_opts$fixed_effect_test, "t")) "t-dist" else "classic"
        a$prediction <- TRUE
        a$level.predict <- ci_lvl
        if (isTRUE(fit_opts$fix_parameters_tau2)) {
          t2v <- as.numeric(fit_opts$fix_parameters_tau2_value)
          if (is.finite(t2v) && t2v >= 0) a$tau.preset <- sqrt(t2v)
        }
      }
      a
    }

    std_fit <- NULL
    std_err <- NULL
    if (is_disconn) {
      subs <- sort(unique(conn$subnet))
      sub_txt <- vapply(seq_along(subs), function(ii) {
        r <- conn$subnet == subs[ii]
        paste0("(", ii, ") ", paste(sort(unique(c(conn$treat1[r], conn$treat2[r]))), collapse = ", "))
      }, character(1L))
      std_err <- sprintf("The network is disconnected: it consists of %d separate subnetworks, %s.",
                         length(subs), paste(sub_txt, collapse = "; "))
      if (!is_count) std_err <- paste(std_err, "A component network meta-analysis can analyse disconnected networks.")
    } else if (identical(pooling, "penalizedLogisticRegression") && length(ret_trts) < 3L) {
      std_err <- "Penalized logistic regression requires at least three treatments."
    } else {
      run_std <- function(ref_g) {
        if (!is_arm) {
          args <- c(list(
            TE      = df[[fit_opts$effect_size]],
            seTE    = df[[fit_opts$effect_size_standard_error]],
            treat1  = as.character(df[[fit_opts$treatment1]]),
            treat2  = as.character(df[[fit_opts$treatment2]]),
            studlab = studs
          ), sm_arg, build_model_args(FALSE, ref_g))
          .nma_capture_call(do.call(netmeta::netmeta, args))
        } else if (identical(pooling, "inverseVariance")) {
          args <- c(list(pw), build_model_args(FALSE, ref_g))
          .nma_capture_call(do.call(netmeta::netmeta, args))
        } else {
          mcode <- c(mantelHaenszel = "MH", nonCentralHypergeometric = "NCH", penalizedLogisticRegression = "LRP")[[pooling]]
          args <- c(list(pw, method = mcode), build_model_args(TRUE, ref_g))
          .nma_capture_call(do.call(netmeta::netmetabin, args))
        }
      }
      cap_f <- run_std(ref_use)
      all_warns <- c(all_warns, cap_f$warnings)
      if (is.list(cap_f$value) && !is.null(cap_f$value$.nma_err)) {
        std_err <- cap_f$value$.nma_err
      } else {
        std_fit <- cap_f$value
        if (!(std_fit$reference.group %in% std_fit$trts)) {
          cap_f2 <- run_std(std_fit$trts[1L])
          if (!(is.list(cap_f2$value) && !is.null(cap_f2$value$.nma_err))) std_fit <- cap_f2$value
        }
      }
    }

    # Component Network Meta-Analysis (netcomb / discomb)
    final_fit <- std_fit
    final_err <- std_err
    comp_meta <- NULL

    if (is_comp) {
      if (is_count) {
        final_fit <- NULL
        final_err <- "The component model is not available for the selected pooling method."
      } else if (is.null(std_fit) && !is_disconn) {
        final_fit <- NULL
        final_err <- std_err
      } else {
        trts <- if (!is.null(std_fit)) std_fit$trts else sort(ret_trts)
        c_res <- tryCatch({
          dropped <- character(0); inactive <- NULL
          if (identical(comp_mode, "splitNames")) {
            sep_c <- as.character(fit_opts$component_separator %||% "+")[1L]
            if (nchar(sep_c) != 1L) stop("The component separator must be a single character.", call. = FALSE)
            sel_in <- as.character(fit_opts$component_inactive_treatment %||% "")[1L]
            parts <- lapply(strsplit(trts, sep_c, fixed = TRUE), trimws)
            names(parts) <- trts
            if (nzchar(sel_in) && sel_in %in% trts && length(parts[[sel_in]]) != 1L) {
              stop(sprintf("The inactive treatment '%s' must consist of a single component.", sel_in), call. = FALSE)
            }
            comps <- setdiff(sort(unique(unlist(parts))), sel_in)
            inactive <- if (nzchar(sel_in) && sel_in %in% unlist(parts)) sel_in else NULL
            cmat <- t(vapply(parts, function(pt) as.numeric(comps %in% pt), numeric(length(comps))))
            cmat <- matrix(cmat, nrow = length(trts), ncol = length(comps), dimnames = list(trts, comps))
          } else {
            cvars <- fit_opts$component_variables
            tv <- as.character(df[[fit_opts$treatment]])
            cmat <- vapply(cvars, function(cv) {
              vals <- df[[cv]]
              nm <- col_disp_map[[cv]] %||% cv
              if (any(!(vals %in% c(0, 1)))) stop(sprintf("Component indicator '%s' must contain only 0 and 1.", nm), call. = FALSE)
              vapply(trts, function(tr) {
                uv <- unique(vals[tv == tr])
                if (length(uv) != 1L) stop(sprintf("Component indicator '%s' is not constant within treatment '%s'.", nm, tr), call. = FALSE)
                as.numeric(uv)
              }, numeric(1L))
            }, numeric(length(trts)))
            cmat <- matrix(cmat, nrow = length(trts), ncol = length(cvars),
                           dimnames = list(trts, vapply(cvars, function(cv) col_disp_map[[cv]] %||% cv, character(1L))))
            emp <- colSums(cmat) == 0
            dropped <- colnames(cmat)[emp]
            cmat <- cmat[, !emp, drop = FALSE]
            if (ncol(cmat) == 0L) stop("The component indicators are 0 for all treatments.", call. = FALSE)
            if (any(rowSums(cmat) == 0)) inactive <- trts[rowSums(cmat) == 0]
          }

          # Optional interactions (splitNames only)
          if (identical(comp_mode, "splitNames")) {
            sep_c <- as.character(fit_opts$component_separator %||% "+")[1L]
            sel_in <- as.character(fit_opts$component_inactive_treatment %||% "")[1L]
            added_ia <- list()
            for (ia in .nma_extract_comp_interactions(fit_opts)) {
              ic <- setdiff(trimws(strsplit(ia, sep_c, fixed = TRUE)[[1L]]), sel_in)
              if (length(ic) < 2L || !all(ic %in% colnames(cmat))) next
              if (!any(rowSums(cmat[, ic, drop = FALSE]) == length(ic))) next
              s_ic <- sort(ic)
              if (any(vapply(added_ia, identical, logical(1L), s_ic))) next
              added_ia[[length(added_ia) + 1L]] <- s_ic
              cmat <- cbind(cmat, apply(cmat[, ic, drop = FALSE], 1L, prod))
              colnames(cmat)[ncol(cmat)] <- paste(ic, collapse = " * ")
            }
          }
          colnames(cmat) <- make.unique(colnames(cmat))
          list(matrix = cmat, inactive = inactive, dropped = dropped)
        }, error = function(e) list(.c_err = conditionMessage(e)))

        if (!is.null(c_res$.c_err)) {
          final_fit <- NULL; final_err <- c_res$.c_err
        } else {
          c_args <- list(common = !is_rnd, random = is_rnd)
          if (is_rnd && isTRUE(fit_opts$fix_parameters_tau2)) {
            t2v <- as.numeric(fit_opts$fix_parameters_tau2_value)
            if (is.finite(t2v) && t2v >= 0) c_args$tau.preset <- sqrt(t2v)
          }
          if (identical(comp_mode, "splitNames")) {
            c_args$sep.comps <- fit_opts$component_separator
            if (identical(fit_opts$component_separator, "*")) c_args$sep.ia <- ":"
          }
          cap_c <- if (!is_disconn) {
            .nma_capture_call(do.call(netmeta::netcomb, c(list(std_fit, C.matrix = c_res$matrix), c_args)))
          } else {
            ref_c <- if (ma_nonempty_str(fit_opts$reference_treatment) && fit_opts$reference_treatment %in% trts) {
              fit_opts$reference_treatment
            } else if (any(c_res$inactive %in% trts)) {
              c_res$inactive[c_res$inactive %in% trts][1L]
            } else {
              trts[1L]
            }
            dc_base <- c(c_args, list(
              level.ma = ci_lvl, tol.multiarm = as.numeric(fit_opts$advanced_multi_arm_tolerance),
              reference.group = ref_c, backtransf = FALSE
            ))
            if (is_arm) {
              .nma_capture_call(do.call(netmeta::discomb, c(list(pw, C.matrix = c_res$matrix), dc_base)))
            } else {
              .nma_capture_call(do.call(netmeta::discomb, c(list(
                TE = df[[fit_opts$effect_size]], seTE = df[[fit_opts$effect_size_standard_error]],
                treat1 = as.character(df[[fit_opts$treatment1]]), treat2 = as.character(df[[fit_opts$treatment2]]),
                studlab = studs, C.matrix = c_res$matrix
              ), sm_arg, dc_base)))
            }
          }
          all_warns <- c(all_warns, cap_c$warnings)
          if (is.list(cap_c$value) && !is.null(cap_c$value$.nma_err)) {
            final_fit <- NULL; final_err <- cap_c$value$.nma_err
          } else {
            cf <- cap_c$value
            if (!is.null(cf$tau)) cf$tau2 <- cf$tau^2
            est_m <- .nma_estimable_contrasts(cf)
            cf <- .nma_mask_not_estimable(cf, est_m)
            final_fit <- cf
            final_err <- NULL
            comp_meta <- list(inactive = c_res$inactive, dropped = c_res$dropped,
                              disconnected = is_disconn, estimable = est_m)
          }
        }
      }
    }

    # Optional person-time total for incidenceRate arm-based data
    person_time_total <- NA_real_
    if (!is.null(final_fit) && is_arm && identical(fit_opts$outcome_type, "incidenceRate")) {
      person_time_total <- sum(df[[fit_opts$person_time_arm]], na.rm = TRUE)
    }

    # Keep slim predictor df for netmetareg
    pred_df <- NULL
    if (!is.null(final_fit) && ma_nonempty_str(fit_opts$predictors) && fit_opts$predictors %in% names(df)) {
      pred_df <- data.frame(
        studlab = studs,
        pred    = df[[fit_opts$predictors]],
        stringsAsFactors = FALSE
      )
      pred_df <- pred_df[!duplicated(pred_df$studlab), , drop = FALSE]
    }

    list(
      error             = final_err,
      subgroup          = sg_lbl,
      full              = is_full,
      n_omitted         = n_omitted,
      fit               = if (!is.null(final_fit)) ma_strip_env(final_fit) else NULL,
      std_fit           = if (!is.null(std_fit)) ma_strip_env(std_fit) else NULL,
      comp_meta         = comp_meta,
      person_time_total = person_time_total,
      pred_df           = pred_df,
      warnings          = unique(all_warns)
    )
  }

nma_rank_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(scope_res, small_values, want_pscore, want_resamp, nsim, set_seed, seed) {
    fit <- scope_res$fit
    if (is.null(fit)) return(list(error = "Model unavailable."))
    nr <- NULL; rg <- NULL; nr_err <- NULL; rg_err <- NULL
    if (isTRUE(want_pscore)) {
      cap <- .nma_capture_call(netmeta::netrank(fit, method = "P-score", small.values = small_values))
      if (is.list(cap$value) && !is.null(cap$value$.nma_err)) nr_err <- cap$value$.nma_err else nr <- cap$value
    }
    if (isTRUE(want_resamp)) {
      if (length(fit$trts) < 3L) {
        rg_err <- "Not available for a network of two treatments."
      } else {
        cap <- .nma_capture_call(ma_with_seed(set_seed, seed, {
          netmeta::rankogram(fit, nsim = as.integer(nsim), small.values = small_values,
                             common = isTRUE(fit$common), random = isTRUE(fit$random))
        }))
        if (is.list(cap$value) && !is.null(cap$value$.nma_err)) rg_err <- cap$value$.nma_err else rg <- cap$value
      }
    }
    list(netrank = nr, rankogram = rg, nr_err = nr_err, rg_err = rg_err)
  }

nma_decomp_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(scope_res) {
    fit <- scope_res$fit
    if (is.null(fit) || inherits(fit, "netmetabin") || inherits(fit, "netcomb")) return(list(error = "Not available."))
    cap <- .nma_capture_call(
      if (!is.null(fit$tau.preset)) netmeta::decomp.design(fit, tau.preset = fit$tau.preset)
      else netmeta::decomp.design(fit)
    )
    if (is.list(cap$value) && !is.null(cap$value$.nma_err)) return(list(error = cap$value$.nma_err))
    list(error = NULL, decomp = cap$value)
  }

nma_netsplit_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(scope_res, method_opt) {
    fit <- scope_res$fit
    if (is.null(fit)) return(list(error = "Model unavailable."))
    m <- if (inherits(fit, "netmetabin") || identical(method_opt, "sidde")) "SIDDE" else "Back-calculation"
    cap <- .nma_capture_call(netmeta::netsplit(fit, method = m))
    if (is.list(cap$value) && !is.null(cap$value$.nma_err)) return(list(error = cap$value$.nma_err))
    list(error = NULL, split = cap$value)
  }

nma_netheat_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(scope_res) {
    fit <- scope_res$fit
    if (is.null(fit) || inherits(fit, "netmetabin") || inherits(fit, "netcomb")) {
      return(list(error = "Net heat plot is not available for this model."))
    }
    if (is.null(fit$d) || fit$d <= 2L) {
      return(list(error = sprintf("The net heat plot is not available for a network with only %d designs.", fit$d %||% 0L)))
    }
    jaspNg::jasp_with_sandbox_guards({
      tryCatch({
        rnd <- isTRUE(fit$random)
        tp <- fit$tau.preset
        if (!rnd && is.null(tp)) {
          nmak <- netmeta:::nma_krahn(fit)
          dc   <- netmeta::decomp.design(fit)
          resd <- dc$residuals.inc.detach
          qinc <- dc$Q.inc.design
        } else {
          tau  <- if (!is.null(tp)) tp else netmeta:::tau.within(fit)
          nmak <- netmeta:::nma_krahn(fit, tau.preset = tau)
          dc   <- netmeta::decomp.design(fit, tau.preset = tau)
          resd <- dc$residuals.inc.detach.random.preset
          qinc <- dc$Q.inc.design.random.preset
        }
        if (dc$Q.decomp["Between designs", "df"] == 0) {
          stop("The net heat plot is not available because the network does not contain a loop of more than one design.", call. = FALSE)
        }
        hat <- nmak$H
        des <- nmak$design
        q_typ <- apply(resd, 2L, function(x) t(x) %*% solve(nmak$V) * x)
        diff_m <- matrix(qinc, nrow = nrow(q_typ), ncol = ncol(q_typ)) - q_typ
        dimnames(diff_m) <- list(rownames(resd), colnames(q_typ))
        if (all(is.na(diff_m)) || length(diff_m) == 1L) {
          stop("The net heat plot is not available because the network contains too few informative designs.", call. = FALSE)
        }
        t1 <- -diff_m
        wi <- which(apply(t1, 2L, function(x) sum(is.na(x)) == nrow(t1)))
        if (length(wi) > 0L) {
          t1 <- t1[-wi, -wi, drop = FALSE]
          des <- des[-wi, , drop = FALSE]
          hat_sub <- hat[as.character(nmak$design$comparison)[-wi], -wi, drop = FALSE]
        } else {
          hat_sub <- hat[as.character(des$comparison), , drop = FALSE]
        }
        dists <- stats::dist(t1, method = "manhattan") + stats::dist(t(t1), method = "manhattan")
        if (length(dists) == 0L) stop("Too few informative designs for net heat plot.", call. = FALSE)
        ord <- stats::hclust(dists)$order
        lbls <- ifelse(
          des$narms[ord] > 2L,
          sprintf("%s (%s)", as.character(des$comparison)[ord], as.character(des$design)[ord]),
          as.character(des$comparison)[ord]
        )
        list(error = NULL, t1 = t1[ord, ord, drop = FALSE], size = abs(hat_sub[ord, ord, drop = FALSE]), labels = lbls)
      }, error = function(e) list(error = conditionMessage(e)))
    }, single_core = TRUE, null_device = TRUE)
  }

nma_netgraph_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(scope_res, layout_opt) {
    fit <- scope_res$std_fit %||% scope_res$fit
    if (is.null(fit)) return(list(error = "Model unavailable."))
    lay_args <- if (inherits(fit, "discomb") || length(fit$trts) < 3L) {
      list(start.layout = "circle", iterate = FALSE)
    } else {
      switch(
        as.character(layout_opt %||% "circle")[1L],
        circle  = list(start.layout = "circle", iterate = FALSE),
        optimal = list(seq = "optimal"),
        stress  = list(start.layout = "eigen", iterate = TRUE),
        list(start.layout = "circle", iterate = FALSE)
      )
    }
    cap <- jaspNg::jasp_with_sandbox_guards(
      .nma_capture_call(do.call(netmeta::netgraph, c(list(fit, figure = FALSE), lay_args))),
      single_core = TRUE, null_device = TRUE
    )
    if (is.list(cap$value) && !is.null(cap$value$.nma_err)) return(list(error = cap$value$.nma_err))
    list(error = NULL, nodes = cap$value$nodes, edges = cap$value$edges)
  }

nma_funnel_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(scope_res, order_vec) {
    fit <- scope_res$fit
    if (is.null(fit)) return(list(error = "Model unavailable."))
    cap <- jaspNg::jasp_with_sandbox_guards(
      .nma_capture_call(
        meta::funnel(fit, order = order_vec, pooled = if (isTRUE(fit$random)) "random" else "common")
      ),
      single_core = TRUE, null_device = TRUE
    )
    if (is.list(cap$value) && !is.null(cap$value$.nma_err)) return(list(error = cap$value$.nma_err))
    d <- cap$value
    df <- data.frame(
      studlab    = as.character(d$studlab),
      comparison = .nma_comp_labels(as.character(d$comparison), fit$trts, .nma_sep(fit)),
      TE         = as.numeric(d$TE),
      TE.adj     = as.numeric(d$TE.adj),
      seTE       = as.numeric(d$seTE),
      stringsAsFactors = FALSE
    )
    list(error = NULL, data = df, order = order_vec)
  }

nma_evidence_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(scope_res, kind, contrib_method = "shortestPath") {
    fit <- scope_res$fit
    if (is.null(fit)) return(list(error = "Model unavailable."))
    if (identical(kind, "measures")) {
      cap <- .nma_capture_call(netmeta::netmeasures(fit, random = isTRUE(fit$random)))
    } else if (identical(kind, "contrib")) {
      cm <- c(shortestPath = "shortestpath", randomWalk = "randomwalk", pseudoinverse = "pseudoinverse")[[contrib_method]]
      cap <- .nma_capture_call(netmeta::netcontrib(fit, method = cm))
    } else if (identical(kind, "impact")) {
      cap <- .nma_capture_call(netmeta::netimpact(fit))
    } else if (identical(kind, "pairwise")) {
      cap <- .nma_capture_call(netmeta::netpairwise(fit, separate = TRUE))
    } else {
      return(list(error = "Unknown evidence metric."))
    }
    if (is.list(cap$value) && !is.null(cap$value$.nma_err)) return(list(error = cap$value$.nma_err))
    list(error = NULL, result = cap$value)
  }

nma_metareg_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(scope_res, assumption, method_opt) {
    fit <- scope_res$fit
    pred_df <- scope_res$pred_df
    if (is.null(fit) || is.null(pred_df)) return(list(error = "Meta-regression unavailable."))
    if (inherits(fit, "netmetabin")) return(list(error = "Not available for the selected pooling method."))

    excl <- fit$data[[".excl"]]
    keep <- if (is.null(excl)) rep(TRUE, nrow(fit$data)) else !(excl %in% TRUE)
    fit_copy <- fit
    fit_copy$data <- fit$data[keep, , drop = FALSE]

    p_raw <- pred_df$pred[match(as.character(fit_copy$data[[".studlab"]]), pred_df$studlab)]
    is_fac <- is.factor(p_raw) || is.character(p_raw)
    if (is_fac) {
      p_fac <- droplevels(ma_to_factor(p_raw))
      orig_lvls <- levels(p_fac)
      if (length(orig_lvls) != 2L) {
        return(list(error = "Network meta-regression supports a continuous predictor or a predictor with two levels."))
      }
      # Safe level labels not colliding with treatment names
      trts_all <- c(fit$trts, make.names(gsub(" ", "_", fit$trts)))
      pfx <- "level"
      repeat {
        lbls <- paste0(pfx, seq_along(orig_lvls))
        if (!any(vapply(lbls, function(l) any(endsWith(trts_all, l)), logical(1L)))) break
        pfx <- paste0(pfx, "x")
      }
      fit_copy$data$covariate <- factor(p_fac, levels = orig_lvls, labels = lbls)
      fit_copy$data$treat1 <- fit_copy$data[[".treat1"]]
      fit_copy$data$treat2 <- fit_copy$data[[".treat2"]]
    } else {
      p_num <- ma_to_numeric(p_raw)
      if (length(unique(p_num[is.finite(p_num)])) < 2L) {
        return(list(error = "The predictor has no variation among the studies."))
      }
      orig_lvls <- NULL
      fit_copy$data$covariate <- p_num
    }

    mt <- switch(as.character(method_opt)[1L], equalEffects = "FE", maximumLikelihood = "ML", "REML")
    cap <- .nma_capture_call(
      netmeta::netmetareg(fit_copy, covar = covariate, assumption = assumption,
                          method.tau = mt, reference.group = fit$reference.group)
    )
    if (is.list(cap$value) && !is.null(cap$value$.nma_err)) {
      msg <- cap$value$.nma_err
      if (grepl("Insufficient variation", msg, fixed = TRUE)) {
        msg <- sprintf("The predictor does not vary among studies including the reference treatment '%s'.", fit$reference.group)
      }
      return(list(error = msg))
    }

    mod <- cap$value
    cf <- mod$results
    slopes <- which(cf$type == "beta")
    mod_test <- if (length(slopes) > 0L) {
      av <- tryCatch(stats::anova(mod, btt = slopes), error = function(e) NULL)
      if (!is.null(av)) c(stat = as.numeric(av$QM), df = as.numeric(av$QMdf[1L]), pval = as.numeric(av$QMp)) else NULL
    } else {
      NULL
    }

    trts <- fit$trts
    trt_mapped <- trts[match(as.character(cf$treat), make.names(gsub(" ", "_", trts)))]
    trt_mapped <- ifelse(is.na(trt_mapped), as.character(cf$treat), trt_mapped)

    list(
      error = NULL,
      coefficients = data.frame(
        type      = as.character(cf$type),
        treatment = trt_mapped,
        est       = as.numeric(cf$coef),
        se        = as.numeric(cf$se),
        lCi       = as.numeric(cf$lower),
        uCi       = as.numeric(cf$upper),
        stat      = as.numeric(cf$z),
        pval      = as.numeric(cf$pval),
        stringsAsFactors = FALSE
      ),
      moderation = mod_test,
      residual   = c(stat = as.numeric(mod$QE), df = as.numeric(mod$QEdf), pval = as.numeric(mod$QEp)),
      reference  = fit$reference.group,
      levels     = orig_lvls
    )
  }

# ── 3. Native Vega-Lite v6 NMA Plot Builders (Zero ggplot2!) ──────────────────

# Extended colorblind-accessible categorical palette (>= 12 distinct Light/Dark-safe hues)
.nma_categorical_palette <- function(n) {
  base_pal <- c(
    "#E69F00", "#56B4E9", "#009E73", "#F0E442",
    "#0072B2", "#D55E00", "#CC79A7", "#8C8C8C",
    "#8E6BC9", "#B5BD2B", "#C46D5E", "#20B2AA"
  )
  n_eff <- max(1L, as.integer(n))
  if (n_eff <= length(base_pal)) return(base_pal[seq_len(n_eff)])
  n_rem <- n_eff - length(base_pal)
  extra <- grDevices::hcl(
    h = seq(15, 375, length.out = n_rem + 1L)[seq_len(n_rem)],
    c = 65,
    l = 60
  )
  c(base_pal, extra)
}

.nma_plot_network_vl6 <- function(fit, graph_res, opts, title = "Network Plot") {
  trts <- fit$trts
  nd_mat <- graph_res$nodes
  ed_mat <- graph_res$edges

  st_counts <- local({
    arms <- unique(data.frame(study = rep(as.character(fit$studlab), 2L),
                              trt   = c(as.character(fit$treat1), as.character(fit$treat2)),
                              stringsAsFactors = FALSE))
    tb <- table(factor(arms$trt, levels = trts))
    stats::setNames(as.numeric(tb), names(tb))
  })
  sz_mode <- as.character(opts$network_plot_node_size %||% "equal")[1L]
  sz_raw <- switch(sz_mode, equal = NULL, numberOfStudies = st_counts, sampleSize = fit$n.trts)
  has_var_size <- !is.null(sz_raw) && length(unique(sz_raw[trts])) > 1L

  nodes <- data.frame(
    id        = trts,
    treatment = trts,
    x         = as.numeric(nd_mat[trts, "xpos"]),
    y         = as.numeric(nd_mat[trts, "ypos"]),
    studies   = as.integer(st_counts[trts]),
    stringsAsFactors = FALSE
  )
  if (has_var_size) {
    nodes$size <- pmax(1, as.numeric(sz_raw[trts]) * as.numeric(opts$network_plot_size_nodes %||% 1))
  }

  adj <- fit$A.matrix
  ew_mode <- as.character(opts$network_plot_edge_width %||% "numberOfStudies")[1L]
  if (identical(ew_mode, "inverseStandardError") && inherits(fit, "discomb")) ew_mode <- "numberOfStudies"
  w_mat <- switch(
    ew_mode,
    numberOfStudies = {
      wm <- 8 * sqrt(adj) / sqrt(max(1, max(adj)))
      if (length(unique(adj[adj > 0])) == 1L) wm / 2 else wm
    },
    inverseStandardError = {
      se_m <- fit[[paste0("seTE.direct.", .nma_eff_elem(fit))]]
      if (is.null(se_m) || all(is.na(se_m))) 4 * sign(adj)
      else 8 * sqrt(min(se_m, na.rm = TRUE)) / sqrt(se_m)
    },
    equal = 4 * sign(adj)
  )
  w_mat[!is.finite(w_mat)] <- 2
  w_mat[w_mat < 1 & w_mat > 0] <- 1

  i_from <- match(as.character(ed_mat$treat1), nodes$id)
  i_to   <- match(as.character(ed_mat$treat2), nodes$id)
  e_ok   <- !is.na(i_from) & !is.na(i_to) & (i_from != i_to)

  edges <- if (any(e_ok)) {
    ef <- as.character(ed_mat$treat1)[e_ok]
    et <- as.character(ed_mat$treat2)[e_ok]
    data.frame(
      from        = ef,
      to          = et,
      x1          = nodes$x[i_from[e_ok]],
      y1          = nodes$y[i_from[e_ok]],
      x2          = nodes$x[i_to[e_ok]],
      y2          = nodes$y[i_to[e_ok]],
      studies     = as.integer(ed_mat$n.stud[e_ok]),
      width       = pmax(1, as.numeric(opts$network_plot_size_edges %||% 1) * w_mat[cbind(ef, et)]),
      studies_str = as.character(as.integer(ed_mat$n.stud[e_ok])),
      stringsAsFactors = FALSE
    )
  } else {
    data.frame()
  }

  width_px  <- 500.0
  height_px <- 460.0
  span <- max(0.5, diff(range(nodes$x)), diff(range(nodes$y)))
  xlim <- range(nodes$x) + c(-0.38 * span, 0.38 * span)
  ylim <- range(nodes$y) + c(-0.34 * span, 0.34 * span)
  x_span <- max(1e-6, diff(xlim))
  y_span <- max(1e-6, diff(ylim))

  x_sc <- jaspGraphsNg::vl_scale(domain = as.numeric(xlim), zero = FALSE, nice = FALSE)
  y_sc <- jaspGraphsNg::vl_scale(domain = as.numeric(ylim), zero = FALSE, nice = FALSE)
  x_enc_n <- jaspGraphsNg::vl_q("x", axis = NULL, scale = x_sc)
  y_enc_n <- jaspGraphsNg::vl_q("y", axis = NULL, scale = y_sc)

  txt_scale <- max(0.6, min(2.0, as.numeric(opts$network_plot_size_text %||% 1.0)))
  node_font <- round(11.0 * txt_scale, 1)
  edge_font <- round(9.5 * txt_scale, 1)

  layers <- list()
  has_multi_arm <- FALSE

  # 1. Optional multi-arm study polygon outlines underneath nodes & edges
  if (isTRUE(opts$network_plot_multi_arm_studies)) {
    ma_studs <- unique(as.character(fit$studies[fit$narms > 2L]))
    if (length(ma_studs) > 0L) {
      poly_list <- lapply(ma_studs, function(st) {
        r <- as.character(fit$studlab) == st
        ts <- unique(c(as.character(fit$treat1[r]), as.character(fit$treat2[r])))
        cr <- nodes[match(ts, trts), c("x", "y"), drop = FALSE]
        a <- atan2(cr$y - mean(cr$y), cr$x - mean(cr$x))
        cr <- cr[order(a), , drop = FALSE]
        cr <- rbind(cr, cr[1L, , drop = FALSE])
        data.frame(study = st, seq_i = seq_len(nrow(cr)), x = cr$x, y = cr$y, stringsAsFactors = FALSE)
      })
      poly_df <- do.call(rbind, poly_list)
      m_lvls <- unique(poly_df$study)
      has_multi_arm <- TRUE
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(poly_df) |>
        jaspGraphsNg::vl_mark_line(strokeWidth = 2.5, opacity = 0.60, strokeDash = c(4, 3), clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x     = x_enc_n,
          y     = y_enc_n,
          color = jaspGraphsNg::vl_n(
            "study",
            title  = "Multi-arm Study",
            scale  = jaspGraphsNg::vl_scale(domain = m_lvls, range = .nma_categorical_palette(length(m_lvls))),
            legend = jaspGraphsNg::vl_legend(title = "Multi-arm Study", orient = "right")
          ),
          order = jaspGraphsNg::vl_q("seq_i")
        )
    }
  }

  # 2. Network edges
  if (nrow(edges) > 0L) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(edges) |>
      jaspGraphsNg::vl_mark_rule(opacity = 0.78, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x           = jaspGraphsNg::vl_q("x1", axis = NULL, scale = x_sc),
        x2          = jaspGraphsNg::vl_field("x2"),
        y           = jaspGraphsNg::vl_q("y1", axis = NULL, scale = y_sc),
        y2          = jaspGraphsNg::vl_field("y2"),
        strokeWidth = jaspGraphsNg::vl_q("width", scale = jaspGraphsNg::vl_scale(range = c(1.0, 4.5)), legend = NULL),
        tooltip     = list(
          jaspGraphsNg::vl_tooltip("from:N", title = "From"),
          jaspGraphsNg::vl_tooltip("to:N", title = "To"),
          jaspGraphsNg::vl_tooltip("studies:Q", title = "Studies")
        )
      )
  }

  # 3. Nodes (drawn above edges, below edge count pills / radial labels)
  node_mark <- if (has_var_size) {
    jaspGraphsNg::vl_mark_point(jaspGraphsNg::vl_chart(nodes), filled = TRUE, strokeWidth = 1.5, opacity = 0.95, clip = TRUE)
  } else {
    jaspGraphsNg::vl_mark_point(jaspGraphsNg::vl_chart(nodes), filled = TRUE, size = 380, strokeWidth = 1.5, opacity = 0.95, clip = TRUE)
  }
  node_enc <- list(
    x       = x_enc_n,
    y       = y_enc_n,
    tooltip = list(
      jaspGraphsNg::vl_tooltip("treatment:N", title = "Treatment"),
      jaspGraphsNg::vl_tooltip("studies:Q", title = "Studies")
    )
  )
  if (has_var_size) {
    node_enc$size <- jaspGraphsNg::vl_q(
      "size",
      title  = "Size",
      scale  = jaspGraphsNg::vl_scale(range = c(160, 800)),
      legend = jaspGraphsNg::vl_legend(title = "Size")
    )
  }
  layers[[length(layers) + 1L]] <- do.call(jaspGraphsNg::vl_encode, c(list(node_mark), node_enc))

  # 4. Edge count badges (clean high-contrast pill background behind count numbers, collision-avoided)
  if (nrow(edges) > 0L && isTRUE(opts$network_plot_number_of_studies)) {
    to_px_x <- function(xv) (xv - xlim[1L]) / x_span * width_px
    to_px_y <- function(yv) (ylim[2L] - yv) / y_span * height_px
    node_px_x <- to_px_x(nodes$x)
    node_px_y <- to_px_y(nodes$y)

    # Order longest edges first so crowded short chords adapt cleanly around them
    e_len_px <- sqrt((to_px_x(edges$x2) - to_px_x(edges$x1))^2 + (to_px_y(edges$y2) - to_px_y(edges$y1))^2)
    ord_e <- order(e_len_px, decreasing = TRUE)
    t_cands <- c(0.50, 0.42, 0.58, 0.35, 0.65, 0.28, 0.72)

    mx_out <- numeric(nrow(edges))
    my_out <- numeric(nrow(edges))
    placed_px <- list()

    for (k in ord_e) {
      best_score <- -Inf
      best_x <- 0.5 * (edges$x1[k] + edges$x2[k])
      best_y <- 0.5 * (edges$y1[k] + edges$y2[k])
      for (tc in t_cands) {
        cx <- (1.0 - tc) * edges$x1[k] + tc * edges$x2[k]
        cy <- (1.0 - tc) * edges$y1[k] + tc * edges$y2[k]
        px <- to_px_x(cx); py <- to_px_y(cy)
        d_node <- min(sqrt((px - node_px_x)^2 + (py - node_px_y)^2))
        d_prev <- if (length(placed_px) > 0L) {
          min(vapply(placed_px, function(pp) sqrt((px - pp[1L])^2 + (py - pp[2L])^2), numeric(1L)))
        } else {
          999.0
        }
        # Strongly reward clearing all nodes (>= 32px) and all previous pills (>= 22px), slightly prefer midpoint
        score <- min(d_node, 34.0) * 2.5 + min(d_prev, 24.0) * 3.0 - abs(tc - 0.5) * 18.0
        if (score > best_score) {
          best_score <- score
          best_x <- cx; best_y <- cy
        }
        if (d_node >= 32.0 && d_prev >= 22.0 && tc == 0.50) break
      }
      mx_out[k] <- best_x
      my_out[k] <- best_y
      placed_px[[length(placed_px) + 1L]] <- c(to_px_x(best_x), to_px_y(best_y))
    }

    el_df <- data.frame(
      mx       = mx_out,
      my       = my_out,
      edge_lbl = edges$studies_str,
      pill_sz  = ifelse(nchar(edges$studies_str) >= 2L, 280, 210),
      stringsAsFactors = FALSE
    )
    pill_bg <- jaspGraphsNg::vl_chart(el_df) |>
      jaspGraphsNg::vl_mark_point(
        shape       = "circle",
        filled      = TRUE,
        fill        = "#edf2f7",
        stroke      = "#64748b",
        strokeWidth = 0.9,
        opacity     = 0.96,
        clip        = TRUE
      ) |>
      jaspGraphsNg::vl_encode(
        x    = jaspGraphsNg::vl_q("mx", axis = NULL, scale = x_sc),
        y    = jaspGraphsNg::vl_q("my", axis = NULL, scale = y_sc),
        size = jaspGraphsNg::vl_q("pill_sz", scale = NULL, legend = NULL)
      )
    pill_txt <- jaspGraphsNg::vl_chart(el_df) |>
      jaspGraphsNg::vl_mark_text(
        fontSize   = edge_font,
        fontWeight = "bold",
        color      = "#1f2937",
        align      = "center",
        baseline   = "middle",
        clip       = TRUE
      ) |>
      jaspGraphsNg::vl_encode(
        x    = jaspGraphsNg::vl_q("mx", axis = NULL, scale = x_sc),
        y    = jaspGraphsNg::vl_q("my", axis = NULL, scale = y_sc),
        text = jaspGraphsNg::vl_text("edge_lbl")
      )
    # Dedicated sub-layer keeps dark badge text crisp on the light pill in Dark mode without affecting node labels
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_layer(pill_bg, pill_txt)
  }

  # 5. Radial outward node labels (placed outside the ring so labels never sit on top of crossing edges)
  cx_n <- mean(nodes$x)
  cy_n <- mean(nodes$y)
  node_areas_est <- if (has_var_size) {
    sr <- range(nodes$size, na.rm = TRUE)
    if (diff(sr) > 0) 160 + (800 - 160) * (nodes$size - sr[1L]) / diff(sr) else rep(380, nrow(nodes))
  } else {
    rep(380, nrow(nodes))
  }
  node_rad_px <- sqrt(node_areas_est / pi)

  lx <- numeric(nrow(nodes))
  ly <- numeric(nrow(nodes))
  quad <- character(nrow(nodes))
  for (i in seq_len(nrow(nodes))) {
    dx_px <- (nodes$x[i] - cx_n) / x_span * width_px
    dy_px <- -(nodes$y[i] - cy_n) / y_span * height_px
    r_px  <- sqrt(dx_px^2 + dy_px^2)
    if (r_px > 1e-6) {
      ux <- dx_px / r_px
      uy <- dy_px / r_px
    } else {
      ux <- 0.0; uy <- -1.0
    }
    off_px <- node_rad_px[i] + 7.5
    lx[i] <- nodes$x[i] + (ux * off_px) / width_px * x_span
    ly[i] <- nodes$y[i] - (uy * off_px) / height_px * y_span
    quad[i] <- if (ux > 0.35) "right" else if (ux < -0.35) "left" else if (uy <= 0) "top" else "bottom"
  }
  lbl_nodes <- data.frame(
    lx    = lx,
    ly    = ly,
    label = nodes$treatment,
    quad  = quad,
    stringsAsFactors = FALSE
  )
  quad_cfg <- list(
    right  = list(align = "left",   baseline = "middle"),
    left   = list(align = "right",  baseline = "middle"),
    top    = list(align = "center", baseline = "bottom"),
    bottom = list(align = "center", baseline = "top")
  )
  for (q_nm in names(quad_cfg)) {
    sub_l <- lbl_nodes[lbl_nodes$quad == q_nm, , drop = FALSE]
    if (nrow(sub_l) == 0L) next
    cfg <- quad_cfg[[q_nm]]
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(sub_l) |>
      jaspGraphsNg::vl_mark_text(
        fontSize   = node_font,
        fontWeight = "bold",
        align      = cfg$align,
        baseline   = cfg$baseline,
        clip       = FALSE
      ) |>
      jaspGraphsNg::vl_encode(
        x    = jaspGraphsNg::vl_q("lx", axis = NULL, scale = x_sc),
        y    = jaspGraphsNg::vl_q("ly", axis = NULL, scale = y_sc),
        text = jaspGraphsNg::vl_text("label")
      )
  }

  spec <- jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(
      width  = as.integer(width_px),
      height = as.integer(height_px),
      title  = title,
      view   = list(stroke = NULL)
    )
  if (has_multi_arm) {
    spec <- spec |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  spec
}

.nma_plot_rankogram_vl6 <- function(rankogram, cumulative = FALSE, title = "Rankogram") {
  el <- .nma_eff_elem(rankogram)
  mat <- rankogram[[paste0(if (isTRUE(cumulative)) "cumrank.matrix." else "ranking.matrix.", el)]]
  trts <- rownames(mat)
  n_trts <- nrow(mat)
  n_ranks <- ncol(mat)

  df <- data.frame(
    treatment   = rep(trts, times = n_ranks),
    rank        = rep(seq_len(n_ranks), each = n_trts),
    probability = as.numeric(mat),
    stringsAsFactors = FALSE
  )

  pal_vec <- .nma_categorical_palette(n_trts)
  col_scale <- jaspGraphsNg::vl_scale(domain = trts, range = pal_vec)
  col_enc <- jaspGraphsNg::vl_n(
    "treatment",
    title  = "Treatment",
    sort   = I(trts),
    scale  = col_scale,
    legend = jaspGraphsNg::vl_legend(title = "Treatment", orient = "right")
  )

  if (isTRUE(cumulative)) {
    spec <- jaspGraphsNg::jg_curve_with_bands(
      df          = df,
      x           = "rank",
      y           = "probability",
      group       = "treatment",
      points_df   = df,
      x_label     = "Rank",
      y_label     = "Cumulative Probability",
      group_label = "Treatment",
      group_order = trts,
      x_scale     = jaspGraphsNg::vl_scale(domain = c(1, n_ranks)),
      y_scale     = jaspGraphsNg::vl_scale(domain = c(0, 1)),
      width       = 480L,
      height      = 340L
    )
    if (!is.null(spec$layer)) {
      for (i in seq_along(spec$layer)) {
        if (!is.null(spec$layer[[i]]$encoding$color)) {
          spec$layer[[i]]$encoding$color$scale <- col_scale
        }
      }
    }
    return(jaspGraphsNg::vl_properties(spec, title = title))
  }

  # Non-cumulative rankogram: compact Vega-Lite v6 `concat` grid (no orphaned axes on empty cells!)
  y_max <- min(1, max(0.2, ceiling(max(df$probability, na.rm = TRUE) * 10) / 10))
  n_cols <- if (n_trts <= 3L) n_trts else if (n_trts == 4L) 2L else if (n_trts <= 6L) 3L else 4L
  rank_dom <- seq_len(n_ranks)

  panels <- lapply(seq_len(n_trts), function(i) {
    tr <- trts[i]
    df_i <- df[df$treatment == tr, , drop = FALSE]
    is_left_col   <- ((i - 1L) %% n_cols) == 0L
    is_col_bottom <- (i + n_cols) > n_trts

    x_enc_i <- if (is_col_bottom) {
      jaspGraphsNg::vl_o("rank", title = "Rank", scale = jaspGraphsNg::vl_scale(domain = rank_dom))
    } else {
      jaspGraphsNg::vl_o("rank", title = NULL, scale = jaspGraphsNg::vl_scale(domain = rank_dom), axis = NULL)
    }
    y_enc_i <- if (is_left_col) {
      jaspGraphsNg::vl_q(
        "probability",
        title = "Probability",
        scale = jaspGraphsNg::vl_scale(domain = c(0, y_max)),
        axis  = jaspGraphsNg::vl_axis(tickCount = 5L)
      )
    } else {
      jaspGraphsNg::vl_q(
        "probability",
        title = NULL,
        scale = jaspGraphsNg::vl_scale(domain = c(0, y_max)),
        axis  = NULL
      )
    }

    p <- jaspGraphsNg::vl_chart(df_i) |>
      jaspGraphsNg::vl_mark_bar(clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x     = x_enc_i,
        y     = y_enc_i,
        color = col_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("treatment:N", title = "Treatment"),
          jaspGraphsNg::vl_tooltip("rank:O", title = "Rank"),
          jaspGraphsNg::vl_tooltip("probability:Q", title = "Probability", format = ".3f")
        )
      ) |>
      jaspGraphsNg::vl_properties(
        width  = 145L,
        height = 115L,
        title  = list(text = tr, fontSize = 12L, fontWeight = "normal")
      )
    child <- unclass(p)
    child[["$schema"]] <- NULL
    child
  })

  structure(
    list(
      `$schema` = "https://vega.github.io/schema/vega-lite/v6.json",
      concat    = I(unname(panels)),
      columns   = as.integer(n_cols),
      spacing   = 14L,
      title     = title
    ),
    class = "jasp_vl_spec"
  ) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared")
}

.nma_plot_netheat_vl6 <- function(heat_res, title = "Net Heat Plot") {
  lbls <- heat_res$labels
  n <- length(lbls)
  clipped <- pmin(pmax(heat_res$t1, -8), 8)
  sz <- as.numeric(heat_res$size)
  sz_norm <- if (max(sz, na.rm = TRUE) > min(sz, na.rm = TRUE)) {
    (sz - min(sz, na.rm = TRUE)) / (max(sz, na.rm = TRUE) - min(sz, na.rm = TRUE))
  } else {
    rep(0.5, length(sz))
  }

  df <- data.frame(
    row_des = rep(lbls, times = n),
    col_des = rep(lbls, each = n),
    value   = -as.numeric(clipped),
    contrib = sz_norm,
    stringsAsFactors = FALSE
  )

  x_enc <- jaspGraphsNg::vl_n("col_des", title = "Detached Design", sort = I(lbls),
                              axis = jaspGraphsNg::vl_axis(orient = "top", labelAngle = -45, labelLimit = 0L))
  y_enc <- jaspGraphsNg::vl_n("row_des", title = "Design", sort = I(lbls),
                              axis = jaspGraphsNg::vl_axis(labelLimit = 0L))

  tiles <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_rect(clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x     = x_enc,
      y     = y_enc,
      color = jaspGraphsNg::vl_q(
        "value",
        title  = "Reduction in Q",
        scale  = jaspGraphsNg::vl_scale(scheme = "redblue", domainMid = 0),
        legend = jaspGraphsNg::vl_legend(title = "Reduction in Q", orient = "right")
      ),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("row_des:N", title = "Row Design"),
        jaspGraphsNg::vl_tooltip("col_des:N", title = "Detached Design"),
        jaspGraphsNg::vl_tooltip("value:Q",   title = "Reduction in Q", format = ".2f"),
        jaspGraphsNg::vl_tooltip("contrib:Q", title = "Relative Weight", format = ".2f")
      )
    )

  # Contribution squares scaled by hat matrix entry with high-contrast stroke/fill
  # (theme-safe contrast against near-zero light tiles in both Light and Dark modes)
  sq_df <- df[is.finite(df$contrib) & df$contrib > 0.01, , drop = FALSE]
  layers <- list(tiles)
  if (nrow(sq_df) > 0L) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(sq_df) |>
      jaspGraphsNg::vl_mark_point(
        shape         = "square",
        filled        = TRUE,
        fill          = "#737373",
        fillOpacity   = 0.72,
        stroke        = "#262626",
        strokeWidth   = 0.9,
        strokeOpacity = 0.85,
        clip          = TRUE
      ) |>
      jaspGraphsNg::vl_encode(
        x    = x_enc,
        y    = y_enc,
        size = jaspGraphsNg::vl_q("contrib", legend = NULL, scale = jaspGraphsNg::vl_scale(range = c(16, 260)))
      )
  }

  dim_px <- as.integer(max(240L, min(720L, 40L + 36L * n)))
  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = dim_px, height = dim_px, title = title)
}

# ── 4. Main Analysis Entry Point ──────────────────────────────────────────────

#' Classical Network Meta-Analysis (`ClassicalNetworkMetaAnalysis`).
#' @export
meta_analysis_classical_network_meta_analysis <- jaspNg::jasp_analysis(
  "ClassicalNetworkMetaAnalysis",
  options    = ClassicalNetworkMetaAnalysisOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  if (is.null(data) || !.nma_is_ready(opts)) {
    if (.nma_is_comp(opts) && identical(.nma_comp_mode(opts), "indicators") &&
        length(opts$component_variables %||% character(0)) == 0L && ma_nonempty_str(opts$study_id)) {
      report$callout(id = "need_indicators", title = "Component Indicators Required",
                     content = "The component model with indicators requires the component indicator variables.",
                     level = "info")
    }
    return(report)
  }

  is_arm   <- .nma_is_arm(opts)
  is_comp  <- .nma_is_comp(opts)
  is_count <- .nma_is_count_based(opts)
  pooling  <- .nma_pooling(opts)
  has_sg   <- ma_nonempty_str(opts$subgroup) && opts$subgroup %in% data$columns
  ci_lvl   <- ma_ci_level(opts$confidence_intervals_level %||% 0.95)
  t_name   <- as.character(opts$transform_effect_size %||% "none")[1L]
  transformed <- !identical(t_name, "none")

  model_cols <- unique(c(
    opts$study_id,
    if (is_arm) c(opts$treatment, .nma_arm_outcome_cols(opts))
    else c(opts$effect_size, opts$effect_size_standard_error, opts$treatment1, opts$treatment2),
    if (is_comp && identical(.nma_comp_mode(opts), "indicators")) opts$component_variables,
    if (.nma_uses_predictor(opts)) opts$predictors,
    if (has_sg) opts$subgroup
  ))
  model_cols <- intersect(model_cols[!is.na(model_cols) & nzchar(model_cols)], data$columns)
  model_view <- data$select(model_cols)
  col_disp_map <- stats::setNames(
    vapply(model_cols, function(c) ma_display_name(data, c), character(1L)),
    model_cols
  )

  # Plain fit-only options (excludes display/table/plot toggles so toggling hits CAS!)
  fit_opts <- list(
    data_format                                   = opts$data_format,
    outcome_type                                  = opts$outcome_type,
    effect_size_measure                           = opts$effect_size_measure,
    arm_effect_size_measure                       = opts$arm_effect_size_measure,
    pooling_method                                = opts$pooling_method,
    method                                        = opts$method,
    fixed_effect_test                             = opts$fixed_effect_test,
    reference_treatment                           = opts$reference_treatment,
    confidence_intervals_level                    = ci_lvl,
    advanced_multi_arm_tolerance                  = opts$advanced_multi_arm_tolerance,
    fix_parameters_tau2                           = opts$fix_parameters_tau2,
    fix_parameters_tau2_value                     = opts$fix_parameters_tau2_value,
    advanced_add                                  = opts$advanced_add,
    advanced_to                                   = opts$advanced_to,
    advanced_drop_studies_with_no_cases_or_events = opts$advanced_drop_studies_with_no_cases_or_events,
    network_model                                 = opts$network_model,
    component_specification                       = opts$component_specification,
    component_separator                           = opts$component_separator,
    component_inactive_treatment                  = opts$component_inactive_treatment,
    component_interactions                        = lapply(opts$component_interactions %||% list(), as.list),
    component_variables                           = as.character(opts$component_variables %||% character(0)),
    study_id                                      = opts$study_id,
    effect_size                                   = opts$effect_size %||% "",
    effect_size_standard_error                    = opts$effect_size_standard_error %||% "",
    treatment1                                    = opts$treatment1 %||% "",
    treatment2                                    = opts$treatment2 %||% "",
    treatment                                     = opts$treatment %||% "",
    events_arm                                    = opts$events_arm %||% "",
    mean_arm                                      = opts$mean_arm %||% "",
    standard_deviation_arm                        = opts$standard_deviation_arm %||% "",
    sample_size_arm                               = opts$sample_size_arm %||% "",
    person_time_arm                               = opts$person_time_arm %||% "",
    effect_size_arm                               = opts$effect_size_arm %||% "",
    effect_size_standard_error_arm                = opts$effect_size_standard_error_arm %||% "",
    predictors                                    = if (.nma_uses_predictor(opts)) opts$predictors else ""
  )

  # Fit full dataset + each subgroup independently (loop OUTSIDE cached step!)
  all_scopes <- list()
  all_scopes[["__fullDataset"]] <- nma_fit_scope_step(model_view, fit_opts, "", NULL, col_disp_map)

  if (has_sg) {
    sg_vec <- data$select(opts$subgroup)$to_data_frame(include_row_id = FALSE)[[1L]]
    for (lv in jaspNg::jasp_factor_levels(sg_vec)) {
      all_scopes[[paste0("subgroup_", lv)]] <- nma_fit_scope_step(model_view, fit_opts, opts$subgroup, lv, col_disp_map)
    }
  }

  vis_scopes <- if (has_sg && !isTRUE(opts$include_full_dataset_in_subgroup_analysis) && length(all_scopes) > 1L) {
    all_scopes[names(all_scopes) != "__fullDataset"]
  } else {
    all_scopes
  }

  if (length(vis_scopes) == 1L && !is.null(vis_scopes[[1L]]$error)) {
    report$callout(id = "nma_error", title = "Network Meta-Analysis Failed",
                   content = vis_scopes[[1L]]$error, level = "error")
    return(report)
  }

  ok_scopes <- Filter(function(s) !is.null(s$fit), vis_scopes)

  # ── 1. Input Summary Table ──────────────────────────────────────────────────
  if (isTRUE(opts$input_summary)) {
    in_rows <- lapply(ok_scopes, function(sc) {
      f <- sc$fit
      r <- data.frame(
        subgroup = sc$subgroup,
        k = as.integer(f$k), m = as.integer(f$m), n = as.integer(f$n),
        d = as.integer(f$d), multiarm = as.integer(sum(f$narms > 2L)),
        stringsAsFactors = FALSE
      )
      if (is_comp) r$components <- as.integer(length(f$comps))
      if (is_arm && opts$outcome_type %in% c("binary", "continuous")) {
        r$observations <- if (!is.null(f$n.trts)) as.integer(sum(f$n.trts)) else NA_integer_
      } else if (is_arm && identical(opts$outcome_type, "incidenceRate")) {
        r$observations <- sc$person_time_total
      }
      r
    })
    in_df <- ma_safe_rbind(in_rows)
    ic <- list()
    if (has_sg) ic[[length(ic) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
    ic <- c(ic, list(
      jaspNg::jasp_col("k",        "Studies (k)",       "int"),
      jaspNg::jasp_col("m",        "Comparisons (m)",   "int"),
      jaspNg::jasp_col("n",        "Treatments (n)",    "int"),
      jaspNg::jasp_col("d",        "Designs (d)",       "int"),
      jaspNg::jasp_col("multiarm", "Multi-arm studies", "int")
    ))
    if (is_comp) ic[[length(ic) + 1L]] <- jaspNg::jasp_col("components", "Components", "int")
    if (is_arm && opts$outcome_type %in% c("binary", "continuous")) ic[[length(ic) + 1L]] <- jaspNg::jasp_col("observations", "Observations", "int")
    if (is_arm && identical(opts$outcome_type, "incidenceRate")) ic[[length(ic) + 1L]] <- jaspNg::jasp_col("observations", "Person-time", "number")
    report$table(id = "input_summary_table", title = "Input Summary",
                 columns = ic, rows = ma_df_to_rows(in_df, vapply(ic, `[[`, character(1L), "key")))
  }

  # ── 2. Network Meta-Analytic Tests Table ────────────────────────────────────
  mk_q_row <- function(lbl, q, df_q, pv, sg) {
    if (!ma_is_finite_scalar(q) || !ma_is_finite_scalar(df_q) || df_q <= 0) return(NULL)
    data.frame(
      test     = lbl, subgroup = sg,
      stat     = sprintf("Q(%s) = %.2f", ma_format_df(df_q), q),
      pval     = as.numeric(pv),
      stringsAsFactors = FALSE
    )
  }

  t_rows <- list()
  t_fns  <- character(0)
  if (!ma_nonempty_str(opts$reference_treatment)) {
    t_fns <- c(t_fns, "Select a reference treatment to see comparisons versus a specific reference.")
  }
  decomp_cache <- list()

  for (sn in names(vis_scopes)) {
    sc <- vis_scopes[[sn]]
    if (!is.null(sc$error) || is.null(sc$fit)) {
      t_fns <- c(t_fns, sprintf("%s failed: %s", sc$subgroup, sc$error %||% "Unknown error"))
      next
    }
    if (sc$n_omitted > 0L) t_fns <- c(t_fns, sprintf("%s: %d observation(s) omitted due to missing values.", sc$subgroup, sc$n_omitted))
    f <- sc$fit
    if (inherits(f, "netcomb")) {
      disc <- isTRUE(sc$comp_meta$disconnected)
      t_rows <- c(t_rows, list(
        mk_q_row("Additive model", f$Q.additive, f$df.Q.additive, f$pval.Q.additive, sc$subgroup),
        if (!disc) mk_q_row("Standard model", f$Q.standard, f$df.Q.standard, f$pval.Q.standard, sc$subgroup),
        if (!disc) mk_q_row("Difference", f$Q.diff, f$df.Q.diff, f$pval.Q.diff, sc$subgroup)
      ))
      if (disc) t_fns <- c(t_fns, "The network is disconnected: the component model is fitted to the subnetworks jointly.")
    } else {
      t_rows <- c(t_rows, list(
        mk_q_row("Total",           f$Q,               f$df.Q,               f$pval.Q,               sc$subgroup),
        mk_q_row("Within designs",  f$Q.heterogeneity, f$df.Q.heterogeneity, f$pval.Q.heterogeneity, sc$subgroup),
        mk_q_row("Between designs", f$Q.inconsistency, f$df.Q.inconsistency, f$pval.Q.inconsistency, sc$subgroup)
      ))
      if (.nma_is_random_fit(f)) {
        dc_res <- nma_decomp_step(sc)
        decomp_cache[[sn]] <- dc_res
        if (is.null(dc_res$error)) {
          ia_q <- dc_res$decomp[[if (is.null(f$tau.preset)) "Q.inc.random" else "Q.inc.random.preset"]]
          if (!is.null(ia_q)) {
            t_rows[[length(t_rows) + 1L]] <- mk_q_row("Between designs (design-by-treatment interaction)",
                                                      ia_q$Q, ia_q$df, ia_q$pval, sc$subgroup)
          }
        }
      }
    }
  }
  t_df <- ma_safe_rbind(t_rows)
  tc <- list(jaspNg::jasp_col("test", "", "string"))
  if (has_sg) tc[[length(tc) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
  tc <- c(tc, list(jaspNg::jasp_col("stat", "Test", "string"), jaspNg::jasp_col("pval", "p", "pvalue")))
  report$table(id = "tests_table", title = "Network Meta-Analytic Tests",
               columns = tc, rows = ma_df_to_rows(t_df, vapply(tc, `[[`, character(1L), "key")),
               footnotes = unique(t_fns))

  # ── 3. Heterogeneity Table ──────────────────────────────────────────────────
  h_rows <- list()
  for (sc in ok_scopes) {
    f <- sc$fit
    if (inherits(f, "netmetabin")) next
    rnd_f <- .nma_is_random_fit(f)
    if (rnd_f && isTRUE(opts$heterogeneity_tau)) {
      h_rows[[length(h_rows) + 1L]] <- data.frame(par = "\u03c4", subgroup = sc$subgroup,
                                                  est = as.numeric(f$tau), l_ci = NA_real_, u_ci = NA_real_, stringsAsFactors = FALSE)
    }
    if (rnd_f && isTRUE(opts$heterogeneity_tau2)) {
      h_rows[[length(h_rows) + 1L]] <- data.frame(par = "\u03c4\u00b2", subgroup = sc$subgroup,
                                                  est = as.numeric(f$tau2), l_ci = NA_real_, u_ci = NA_real_, stringsAsFactors = FALSE)
    }
    if (isTRUE(opts$heterogeneity_i2) && !is.null(f$I2)) {
      h_rows[[length(h_rows) + 1L]] <- data.frame(par = "I\u00b2 (%)", subgroup = sc$subgroup,
                                                  est = 100 * as.numeric(f$I2),
                                                  l_ci = 100 * as.numeric(f$lower.I2 %||% NA_real_),
                                                  u_ci = 100 * as.numeric(f$upper.I2 %||% NA_real_),
                                                  stringsAsFactors = FALSE)
    }
  }
  h_df <- ma_safe_rbind(h_rows)
  if (nrow(h_df) > 0L) {
    hc <- list(jaspNg::jasp_col("par", "", "string"))
    if (has_sg) hc[[length(hc) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
    hc[[length(hc) + 1L]] <- jaspNg::jasp_col("est", "Estimate", "number")
    hc <- ma_add_stat_columns(hc, include_se = FALSE, include_ci = isTRUE(opts$confidence_intervals),
                              include_pi = FALSE, ci_level = ci_lvl, transformed = FALSE)
    report$table(id = "heterogeneity_table", title = "Heterogeneity",
                 columns = hc, rows = ma_df_to_rows(h_df, vapply(hc, `[[`, character(1L), "key")))
  }

  # ── 4. Treatment Effects Table ──────────────────────────────────────────────
  want_te <- isTRUE(opts$treatment_effects) &&
    (identical(opts$treatment_effects_comparisons, "allPairwise") || ma_nonempty_str(opts$reference_treatment) || length(ok_scopes) > 0L)
  if (want_te && length(ok_scopes) > 0L) {
    refs <- unique(vapply(ok_scopes, function(s) s$fit$reference.group, character(1L)))
    by_ref <- identical(opts$treatment_effects_comparisons, "versusReference") && length(refs) == 1L
    any_t  <- any(vapply(ok_scopes, function(s) .nma_is_test_fit(s$fit), logical(1L)))
    any_pi <- isTRUE(opts$prediction_intervals) && !is_comp && any(vapply(ok_scopes, function(s) .nma_has_pi(s$fit), logical(1L)))

    te_rows <- lapply(ok_scopes, function(sc) {
      f <- sc$fit
      el <- .nma_eff_elem(f)
      trts <- f$trts
      ref <- f$reference.group
      pairs <- if (identical(opts$treatment_effects_comparisons, "versusReference")) {
        data.frame(first = setdiff(trts, ref), second = ref, stringsAsFactors = FALSE)
      } else {
        do.call(rbind, lapply(seq_len(length(trts) - 1L), function(i) {
          data.frame(first = trts[i], second = trts[-seq_len(i)], stringsAsFactors = FALSE)
        }))
      }
      idx <- cbind(match(pairs$first, trts), match(pairs$second, trts))
      data.frame(
        comparison = if (by_ref) pairs$first else sprintf("%s vs. %s", pairs$first, pairs$second),
        subgroup   = sc$subgroup,
        est        = ma_apply_transform(f[[paste0("TE.", el)]][idx], t_name),
        se         = as.numeric(f[[paste0("seTE.", el)]][idx]),
        l_ci       = ma_apply_transform(f[[paste0("lower.", el)]][idx], t_name),
        u_ci       = ma_apply_transform(f[[paste0("upper.", el)]][idx], t_name),
        l_pi       = if (any_pi && .nma_has_pi(f)) ma_apply_transform(f$lower.predict[idx], t_name) else NA_real_,
        u_pi       = if (any_pi && .nma_has_pi(f)) ma_apply_transform(f$upper.predict[idx], t_name) else NA_real_,
        stat       = as.numeric(f[[paste0("statistic.", el)]][idx]),
        df         = if (.nma_is_test_fit(f)) jaspNg::jasp_cell_int(f$df.Q) %||% NA_integer_ else NA_integer_,
        pval       = as.numeric(f[[paste0("pval.", el)]][idx]),
        stringsAsFactors = FALSE
      )
    })
    te_df <- ma_safe_rbind(te_rows)
    tec <- list(jaspNg::jasp_col("comparison", if (by_ref) "Treatment" else "Comparison", "string"))
    if (has_sg) tec[[length(tec) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
    tec[[length(tec) + 1L]] <- jaspNg::jasp_col("est", "Estimate", "number")
    tec <- ma_add_stat_columns(tec, include_se = isTRUE(opts$standard_errors),
                               include_ci = isTRUE(opts$confidence_intervals),
                               include_pi = any_pi, ci_level = ci_lvl, transformed = transformed)
    tec[[length(tec) + 1L]] <- jaspNg::jasp_col("stat", if (any_t) "t" else "z", "number")
    if (any_t) tec[[length(tec) + 1L]] <- jaspNg::jasp_col("df", "df", "int")
    tec[[length(tec) + 1L]] <- jaspNg::jasp_col("pval", "p", "pvalue")

    te_title <- if (by_ref) sprintf("Treatment Effects vs. %s", refs[1L]) else "Treatment Effects"
    te_fns <- character(0)
    if (transformed) te_fns <- c(te_fns, sprintf("Treatment effects transformed via %s.", ma_transform_label(t_name)))
    report$table(id = "treatment_effects_table", title = te_title,
                 columns = tec, rows = ma_df_to_rows(te_df, vapply(tec, `[[`, character(1L), "key")),
                 footnotes = te_fns)
  }

  # ── 5. Component Effects Table ──────────────────────────────────────────────
  if (is_comp && isTRUE(opts$component_effects)) {
    ce_rows <- lapply(ok_scopes, function(sc) {
      f <- sc$fit
      if (!inherits(f, "netcomb")) return(NULL)
      el <- .nma_eff_elem(f)
      data.frame(
        component = as.character(f$comps),
        subgroup  = sc$subgroup,
        est       = ma_apply_transform(f[[paste0("Comp.", el)]], t_name),
        se        = as.numeric(f[[paste0("seComp.", el)]]),
        l_ci      = ma_apply_transform(f[[paste0("lower.Comp.", el)]], t_name),
        u_ci      = ma_apply_transform(f[[paste0("upper.Comp.", el)]], t_name),
        stat      = as.numeric(f[[paste0("statistic.Comp.", el)]]),
        pval      = as.numeric(f[[paste0("pval.Comp.", el)]]),
        stringsAsFactors = FALSE
      )
    })
    ce_df <- ma_safe_rbind(ce_rows)
    if (nrow(ce_df) > 0L) {
      cec <- list(jaspNg::jasp_col("component", "Component", "string"))
      if (has_sg) cec[[length(cec) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
      cec[[length(cec) + 1L]] <- jaspNg::jasp_col("est", "Estimate", "number")
      cec <- ma_add_stat_columns(cec, include_se = isTRUE(opts$standard_errors),
                                 include_ci = isTRUE(opts$confidence_intervals),
                                 include_pi = FALSE, ci_level = ci_lvl, transformed = transformed)
      cec <- c(cec, list(jaspNg::jasp_col("stat", "z", "number"), jaspNg::jasp_col("pval", "p", "pvalue")))
      report$table(id = "component_effects_table", title = "Component Effects",
                   columns = cec, rows = ma_df_to_rows(ce_df, vapply(cec, `[[`, character(1L), "key")))
    }
  }

  # ── 6. Ranking (P-score + Rankogram Resampling) ─────────────────────────────
  can_resamp <- !is_comp && !is_count
  want_resamp_tbl <- can_resamp && isTRUE(opts$ranking_table) && (
    isTRUE(opts$ranking_sucra) || isTRUE(opts$ranking_probability_of_being_best) ||
    isTRUE(opts$ranking_mean_rank) || isTRUE(opts$ranking_median_rank)
  )
  want_rankogram <- can_resamp && isTRUE(opts$rankogram)
  need_pscore <- (isTRUE(opts$ranking_table) && isTRUE(opts$ranking_p_score)) ||
    (isTRUE(opts$league_table) && identical(opts$league_table_order, "ranking")) ||
    (isTRUE(opts$forest_plot) && identical(opts$forest_plot_order, "ranking"))
  need_resamp <- want_resamp_tbl || want_rankogram

  rank_cache <- list()
  if (need_pscore || need_resamp) {
    sm_val <- .nma_small_values(opts)
    for (sn in names(ok_scopes)) {
      rank_cache[[sn]] <- nma_rank_step(
        scope_res    = ok_scopes[[sn]],
        small_values = sm_val,
        want_pscore  = need_pscore,
        want_resamp  = need_resamp,
        nsim         = opts$ranking_number_of_simulations,
        set_seed     = opts$set_seed,
        seed         = opts$seed
      )
    }
  }

  get_trt_order <- function(sn, mode) {
    f <- ok_scopes[[sn]]$fit
    trts <- f$trts
    if (identical(mode, "ranking") && !is.null(rank_cache[[sn]]$netrank)) {
      ps <- rank_cache[[sn]]$netrank[[paste0("ranking.", .nma_eff_elem(f))]]
      return(names(sort(ps[trts], decreasing = TRUE)))
    }
    if (identical(mode, "effectSize")) {
      te_v <- f[[paste0("TE.", .nma_eff_elem(f))]][trts, f$reference.group]
      return(trts[order(te_v)])
    }
    trts
  }

  # League Table
  if (isTRUE(opts$league_table) && length(ok_scopes) > 0L) {
    dec <- as.integer(opts$league_table_decimals %||% 2L)
    show_ci_l <- isTRUE(opts$league_table_confidence_intervals)
    for (sn in names(ok_scopes)) {
      sc <- ok_scopes[[sn]]
      f <- sc$fit
      el <- .nma_eff_elem(f)
      trts <- get_trt_order(sn, opts$league_table_order)
      direct_u <- isTRUE(opts$league_table_direct_estimates) && !inherits(f, "netcomb")

      net_e <- ma_apply_transform(f[[paste0("TE.", el)]][trts, trts, drop = FALSE], t_name)
      net_l <- ma_apply_transform(f[[paste0("lower.", el)]][trts, trts, drop = FALSE], t_name)
      net_u <- ma_apply_transform(f[[paste0("upper.", el)]][trts, trts, drop = FALSE], t_name)

      if (direct_u) {
        up_e <- ma_apply_transform(f[[paste0("TE.direct.", el)]][trts, trts, drop = FALSE], t_name)
        up_l <- ma_apply_transform(f[[paste0("lower.direct.", el)]][trts, trts, drop = FALSE], t_name)
        up_u <- ma_apply_transform(f[[paste0("upper.direct.", el)]][trts, trts, drop = FALSE], t_name)
      } else {
        up_e <- net_e; up_l <- net_l; up_u <- net_u
      }

      n_t <- length(trts)
      cells <- matrix("", nrow = n_t, ncol = n_t)
      fmt_c <- function(e, l, u) {
        if (!ma_is_finite_scalar(e)) return("")
        if (show_ci_l && ma_is_finite_scalar(l) && ma_is_finite_scalar(u)) ma_format_ci(e, l, u, digits = dec)
        else sprintf(paste0("%.", dec, "f"), e)
      }
      for (r in seq_len(n_t)) {
        for (c_i in seq_len(n_t)) {
          if (r == c_i) cells[r, c_i] <- trts[r]
          else if (r > c_i) cells[r, c_i] <- fmt_c(net_e[c_i, r], net_l[c_i, r], net_u[c_i, r])
          else cells[r, c_i] <- fmt_c(up_e[r, c_i], up_l[r, c_i], up_u[r, c_i])
        }
      }
      ck <- paste0("trt", seq_len(n_t))
      ldf <- as.data.frame(cells, stringsAsFactors = FALSE)
      names(ldf) <- ck
      ldf$treatment <- trts
      lcols <- c(
        list(jaspNg::jasp_col("treatment", "Treatment", "string")),
        lapply(seq_len(n_t), function(j) jaspNg::jasp_col(ck[j], trts[j], "string"))
      )
      report$table(
        id        = if (has_sg) ma_slug_id(sc$subgroup, prefix = "league") else "league_table",
        title     = if (has_sg) sprintf("League Table (%s)", sc$subgroup) else "League Table",
        columns   = lcols,
        rows      = ma_df_to_rows(ldf, c("treatment", ck)),
        footnotes = c(if (direct_u) "Lower triangle: network estimates (col vs row). Upper triangle: direct estimates (row vs col)."
                      else "Lower triangle: network estimates (col vs row). Upper triangle: network estimates (row vs col).")
      )
    }
  }

  # Ranking Table & Rankogram Plot
  if (isTRUE(opts$ranking_table) && (isTRUE(opts$ranking_p_score) || want_resamp_tbl) && length(ok_scopes) > 0L) {
    rk_rows <- lapply(names(ok_scopes), function(sn) {
      sc <- ok_scopes[[sn]]
      f <- sc$fit; el <- .nma_eff_elem(f); trts <- f$trts
      rc <- rank_cache[[sn]]
      df_r <- data.frame(treatment = trts, subgroup = sc$subgroup, stringsAsFactors = FALSE)
      if (isTRUE(opts$ranking_p_score) && !is.null(rc$netrank)) {
        df_r$pScore <- as.numeric(rc$netrank[[paste0("ranking.", el)]][trts])
      }
      if (want_resamp_tbl && !is.null(rc$rankogram)) {
        rg <- rc$rankogram
        if (isTRUE(opts$ranking_sucra))                   df_r$sucra      <- as.numeric(rg[[paste0("ranking.", el)]][trts])
        if (isTRUE(opts$ranking_probability_of_being_best)) df_r$pBest    <- as.numeric(rg[[paste0("ranking.matrix.", el)]][trts, 1L])
        if (isTRUE(opts$ranking_mean_rank))               df_r$meanRank   <- as.numeric(rg[[paste0("meanranks.", el)]][trts])
        if (isTRUE(opts$ranking_median_rank))             df_r$medianRank <- as.numeric(rg[[paste0("medianranks.", el)]][trts])
      }
      sc_ord <- df_r$pScore %||% df_r$sucra
      if (!is.null(sc_ord)) df_r <- df_r[order(-sc_ord), , drop = FALSE]
      df_r
    })
    rk_df <- ma_safe_rbind(rk_rows)
    rkc <- list(jaspNg::jasp_col("treatment", "Treatment", "string"))
    if (has_sg) rkc[[length(rkc) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
    if ("pScore" %in% names(rk_df))     rkc[[length(rkc) + 1L]] <- jaspNg::jasp_col("pScore",     "P-score",     "number")
    if ("sucra" %in% names(rk_df))      rkc[[length(rkc) + 1L]] <- jaspNg::jasp_col("sucra",      "SUCRA",       "number")
    if ("pBest" %in% names(rk_df))      rkc[[length(rkc) + 1L]] <- jaspNg::jasp_col("pBest",      "P(best)",     "number")
    if ("meanRank" %in% names(rk_df))   rkc[[length(rkc) + 1L]] <- jaspNg::jasp_col("meanRank",   "Mean rank",   "number")
    if ("medianRank" %in% names(rk_df)) rkc[[length(rkc) + 1L]] <- jaspNg::jasp_col("medianRank", "Median rank", "number")
    report$table(
      id        = "ranking_table",
      title     = "Ranking of Treatments",
      columns   = rkc,
      rows      = ma_df_to_rows(rk_df, vapply(rkc, `[[`, character(1L), "key")),
      footnotes = c(if (identical(opts$beneficial_effect, "negative")) "Negative treatment effects are considered beneficial."
                    else "Positive treatment effects are considered beneficial.")
    )
  }

  if (want_rankogram && length(ok_scopes) > 0L) {
    for (sn in names(ok_scopes)) {
      rc <- rank_cache[[sn]]
      if (is.null(rc$rankogram)) next
      ptitle <- if (has_sg) sprintf("Rankogram (%s)", ok_scopes[[sn]]$subgroup) else "Rankogram"
      ps <- .nma_plot_rankogram_vl6(rc$rankogram, cumulative = isTRUE(opts$rankogram_cumulative), title = ptitle)
      report$plot(id = if (has_sg) ma_slug_id(ok_scopes[[sn]]$subgroup, prefix = "rankogram") else "rankogram_plot",
                  title = ptitle, spec = ps)
    }
  }

  # ── 7. Network Meta-Regression & Subgroup Differences ───────────────────────
  if (.nma_uses_predictor(opts) && length(ok_scopes) > 0L) {
    cov_disp <- ma_display_name(data, opts$predictors)
    mr_t_rows <- list(); mr_c_rows <- list(); mr_fns <- character(0)
    for (sn in names(ok_scopes)) {
      sc <- ok_scopes[[sn]]
      mr <- nma_metareg_step(sc, opts$metaregression_assumption, opts$method)
      if (!is.null(mr$error)) {
        mr_fns <- c(mr_fns, sprintf("%s: %s", sc$subgroup, mr$error))
        next
      }
      if (!is.null(mr$moderation)) {
        mr_t_rows[[length(mr_t_rows) + 1L]] <- mk_q_row("Moderation", mr$moderation[["stat"]], mr$moderation[["df"]], mr$moderation[["pval"]], sc$subgroup)
      }
      if (!is.null(mr$residual)) {
        mr_t_rows[[length(mr_t_rows) + 1L]] <- mk_q_row("Residual heterogeneity", mr$residual[["stat"]], mr$residual[["df"]], mr$residual[["pval"]], sc$subgroup)
      }
      cf <- mr$coefficients
      pred_lbl <- if (length(mr$levels) == 2L) sprintf("%s (%s)", cov_disp, mr$levels[2L]) else cov_disp
      terms_v <- ifelse(
        cf$type == "d",
        sprintf("%s vs. %s", cf$treatment, mr$reference),
        if (identical(opts$metaregression_assumption, "independent")) sprintf("%s vs. %s \u00d7 %s", cf$treatment, mr$reference, pred_lbl)
        else pred_lbl
      )
      est_v <- cf$est; lci_v <- cf$lCi; uci_v <- cf$uCi; se_v <- cf$se
      if (transformed) {
        dm <- cf$type == "d"
        est_v[dm] <- ma_apply_transform(est_v[dm], t_name)
        lci_v[dm] <- ma_apply_transform(lci_v[dm], t_name)
        uci_v[dm] <- ma_apply_transform(uci_v[dm], t_name)
        se_v[dm]  <- NA_real_
      }
      mr_c_rows[[length(mr_c_rows) + 1L]] <- data.frame(
        term = terms_v, subgroup = sc$subgroup, est = est_v, se = se_v,
        l_ci = lci_v, u_ci = uci_v, stat = cf$stat, pval = cf$pval,
        stringsAsFactors = FALSE
      )
    }
    mr_t_df <- ma_safe_rbind(mr_t_rows)
    if (nrow(mr_t_df) > 0L || length(mr_fns) > 0L) {
      mtc <- list(jaspNg::jasp_col("test", "", "string"))
      if (has_sg) mtc[[length(mtc) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
      mtc <- c(mtc, list(jaspNg::jasp_col("stat", "Test", "string"), jaspNg::jasp_col("pval", "p", "pvalue")))
      report$table(id = "metaregression_tests_table", title = "Network Meta-Regression Tests",
                   columns = mtc, rows = ma_df_to_rows(mr_t_df, vapply(mtc, `[[`, character(1L), "key")),
                   footnotes = unique(mr_fns))
    }
    mr_c_df <- ma_safe_rbind(mr_c_rows)
    if (nrow(mr_c_df) > 0L) {
      mcc <- list(jaspNg::jasp_col("term", "", "string"))
      if (has_sg) mcc[[length(mcc) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
      mcc[[length(mcc) + 1L]] <- jaspNg::jasp_col("est", "Estimate", "number")
      mcc <- ma_add_stat_columns(mcc, include_se = isTRUE(opts$standard_errors),
                                 include_ci = isTRUE(opts$confidence_intervals),
                                 include_pi = FALSE, ci_level = ci_lvl, transformed = FALSE)
      mcc <- c(mcc, list(jaspNg::jasp_col("stat", "z", "number"), jaspNg::jasp_col("pval", "p", "pvalue")))
      report$table(id = "metaregression_coef_table", title = "Network Meta-Regression Coefficients",
                   columns = mcc, rows = ma_df_to_rows(mr_c_df, vapply(mcc, `[[`, character(1L), "key")))
    }
  }

  if (has_sg) {
    sg_fits <- Filter(function(s) !is.null(s$fit), all_scopes[names(all_scopes) != "__fullDataset"])
    if (length(sg_fits) >= 2L) {
      all_trts <- sort(unique(unlist(lapply(sg_fits, function(s) s$fit$trts))))
      sd_rows <- list()
      if (length(all_trts) >= 2L) {
        for (i in seq_len(length(all_trts) - 1L)) {
          for (j in seq.int(i + 1L, length(all_trts))) {
            pair <- c(all_trts[i], all_trts[j])
            est_m <- vapply(sg_fits, function(sc) {
              f <- sc$fit; el <- .nma_eff_elem(f)
              if (!all(pair %in% f$trts)) return(c(NA_real_, NA_real_))
              c(f[[paste0("TE.", el)]][pair[1L], pair[2L]], f[[paste0("seTE.", el)]][pair[1L], pair[2L]])
            }, numeric(2L))
            ok_e <- is.finite(est_m[1L, ]) & is.finite(est_m[2L, ]) & est_m[2L, ] > 0
            if (sum(ok_e) < 2L) next
            w <- 1 / est_m[2L, ok_e]^2
            mu <- sum(w * est_m[1L, ok_e]) / sum(w)
            qv <- sum(w * (est_m[1L, ok_e] - mu)^2)
            df_q <- as.integer(sum(ok_e) - 1L)
            sd_rows[[length(sd_rows) + 1L]] <- data.frame(
              comparison = sprintf("%s vs. %s", pair[1L], pair[2L]),
              Q = qv, df = df_q, pval = stats::pchisq(qv, df_q, lower.tail = FALSE),
              stringsAsFactors = FALSE
            )
          }
        }
      }
      sd_df <- ma_safe_rbind(sd_rows)
      if (nrow(sd_df) > 0L) {
        sdc <- list(
          jaspNg::jasp_col("comparison", "Comparison", "string"),
          jaspNg::jasp_col("Q", "Q", "number"),
          jaspNg::jasp_col("df", "df", "int"),
          jaspNg::jasp_col("pval", "p", "pvalue")
        )
        report$table(id = "subgroup_differences_table", title = "Test for Subgroup Differences",
                     columns = sdc, rows = ma_df_to_rows(sd_df, c("comparison", "Q", "df", "pval")))
      }
    }
  }

  # ── 8. Inconsistency (Design Decomposition, Node Splitting, Net Heat Plot) ──
  if (!is_comp && length(ok_scopes) > 0L) {
    if (isTRUE(opts$design_decomposition) && !is_count) {
      w_rows <- list(); d_rows <- list()
      for (sn in names(ok_scopes)) {
        dc_res <- decomp_cache[[sn]] %||% nma_decomp_step(ok_scopes[[sn]])
        if (!is.null(dc_res$error)) next
        qh <- dc_res$decomp$Q.het.design
        if (!is.null(qh) && nrow(qh) > 0L) {
          qh <- qh[qh$df > 0, , drop = FALSE]
          if (nrow(qh) > 0L) w_rows[[length(w_rows) + 1L]] <- data.frame(design = as.character(qh$design), subgroup = ok_scopes[[sn]]$subgroup, Q = qh$Q, df = as.integer(qh$df), pval = qh$pval, stringsAsFactors = FALSE)
        }
        qd <- dc_res$decomp$Q.inc.detach
        if (!is.null(qd) && nrow(qd) > 0L) {
          d_rows[[length(d_rows) + 1L]] <- data.frame(design = as.character(qd$design), subgroup = ok_scopes[[sn]]$subgroup, Q = qd$Q, df = as.integer(qd$df), pval = qd$pval, stringsAsFactors = FALSE)
        }
      }
      mk_dc_cols <- function(lbl) {
        c(list(jaspNg::jasp_col("design", lbl, "string")),
          if (has_sg) list(jaspNg::jasp_col("subgroup", "Subgroup", "string")),
          list(jaspNg::jasp_col("Q", "Q", "number"), jaspNg::jasp_col("df", "df", "int"), jaspNg::jasp_col("pval", "p", "pvalue")))
      }
      w_df <- ma_safe_rbind(w_rows)
      if (nrow(w_df) > 0L) {
        wc <- mk_dc_cols("Design")
        report$table(id = "design_decomp_within", title = "Within-Design Heterogeneity",
                     columns = wc, rows = ma_df_to_rows(w_df, vapply(wc, `[[`, character(1L), "key")))
      }
      d_df <- ma_safe_rbind(d_rows)
      if (nrow(d_df) > 0L) {
        dc_c <- mk_dc_cols("Detached design")
        report$table(id = "design_decomp_detach", title = "Between-Designs Inconsistency After Detaching Single Designs",
                     columns = dc_c, rows = ma_df_to_rows(d_df, vapply(dc_c, `[[`, character(1L), "key")))
      }
    }

    if (isTRUE(opts$direct_indirect_evidence) && !identical(pooling, "penalizedLogisticRegression")) {
      ns_rows <- list()
      ns_splits <- list()
      for (sn in names(ok_scopes)) {
        sc <- ok_scopes[[sn]]
        sp_res <- nma_netsplit_step(sc, opts$direct_indirect_evidence_method)
        if (!is.null(sp_res$error)) next
        sp <- sp_res$split
        el <- .nma_eff_elem(sc$fit)
        nw <- sp[[el]]; dr <- sp[[paste0("direct.", el)]]; ind <- sp[[paste0("indirect.", el)]]; cmp <- sp[[paste0("compare.", el)]]
        prop_v <- sp[[paste0("prop.", el)]]
        df_s <- data.frame(
          comparison    = .nma_comp_labels(sp$comparison, sc$fit$trts, sp$sep.trts %||% ":"),
          subgroup      = sc$subgroup,
          k             = as.integer(sp$k),
          proportion    = if (is.null(prop_v)) NA_real_ else as.numeric(prop_v),
          est           = ma_apply_transform(nw$TE, t_name),
          lCi           = ma_apply_transform(nw$lower, t_name),
          uCi           = ma_apply_transform(nw$upper, t_name),
          estDirect     = ma_apply_transform(dr$TE, t_name),
          lCiDirect     = ma_apply_transform(dr$lower, t_name),
          uCiDirect     = ma_apply_transform(dr$upper, t_name),
          estIndirect   = ma_apply_transform(ind$TE, t_name),
          lCiIndirect   = ma_apply_transform(ind$lower, t_name),
          uCiIndirect   = ma_apply_transform(ind$upper, t_name),
          estDifference = ma_apply_transform(cmp$TE, t_name),
          lCiDifference = ma_apply_transform(cmp$lower, t_name),
          uCiDifference = ma_apply_transform(cmp$upper, t_name),
          z             = as.numeric(cmp$z %||% cmp$statistic),
          pval          = as.numeric(cmp$p),
          stringsAsFactors = FALSE
        )
        has_d <- !is.na(dr$TE); has_i <- !is.na(ind$TE)
        sel <- switch(opts$direct_indirect_evidence_show, both = has_d & has_i, withDirect = has_d, rep(TRUE, nrow(df_s)))
        df_s <- df_s[sel & !is.na(nw$TE), , drop = FALSE]
        ns_rows[[length(ns_rows) + 1L]] <- df_s
        ns_splits[[sn]] <- df_s[has_d[sel & !is.na(nw$TE)] & has_i[sel & !is.na(nw$TE)], , drop = FALSE]
      }
      ns_df <- ma_safe_rbind(ns_rows)
      if (nrow(ns_df) > 0L) {
        nsc <- list(jaspNg::jasp_col("comparison", "Comparison", "string"))
        if (has_sg) nsc[[length(nsc) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
        nsc[[length(nsc) + 1L]] <- jaspNg::jasp_col("k", "k", "int")
        if (!is_count) nsc[[length(nsc) + 1L]] <- jaspNg::jasp_col("proportion", "Direct proportion", "number")
        for (grp in list(list("", "Network"), list("Direct", "Direct"), list("Indirect", "Indirect"),
                         list("Difference", if (identical(t_name, "exponential")) "Ratio" else "Difference"))) {
          suf <- grp[[1L]]; ot <- grp[[2L]]
          nsc[[length(nsc) + 1L]] <- jaspNg::jasp_col(paste0("est", suf), "Estimate", "number", overtitle = ot)
          if (identical(suf, "Difference")) {
            nsc[[length(nsc) + 1L]] <- jaspNg::jasp_col("z", "z", "number", overtitle = ot)
            nsc[[length(nsc) + 1L]] <- jaspNg::jasp_col("pval", "p", "pvalue", overtitle = ot)
          }
          if (isTRUE(opts$confidence_intervals)) {
            nsc[[length(nsc) + 1L]] <- jaspNg::jasp_col(paste0("lCi", suf), "Lower", "number", overtitle = ot)
            nsc[[length(nsc) + 1L]] <- jaspNg::jasp_col(paste0("uCi", suf), "Upper", "number", overtitle = ot)
          }
        }
        report$table(id = "node_splitting_table", title = "Direct and Indirect Evidence",
                     columns = nsc, rows = ma_df_to_rows(ns_df, vapply(nsc, `[[`, character(1L), "key")))
      }

      if (isTRUE(opts$direct_indirect_evidence_forest_plot)) {
        for (sn in names(ns_splits)) {
          df_b <- ns_splits[[sn]]
          if (is.null(df_b) || nrow(df_b) == 0L) next
          fp_list <- list()
          for (i in seq_len(nrow(df_b))) {
            cmp_lbl <- df_b$comparison[i]
            fp_list[[length(fp_list) + 1L]] <- data.frame(
              label = c(paste0(cmp_lbl, " (Direct)"), paste0(cmp_lbl, " (Indirect)"), paste0(cmp_lbl, " (Network)")),
              est   = c(df_b$estDirect[i], df_b$estIndirect[i], df_b$est[i]),
              l_ci  = c(df_b$lCiDirect[i], df_b$lCiIndirect[i], df_b$lCi[i]),
              u_ci  = c(df_b$uCiDirect[i], df_b$uCiIndirect[i], df_b$uCi[i]),
              group = factor(c("Direct", "Indirect", "Network"), levels = c("Direct", "Indirect", "Network")),
              kind  = c("study", "study", "estimate"),
              stringsAsFactors = FALSE
            )
          }
          fp_df <- do.call(rbind, fp_list)
          ps <- ma_plot_forest(
            rows_df = fp_df,
            effect_label = opts$forest_plot_auxiliary_effect_label %||% "Effect Size",
            digits = opts$forest_plot_auxiliary_digits %||% 2L,
            show_right_text = isTRUE(opts$forest_plot_estimates_and_confidence_intervals),
            ref_lines = if (identical(t_name, "exponential")) 1 else 0,
            color_title = "Evidence"
          )
          report$plot(
            id    = if (has_sg) ma_slug_id(ok_scopes[[sn]]$subgroup, prefix = "ns_forest") else "node_splitting_forest_plot",
            title = if (has_sg) sprintf("Direct and Indirect Evidence (%s)", ok_scopes[[sn]]$subgroup) else "Direct and Indirect Evidence",
            spec  = ps
          )
        }
      }
    }

    if (isTRUE(opts$net_heat_plot) && !is_count) {
      for (sn in names(ok_scopes)) {
        hr <- nma_netheat_step(ok_scopes[[sn]])
        if (!is.null(hr$error)) {
          report$callout(id = ma_slug_id(ok_scopes[[sn]]$subgroup, prefix = "nh_info"),
                         title = "Net Heat Plot", content = hr$error, level = "info")
        } else {
          ptitle <- if (has_sg) sprintf("Net Heat Plot (%s)", ok_scopes[[sn]]$subgroup) else "Net Heat Plot"
          ps <- .nma_plot_netheat_vl6(hr, title = ptitle)
          report$plot(id = if (has_sg) ma_slug_id(ok_scopes[[sn]]$subgroup, prefix = "netheat") else "net_heat_plot",
                      title = ptitle, spec = ps)
        }
      }
    }
  }

  # ── 9. Evidence Structure (Direct Proportion, Contribution Matrix, Study Impact, Pairwise) ─
  if (!is_comp && length(ok_scopes) > 0L) {
    if (isTRUE(opts$direct_evidence_proportion)) {
      de_rows <- lapply(ok_scopes, function(sc) {
        er <- nma_evidence_step(sc, "measures")
        if (!is.null(er$error)) return(NULL)
        m <- er$result
        data.frame(
          comparison = .nma_comp_labels(names(m$proportion), sc$fit$trts, .nma_sep(sc$fit)),
          subgroup   = sc$subgroup,
          proportion = as.numeric(m$proportion),
          meanPath   = as.numeric(m$meanpath),
          minPar     = if (is.null(m$minpar)) NA_real_ else as.numeric(m$minpar),
          stringsAsFactors = FALSE
        )
      })
      de_df <- ma_safe_rbind(de_rows)
      if (nrow(de_df) > 0L) {
        dec_c <- list(jaspNg::jasp_col("comparison", "Comparison", "string"))
        if (has_sg) dec_c[[length(dec_c) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
        dec_c[[length(dec_c) + 1L]] <- jaspNg::jasp_col("proportion", "Direct evidence proportion", "number")
        if (!is_count) {
          dec_c <- c(dec_c, list(
            jaspNg::jasp_col("meanPath", "Mean path length", "number"),
            jaspNg::jasp_col("minPar",   "Minimal parallelism", "number")
          ))
        }
        report$table(id = "direct_evidence_table", title = "Direct Evidence",
                     columns = dec_c, rows = ma_df_to_rows(de_df, vapply(dec_c, `[[`, character(1L), "key")))
      }
    }

    if (isTRUE(opts$contribution_matrix) && !is_count) {
      for (sn in names(ok_scopes)) {
        sc <- ok_scopes[[sn]]
        er <- nma_evidence_step(sc, "contrib", opts$contribution_matrix_method)
        if (!is.null(er$error)) next
        mat <- 100 * er$result[[.nma_eff_elem(sc$fit)]]
        if (is.null(mat) || !is.matrix(mat)) next
        r_lbls <- .nma_comp_labels(rownames(mat), sc$fit$trts, .nma_sep(sc$fit))
        c_lbls <- .nma_comp_labels(colnames(mat), sc$fit$trts, .nma_sep(sc$fit))
        ck <- paste0("c", seq_along(c_lbls))
        cdf <- as.data.frame(mat)
        names(cdf) <- ck
        cdf$row <- r_lbls
        cols <- c(list(jaspNg::jasp_col("row", "Network comparison", "string")),
                  lapply(seq_along(c_lbls), function(j) jaspNg::jasp_col(ck[j], c_lbls[j], "number")))
        report$table(id = if (has_sg) ma_slug_id(sc$subgroup, prefix = "contrib") else "contribution_matrix_table",
                     title = if (has_sg) sprintf("Contribution Matrix (%s)", sc$subgroup) else "Contribution Matrix",
                     columns = cols, rows = ma_df_to_rows(cdf, c("row", ck)))
      }
    }

    if (isTRUE(opts$study_impact)) {
      for (sn in names(ok_scopes)) {
        sc <- ok_scopes[[sn]]
        er <- nma_evidence_step(sc, "impact")
        if (!is.null(er$error)) next
        mat <- 100 * er$result[[paste0("impact.", .nma_eff_elem(sc$fit))]]
        if (is.null(mat) || !is.matrix(mat)) next
        ref <- if (!(isTRUE(opts$treatment_effects) && identical(opts$treatment_effects_comparisons, "allPairwise"))) sc$fit$reference.group else NULL
        if (!is.null(ref)) {
          prs <- .nma_comp_pairs(colnames(mat), sc$fit$trts, .nma_sep(sc$fit))
          keep_c <- !is.na(prs$first) & (prs$first == ref | prs$second == ref)
          if (any(keep_c)) mat <- mat[, keep_c, drop = FALSE]
        }
        c_lbls <- .nma_comp_labels(colnames(mat), sc$fit$trts, .nma_sep(sc$fit), reference = ref)
        ck <- paste0("c", seq_along(c_lbls))
        idf <- as.data.frame(mat)
        names(idf) <- ck
        idf$row <- rownames(mat)
        cols <- c(list(jaspNg::jasp_col("row", "Study", "string")),
                  lapply(seq_along(c_lbls), function(j) jaspNg::jasp_col(ck[j], c_lbls[j], "number")))
        report$table(id = if (has_sg) ma_slug_id(sc$subgroup, prefix = "impact") else "study_impact_table",
                     title = if (has_sg) sprintf("Study Impact (%s)", sc$subgroup) else "Study Impact",
                     columns = cols, rows = ma_df_to_rows(idf, c("row", ck)))
      }
    }

    if (isTRUE(opts$pairwise_meta_analyses)) {
      pw_rows <- list()
      any_rnd <- any(vapply(ok_scopes, function(s) isTRUE(s$fit$random), logical(1L)))
      for (sn in names(ok_scopes)) {
        sc <- ok_scopes[[sn]]
        er <- nma_evidence_step(sc, "pairwise")
        if (!is.null(er$error)) next
        el <- .nma_eff_elem(sc$fit)
        rnd <- isTRUE(sc$fit$random)
        for (m in er$result) {
          pw_rows[[length(pw_rows) + 1L]] <- data.frame(
            comparison = sprintf("%s vs. %s", m$label.e, m$label.c),
            subgroup   = sc$subgroup,
            k          = as.integer(m$k),
            est        = ma_apply_transform(m[[paste0("TE.", el)]], t_name),
            se         = as.numeric(m[[paste0("seTE.", el)]]),
            l_ci       = ma_apply_transform(m[[paste0("lower.", el)]], t_name),
            u_ci       = ma_apply_transform(m[[paste0("upper.", el)]], t_name),
            stat       = as.numeric(m[[paste0("statistic.", el)]]),
            pval       = as.numeric(m[[paste0("pval.", el)]]),
            tau2       = if (rnd && !is.null(m$tau2)) as.numeric(m$tau2) else NA_real_,
            I2         = if (rnd && !is.null(m$I2)) 100 * as.numeric(m$I2) else NA_real_,
            stringsAsFactors = FALSE
          )
        }
      }
      pw_df <- ma_safe_rbind(pw_rows)
      if (nrow(pw_df) > 0L) {
        pwc <- list(jaspNg::jasp_col("comparison", "Comparison", "string"))
        if (has_sg) pwc[[length(pwc) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
        pwc <- c(pwc, list(jaspNg::jasp_col("k", "k", "int"), jaspNg::jasp_col("est", "Estimate", "number")))
        pwc <- ma_add_stat_columns(pwc, include_se = isTRUE(opts$standard_errors),
                                   include_ci = isTRUE(opts$confidence_intervals),
                                   include_pi = FALSE, ci_level = ci_lvl, transformed = transformed)
        pwc <- c(pwc, list(jaspNg::jasp_col("stat", "z", "number"), jaspNg::jasp_col("pval", "p", "pvalue")))
        if (any_rnd) {
          if (!identical(pooling, "penalizedLogisticRegression")) pwc[[length(pwc) + 1L]] <- jaspNg::jasp_col("tau2", "\u03c4\u00b2", "number")
          pwc[[length(pwc) + 1L]] <- jaspNg::jasp_col("I2", "I\u00b2 (%)", "number")
        }
        report$table(id = "pairwise_meta_analyses_table", title = "Pairwise Meta-Analyses",
                     columns = pwc, rows = ma_df_to_rows(pw_df, vapply(pwc, `[[`, character(1L), "key")))
      }
    }
  }

  # ── 10. Network Geometry Plot (Vega-Lite v6) ────────────────────────────────
  if (isTRUE(opts$network_plot) && length(ok_scopes) > 0L) {
    for (sn in names(ok_scopes)) {
      sc <- ok_scopes[[sn]]
      f_net <- sc$std_fit %||% sc$fit
      gr <- nma_netgraph_step(sc, opts$network_plot_layout)
      if (!is.null(gr$error)) {
        report$callout(id = ma_slug_id(sc$subgroup, prefix = "ng_err"), title = "Network Plot",
                       content = gr$error, level = "warning")
      } else {
        ptitle <- if (has_sg) sprintf("Network Plot (%s)", sc$subgroup) else "Network Plot"
        ps <- .nma_plot_network_vl6(f_net, gr, opts, title = ptitle)
        report$plot(id = if (has_sg) ma_slug_id(sc$subgroup, prefix = "network_plot") else "network_plot",
                    title = ptitle, spec = ps)
      }
    }
  }

  # ── 11. Treatment Effects & Component Forest Plots (Vega-Lite v6) ───────────
  if (isTRUE(opts$forest_plot) && length(ok_scopes) > 0L) {
    ref_lines <- numeric(0)
    if (isTRUE(opts$forest_plot_auxiliary_add_vertical_line))  ref_lines <- c(ref_lines, opts$forest_plot_auxiliary_add_vertical_line_value)
    if (isTRUE(opts$forest_plot_auxiliary_add_vertical_line2)) ref_lines <- c(ref_lines, opts$forest_plot_auxiliary_add_vertical_line_value2)
    if (length(ref_lines) == 0L) ref_lines <- if (identical(t_name, "exponential")) 1 else 0
    xlim <- if (isTRUE(opts$forest_plot_auxiliary_set_x_axis_limit)) c(opts$forest_plot_auxiliary_set_x_axis_limit_lower, opts$forest_plot_auxiliary_set_x_axis_limit_upper) else NULL
    ticks <- if (isTRUE(opts$forest_plot_auxiliary_set_x_axis_ticks)) ma_parse_num_vec(opts$forest_plot_auxiliary_set_x_axis_ticks_values) else NULL
    eff_lbl <- if (ma_nonempty_str(opts$forest_plot_auxiliary_effect_label)) opts$forest_plot_auxiliary_effect_label else "Effect Size"

    for (sn in names(ok_scopes)) {
      sc <- ok_scopes[[sn]]
      f <- sc$fit; el <- .nma_eff_elem(f); ref <- f$reference.group
      trts <- get_trt_order(sn, opts$forest_plot_order)
      pairs <- if (identical(opts$forest_plot_comparisons, "versusReference")) {
        o <- setdiff(trts, ref)
        data.frame(first = o, second = ref, label = sprintf("%s vs. %s", o, ref), stringsAsFactors = FALSE)
      } else {
        do.call(rbind, lapply(seq_len(length(trts) - 1L), function(i) {
          o <- trts[-seq_len(i)]
          data.frame(first = trts[i], second = o, label = sprintf("%s vs. %s", trts[i], o), stringsAsFactors = FALSE)
        }))
      }
      idx <- cbind(match(pairs$first, f$trts), match(pairs$second, f$trts))
      use_pi <- isTRUE(opts$forest_plot_prediction_intervals) && .nma_has_pi(f)
      fp_df <- data.frame(
        label = pairs$label,
        est   = ma_apply_transform(f[[paste0("TE.", el)]][idx], t_name),
        l_ci  = ma_apply_transform(f[[paste0("lower.", el)]][idx], t_name),
        u_ci  = ma_apply_transform(f[[paste0("upper.", el)]][idx], t_name),
        l_pi  = if (use_pi) ma_apply_transform(f$lower.predict[idx], t_name) else NA_real_,
        u_pi  = if (use_pi) ma_apply_transform(f$upper.predict[idx], t_name) else NA_real_,
        kind  = "estimate",
        stringsAsFactors = FALSE
      )
      fp_df <- fp_df[is.finite(fp_df$est), , drop = FALSE]
      if (nrow(fp_df) > 0L) {
        ps <- ma_plot_forest(
          rows_df = fp_df, effect_label = eff_lbl,
          digits = opts$forest_plot_auxiliary_digits %||% 2L,
          show_right_text = isTRUE(opts$forest_plot_estimates_and_confidence_intervals),
          ref_lines = ref_lines, xlim = xlim, ticks = ticks
        )
        report$plot(id = if (has_sg) ma_slug_id(sc$subgroup, prefix = "forest") else "forest_plot",
                    title = if (has_sg) sprintf("Forest Plot (%s)", sc$subgroup) else "Forest Plot",
                    spec = ps)
      }
    }
  }

  if (is_comp && isTRUE(opts$component_forest_plot) && length(ok_scopes) > 0L) {
    for (sn in names(ok_scopes)) {
      sc <- ok_scopes[[sn]]
      f <- sc$fit
      if (!inherits(f, "netcomb")) next
      el <- .nma_eff_elem(f)
      cfp <- data.frame(
        label = as.character(f$comps),
        est   = ma_apply_transform(f[[paste0("Comp.", el)]], t_name),
        l_ci  = ma_apply_transform(f[[paste0("lower.Comp.", el)]], t_name),
        u_ci  = ma_apply_transform(f[[paste0("upper.Comp.", el)]], t_name),
        kind  = "estimate",
        stringsAsFactors = FALSE
      )
      cfp <- cfp[is.finite(cfp$est), , drop = FALSE]
      if (nrow(cfp) > 0L) {
        ps <- ma_plot_forest(
          rows_df = cfp,
          effect_label = opts$forest_plot_auxiliary_effect_label %||% "Component Effect",
          digits = opts$forest_plot_auxiliary_digits %||% 2L,
          show_right_text = isTRUE(opts$forest_plot_estimates_and_confidence_intervals),
          ref_lines = if (identical(t_name, "exponential")) 1 else 0
        )
        report$plot(id = if (has_sg) ma_slug_id(sc$subgroup, prefix = "comp_forest") else "component_forest_plot",
                    title = if (has_sg) sprintf("Component Forest Plot (%s)", sc$subgroup) else "Component Forest Plot",
                    spec = ps)
      }
    }
  }

  # ── 12. Small-Study Effects (Comparison-Adjusted Funnel + Asymmetry Tests) ──
  any_ft <- isTRUE(opts$funnel_plot_asymmetry_tests_weighted_regression) ||
    isTRUE(opts$funnel_plot_asymmetry_tests_rank_correlation) ||
    isTRUE(opts$funnel_plot_asymmetry_tests_thompson_sharp)
  if (!is_comp && (isTRUE(opts$funnel_plot) || any_ft) && length(ok_scopes) > 0L) {
    cust_ord <- .nma_extract_custom_order(opts$funnel_plot_treatment_order_custom)
    fun_list <- list()
    for (sn in names(ok_scopes)) {
      f <- ok_scopes[[sn]]$fit
      trts <- f$trts
      ord <- if (identical(opts$funnel_plot_treatment_order, "custom")) {
        co <- cust_ord[cust_ord %in% trts]
        c(co, setdiff(trts, co))
      } else {
        c(f$reference.group, setdiff(trts, f$reference.group))
      }
      fun_list[[sn]] <- nma_funnel_step(ok_scopes[[sn]], ord)
    }

    if (isTRUE(opts$funnel_plot)) {
      for (sn in names(fun_list)) {
        fr <- fun_list[[sn]]
        if (!is.null(fr$error)) next
        fd <- fr$data[is.finite(fr$data$TE.adj) & is.finite(fr$data$seTE), , drop = FALSE]
        if (nrow(fd) == 0L) next
        st_df <- data.frame(
          yi    = fd$TE.adj,
          sei   = fd$seTE,
          label = fd$studlab,
          group = factor(fd$comparison, levels = unique(fd$comparison)),
          stringsAsFactors = FALSE
        )
        fnls <- if (isTRUE(opts$funnel_plot_pseudo_confidence_intervals)) {
          list(list(mu = 0, tau = 0, levels = c(0.90, 0.95, 0.99), fill = TRUE, line_type = "none"))
        } else {
          list(list(mu = 0, tau = 0, levels = numeric(0), fill = FALSE, line_type = "none"))
        }
        ptitle <- if (has_sg) sprintf("Comparison-Adjusted Funnel Plot (%s)", ok_scopes[[sn]]$subgroup) else "Comparison-Adjusted Funnel Plot"
        ps <- ma_plot_funnel(
          studies_df   = st_df,
          funnels      = fnls,
          effect_label = "Comparison-Adjusted Effect Size",
          se_label     = "Standard Error",
          color_title  = "Comparison",
          legend_pos   = "right",
          title        = ptitle
        )
        report$plot(id = if (has_sg) ma_slug_id(ok_scopes[[sn]]$subgroup, prefix = "nma_funnel") else "nma_funnel_plot",
                    title = ptitle, spec = ps)
      }
    }

    if (any_ft) {
      sel_t <- c(
        if (isTRUE(opts$funnel_plot_asymmetry_tests_weighted_regression)) "Egger",
        if (isTRUE(opts$funnel_plot_asymmetry_tests_rank_correlation))    "Begg",
        if (isTRUE(opts$funnel_plot_asymmetry_tests_thompson_sharp))      "Thompson"
      )
      lbl_map <- c(Egger = "Egger (t)", Begg = "Begg and Mazumdar (z)", Thompson = "Thompson and Sharp (t)")
      ft_rows <- list(); ft_fns <- character(0)
      for (sn in names(fun_list)) {
        fr <- fun_list[[sn]]
        if (!is.null(fr$error)) next
        fd <- fr$data[is.finite(fr$data$TE.adj) & is.finite(fr$data$seTE), , drop = FALSE]
        mg <- tryCatch(suppressWarnings(meta::metagen(TE = fd$TE.adj, seTE = fd$seTE, method.tau = "DL", method.tau.ci = "")),
                       error = function(e) e)
        for (tn in sel_t) {
          if (inherits(mg, "error")) {
            ft_rows[[length(ft_rows) + 1L]] <- data.frame(test = lbl_map[[tn]], subgroup = ok_scopes[[sn]]$subgroup,
                                                          stat = NA_real_, df = NA_integer_, pval = NA_real_, stringsAsFactors = FALSE)
          } else {
            mb <- tryCatch(suppressWarnings(meta::metabias(mg, method.bias = tn)), error = function(e) e)
            if (inherits(mb, "error")) {
              ft_fns <- c(ft_fns, sprintf("%s: %s", lbl_map[[tn]], conditionMessage(mb)))
              ft_rows[[length(ft_rows) + 1L]] <- data.frame(test = lbl_map[[tn]], subgroup = ok_scopes[[sn]]$subgroup,
                                                            stat = NA_real_, df = NA_integer_, pval = NA_real_, stringsAsFactors = FALSE)
            } else {
              st_v <- if (is.null(mb$statistic)) NA_real_ else as.numeric(mb$statistic)
              df_v <- if (is.null(mb$df) || length(mb$df) == 0L) NA_integer_ else as.integer(mb$df)
              pv_v <- if (is.null(mb$p.value)) NA_real_ else as.numeric(mb$p.value)
              if (is.na(st_v)) ft_fns <- c(ft_fns, "Asymmetry tests require at least 10 comparisons.")
              ft_rows[[length(ft_rows) + 1L]] <- data.frame(test = lbl_map[[tn]], subgroup = ok_scopes[[sn]]$subgroup,
                                                            stat = st_v, df = df_v, pval = pv_v, stringsAsFactors = FALSE)
            }
          }
        }
      }
      ft_df <- ma_safe_rbind(ft_rows)
      ftc <- list(jaspNg::jasp_col("test", "", "string"))
      if (has_sg) ftc[[length(ftc) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
      ftc <- c(ftc, list(jaspNg::jasp_col("stat", "Statistic", "number"),
                         jaspNg::jasp_col("df", "df", "int"),
                         jaspNg::jasp_col("pval", "p", "pvalue")))
      report$table(id = "funnel_asymmetry_tests_table", title = "Funnel Plot Asymmetry Tests",
                   columns = ftc, rows = ma_df_to_rows(ft_df, vapply(ftc, `[[`, character(1L), "key")),
                   footnotes = unique(ft_fns))
    }
  }

  # ── 13. Show Netmeta R Code ─────────────────────────────────────────────────
  if (isTRUE(opts$show_netmeta_r_code)) {
    rnd <- .nma_is_random(opts)
    code_lines <- if (!is_arm) {
      sprintf(
        "fit <- netmeta::netmeta(TE = `%s`, seTE = `%s`, treat1 = `%s`, treat2 = `%s`, studlab = `%s`, data = dataset, common = %s, random = %s, method.tau = '%s', backtransf = FALSE)",
        ma_display_name(data, opts$effect_size), ma_display_name(data, opts$effect_size_standard_error),
        ma_display_name(data, opts$treatment1), ma_display_name(data, opts$treatment2),
        ma_display_name(data, opts$study_id), !rnd, rnd, .nma_method_tau(opts)
      )
    } else {
      c(
        sprintf("pw <- meta::pairwise(treat = `%s`, studlab = `%s`, data = dataset, sm = '%s')",
                ma_display_name(data, opts$treatment), ma_display_name(data, opts$study_id), .nma_eff_measure(opts)),
        sprintf("fit <- netmeta::netmeta(pw, common = %s, random = %s, method.tau = '%s', backtransf = FALSE)",
                !rnd, rnd, .nma_method_tau(opts))
      )
    }
    report$text(id = "netmeta_r_code", title = "Netmeta R Code",
                content = paste0("```r\n", paste(code_lines, collapse = "\n"), "\n```"))
  }

  report
}
