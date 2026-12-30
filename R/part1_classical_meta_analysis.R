# Classical Meta-Analysis (`ClassicalMetaAnalysis` -> `meta_analysis_classical_meta_analysis`)
# Ported from jaspMetaAnalysis PR #506 (`classicalmetaanalysis.R`).

ClassicalMetaAnalysisOptions <- do.call(
  jaspNg::jasp_options,
  c(
    list(
      effect_size                = jaspNg::opt_var(default = NULL),
      effect_size_standard_error = jaspNg::opt_var(default = NULL),
      method                     = jaspNg::opt_enum(MA_OPT_METHOD_CHOICES, default = "restrictedML"),
      fixed_effect_test          = jaspNg::opt_enum(c("z", "t", "knha"), default = "knha"),
      predictors                 = jaspNg::opt_vars(default = character(0)),
      clustering                 = jaspNg::opt_var(default = NULL),
      study_labels               = jaspNg::opt_var(default = NULL),
      subgroup                   = jaspNg::opt_var(default = NULL)
    ),
    ma_opts_model_section(),
    ma_opts_statistics_section(),
    ma_opts_emm_section(),
    ma_opts_forest_section(),
    ma_opts_bubble_section(),
    ma_opts_diagnostics_section(),
    ma_opts_export_section(),
    ma_opts_advanced_section()
  )
)

.ma_extract_fit_only_opts <- function(opts, include_mv = FALSE) {
  base_keys <- c(
    "effect_size", "effect_size_standard_error", "method", "fixed_effect_test",
    "predictors", "clustering", "subgroup",
    "effect_size_model_terms", "effect_size_model_include_intercept",
    "heterogeneity_model_terms", "heterogeneity_model_include_intercept", "heterogeneity_model_link",
    "confidence_intervals_level",
    "weighted_estimation", "clustering_use_club_sandwich", "clustering_small_sample_correction",
    "fix_parameters_tau2", "fix_parameters_tau2_value",
    "fix_parameters_weights", "fix_parameters_weights_variable",
    "optimizer_method",
    "optimizer_initial_tau2", "optimizer_initial_tau2_value",
    "optimizer_minimum_tau2", "optimizer_minimum_tau2_value",
    "optimizer_maximum_tau2", "optimizer_maximum_tau2_value",
    "optimizer_maximum_evaluations", "optimizer_maximum_evaluations_value",
    "optimizer_maximum_iterations", "optimizer_maximum_iterations_value",
    "optimizer_convergence_tolerance", "optimizer_convergence_tolerance_value",
    "optimizer_convergence_relative_tolerance", "optimizer_convergence_relative_tolerance_value",
    "optimizer_step_adjustment", "optimizer_step_adjustment_value",
    "optimizer_initial_trust_region_radius", "optimizer_initial_trust_region_radius_value",
    "optimizer_final_trust_region_radius", "optimizer_final_trust_region_radius_value",
    "optimizer_maximum_restarts", "optimizer_maximum_restarts_value",
    "permutation_test", "permutation_test_type", "permutation_test_iteration",
    "set_seed", "seed",
    "advanced_extend_metafor_call", "advanced_extend_metafor_call_code"
  )
  mv_keys <- c(
    "multilevel_multivariate", "use_sparse_matrices", "compute_covariance_matrix",
    "random_effects", "random_effects_specification",
    "variance_covariance_matrix_type",
    "variance_covariance_matrix_columns",
    "variance_covariance_matrix_correlation_matrix",
    "variance_covariance_matrix_construct", "variance_covariance_matrix_construct_type",
    "variance_covariance_matrix_time1", "variance_covariance_matrix_time2",
    "variance_covariance_matrix_group1", "variance_covariance_matrix_group2",
    "variance_covariance_matrix_group_size1", "variance_covariance_matrix_group_size2",
    "variance_covariance_matrix_subcluster", "variance_covariance_matrix_cluster",
    "variance_covariance_matrix_construct_correlation_matrix",
    "variance_covariance_matrix_construct_correlation_matrix_value",
    "construct_correlation_matrix_columns",
    "variance_covariance_matrix_construct_type_correlation_matrix",
    "variance_covariance_matrix_construct_type_correlation_matrix_value",
    "construct_type_correlation_matrix_columns",
    "variance_covariance_matrix_time_lag1_correlation",
    "variance_covariance_matrix_check_positive_definiteness",
    "variance_covariance_matrix_force_positive_definiteness"
  )
  keys <- if (isTRUE(include_mv)) c(base_keys, mv_keys) else base_keys
  raw <- as.list(opts)
  out <- raw[intersect(keys, names(raw))]
  # Plain-list nested item_schema rows so BLAKE3 CAS hashes deterministically
  for (nk in c("random_effects", "random_effects_specification")) {
    if (!is.null(out[[nk]]) && is.list(out[[nk]])) {
      out[[nk]] <- lapply(out[[nk]], as.list)
    }
  }
  out
}

#' Classical Meta-Analysis (`ClassicalMetaAnalysis`).
#' @export
meta_analysis_classical_meta_analysis <- jaspNg::jasp_analysis(
  "ClassicalMetaAnalysis",
  options    = ClassicalMetaAnalysisOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  if (!ma_nonempty_str(opts$effect_size) || !ma_nonempty_str(opts$effect_size_standard_error)) {
    return(report)
  }
  if (length(opts$effect_size_model_terms) == 0L && !isTRUE(opts$effect_size_model_include_intercept)) {
    return(report)
  }
  if (length(opts$heterogeneity_model_terms) > 0L && ma_nonempty_str(opts$clustering)) {
    report$callout(
      id      = "invalid_opts",
      title   = "Unsupported Option Combination",
      content = "Clustering is not supported when specifying a heterogeneity (location-scale) meta-regression model.",
      level   = "warning"
    )
    return(report)
  }

  fit_opts <- .ma_extract_fit_only_opts(opts, include_mv = FALSE)
  pred_cols <- as.character(opts$predictors %||% character(0))
  has_sg <- ma_nonempty_str(opts$subgroup) && opts$subgroup %in% data$columns

  model_cols <- unique(c(
    opts$effect_size, opts$effect_size_standard_error,
    pred_cols,
    if (ma_nonempty_str(opts$clustering)) opts$clustering,
    if (has_sg) opts$subgroup,
    if (isTRUE(opts$fix_parameters_weights) && ma_nonempty_str(opts$fix_parameters_weights_variable)) opts$fix_parameters_weights_variable
  ))
  model_cols <- intersect(model_cols, data$columns)
  model_view <- data$select(model_cols)
  df_meta <- model_view$to_data_frame(include_row_id = TRUE)
  all_rids <- as.integer(df_meta[["__row_id"]])

  nominal_flags <- vapply(pred_cols, function(p) ma_is_nominal_col(df_meta, p, opts, "predictors"), logical(1L))

  # Fit full dataset + each subgroup independently (loop OUTSIDE cached step!)
  scope_fits <- list()
  scope_fits[["__fullDataset"]] <- ma_fit_scope_step(
    view          = model_view,
    opts_plain    = fit_opts,
    analysis_type = "metaAnalysis",
    sg_col        = "",
    sg_level      = NULL,
    nominal_flags = nominal_flags,
    slots         = list()
  )

  if (has_sg) {
    sg_lvls <- jaspNg::jasp_factor_levels(df_meta[[opts$subgroup]])
    for (lv in sg_lvls) {
      scope_fits[[paste0("subgroup_", lv)]] <- ma_fit_scope_step(
        view          = model_view,
        opts_plain    = fit_opts,
        analysis_type = "metaAnalysis",
        sg_col        = opts$subgroup,
        sg_level      = lv,
        nominal_flags = nominal_flags,
        slots         = list()
      )
    }
  }

  r_code <- sprintf(
    "fit <- metafor::rma(yi = `%s`, sei = `%s`, method = '%s', test = '%s', level = %.1f, data = dataset)",
    ma_display_name(data, opts$effect_size),
    ma_display_name(data, opts$effect_size_standard_error),
    ma_method_to_metafor(opts$method, "metaAnalysis"),
    opts$fixed_effect_test,
    100 * ma_ci_level(opts$confidence_intervals_level)
  )

  ma_emit_classical_report(
    report        = report,
    data          = data,
    opts          = opts,
    scope_fits    = scope_fits,
    analysis_type = "metaAnalysis",
    all_row_ids   = all_rids,
    r_code_text   = r_code
  )
}
