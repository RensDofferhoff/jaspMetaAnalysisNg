# Classical Multilevel/Multivariate Meta-Analysis
# (`ClassicalMetaAnalysisMultilevelMultivariate` -> `meta_analysis_classical_meta_analysis_multilevel_multivariate`)
# Ported from jaspMetaAnalysis PR #506 (`classicalmetaanalysismultilevelmultivariate*.R`).
# Uses `input_mode = "multi"` to accept optional secondary matrix dataset slots
# (`varianceCovarianceMatrix`, `constructCorrelationMatrix`, `constructTypeCorrelationMatrix`,
# `distanceMatrix`, `correlationMatrix`) with zero host disk I/O.

ClassicalMetaAnalysisMultilevelMultivariateOptions <- do.call(
  jaspNg::jasp_options,
  c(
    list(
      effect_size                = jaspNg::opt_var(default = NULL),
      effect_size_standard_error = jaspNg::opt_var(default = NULL),
      method                     = jaspNg::opt_enum(MA_OPT_METHOD_CHOICES, default = "restrictedML"),
      fixed_effect_test          = jaspNg::opt_enum(c("z", "t"), default = "t"),
      predictors                 = jaspNg::opt_vars(default = character(0)),
      clustering                 = jaspNg::opt_var(default = NULL),
      study_labels               = jaspNg::opt_var(default = NULL),
      subgroup                   = jaspNg::opt_var(default = NULL)
    ),
    ma_opts_multivariate_section(default_type = "correlationMatrix"),
    ma_opts_random_effects_section(),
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

#' Classical Multilevel/Multivariate Meta-Analysis (`ClassicalMetaAnalysisMultilevelMultivariate`).
#' @export
meta_analysis_classical_meta_analysis_multilevel_multivariate <- jaspNg::jasp_analysis(
  "ClassicalMetaAnalysisMultilevelMultivariate",
  options    = ClassicalMetaAnalysisMultilevelMultivariateOptions,
  input_mode = "multi"
) %jasp% function(datasets, opts) {
  report <- jaspNg::jasp_report()
  ps <- ma_extract_primary_and_slots(datasets)
  data  <- ps$primary
  slots <- ps$slots

  if (is.null(data) || !ma_nonempty_str(opts$effect_size) || !ma_nonempty_str(opts$effect_size_standard_error)) {
    return(report)
  }
  if (length(opts$effect_size_model_terms) == 0L && !isTRUE(opts$effect_size_model_include_intercept)) {
    return(report)
  }

  fit_opts  <- .ma_extract_fit_only_opts(opts, include_mv = TRUE)
  pred_cols <- as.character(opts$predictors %||% character(0))
  has_sg    <- ma_nonempty_str(opts$subgroup) && opts$subgroup %in% data$columns

  model_cols <- unique(c(
    opts$effect_size, opts$effect_size_standard_error,
    pred_cols,
    if (ma_nonempty_str(opts$clustering)) opts$clustering,
    if (has_sg) opts$subgroup,
    ma_extract_random_col_names(fit_opts),
    ma_extract_vcov_col_names(fit_opts)
  ))
  model_cols <- intersect(model_cols, data$columns)
  model_view <- data$select(model_cols)
  df_meta    <- model_view$to_data_frame(include_row_id = TRUE)
  all_rids   <- as.integer(df_meta[["__row_id"]])

  nominal_flags <- vapply(pred_cols, function(p) ma_is_nominal_col(df_meta, p, opts, "predictors"), logical(1L))

  scope_fits <- list()
  scope_fits[["__fullDataset"]] <- ma_fit_scope_step(
    view          = model_view,
    opts_plain    = fit_opts,
    analysis_type = "metaAnalysisMultilevelMultivariate",
    sg_col        = "",
    sg_level      = NULL,
    nominal_flags = nominal_flags,
    slots         = slots
  )

  if (has_sg) {
    sg_lvls <- jaspNg::jasp_factor_levels(df_meta[[opts$subgroup]])
    for (lv in sg_lvls) {
      scope_fits[[paste0("subgroup_", lv)]] <- ma_fit_scope_step(
        view          = model_view,
        opts_plain    = fit_opts,
        analysis_type = "metaAnalysisMultilevelMultivariate",
        sg_col        = opts$subgroup,
        sg_level      = lv,
        nominal_flags = nominal_flags,
        slots         = slots
      )
    }
  }

  r_code <- sprintf(
    "fit <- metafor::rma.mv(yi = `%s`, V = `%s`^2, method = '%s', test = '%s', level = %.1f, data = dataset)",
    ma_display_name(data, opts$effect_size),
    ma_display_name(data, opts$effect_size_standard_error),
    ma_method_to_metafor(opts$method, "metaAnalysisMultilevelMultivariate"),
    opts$fixed_effect_test,
    100 * ma_ci_level(opts$confidence_intervals_level)
  )

  ma_emit_classical_report(
    report        = report,
    data          = data,
    opts          = opts,
    scope_fits    = scope_fits,
    analysis_type = "metaAnalysisMultilevelMultivariate",
    all_row_ids   = all_rids,
    r_code_text   = r_code
  )
}
