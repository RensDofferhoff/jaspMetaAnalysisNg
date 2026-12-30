# Classical Generalized (GLMM) Meta-Analysis
# (`ClassicalGeneralizedMetaAnalysis` -> `meta_analysis_classical_generalized_meta_analysis`)
# Ported from jaspMetaAnalysis PR #506 (`classicalgeneralizedmetaanalysis.R`).

ClassicalGeneralizedMetaAnalysisOptions <- do.call(
  jaspNg::jasp_options,
  c(
    list(
      events_group1      = jaspNg::opt_var(default = NULL),
      events_group2      = jaspNg::opt_var(default = NULL),
      sample_size_group1 = jaspNg::opt_var(default = NULL),
      sample_size_group2 = jaspNg::opt_var(default = NULL),
      person_time_group1 = jaspNg::opt_var(default = NULL),
      person_time_group2 = jaspNg::opt_var(default = NULL),
      effect_size_measure = jaspNg::opt_enum(c("OR", "RR", "RD", "IRR"), default = "OR"),
      glmm_model         = jaspNg::opt_enum(c("UM.FS", "UM.RS", "CM.AL", "CM.EL"), default = "UM.FS"),
      method             = jaspNg::opt_enum(c("maximumLikelihood", "equalEffects"), default = "maximumLikelihood"),
      fixed_effect_test  = jaspNg::opt_enum(c("z", "t"), default = "t"),
      predictors         = jaspNg::opt_vars(default = character(0)),
      study_labels       = jaspNg::opt_var(default = NULL),
      subgroup           = jaspNg::opt_var(default = NULL)
    ),
    ma_opts_model_section(),
    ma_opts_statistics_section(),
    ma_opts_emm_section(),
    ma_opts_forest_section(),
    ma_opts_bubble_section(),
    ma_opts_diagnostics_section(),
    ma_opts_export_section(),
    ma_opts_glmm_advanced_section()
  )
)

glmm_fit_scope_step <- jaspNg::jasp_step(cache = "auto", max_rows = 200000L) %jasp%
  function(view, fit_opts, sg_col, sg_level, nominal_flags) {
    df_full <- view$to_data_frame(include_row_id = TRUE)
    rids <- as.integer(df_full[["__row_id"]])
    df_full[["__row_id"]] <- NULL

    keep_sg <- rep(TRUE, nrow(df_full))
    sg_lbl <- "Full dataset"
    if (ma_nonempty_str(sg_col) && !is.null(sg_level) && sg_col %in% names(df_full)) {
      sv <- as.character(df_full[[sg_col]])
      keep_sg <- !is.na(sv) & sv == as.character(sg_level)
      sg_lbl <- as.character(sg_level)
    }

    df_sub <- df_full[keep_sg, , drop = FALSE]
    rids_sub <- rids[keep_sg]
    meas <- fit_opts$effect_size_measure
    is_irr <- identical(meas, "IRR")

    amap <- ma_alias_map(names(df_sub), prefix = "g")
    df_safe <- ma_rename_to_safe(df_sub, amap)

    c_e1 <- amap$to_safe[[fit_opts$events_group1]]
    c_e2 <- amap$to_safe[[fit_opts$events_group2]]
    df_safe[[c_e1]] <- ma_to_numeric(df_safe[[c_e1]])
    df_safe[[c_e2]] <- ma_to_numeric(df_safe[[c_e2]])

    if (is_irr) {
      c_d1 <- amap$to_safe[[fit_opts$person_time_group1]]
      c_d2 <- amap$to_safe[[fit_opts$person_time_group2]]
    } else {
      c_d1 <- amap$to_safe[[fit_opts$sample_size_group1]]
      c_d2 <- amap$to_safe[[fit_opts$sample_size_group2]]
    }
    df_safe[[c_d1]] <- ma_to_numeric(df_safe[[c_d1]])
    df_safe[[c_d2]] <- ma_to_numeric(df_safe[[c_d2]])

    pred_cols <- as.character(fit_opts$predictors %||% character(0))
    prep <- .ma_prepare_predictors_safe(df_safe, pred_cols, amap, nominal_flags)
    df_safe <- prep$df
    factor_safe <- prep$factor_safe

    check_cols <- unique(c(c_e1, c_e2, c_d1, c_d2, unname(amap$to_safe[intersect(pred_cols, names(amap$to_safe))])))
    cc <- stats::complete.cases(df_safe[, check_cols, drop = FALSE])
    n_omitted <- as.integer(sum(!cc))
    df_fit <- droplevels(df_safe[cc, , drop = FALSE])
    rids_fit <- rids_sub[cc]

    if (nrow(df_fit) < 2L) {
      return(list(error = "Fewer than two complete observations.", subgroup = sg_lbl, n_omitted = n_omitted, fit = NULL))
    }
    if (any(df_fit[[c_e1]] < 0 | df_fit[[c_e2]] < 0 | df_fit[[c_d1]] <= 0 | df_fit[[c_d2]] <= 0)) {
      return(list(error = "Events must be non-negative and sample sizes / person-times must be positive.",
                  subgroup = sg_lbl, n_omitted = n_omitted, fit = NULL))
    }
    if (!is_irr && any(df_fit[[c_e1]] > df_fit[[c_d1]] | df_fit[[c_e2]] > df_fit[[c_d2]])) {
      return(list(error = "Event counts must not exceed group sample sizes.",
                  subgroup = sg_lbl, n_omitted = n_omitted, fit = NULL))
    }

    mods_f <- .ma_terms_to_formula(fit_opts$effect_size_model_terms,
                                   isTRUE(fit_opts$effect_size_model_include_intercept), amap)
    method_code <- ma_method_to_metafor(fit_opts$method, "generalizedMetaAnalysis")
    glmm_args <- list(
      measure = meas,
      model   = fit_opts$glmm_model,
      method  = method_code,
      test    = fit_opts$fixed_effect_test,
      level   = 100 * ma_ci_level(fit_opts$confidence_intervals_level %||% 0.95),
      nAGQ    = as.integer(fit_opts$glmm_quadrature_points %||% 7L),
      add     = as.numeric(fit_opts$advanced_add %||% 0.5),
      to      = ma_to_metafor_zero_rule(fit_opts$advanced_to %||% "onlyZero"),
      drop00  = identical(fit_opts$advanced_drop_studies_with_no_cases_or_events, "yes"),
      data    = df_fit
    )
    if (is_irr) {
      glmm_args$x1i <- as.name(c_e1); glmm_args$x2i <- as.name(c_e2)
      glmm_args$t1i <- as.name(c_d1); glmm_args$t2i <- as.name(c_d2)
    } else {
      glmm_args$ai  <- as.name(c_e1); glmm_args$ci  <- as.name(c_e2)
      glmm_args$n1i <- as.name(c_d1); glmm_args$n2i <- as.name(c_d2)
    }
    if (!is.null(mods_f)) glmm_args$mods <- mods_f
    if (fit_opts$glmm_model %in% c("UM.FS", "UM.RS")) glmm_args$coding <- as.numeric(fit_opts$glmm_coding %||% 0.5)
    if (identical(fit_opts$glmm_model, "UM.RS")) glmm_args$cor <- isTRUE(fit_opts$glmm_correlated_effects)
    if (isTRUE(fit_opts$advanced_extend_metafor_call) && ma_nonempty_str(fit_opts$advanced_extend_metafor_call_code)) {
      ext <- ma_safe_eval_metafor_ext(fit_opts$advanced_extend_metafor_call_code)
      for (nm in names(ext)) glmm_args[[nm]] <- ext[[nm]]
    }

    fit_raw <- tryCatch(do.call(metafor::rma.glmm, glmm_args), error = function(e) e)
    if (inherits(fit_raw, "error")) {
      return(list(error = ma_clean_metafor_error(fit_raw), subgroup = sg_lbl, n_omitted = n_omitted, fit = NULL))
    }

    # Align rows when drop00 drops studies
    if (!is.null(fit_raw$not.na) && length(fit_raw$not.na) == nrow(df_fit)) {
      df_fit   <- df_fit[fit_raw$not.na, , drop = FALSE]
      rids_fit <- rids_fit[fit_raw$not.na]
    }

    list(
      error         = NULL,
      subgroup      = sg_lbl,
      fit           = ma_strip_env(fit_raw),
      fit_clustered = NULL,
      perm          = NULL,
      df_fit        = df_fit,
      row_ids       = rids_fit,
      n_omitted     = n_omitted,
      amap          = amap,
      factor_safe   = factor_safe,
      is_mv         = FALSE,
      is_uwls       = FALSE,
      has_scale_reg = FALSE,
      method_code   = method_code,
      test_type     = fit_opts$fixed_effect_test,
      vcov_msgs     = character(0)
    )
  }

#' Classical Generalized (GLMM) Meta-Analysis (`ClassicalGeneralizedMetaAnalysis`).
#' @export
meta_analysis_classical_generalized_meta_analysis <- jaspNg::jasp_analysis(
  "ClassicalGeneralizedMetaAnalysis",
  options    = ClassicalGeneralizedMetaAnalysisOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  meas <- opts$effect_size_measure
  is_irr <- identical(meas, "IRR")
  ready_in <- ma_nonempty_str(opts$events_group1) && ma_nonempty_str(opts$events_group2) &&
    if (is_irr) {
      ma_nonempty_str(opts$person_time_group1) && ma_nonempty_str(opts$person_time_group2)
    } else {
      ma_nonempty_str(opts$sample_size_group1) && ma_nonempty_str(opts$sample_size_group2)
    }
  if (!ready_in) return(report)
  if (length(opts$effect_size_model_terms) == 0L && !isTRUE(opts$effect_size_model_include_intercept)) return(report)

  valid_models <- switch(meas, OR = c("UM.FS", "UM.RS", "CM.AL", "CM.EL"), IRR = c("UM.FS", "UM.RS", "CM.EL"), c("UM.FS", "UM.RS"))
  if (!(opts$glmm_model %in% valid_models)) {
    jaspNg::jasp_validation_error(sprintf("Model type '%s' is not available for effect size measure '%s'.", opts$glmm_model, meas))
  }

  pred_cols <- as.character(opts$predictors %||% character(0))
  has_sg <- ma_nonempty_str(opts$subgroup) && opts$subgroup %in% data$columns
  model_cols <- unique(c(
    opts$events_group1, opts$events_group2,
    if (is_irr) c(opts$person_time_group1, opts$person_time_group2) else c(opts$sample_size_group1, opts$sample_size_group2),
    pred_cols, if (has_sg) opts$subgroup
  ))
  model_cols <- intersect(model_cols, data$columns)
  model_view <- data$select(model_cols)
  df_meta <- model_view$to_data_frame(include_row_id = TRUE)
  all_rids <- as.integer(df_meta[["__row_id"]])
  nominal_flags <- vapply(pred_cols, function(p) ma_is_nominal_col(df_meta, p, opts, "predictors"), logical(1L))

  fit_opts <- list(
    events_group1 = opts$events_group1, events_group2 = opts$events_group2,
    sample_size_group1 = opts$sample_size_group1, sample_size_group2 = opts$sample_size_group2,
    person_time_group1 = opts$person_time_group1, person_time_group2 = opts$person_time_group2,
    effect_size_measure = opts$effect_size_measure, glmm_model = opts$glmm_model,
    method = opts$method, fixed_effect_test = opts$fixed_effect_test,
    predictors = pred_cols,
    effect_size_model_terms = opts$effect_size_model_terms,
    effect_size_model_include_intercept = opts$effect_size_model_include_intercept,
    confidence_intervals_level = opts$confidence_intervals_level,
    glmm_coding = opts$glmm_coding, glmm_correlated_effects = opts$glmm_correlated_effects,
    glmm_quadrature_points = opts$glmm_quadrature_points,
    advanced_add = opts$advanced_add, advanced_to = opts$advanced_to,
    advanced_drop_studies_with_no_cases_or_events = opts$advanced_drop_studies_with_no_cases_or_events,
    advanced_extend_metafor_call = opts$advanced_extend_metafor_call,
    advanced_extend_metafor_call_code = opts$advanced_extend_metafor_call_code
  )

  scope_fits <- list()
  scope_fits[["__fullDataset"]] <- glmm_fit_scope_step(model_view, fit_opts, "", NULL, nominal_flags)
  if (has_sg) {
    for (lv in jaspNg::jasp_factor_levels(df_meta[[opts$subgroup]])) {
      scope_fits[[paste0("subgroup_", lv)]] <- glmm_fit_scope_step(model_view, fit_opts, opts$subgroup, lv, nominal_flags)
    }
  }

  r_code <- sprintf(
    "fit <- metafor::rma.glmm(measure = '%s', model = '%s', method = '%s', test = '%s', nAGQ = %d, data = dataset)",
    meas, opts$glmm_model, ma_method_to_metafor(opts$method, "generalizedMetaAnalysis"),
    opts$fixed_effect_test, as.integer(opts$glmm_quadrature_points)
  )

  ma_emit_classical_report(
    report        = report,
    data          = data,
    opts          = opts,
    scope_fits    = scope_fits,
    analysis_type = "generalizedMetaAnalysis",
    all_row_ids   = all_rids,
    r_code_text   = r_code
  )
}
