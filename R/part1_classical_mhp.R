# Classical Mantel-Haenszel / Peto Meta-Analysis
# (`ClassicalMantelHaenszelPeto` -> `meta_analysis_classical_mantel_haenszel_peto`)
# Ported from jaspMetaAnalysis PR #506 (`classicalmantelhaenszelpeto.R`).

ClassicalMantelHaenszelPetoOptions <- do.call(
  jaspNg::jasp_options,
  c(
    list(
      events_group1       = jaspNg::opt_var(default = NULL),
      events_group2       = jaspNg::opt_var(default = NULL),
      sample_size_group1  = jaspNg::opt_var(default = NULL),
      sample_size_group2  = jaspNg::opt_var(default = NULL),
      person_time_group1  = jaspNg::opt_var(default = NULL),
      person_time_group2  = jaspNg::opt_var(default = NULL),
      method              = jaspNg::opt_enum(c("mantelHaenszelFrequencies", "mantelHaenszelEvents", "peto"), default = "mantelHaenszelFrequencies"),
      effect_size_measure = jaspNg::opt_enum(c("OR", "RR", "RD", "IRR", "IRD"), default = "OR"),
      study_labels        = jaspNg::opt_var(default = NULL),
      subgroup            = jaspNg::opt_var(default = NULL)
    ),
    ma_opts_statistics_section(default_i2 = TRUE),
    ma_opts_forest_section(),
    ma_opts_diagnostics_section(),
    ma_opts_mhp_advanced_section()
  )
)

mhp_fit_scope_step <- jaspNg::jasp_step(cache = "auto", max_rows = 200000L) %jasp%
  function(view, fit_opts, sg_col, sg_level) {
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
    is_ev <- identical(fit_opts$method, "mantelHaenszelEvents")

    amap <- ma_alias_map(names(df_sub), prefix = "m")
    df_safe <- ma_rename_to_safe(df_sub, amap)
    c_e1 <- amap$to_safe[[fit_opts$events_group1]]
    c_e2 <- amap$to_safe[[fit_opts$events_group2]]
    c_d1 <- amap$to_safe[[if (is_ev) fit_opts$person_time_group1 else fit_opts$sample_size_group1]]
    c_d2 <- amap$to_safe[[if (is_ev) fit_opts$person_time_group2 else fit_opts$sample_size_group2]]
    for (cn in c(c_e1, c_e2, c_d1, c_d2)) df_safe[[cn]] <- ma_to_numeric(df_safe[[cn]])

    cc <- stats::complete.cases(df_safe[, c(c_e1, c_e2, c_d1, c_d2), drop = FALSE])
    n_omitted <- as.integer(sum(!cc))
    df_fit <- df_safe[cc, , drop = FALSE]
    rids_fit <- rids_sub[cc]

    if (nrow(df_fit) < 2L) {
      return(list(error = "Fewer than two complete observations.", subgroup = sg_lbl, n_omitted = n_omitted, fit = NULL))
    }
    if (any(df_fit[[c_e1]] < 0 | df_fit[[c_e2]] < 0 | df_fit[[c_d1]] <= 0 | df_fit[[c_d2]] <= 0)) {
      return(list(error = "Observations must be non-negative and denominators positive.", subgroup = sg_lbl, n_omitted = n_omitted, fit = NULL))
    }

    args <- list(
      level = 100 * ma_ci_level(fit_opts$confidence_intervals_level %||% 0.95),
      data  = df_fit
    )
    if (is_ev) {
      args$x1i <- as.name(c_e1); args$x2i <- as.name(c_e2)
      args$t1i <- as.name(c_d1); args$t2i <- as.name(c_d2)
      args$measure <- fit_opts$effect_size_measure
    } else {
      args$ai  <- as.name(c_e1); args$ci  <- as.name(c_e2)
      args$n1i <- as.name(c_d1); args$n2i <- as.name(c_d2)
      args$add    <- as.numeric(fit_opts$advanced_add %||% 0.5)
      args$to     <- ma_to_metafor_zero_rule(fit_opts$advanced_to %||% "onlyZero")
      args$drop00 <- identical(fit_opts$advanced_drop_studies_with_no_cases_or_events, "yes")
      if (identical(fit_opts$method, "mantelHaenszelFrequencies")) {
        args$measure <- fit_opts$effect_size_measure
        if (identical(fit_opts$effect_size_measure, "OR")) {
          args$correct <- isTRUE(fit_opts$advanced_continuity_correction)
        }
      }
    }

    fit_raw <- tryCatch(
      if (identical(fit_opts$method, "peto")) do.call(metafor::rma.peto, args) else do.call(metafor::rma.mh, args),
      error = function(e) e
    )
    if (inherits(fit_raw, "error")) {
      return(list(error = ma_clean_metafor_error(fit_raw), subgroup = sg_lbl, n_omitted = n_omitted, fit = NULL))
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
      factor_safe   = character(0),
      is_mv         = FALSE,
      is_uwls       = FALSE,
      has_scale_reg = FALSE,
      method_code   = if (identical(fit_opts$method, "peto")) "PETO" else "MH",
      test_type     = "z",
      vcov_msgs     = character(0)
    )
  }

#' Classical Mantel-Haenszel / Peto Meta-Analysis (`ClassicalMantelHaenszelPeto`).
#' @export
meta_analysis_classical_mantel_haenszel_peto <- jaspNg::jasp_analysis(
  "ClassicalMantelHaenszelPeto",
  options    = ClassicalMantelHaenszelPetoOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  is_ev <- identical(opts$method, "mantelHaenszelEvents")
  ready_in <- ma_nonempty_str(opts$events_group1) && ma_nonempty_str(opts$events_group2) &&
    if (is_ev) {
      ma_nonempty_str(opts$person_time_group1) && ma_nonempty_str(opts$person_time_group2)
    } else {
      ma_nonempty_str(opts$sample_size_group1) && ma_nonempty_str(opts$sample_size_group2)
    }
  if (!ready_in) return(report)

  has_sg <- ma_nonempty_str(opts$subgroup) && opts$subgroup %in% data$columns
  model_cols <- unique(c(
    opts$events_group1, opts$events_group2,
    if (is_ev) c(opts$person_time_group1, opts$person_time_group2) else c(opts$sample_size_group1, opts$sample_size_group2),
    if (has_sg) opts$subgroup
  ))
  model_cols <- intersect(model_cols, data$columns)
  model_view <- data$select(model_cols)
  df_meta <- model_view$to_data_frame(include_row_id = TRUE)
  all_rids <- as.integer(df_meta[["__row_id"]])

  fit_opts <- list(
    events_group1 = opts$events_group1, events_group2 = opts$events_group2,
    sample_size_group1 = opts$sample_size_group1, sample_size_group2 = opts$sample_size_group2,
    person_time_group1 = opts$person_time_group1, person_time_group2 = opts$person_time_group2,
    method = opts$method, effect_size_measure = opts$effect_size_measure,
    confidence_intervals_level = opts$confidence_intervals_level,
    advanced_add = opts$advanced_add, advanced_to = opts$advanced_to,
    advanced_drop_studies_with_no_cases_or_events = opts$advanced_drop_studies_with_no_cases_or_events,
    advanced_continuity_correction = opts$advanced_continuity_correction
  )

  scope_fits <- list()
  scope_fits[["__fullDataset"]] <- mhp_fit_scope_step(model_view, fit_opts, "", NULL)
  if (has_sg) {
    for (lv in jaspNg::jasp_factor_levels(df_meta[[opts$subgroup]])) {
      scope_fits[[paste0("subgroup_", lv)]] <- mhp_fit_scope_step(model_view, fit_opts, opts$subgroup, lv)
    }
  }

  fn_nm <- if (identical(opts$method, "peto")) "metafor::rma.peto" else "metafor::rma.mh"
  r_code <- sprintf("fit <- %s(measure = '%s', level = %.1f, data = dataset)",
                    fn_nm, opts$effect_size_measure, 100 * ma_ci_level(opts$confidence_intervals_level))

  ma_emit_classical_report(
    report        = report,
    data          = data,
    opts          = opts,
    scope_fits    = scope_fits,
    analysis_type = "mantelHaenszelPeto",
    all_row_ids   = all_rids,
    r_code_text   = r_code
  )
}
