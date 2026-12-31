# WAAP-WLS Publication-Bias Adjustment (`WaapWls` -> `meta_analysis_waap_wls`)
# Ported from jaspMetaAnalysis PR #506 (`waapwls.R`, `waapwls-tables.R`, `waapwls-exports.R`).
# Uses `input_mode = "multi"` for optional multilevel/multivariate working VCOV & matrix slots.

WaapWlsOptions <- do.call(
  jaspNg::jasp_options,
  c(
    list(
      effect_size                     = jaspNg::opt_var(default = NULL),
      effect_size_standard_error      = jaspNg::opt_var(default = NULL),
      method                          = jaspNg::opt_enum(MA_OPT_METHOD_CHOICES, default = "unrestrictedWeightedLeastSquares"),
      fixed_effect_test               = jaspNg::opt_enum(c("z", "t", "knha"), default = "knha"),
      predictors                      = jaspNg::opt_vars(default = character(0)),
      clustering                      = jaspNg::opt_var(default = NULL),
      study_labels                    = jaspNg::opt_var(default = NULL),
      subgroup                        = jaspNg::opt_var(default = NULL),
      no_selection                    = jaspNg::opt_var(default = NULL),
      no_selection_level              = jaspNg::opt_string(default = ""),
      power_criterion                 = jaspNg::opt_proportion(default = 0.80),
      power_conditional_on_moderators = jaspNg::opt_bool(default = TRUE),
      multilevel_multivariate         = jaspNg::opt_bool(default = FALSE)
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

.ww_power <- function(z) {
  z_alpha <- stats::qnorm(0.975)
  stats::pnorm(abs(z) - z_alpha) + stats::pnorm(-abs(z) - z_alpha)
}

ww_fit_scope_step <- jaspNg::jasp_step(cache = "auto", max_rows = 500000L) %jasp%
  function(view, fit_opts, sg_col, sg_level, nominal_flags, slots,
           no_sel_col, no_sel_level, power_crit, power_cond) {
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
    if (ma_nonempty_str(no_sel_col) && no_sel_col %in% names(df_sub)) {
      ok_ns <- !is.na(df_sub[[no_sel_col]])
      df_sub <- df_sub[ok_ns, , drop = FALSE]
      rids_sub <- rids_sub[ok_ns]
    }

    # Normalize UWLS / MV overrides matching Classic .ppModelOptions
    eff_opts <- fit_opts
    if (identical(eff_opts$method, "unrestrictedWeightedLeastSquares") && !isTRUE(eff_opts$multilevel_multivariate)) {
      eff_opts$fix_parameters_weights <- FALSE
      eff_opts$weighted_estimation    <- TRUE
    }
    if (isTRUE(eff_opts$multilevel_multivariate)) {
      eff_opts$fix_parameters_tau2    <- FALSE
      eff_opts$fix_parameters_weights <- FALSE
    }

    # 1. Fit WLS model on all estimates
    wls_res <- ma_fit_single_scope(
      df_raw         = df_sub,
      row_ids        = rids_sub,
      keep_orig_mask = keep_sg,
      opts_plain     = eff_opts,
      analysis_type  = "waapWls",
      subgroup_label = sg_lbl,
      nominal_flags  = nominal_flags,
      slots          = slots
    )
    if (!is.null(wls_res$error) || is.null(wls_res$fit)) {
      wls_res$selected_model <- "wls"
      return(wls_res)
    }

    wls_fit <- wls_res$fit
    df_wls_raw <- df_sub[wls_res$cc_mask, , drop = FALSE]
    rids_wls   <- wls_res$row_ids
    se_vec     <- ma_to_numeric(df_wls_raw[[eff_opts$effect_size_standard_error]])

    # 2. Compute per-estimate power to detect the WLS effect (two-sided z-test, alpha = 0.05)
    has_mods <- length(eff_opts$effect_size_model_terms %||% list()) > 0L
    eff_target <- if (!has_mods || isTRUE(power_cond)) {
      as.numeric(stats::predict(wls_fit)$pred)
    } else {
      pe <- .ma_extract_pooled_effect(wls_res, ci_level = ma_ci_level(eff_opts$confidence_intervals_level %||% 0.95), transform_name = "none")
      rep(pe$raw_est, length(se_vec))
    }
    power_vec <- .ww_power(eff_target / se_vec)

    selected_mask <- if (ma_nonempty_str(no_sel_col) && no_sel_col %in% names(df_wls_raw)) {
      as.character(df_wls_raw[[no_sel_col]]) != as.character(no_sel_level)
    } else {
      rep(TRUE, length(power_vec))
    }
    powered_mask  <- selected_mask & is.finite(power_vec) & (power_vec >= power_crit)
    retained_mask <- powered_mask | !selected_mask
    req_k <- nrow(wls_fit$beta) + 1L

    # 3. Attempt WAAP fit on retained estimates if enough retained
    waap_res <- NULL
    decision_msg <- NULL
    selected_model <- "wls"

    if (sum(retained_mask) >= req_k) {
      v_sub <- if (isTRUE(wls_res$is_mv) && !is.null(wls_fit$V)) {
        as.matrix(wls_fit$V)[retained_mask, retained_mask, drop = FALSE]
      } else {
        NULL
      }
      cand <- ma_fit_single_scope(
        df_raw         = df_wls_raw[retained_mask, , drop = FALSE],
        row_ids        = rids_wls[retained_mask],
        keep_orig_mask = NULL,
        opts_plain     = eff_opts,
        analysis_type  = "waapWls",
        subgroup_label = sg_lbl,
        nominal_flags  = nominal_flags,
        slots          = slots,
        V_override     = v_sub
      )
      if (!is.null(cand$error) || is.null(cand$fit)) {
        decision_msg <- sprintf("The WAAP model failed: %s", cand$error %||% "unknown error")
      } else if (!identical(rownames(cand$fit$beta), rownames(wls_fit$beta))) {
        decision_msg <- "The moderators of the WAAP model are not estimable from the retained estimates."
      } else {
        waap_res <- cand
        waap_res$reference_fit <- wls_fit
        selected_model <- "waap"
      }
    }

    chosen <- if (identical(selected_model, "waap")) waap_res else wls_res
    chosen$selected_model <- selected_model
    chosen$wls_fit        <- wls_fit
    chosen$wls_row_ids    <- rids_wls
    chosen$power_vec      <- power_vec
    chosen$selected_mask  <- selected_mask
    chosen$powered_mask   <- powered_mask
    chosen$retained_mask  <- retained_mask
    chosen$required_k     <- as.integer(req_k)
    chosen$decision_msg   <- decision_msg
    chosen
  }

#' WAAP-WLS Publication-Bias Adjusted Meta-Analysis (`WaapWls`).
#' @export
meta_analysis_waap_wls <- jaspNg::jasp_analysis(
  "WaapWls",
  options    = WaapWlsOptions,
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

  fit_opts <- .ma_extract_fit_only_opts(opts, include_mv = TRUE)
  pred_cols <- as.character(opts$predictors %||% character(0))
  has_sg <- ma_nonempty_str(opts$subgroup) && opts$subgroup %in% data$columns
  has_ns <- ma_nonempty_str(opts$no_selection) && opts$no_selection %in% data$columns

  model_cols <- unique(c(
    opts$effect_size, opts$effect_size_standard_error,
    pred_cols,
    if (ma_nonempty_str(opts$clustering)) opts$clustering,
    if (has_sg) opts$subgroup,
    if (has_ns) opts$no_selection,
    if (isTRUE(opts$fix_parameters_weights) && ma_nonempty_str(opts$fix_parameters_weights_variable)) opts$fix_parameters_weights_variable,
    if (isTRUE(opts$multilevel_multivariate)) c(ma_extract_random_col_names(fit_opts), ma_extract_vcov_col_names(fit_opts))
  ))
  model_cols <- intersect(model_cols, data$columns)
  model_view <- data$select(model_cols)
  df_meta <- model_view$to_data_frame(include_row_id = TRUE)
  all_rids <- as.integer(df_meta[["__row_id"]])

  if (has_ns) {
    avail_lvls <- jaspNg::jasp_factor_levels(df_meta[[opts$no_selection]])
    if (!(opts$no_selection_level %in% avail_lvls)) {
      jaspNg::jasp_validation_error("The selected unaffected level is not present in the No Selection variable.")
    }
  }

  nominal_flags <- vapply(pred_cols, function(p) ma_is_nominal_col(df_meta, p, opts, "predictors"), logical(1L))
  p_crit <- as.numeric(opts$power_criterion)

  scope_fits <- list()
  scope_fits[["__fullDataset"]] <- ww_fit_scope_step(
    model_view, fit_opts, "", NULL, nominal_flags, slots,
    if (has_ns) opts$no_selection else "", opts$no_selection_level,
    p_crit, isTRUE(opts$power_conditional_on_moderators)
  )
  if (has_sg) {
    for (lv in jaspNg::jasp_factor_levels(df_meta[[opts$subgroup]])) {
      scope_fits[[paste0("subgroup_", lv)]] <- ww_fit_scope_step(
        model_view, fit_opts, opts$subgroup, lv, nominal_flags, slots,
        if (has_ns) opts$no_selection else "", opts$no_selection_level,
        p_crit, isTRUE(opts$power_conditional_on_moderators)
      )
    }
  }

  # Build WAAP-WLS decision footnotes matching Classic waapwls-tables.R
  extra_fns <- character(0)
  show_sc <- if (has_sg && !isTRUE(opts$include_full_dataset_in_subgroup_analysis)) scope_fits[names(scope_fits) != "__fullDataset"] else scope_fits
  for (sc in show_sc) {
    if (!is.null(sc$error)) next
    pfx <- if (has_sg) paste0(sc$subgroup, ": ") else ""
    msg <- if (identical(sc$selected_model, "waap")) {
      "Results are based on the WAAP model."
    } else if (!is.null(sc$decision_msg)) {
      sprintf("Results are based on the WLS model. %s", sc$decision_msg)
    } else {
      sprintf("Results are based on the WLS model: the WAAP model requires at least %d adequately powered estimates.", sc$required_k)
    }
    n_pow <- sum(sc$powered_mask %||% FALSE)
    n_sel <- sum(sc$selected_mask %||% FALSE)
    extra_fns <- c(extra_fns, sprintf(
      "%s%s %d of %d estimates are adequately powered (power >= %s%%).",
      pfx, msg, n_pow, n_sel, format(round(100 * p_crit, 1))
    ))
    if (has_ns) {
      n_unaff <- sum(!(sc$selected_mask %||% TRUE))
      extra_fns <- c(extra_fns, sprintf(
        "%s%d estimate(s) at level '%s' are unaffected and always retained.",
        pfx, n_unaff, opts$no_selection_level
      ))
    }
  }

  r_code <- sprintf(
    "wls <- metafor::rma(yi = `%s`, sei = `%s`, method = '%s', test = '%s', data = dataset)\n# WAAP retains estimates with two-sided z-test power >= %.2f",
    ma_display_name(data, opts$effect_size),
    ma_display_name(data, opts$effect_size_standard_error),
    ma_method_to_metafor(opts$method, "waapWls"),
    if (identical(opts$method, "unrestrictedWeightedLeastSquares") && !isTRUE(opts$multilevel_multivariate)) "knha" else opts$fixed_effect_test,
    p_crit
  )

  report <- ma_emit_classical_report(
    report               = report,
    data                 = data,
    opts                 = opts,
    scope_fits           = scope_fits,
    analysis_type        = "waapWls",
    all_row_ids          = all_rids,
    extra_test_footnotes = extra_fns,
    r_code_text          = r_code
  )

  # WAAP-WLS specific output columns (Estimated Power & Included in WAAP)
  export_scopes <- if (has_sg) scope_fits[names(scope_fits) != "__fullDataset"] else scope_fits
  pfx_str <- if (isTRUE(opts$export_column_prefix) && ma_nonempty_str(opts$export_column_prefix_value)) {
    paste0(trimws(opts$export_column_prefix_value), ": ")
  } else {
    ""
  }
  if (isTRUE(opts$export_waap_wls_estimated_power)) {
    pw_out <- rep(NA_real_, length(all_rids))
    for (sc in export_scopes) {
      if (!is.null(sc$power_vec) && !is.null(sc$wls_row_ids)) {
        pos <- match(sc$wls_row_ids, all_rids)
        ok <- !is.na(pos)
        pw_out[pos[ok]] <- sc$power_vec[ok]
      }
    }
    jaspNg::jasp_emit_output_column(
      report = report, target = data, key = "waap_estimated_power",
      name = "Estimated Power", values = pw_out, row_ids = all_rids,
      column_type = "scale", prefix = if (nzchar(pfx_str)) pfx_str else NULL
    )
  }
  if (isTRUE(opts$export_waap_wls_included_in_waap)) {
    inc_out <- rep(NA_character_, length(all_rids))
    for (sc in export_scopes) {
      if (!is.null(sc$retained_mask) && !is.null(sc$wls_row_ids)) {
        pos <- match(sc$wls_row_ids, all_rids)
        ok <- !is.na(pos)
        inc_out[pos[ok]] <- ifelse(sc$retained_mask[ok], "Yes", "No")
      }
    }
    jaspNg::jasp_emit_output_column(
      report = report, target = data, key = "waap_included",
      name = "Included in WAAP", values = factor(inc_out, levels = c("No", "Yes")),
      row_ids = all_rids, column_type = "nominal", prefix = if (nzchar(pfx_str)) pfx_str else NULL
    )
  }

  report
}
