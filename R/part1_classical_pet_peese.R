# PET-PEESE Publication-Bias Adjustment (`PetPeese` -> `meta_analysis_pet_peese`)
# Ported from jaspMetaAnalysis PR #506 (`petpeese.R`, `petpeese-tables.R`, `petpeese-plots.R`).
# Uses `input_mode = "multi"` for optional multilevel/multivariate working VCOV & matrix slots.

PetPeeseOptions <- do.call(
  jaspNg::jasp_options,
  c(
    list(
      effect_size                 = jaspNg::opt_var(default = NULL),
      effect_size_standard_error  = jaspNg::opt_var(default = NULL),
      method                      = jaspNg::opt_enum(MA_OPT_METHOD_CHOICES, default = "unrestrictedWeightedLeastSquares"),
      fixed_effect_test           = jaspNg::opt_enum(c("z", "t", "knha"), default = "knha"),
      predictors                  = jaspNg::opt_vars(default = character(0)),
      clustering                  = jaspNg::opt_var(default = NULL),
      study_labels                = jaspNg::opt_var(default = NULL),
      subgroup                    = jaspNg::opt_var(default = NULL),
      no_selection                = jaspNg::opt_var(default = NULL),
      no_selection_level          = jaspNg::opt_string(default = ""),
      publication_bias_adjustment = jaspNg::opt_enum(c("petPeese", "pet", "peese"), default = "petPeese"),
      multilevel_multivariate     = jaspNg::opt_bool(default = FALSE)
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

pp_fit_candidates_step <- jaspNg::jasp_step(cache = "auto", max_rows = 500000L) %jasp%
  function(view, fit_opts, sg_col, sg_level, nominal_flags, slots, no_sel_col, no_sel_level) {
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

    eff_opts <- fit_opts
    if (identical(eff_opts$method, "unrestrictedWeightedLeastSquares") && !isTRUE(eff_opts$multilevel_multivariate)) {
      eff_opts$fix_parameters_weights <- FALSE
      eff_opts$weighted_estimation    <- TRUE
    }
    if (isTRUE(eff_opts$multilevel_multivariate)) {
      eff_opts$fix_parameters_tau2    <- FALSE
      eff_opts$fix_parameters_weights <- FALSE
    }

    se_raw <- ma_to_numeric(df_sub[[eff_opts$effect_size_standard_error]])
    sel_mask <- if (ma_nonempty_str(no_sel_col) && no_sel_col %in% names(df_sub)) {
      as.character(df_sub[[no_sel_col]]) != as.character(no_sel_level)
    } else {
      rep(TRUE, nrow(df_sub))
    }

    pet_bias   <- se_raw * as.numeric(sel_mask)
    peese_bias <- (se_raw^2) * as.numeric(sel_mask)

    fit_cand <- function(cname, bterm, bvec) {
      res <- ma_fit_single_scope(
        df_raw         = df_sub,
        row_ids        = rids_sub,
        keep_orig_mask = keep_sg,
        opts_plain     = eff_opts,
        analysis_type  = "petPeese",
        subgroup_label = sg_lbl,
        nominal_flags  = nominal_flags,
        slots          = slots,
        extra_bias_col = bterm,
        extra_bias_vec = bvec
      )
      if (is.null(res$error) && !is.null(res$fit) && !(bterm %in% rownames(res$fit$beta))) {
        res$error <- if (ma_nonempty_str(no_sel_col) && all(bvec == 0)) {
          "No estimates are subject to selection. Publication bias adjustment is not estimable."
        } else {
          "Publication bias adjustment is not estimable: standard errors are constant or redundant with moderators."
        }
        res$fit <- NULL
        res$fit_clustered <- NULL
      }
      res$candidate <- cname
      res$se_obs    <- se_raw[res$cc_mask %||% seq_len(nrow(df_sub))]
      res$sel_obs   <- sel_mask[res$cc_mask %||% seq_len(nrow(df_sub))]
      res
    }

    list(
      subgroup = sg_lbl,
      pet      = fit_cand("pet",   "petBias",   pet_bias),
      peese    = fit_cand("peese", "peeseBias", peese_bias)
    )
  }

.pp_extract_bias_coef <- function(sc) {
  fit <- sc$fit_clustered %||% sc$fit
  if (is.null(fit) || is.null(sc$bias_term)) return(NULL)
  idx <- match(sc$bias_term, rownames(fit$beta))
  if (is.na(idx)) return(NULL)
  is_t <- !is.null(fit$test) && fit$test %in% c("t", "knha", "adhoc")
  ddf <- if (!is.null(fit$ddf)) fit$ddf else rep(fit$k - fit$p, nrow(fit$beta))
  df_i <- if (is_t) as.numeric(ddf[min(idx, length(ddf))]) else NA_real_
  list(
    par  = if (identical(sc$candidate, "peese")) "SE\u00b2" else "SE",
    est  = as.numeric(fit$beta[idx, 1L]),
    se   = as.numeric(fit$se[idx]),
    l_ci = as.numeric(fit$ci.lb[idx]),
    u_ci = as.numeric(fit$ci.ub[idx]),
    stat = as.numeric(fit$zval[idx]),
    df   = df_i,
    pval = as.numeric(fit$pval[idx]),
    is_t = is_t
  )
}

#' PET-PEESE Publication-Bias Adjusted Meta-Analysis (`PetPeese`).
#' @export
meta_analysis_pet_peese <- jaspNg::jasp_analysis(
  "PetPeese",
  options    = PetPeeseOptions,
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

  # Fit cached PET & PEESE candidates (toggling publication_bias_adjustment or pet_peese_threshold hits CAS!)
  cand_scopes <- list()
  cand_scopes[["__fullDataset"]] <- pp_fit_candidates_step(
    model_view, fit_opts, "", NULL, nominal_flags, slots,
    if (has_ns) opts$no_selection else "", opts$no_selection_level
  )
  if (has_sg) {
    for (lv in jaspNg::jasp_factor_levels(df_meta[[opts$subgroup]])) {
      cand_scopes[[paste0("subgroup_", lv)]] <- pp_fit_candidates_step(
        model_view, fit_opts, opts$subgroup, lv, nominal_flags, slots,
        if (has_ns) opts$no_selection else "", opts$no_selection_level
      )
    }
  }

  # Select PET vs PEESE per scope
  mode <- opts$publication_bias_adjustment
  thresh <- as.numeric(opts$pet_peese_threshold %||% 0.10)
  ci_lvl <- ma_ci_level(opts$confidence_intervals_level %||% 0.95)
  scope_fits <- list()
  extra_test_rows <- list()
  extra_fns <- character(0)

  for (nm in names(cand_scopes)) {
    cs <- cand_scopes[[nm]]
    pet_sc   <- cs$pet
    peese_sc <- cs$peese
    pet_pval <- NA_real_

    if (identical(mode, "petPeese")) {
      if (!is.null(pet_sc$error) || is.null(pet_sc$fit)) {
        chosen <- pet_sc
        chosen$selected_model <- NA_character_
      } else {
        pe_pet <- .ma_extract_pooled_effect(pet_sc, ci_level = ci_lvl, transform_name = "none")
        pet_pval <- if (!is.null(pe_pet)) pe_pet$pval else NA_real_
        sel <- if (is.finite(pet_pval) && pet_pval < thresh) "peese" else "pet"
        chosen <- if (identical(sel, "peese")) peese_sc else pet_sc
        chosen$selected_model <- sel
      }
    } else {
      chosen <- if (identical(mode, "peese")) peese_sc else pet_sc
      chosen$selected_model <- mode
    }
    chosen$pet_sc <- pet_sc
    scope_fits[[nm]] <- chosen
  }

  show_sc <- if (has_sg && !isTRUE(opts$include_full_dataset_in_subgroup_analysis)) scope_fits[names(scope_fits) != "__fullDataset"] else scope_fits
  for (sc in show_sc) {
    if (!is.null(sc$error) || is.null(sc$fit)) next
    pfx <- if (has_sg) paste0(sc$subgroup, ": ") else ""
    bias_sc <- if (identical(mode, "peese")) sc else sc$pet_sc
    bc <- .pp_extract_bias_coef(bias_sc)
    if (!is.null(bc)) {
      st_b <- if (isTRUE(bc$is_t) && ma_is_finite_scalar(bc$df)) sprintf("t(%s) = %.2f", ma_format_df(bc$df), bc$stat) else sprintf("z = %.2f", bc$stat)
      extra_test_rows[[length(extra_test_rows) + 1L]] <- data.frame(
        test     = if (identical(mode, "peese")) "Publication bias (PEESE)" else "Publication bias (PET)",
        subgroup = sc$subgroup,
        stat     = st_b,
        pval     = bc$pval,
        stringsAsFactors = FALSE
      )
    }
    if (identical(mode, "petPeese")) {
      pe_pet <- .ma_extract_pooled_effect(sc$pet_sc, ci_level = ci_lvl, transform_name = "none")
      extra_fns <- c(extra_fns, sprintf(
        "%sResults are based on the %s model (PET adjusted effect %s; threshold = %s).",
        pfx, toupper(sc$selected_model), ma_format_p(pe_pet$pval %||% NA_real_), format(thresh)
      ))
    } else {
      extra_fns <- c(extra_fns, sprintf("%sResults are based on the %s model.", pfx, toupper(mode)))
    }
  }

  r_code <- sprintf(
    "pet <- metafor::rma(yi = `%s`, sei = `%s`, mods = ~ `%s`, method = '%s', data = dataset)\npeese <- metafor::rma(yi = `%s`, sei = `%s`, mods = ~ I(`%s`^2), method = '%s', data = dataset)",
    ma_display_name(data, opts$effect_size), ma_display_name(data, opts$effect_size_standard_error),
    ma_display_name(data, opts$effect_size_standard_error), ma_method_to_metafor(opts$method, "petPeese"),
    ma_display_name(data, opts$effect_size), ma_display_name(data, opts$effect_size_standard_error),
    ma_display_name(data, opts$effect_size_standard_error), ma_method_to_metafor(opts$method, "petPeese")
  )

  report <- ma_emit_classical_report(
    report               = report,
    data                 = data,
    opts                 = opts,
    scope_fits           = scope_fits,
    analysis_type        = "petPeese",
    all_row_ids          = all_rids,
    extra_test_rows      = extra_test_rows,
    extra_test_footnotes = extra_fns,
    r_code_text          = r_code
  )

  # Bias Coefficient Estimates table
  if (isTRUE(opts$pet_peese_coefficient_estimates)) {
    b_rows <- list()
    any_t <- FALSE
    for (sc in show_sc) {
      bc <- .pp_extract_bias_coef(sc)
      if (is.null(bc)) next
      if (isTRUE(bc$is_t)) any_t <- TRUE
      b_rows[[length(b_rows) + 1L]] <- data.frame(
        par = bc$par, subgroup = sc$subgroup,
        est = bc$est, se = bc$se, l_ci = bc$l_ci, u_ci = bc$u_ci,
        stat = bc$stat, df = bc$df, pval = bc$pval, stringsAsFactors = FALSE
      )
    }
    b_df <- ma_safe_rbind(b_rows)
    if (nrow(b_df) > 0L) {
      bc_cols <- list(jaspNg::jasp_col("par", "", "string"))
      if (has_sg) bc_cols[[length(bc_cols) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
      bc_cols[[length(bc_cols) + 1L]] <- jaspNg::jasp_col("est", "Estimate", "number")
      bc_cols <- ma_add_stat_columns(bc_cols, include_se = isTRUE(opts$standard_errors),
                                     include_ci = isTRUE(opts$confidence_intervals),
                                     include_pi = FALSE, ci_level = ci_lvl, transformed = FALSE)
      bc_cols[[length(bc_cols) + 1L]] <- jaspNg::jasp_col("stat", if (any_t) "t" else "z", "number")
      if (any_t) bc_cols[[length(bc_cols) + 1L]] <- jaspNg::jasp_col("df", "df", "number")
      bc_cols[[length(bc_cols) + 1L]] <- jaspNg::jasp_col("pval", "p", "pvalue")
      report$table(
        id      = "pet_peese_bias_coef",
        title   = "Bias Coefficient Estimates",
        columns = bc_cols,
        rows    = ma_df_to_rows(b_df, vapply(bc_cols, `[[`, character(1L), "key")),
        footnotes = if (!identical(opts$transform_effect_size, "none")) c("The bias coefficient is not transformed.") else character(0)
      )
    }
  }

  # PET-PEESE Regression Plot (Vega-Lite v6)
  if (isTRUE(opts$pet_peese_regression_plot)) {
    t_name <- opts$transform_effect_size
    y_lbl <- if (identical(t_name, "none")) "Effect Size" else paste0("Effect Size (", ma_transform_label(t_name), ")")
    for (sc in show_sc) {
      f <- sc$fit_clustered %||% sc$fit
      if (is.null(f)) next
      se_obs <- sc$se_obs
      se_grid <- seq(0, max(se_obs, na.rm = TRUE) * 1.05, length.out = 60L)
      mm <- stats::model.matrix(f)
      nm_mat <- matrix(colMeans(mm), nrow = length(se_grid), ncol = ncol(mm), byrow = TRUE, dimnames = list(NULL, colnames(mm)))
      nm_mat[, sc$bias_term] <- if (identical(sc$candidate, "peese")) se_grid^2 else se_grid
      if (isTRUE(f$int.incl)) nm_mat <- nm_mat[, -1L, drop = FALSE]
      pr <- tryCatch(as.data.frame(stats::predict(f, newmods = nm_mat, level = 100 * ci_lvl)), error = function(e) NULL)
      if (is.null(pr)) next

      reg_df <- data.frame(
        x     = se_grid,
        y     = ma_apply_transform(as.numeric(pr$pred), t_name),
        lower = ma_apply_transform(as.numeric(pr$ci.lb), t_name),
        upper = ma_apply_transform(as.numeric(pr$ci.ub), t_name)
      )
      st_df <- data.frame(
        x         = se_obs,
        y         = ma_apply_transform(as.numeric(f$yi), t_name),
        weight    = 1 / pmax(1e-12, se_obs^2),
        `_row_id` = sc$row_ids,
        check.names = FALSE
      )
      if (has_ns) {
        st_df$group <- factor(ifelse(sc$sel_obs, "Subject to selection", "Unaffected"),
                              levels = c("Subject to selection", "Unaffected"))
      }
      spec_pp <- ma_plot_pet_peese(
        studies_df       = st_df,
        reg_df           = reg_df,
        x_label          = ma_display_name(data, opts$effect_size_standard_error),
        y_label          = y_lbl,
        has_no_selection = has_ns,
        palette          = opts$color_palette
      )
      pid <- if (has_sg) ma_slug_id(paste0("pp_reg_", sc$subgroup), prefix = "p") else "pet_peese_regression_plot"
      ptl <- if (has_sg) sprintf("PET-PEESE Regression Plot (%s)", sc$subgroup) else "PET-PEESE Regression Plot"
      report$plot(id = pid, title = ptl, spec = spec_pp)
    }
  }

  report
}
