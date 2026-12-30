# Selection Models Publication-Bias Analysis (`SelectionModels` -> `meta_analysis_selection_models`)
# Ported from jaspMetaAnalysis PR #506 (`selectionmodels*.R`) using `metafor::rma.uni` + `metafor::selmodel`.
# Strictly alphabetical load-order safe (depends only on `common.R`, `plots_common.R`, `part1_classical_shared.R`).

SM_MODEL_ROW_SCHEMA <- jaspNg::jasp_options(
  name        = jaspNg::opt_string(default = "model1"),
  type        = jaspNg::opt_enum(
    c("stepfun", "beta", "halfnorm", "negexp", "logistic", "power", "negexppow", "trunc", "truncest", "none"),
    default = "stepfun"
  ),
  steps       = jaspNg::opt_string(default = "(.025, .50)"),
  delta       = jaspNg::opt_string(default = ""),
  sidedness   = jaspNg::opt_enum(c("oneSided", "twoSided"), default = "oneSided"),
  prec        = jaspNg::opt_enum(c("none", "sei", "vi", "ninv", "sqrtninv"), default = "none"),
  sample_size = jaspNg::opt_var(default = NULL),
  scaleprec   = jaspNg::opt_bool(default = TRUE),
  decreasing  = jaspNg::opt_bool(default = FALSE)
)

SelectionModelsOptions <- do.call(
  jaspNg::jasp_options,
  c(
    list(
      effect_size                           = jaspNg::opt_var(default = NULL),
      effect_size_standard_error            = jaspNg::opt_var(default = NULL),
      method                                = jaspNg::opt_enum(MA_OPT_METHOD_CHOICES, default = "maximumLikelihood"),
      predictors                            = jaspNg::opt_vars(default = character(0)),
      study_labels                          = jaspNg::opt_var(default = NULL),
      subgroup                              = jaspNg::opt_var(default = NULL),
      p_value                               = jaspNg::opt_var(default = NULL),
      no_selection                          = jaspNg::opt_var(default = NULL),
      no_selection_level                    = jaspNg::opt_string(default = ""),
      publication_bias_adjustment           = jaspNg::opt_enum(c("4PSM", "3PSM", "custom"), default = "4PSM"),
      model_expected_direction_of_the_effect = jaspNg::opt_enum(c("detect", "positive", "negative"), default = "detect"),
      selection_force_ordinality            = jaspNg::opt_bool(default = FALSE),
      show_selection_models                 = jaspNg::opt_string(default = "all"),
      model_comparison                      = jaspNg::opt_bool(default = TRUE),
      selection_models                      = jaspNg::opt_list(
        default = list(list(
          name        = "model1",
          type        = "stepfun",
          steps       = "(.025, .50)",
          delta       = "",
          sidedness   = "oneSided",
          prec        = "none",
          sample_size = NULL,
          scaleprec   = TRUE,
          decreasing  = FALSE
        )),
        item_schema = SM_MODEL_ROW_SCHEMA
      )
    ),
    ma_opts_model_section(),
    ma_opts_statistics_section(),
    ma_opts_emm_section(),
    ma_opts_forest_section(),
    ma_opts_bubble_section(),
    ma_opts_diagnostics_section(),
    ma_opts_export_section(),
    utils::modifyList(
      ma_opts_advanced_section(),
      list(
        optimizer_method = jaspNg::opt_enum(
          c("default", "nlminb", "BFGS", "Nelder-Mead", "uobyqa", "newuoa", "bobyqa", "nloptr", "nlm", "constrOptim", "hjk", "nmk", "mads"),
          default = "default"
        )
      )
    )
  )
)

# ── 1. Specification Parsing & Validation Helpers ─────────────────────────────

.sm_parse_numbers <- function(text, allow_na = FALSE) {
  if (is.null(text) || length(text) == 0L) return(numeric(0))
  t1 <- if (is.na(text[1L])) "NA" else trimws(as.character(text[1L]))
  if (!nzchar(t1)) return(numeric(0))
  t1 <- sub("^c\\s*\\(", "(", t1)
  if (startsWith(t1, "(") && endsWith(t1, ")")) {
    t1 <- substr(t1, 2L, nchar(t1) - 1L)
  }
  tokens <- trimws(utils::head(strsplit(paste0(t1, ",END"), ",", fixed = TRUE)[[1L]], -1L))
  valid  <- grepl("^[+-]?([0-9]+(\\.[0-9]*)?|\\.[0-9]+)([eE][+-]?[0-9]+)?$", tokens) |
    (isTRUE(allow_na) & tokens == "NA")
  if (length(tokens) == 0L || any(!valid)) {
    stop("Enter comma-separated numbers, optionally enclosed in parentheses. Use NA for parameters to estimate.", call. = FALSE)
  }
  vals <- suppressWarnings(as.numeric(tokens))
  if (any(!is.finite(vals) & !(isTRUE(allow_na) & is.na(vals)))) {
    stop("All specified numbers must be finite.", call. = FALSE)
  }
  vals
}

.sm_parse_one_spec <- function(el) {
  el <- as.list(el)
  tp <- as.character(el$type %||% "stepfun")[1L]
  if (identical(tp, "none")) {
    return(list(
      type = "none", steps = numeric(0), delta = numeric(0),
      sidedness = "oneSided", prec = "none", sample_size = "",
      scaleprec = TRUE, decreasing = FALSE, error = NULL
    ))
  }

  steps <- .sm_parse_numbers(el$steps %||% "")
  delta <- .sm_parse_numbers(el$delta %||% "", allow_na = TRUE)

  if (identical(tp, "stepfun")) {
    if (length(steps) == 0L || any(steps <= 0 | steps > 1) || is.unsorted(steps, strictly = TRUE)) {
      stop("Step-function cutoffs must be strictly increasing and greater than 0, with a maximum of 1.", call. = FALSE)
    }
    if (utils::tail(steps, 1L) != 1) steps <- c(steps, 1)
    if (length(steps) < 2L) stop("Specify at least one cutoff below 1.", call. = FALSE)
  } else if (identical(tp, "beta")) {
    if (length(steps) > 0L && (length(steps) != 2L || any(steps <= 0 | steps >= 1) || steps[1L] >= steps[2L])) {
      stop("Beta truncation requires two increasing p-value cutoffs strictly between 0 and 1.", call. = FALSE)
    }
  } else if (identical(tp, "trunc")) {
    if (length(steps) != 1L) stop("Specify one effect-size cutoff for the truncated model.", call. = FALSE)
  } else if (identical(tp, "truncest")) {
    steps <- numeric(0)
  } else if (length(steps) > 0L && (length(steps) != 1L || steps[1L] <= 0 || steps[1L] >= 1)) {
    stop("Specify a single p-value threshold strictly between 0 and 1, or leave the threshold empty.", call. = FALSE)
  }

  n_pars <- switch(tp, stepfun = length(steps), beta = 2L, negexppow = 2L, truncest = 2L, 1L)
  if (length(delta) > 0L && length(delta) != n_pars) {
    stop(sprintf(
      "This model requires %d selection parameters. Use NA for each parameter to estimate, or leave the field empty to estimate all parameters.",
      n_pars
    ), call. = FALSE)
  }
  if (length(delta) > 0L) {
    bounded <- if (identical(tp, "truncest")) delta[1L] else delta
    if (any(bounded < 0, na.rm = TRUE) || (identical(tp, "beta") && any(delta <= 0, na.rm = TRUE))) {
      stop("Selection parameters must be non-negative; beta parameters must be strictly positive.", call. = FALSE)
    }
    if (identical(tp, "stepfun") && (is.na(delta[1L]) || delta[1L] != 1)) {
      stop("The first step-function weight must equal 1 (the reference interval).", call. = FALSE)
    }
  }

  decreasing <- identical(tp, "stepfun") && isTRUE(el$decreasing)
  if (decreasing && length(delta) > 0L && any(!is.na(delta[-1L]))) {
    stop("Ordinality requires estimated non-reference weights. Clear the parameters or turn off ordinality.", call. = FALSE)
  }

  prec <- if (tp %in% c("halfnorm", "negexp", "logistic", "power", "negexppow")) {
    as.character(el$prec %||% "none")[1L]
  } else {
    "none"
  }
  ss <- if (prec %in% c("ninv", "sqrtninv")) {
    raw_ss <- el$sample_size
    if (ma_nonempty_str(raw_ss)) raw_ss else ""
  } else {
    ""
  }

  list(
    type        = tp,
    steps       = steps,
    delta       = delta,
    sidedness   = as.character(el$sidedness %||% "oneSided")[1L],
    prec        = prec,
    sample_size = ss,
    scaleprec   = isTRUE(el$scaleprec),
    decreasing  = decreasing,
    error       = NULL
  )
}

.sm_build_specs <- function(opts) {
  adj <- as.character(opts$publication_bias_adjustment %||% "4PSM")[1L]
  if (!identical(adj, "custom")) {
    return(list(
      preset = list(
        type        = "stepfun",
        steps       = if (identical(adj, "4PSM")) c(0.025, 0.5, 1) else c(0.025, 1),
        delta       = numeric(0),
        sidedness   = "oneSided",
        prec        = "none",
        sample_size = "",
        scaleprec   = TRUE,
        decreasing  = isTRUE(opts$selection_force_ordinality),
        error       = NULL
      )
    ))
  }

  els <- opts$selection_models %||% list()
  if (length(els) == 0L) return(list())
  out <- lapply(els, function(el) {
    tryCatch(
      .sm_parse_one_spec(el),
      error = function(e) list(type = "invalid", error = conditionMessage(e), steps = numeric(0), delta = numeric(0), prec = "none", sample_size = "")
    )
  })
  nms <- vapply(seq_along(els), function(i) {
    nm <- as.character(as.list(els[[i]])$name %||% "")[1L]
    if (nzchar(nm)) nm else paste0("model", i)
  }, character(1L))
  names(out) <- make.unique(nms, sep = "_")
  out
}

.sm_spec_label <- function(spec, data = NULL) {
  if (!is.null(spec$error)) return("Invalid specification")
  if (identical(spec$type, "none")) return("None (unadjusted)")
  nm <- switch(
    spec$type,
    stepfun   = "Step function",
    beta      = "Beta",
    halfnorm  = "Half-normal",
    negexp    = "Negative exponential",
    logistic  = "Logistic",
    power     = "Power",
    negexppow = "Negative exponential power",
    trunc     = "Truncation",
    truncest  = "Estimated truncation",
    spec$type
  )
  prec_lbl <- switch(
    spec$prec %||% "none",
    sei      = "Standard error",
    vi       = "Variance",
    ninv     = "Inverse sample size",
    sqrtninv = "Inverse square root sample size",
    ""
  )
  paste0(
    nm,
    if (length(spec$steps) > 0L) paste0(" (", paste(spec$steps, collapse = ", "), ")"),
    if (isTRUE(spec$decreasing)) "; ordinal",
    if (identical(spec$sidedness, "twoSided")) "; two-sided" else "; one-sided",
    if (nzchar(prec_lbl)) paste0("; ", prec_lbl),
    if (ma_nonempty_str(spec$sample_size)) sprintf("; sample size: %s", ma_display_name(data, spec$sample_size)),
    if (nzchar(prec_lbl) && !isTRUE(spec$scaleprec)) "; unscaled precision",
    if (length(spec$delta) > 0L) paste0("; delta = (", paste(spec$delta, collapse = ", "), ")")
  )
}

.sm_interval_labels <- function(steps) {
  paste0("(", utils::head(c(0, steps), -1L), ", ", steps, "]")
}

.sm_capture <- function(expr) {
  warns <- character(0)
  val <- tryCatch(
    withCallingHandlers(
      expr,
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) list(.sm_err = conditionMessage(e))
  )
  list(value = val, warnings = unique(warns))
}

.sm_no_bias_nested <- function(fit, spec) {
  if (!inherits(fit, "rma.uni.selmodel")) return(FALSE)
  if (length(spec$delta) == 0L) return(TRUE)
  if (identical(spec$type, "negexppow")) {
    return(any(is.na(spec$delta) | spec$delta == 0))
  }
  null_v <- switch(
    spec$type,
    beta     = c(1, 1),
    stepfun  = rep(1, length(fit$delta)),
    trunc    = 1,
    truncest = c(1, NA_real_),
    0
  )
  fixed <- !is.na(spec$delta) & !is.na(null_v)
  all(spec$delta[fixed] == null_v[fixed])
}

.sm_has_pub_bias_test <- function(fit, spec) {
  inherits(fit, "rma.uni.selmodel") &&
    .sm_no_bias_nested(fit, spec) &&
    ma_is_finite_scalar(fit$LRTdf) && fit$LRTdf > 0
}

.sm_fit_stats <- function(fit) {
  if (is.null(fit) || is.null(fit$fit.stats)) {
    return(c(k = NA_real_, parameters = NA_real_, logLik = NA_real_, dev = NA_real_,
             AIC = NA_real_, BIC = NA_real_, AICc = NA_real_))
  }
  fs <- fit$fit.stats
  col_use <- if ("ML" %in% colnames(fs)) "ML" else colnames(fs)[1L]
  ll <- as.numeric(fs["ll", col_use])
  c(
    k          = as.numeric(fit$k),
    parameters = as.numeric(fit$parms),
    logLik     = ll,
    dev        = -2 * ll,
    AIC        = as.numeric(fs["AIC", col_use]),
    BIC        = as.numeric(fs["BIC", col_use]),
    AICc       = if ("AICc" %in% rownames(fs)) as.numeric(fs["AICc", col_use]) else NA_real_
  )
}

.sm_ic_weights <- function(vals) {
  w <- rep(NA_real_, length(vals))
  ok <- which(is.finite(vals))
  if (length(ok) > 0L) {
    rel <- exp(-0.5 * (vals[ok] - min(vals[ok])))
    w[ok] <- rel / sum(rel)
  }
  w
}

.sm_has_est_het <- function(fit) {
  !is.null(fit) && !isTRUE(fit$tau2.fix) && !(fit$method %in% c("FE", "EE", "CE"))
}

.sm_build_opt_ctrl <- function(opt_plain) {
  ctrl <- list()
  om <- as.character(opt_plain$optimizer_method %||% "default")[1L]
  if (!identical(om, "default")) ctrl$optimizer <- om
  if (isTRUE(opt_plain$optimizer_maximum_iterations)) {
    ctrl[[if (identical(om, "nlminb")) "iter.max" else "maxit"]] <- as.integer(opt_plain$optimizer_maximum_iterations_value)
  }
  if (isTRUE(opt_plain$optimizer_convergence_relative_tolerance)) {
    ctrl[[if (identical(om, "nlminb")) "rel.tol" else "reltol"]] <- as.numeric(opt_plain$optimizer_convergence_relative_tolerance_value)
  }
  ctrl
}

# ── 2. Cached Steps (Split: Reference Fit, Per-Candidate Fit, Profile CI, Profiles) ─

sm_fit_reference_step <- jaspNg::jasp_step(cache = "auto", max_rows = 500000L) %jasp%
  function(view, base_opts, sg_col, sg_level, nominal_flags, req_extra_cols) {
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

    es_col <- base_opts$effect_size
    se_col <- base_opts$effect_size_standard_error
    pred_cols <- as.character(base_opts$predictors %||% character(0))

    amap <- ma_alias_map(names(df_sub), prefix = "v")
    df_safe <- ma_rename_to_safe(df_sub, amap)
    s_es <- amap$to_safe[[es_col]]
    s_se <- amap$to_safe[[se_col]]
    df_safe[[s_es]] <- ma_to_numeric(df_safe[[s_es]])
    df_safe[[s_se]] <- ma_to_numeric(df_safe[[s_se]])

    prep <- .ma_prepare_predictors_safe(df_safe, pred_cols, amap, nominal_flags)
    df_safe <- prep$df
    factor_safe <- prep$factor_safe

    # Convert pValue and sampleSize columns to numeric safely
    pv_orig <- base_opts$p_value %||% ""
    if (ma_nonempty_str(pv_orig) && pv_orig %in% names(amap$to_safe)) {
      df_safe[[amap$to_safe[[pv_orig]]]] <- ma_to_numeric(df_safe[[amap$to_safe[[pv_orig]]]])
    }
    for (ec in req_extra_cols) {
      if (ma_nonempty_str(ec) && ec %in% names(amap$to_safe) && !identical(ec, base_opts$no_selection %||% "")) {
        df_safe[[amap$to_safe[[ec]]]] <- ma_to_numeric(df_safe[[amap$to_safe[[ec]]]])
      }
    }

    check_orig <- unique(c(es_col, se_col, pred_cols,
                           if (ma_nonempty_str(pv_orig)) pv_orig,
                           if (ma_nonempty_str(base_opts$no_selection)) base_opts$no_selection,
                           req_extra_cols))
    check_safe <- unname(amap$to_safe[intersect(check_orig, names(amap$to_safe))])
    cc_mask <- stats::complete.cases(df_safe[, check_safe, drop = FALSE]) &
      is.finite(df_safe[[s_es]]) & is.finite(df_safe[[s_se]])

    n_omitted <- as.integer(sum(!cc_mask))
    df_fit <- droplevels(df_safe[cc_mask, , drop = FALSE])
    fit_rids <- rids_sub[cc_mask]

    if (nrow(df_fit) < 2L) {
      return(list(error = "Fewer than two complete estimates.", subgroup = sg_lbl,
                  n_omitted = n_omitted, ref_fit = NULL))
    }
    se_v <- df_fit[[s_se]]
    vi_v <- se_v^2
    if (any(se_v <= 0 | !is.finite(vi_v) | vi_v == 0)) {
      return(list(error = "All standard errors must be strictly positive with finite positive sampling variances.",
                  subgroup = sg_lbl, n_omitted = n_omitted, ref_fit = NULL))
    }
    if (ma_nonempty_str(pv_orig) && pv_orig %in% names(amap$to_safe)) {
      pvv <- df_fit[[amap$to_safe[[pv_orig]]]]
      if (any(!is.finite(pvv) | pvv <= 0 | pvv > 1)) {
        return(list(error = "P-values must be finite, greater than zero, and at most one.",
                    subgroup = sg_lbl, n_omitted = n_omitted, ref_fit = NULL))
      }
    }

    mods_f <- .ma_terms_to_formula(
      base_opts$effect_size_model_terms,
      isTRUE(base_opts$effect_size_model_include_intercept),
      amap
    )
    method_code <- ma_method_to_metafor(base_opts$method, "metaAnalysis")
    ci_lvl <- 100 * ma_ci_level(base_opts$confidence_intervals_level %||% 0.95)

    rma_args <- list(
      yi        = as.name(s_es),
      sei       = as.name(s_se),
      data      = df_fit,
      method    = method_code,
      test      = "z",
      level     = ci_lvl,
      intercept = isTRUE(base_opts$effect_size_model_include_intercept)
    )
    if (!is.null(mods_f)) rma_args$mods <- mods_f

    cap <- .sm_capture(do.call(metafor::rma.uni, rma_args))
    if (is.list(cap$value) && !is.null(cap$value$.sm_err)) {
      return(list(error = ma_clean_metafor_error(cap$value$.sm_err), subgroup = sg_lbl,
                  n_omitted = n_omitted, ref_fit = NULL, warnings = cap$warnings))
    }

    # Unadjusted FE and REML comparison fits for forest plot
    fit_fe <- tryCatch({
      a <- rma_args; a$method <- "FE"; ma_strip_env(do.call(metafor::rma.uni, a))
    }, error = function(e) NULL)
    fit_re <- tryCatch({
      a <- rma_args; a$method <- "REML"; ma_strip_env(do.call(metafor::rma.uni, a))
    }, error = function(e) NULL)

    list(
      error       = NULL,
      subgroup    = sg_lbl,
      ref_fit     = ma_strip_env(cap$value),
      unadj_fe    = fit_fe,
      unadj_re    = fit_re,
      warnings    = cap$warnings,
      df_fit      = df_fit,
      row_ids     = fit_rids,
      n_omitted   = n_omitted,
      amap        = amap,
      factor_safe = factor_safe,
      s_es        = s_es,
      s_se        = s_se,
      method_code = method_code,
      ci_lvl      = ci_lvl,
      rma_args    = list(method = method_code, test = "z", level = ci_lvl,
                         intercept = isTRUE(base_opts$effect_size_model_include_intercept),
                         mods = mods_f)
    )
  }

sm_fit_candidate_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(ref_res, spec, direction_opt, pval_orig, no_sel_orig, no_sel_level, opt_ctrl) {
    if (!is.null(ref_res$error) || is.null(ref_res$ref_fit)) {
      return(list(error = ref_res$error %||% "Reference model unavailable.", subgroup = ref_res$subgroup,
                  fit = NULL, spec = spec, ptable = NULL, warnings = ref_res$warnings))
    }
    if (!is.null(spec$error)) {
      return(list(error = spec$error, subgroup = ref_res$subgroup,
                  fit = NULL, spec = spec, ptable = NULL, warnings = character(0)))
    }
    if (identical(spec$type, "none")) {
      return(list(
        error       = NULL,
        subgroup    = ref_res$subgroup,
        fit         = ref_res$ref_fit,
        spec        = spec,
        ptable      = NULL,
        warnings    = ref_res$warnings,
        sel_subset  = NULL
      ))
    }

    df_fit <- ref_res$df_fit
    amap   <- ref_res$amap
    ref_fit <- ref_res$ref_fit
    extra_warns <- ref_res$warnings

    # Handle precision measures requiring ni (ninv / sqrtninv)
    if (spec$prec %in% c("ninv", "sqrtninv")) {
      if (!ma_nonempty_str(spec$sample_size) || !(spec$sample_size %in% names(amap$to_safe))) {
        return(list(error = "Assign a sample-size variable for this precision measure.",
                    subgroup = ref_res$subgroup, fit = NULL, spec = spec, ptable = NULL, warnings = character(0)))
      }
      s_ni <- amap$to_safe[[spec$sample_size]]
      ni_v <- df_fit[[s_ni]]
      if (any(!is.finite(ni_v) | ni_v <= 0)) {
        return(list(error = "Sample sizes must be finite and greater than zero.",
                    subgroup = ref_res$subgroup, fit = NULL, spec = spec, ptable = NULL, warnings = character(0)))
      }
      ra <- list(
        yi        = as.name(ref_res$s_es),
        sei       = as.name(ref_res$s_se),
        ni        = ni_v,
        data      = df_fit,
        method    = ref_res$rma_args$method,
        test      = "z",
        level     = ref_res$rma_args$level,
        intercept = ref_res$rma_args$intercept
      )
      if (!is.null(ref_res$rma_args$mods)) ra$mods <- ref_res$rma_args$mods
      cap_r <- .sm_capture(do.call(metafor::rma.uni, ra))
      if (is.list(cap_r$value) && !is.null(cap_r$value$.sm_err)) {
        return(list(error = ma_clean_metafor_error(cap_r$value$.sm_err),
                    subgroup = ref_res$subgroup, fit = NULL, spec = spec, ptable = NULL, warnings = cap_r$warnings))
      }
      ref_fit <- cap_r$value
      extra_warns <- unique(c(extra_warns, cap_r$warnings))
    }

    dir_eff <- direction_opt
    if (identical(dir_eff, "detect")) {
      dir_eff <- if (stats::median(df_fit[[ref_res$s_es]], na.rm = TRUE) >= 0) "positive" else "negative"
    }
    alt_str <- if (identical(spec$sidedness, "twoSided")) {
      "two.sided"
    } else if (identical(dir_eff, "positive")) {
      "greater"
    } else {
      "less"
    }

    s_args <- list(type = spec$type, alternative = alt_str)
    if (length(spec$steps) > 0L) s_args$steps <- spec$steps
    if (length(spec$delta) > 0L) s_args$delta <- spec$delta
    if (!identical(spec$prec, "none")) {
      s_args$prec      <- spec$prec
      s_args$scaleprec <- isTRUE(spec$scaleprec)
    }
    if (identical(spec$type, "stepfun")) s_args$decreasing <- isTRUE(spec$decreasing)
    if (ma_nonempty_str(pval_orig) && pval_orig %in% names(amap$to_safe)) {
      s_args$pval <- df_fit[[amap$to_safe[[pval_orig]]]]
    }
    sel_subset <- NULL
    if (ma_nonempty_str(no_sel_orig) && no_sel_orig %in% names(amap$to_safe)) {
      sel_subset <- as.character(df_fit[[amap$to_safe[[no_sel_orig]]]]) != as.character(no_sel_level)
      if (!any(sel_subset)) {
        return(list(
          error = "No estimates are marked as subject to selection. Use the unadjusted model (None) or choose a different unaffected level.",
          subgroup = ref_res$subgroup, fit = NULL, spec = spec, ptable = NULL, warnings = character(0)
        ))
      }
      s_args$subset <- sel_subset
    }
    if (length(opt_ctrl) > 0L) s_args$control <- opt_ctrl

    # P-value frequency table
    ptab <- NULL
    if (!(spec$type %in% c("none", "trunc", "truncest")) && length(spec$steps) > 0L) {
      cap_pt <- .sm_capture(do.call(metafor::selmodel, c(list(x = ref_fit), s_args, list(ptable = TRUE))))
      if (!(is.list(cap_pt$value) && !is.null(cap_pt$value$.sm_err))) {
        ptab <- as.data.frame(cap_pt$value)
      }
    }

    # Check empty stepfun intervals / fixed zero weights
    if (identical(spec$type, "stepfun") && !is.null(ptab) &&
        (length(spec$delta) == 0L || anyNA(spec$delta[-1L]) || any(spec$delta == 0, na.rm = TRUE))) {
      d_chk <- if (length(spec$delta) > 0L) spec$delta else c(1, rep(NA_real_, length(spec$steps) - 1L))
      empty <- ptab$k == 0
      zero_bad <- which(!is.na(d_chk) & d_chk == 0 & !empty)
      if (length(zero_bad) > 0L) {
        ivls <- .sm_interval_labels(spec$steps)
        msgs <- sprintf("The selection weight for p-value interval %s is fixed at zero, but the interval contains %d selected estimate(s).",
                        ivls[zero_bad], ptab$k[zero_bad])
        return(list(error = paste(msgs, collapse = " "), subgroup = ref_res$subgroup,
                    fit = NULL, spec = spec, ptable = ptab, warnings = extra_warns))
      }
      if ((length(spec$delta) == 0L || anyNA(spec$delta[-1L])) && (empty[1L] || any(empty & is.na(d_chk)))) {
        return(list(
          error = "The reference interval or an interval with an estimated weight contains no selected estimates. Change the cutoffs or fix the empty interval's weight; intervals are not merged automatically.",
          subgroup = ref_res$subgroup, fit = NULL, spec = spec, ptable = ptab, warnings = extra_warns
        ))
      }
    }

    cap_fit <- .sm_capture(do.call(metafor::selmodel, c(list(x = ref_fit), s_args)))
    if (is.list(cap_fit$value) && !is.null(cap_fit$value$.sm_err)) {
      emsg <- cap_fit$value$.sm_err
      if (grepl("Error during the optimization\\.|did not achieve convergence", emsg)) {
        emsg <- "Selection model fitting failed. Try a different optimizer or increase maximum iterations, and check cutoffs/parameters."
      }
      return(list(error = emsg, subgroup = ref_res$subgroup, fit = NULL, spec = spec,
                  ptable = ptab, warnings = unique(c(extra_warns, cap_fit$warnings))))
    }

    fit_live <- cap_fit$value
    wf_data_raw <- tryCatch(.sm_extract_weight_curve_df(fit_live, rescale_x = FALSE), error = function(e) NULL)
    wf_data_res <- tryCatch(.sm_extract_weight_curve_df(fit_live, rescale_x = TRUE),  error = function(e) NULL)

    # Preserve full selmodel object as CAS-safe raw bytes for confint()/profile(), while removing
    # the `wi.fun` closure (which has `...` formal) from `fit` so jasp_has_externalptr() passes cleanly.
    fit_rds <- serialize(fit_live, NULL)
    fit_clean <- fit_live
    if ("wi.fun" %in% names(fit_clean)) fit_clean$wi.fun <- NULL
    fit_clean <- ma_strip_env(fit_clean)

    list(
      error       = NULL,
      subgroup    = ref_res$subgroup,
      fit         = fit_clean,
      fit_rds     = fit_rds,
      wf_data_raw = wf_data_raw,
      wf_data_res = wf_data_res,
      spec        = spec,
      ptable      = ptab,
      warnings    = unique(c(extra_warns, cap_fit$warnings)),
      sel_subset  = sel_subset
    )
  }

sm_tau_ci_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(cand_res, ci_level) {
    fit <- if (!is.null(cand_res$fit_rds)) unserialize(cand_res$fit_rds) else cand_res$fit
    if (is.null(fit) || !inherits(fit, "rma.uni.selmodel") || !.sm_has_est_het(fit)) {
      return(list(lb = NA_real_, ub = NA_real_, error = NULL, warnings = character(0)))
    }
    cap <- .sm_capture(stats::confint(fit, tau2 = 1, level = 100 * ci_level))
    if (is.list(cap$value) && !is.null(cap$value$.sm_err)) {
      return(list(lb = NA_real_, ub = NA_real_, error = cap$value$.sm_err, warnings = cap$warnings))
    }
    rnd <- cap$value$random
    if (!is.null(rnd) && nrow(rnd) >= 1L) {
      list(lb = as.numeric(rnd[1L, "ci.lb"]), ub = as.numeric(rnd[1L, "ci.ub"]),
           error = NULL, warnings = cap$warnings)
    } else {
      list(lb = NA_real_, ub = NA_real_, error = NULL, warnings = cap$warnings)
    }
  }

sm_profile_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(cand_res) {
    fit <- if (!is.null(cand_res$fit_rds)) unserialize(cand_res$fit_rds) else cand_res$fit
    if (is.null(fit)) return(list(error = cand_res$error %||% "Model unavailable.", profiles = list()))
    if (inherits(fit, "rma.uni.selmodel") && isTRUE(fit$decreasing)) {
      return(list(error = "Profile likelihood diagnostics are not available for ordinal selection models.", profiles = list()))
    }
    pars <- list()
    if (.sm_has_est_het(fit)) pars$tau2 <- list(tau2 = 1)
    if (inherits(fit, "rma.uni.selmodel")) {
      for (i in which(!fit$delta.fix)) pars[[paste0("delta", i)]] <- list(delta = i)
    }
    if (length(pars) == 0L) return(list(error = "There are no free heterogeneity or selection parameters to profile.", profiles = list()))

    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    out <- list()
    for (pn in names(pars)) {
      args <- c(list(fitted = fit, plot = FALSE, progbar = FALSE, parallel = "no", ncpus = 1L), pars[[pn]])
      if (!inherits(fit, "rma.uni.selmodel")) args$tau2 <- NULL
      cap <- .sm_capture(do.call(stats::profile, args))
      if (!(is.list(cap$value) && !is.null(cap$value$.sm_err))) {
        pr <- cap$value
        xv <- as.numeric(pr[[1L]])
        ll <- as.numeric(pr$ll)
        ok <- is.finite(xv) & is.finite(ll)
        if (sum(ok) >= 2L) {
          mle_x <- if (identical(pn, "tau2")) as.numeric(fit$tau2) else as.numeric(fit$delta[as.integer(sub("delta", "", pn))])
          out[[pn]] <- list(
            df    = data.frame(x = xv[ok], ll = ll[ok]),
            mle_x = mle_x,
            xlab  = if (identical(pn, "tau2")) "\u03c4\u00b2" else paste0("\u03b4", sub("delta", "", pn)),
            title = if (identical(pn, "tau2")) "Profile Likelihood: \u03c4\u00b2" else sprintf("Profile Likelihood: Selection Parameter %s", sub("delta", "", pn))
          )
        }
      }
    }
    list(error = NULL, profiles = out)
  }

# ── 3. Weight-Function Curve Geometry & Vega-Lite v6 Plot Builder ─────────────

.sm_color_scale <- function(levels_vec, palette = "colorblind") {
  lvls <- as.character(levels_vec)
  pal <- tryCatch(
    jaspGraphsNg::jg_resolve_discrete_palette(palette, n = max(1L, length(lvls))),
    error = function(e) c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#D55E00", "#56B4E9")[seq_len(max(1L, length(lvls)))]
  )
  jaspGraphsNg::vl_scale(domain = as.list(lvls), range = as.list(as.character(pal[seq_len(length(lvls))])))
}

.sm_extract_weight_curve_df <- function(fit, rescale_x = TRUE) {
  if (!inherits(fit, "rma.uni.selmodel")) {
    return(list(
      mode = "line",
      df = data.frame(x = c(0, 1), y = c(1, 1), lo = c(1, 1), hi = c(1, 1), seq_i = 1:2, stringsAsFactors = FALSE),
      x_title = "P-value", has_prec = FALSE
    ))
  }
  if (identical(fit$type, "stepfun")) {
    steps <- as.numeric(fit$steps)
    p_lo <- utils::head(c(0, steps), -1L)
    p_hi <- steps
    omega <- as.numeric(fit$delta)
    l_ci  <- ifelse(fit$delta.fix, omega, pmax(0, as.numeric(fit$ci.lb.delta)))
    u_ci  <- ifelse(fit$delta.fix, omega, pmax(0, as.numeric(fit$ci.ub.delta)))
    if (isTRUE(rescale_x)) {
      thresholds <- sort(unique(c(0, steps, 1)))
      breaks <- seq(0, 1, length.out = length(thresholds))
      x_lo <- stats::approx(thresholds, breaks, xout = p_lo)$y
      x_hi <- stats::approx(thresholds, breaks, xout = p_hi)$y
      x_title <- if (identical(fit$alternative, "two.sided")) "P-value (two-sided, rescaled)" else "P-value (one-sided, rescaled)"
    } else {
      x_lo <- p_lo; x_hi <- p_hi
      x_title <- if (identical(fit$alternative, "two.sided")) "P-value (two-sided)" else "P-value (one-sided)"
    }
    xs <- as.vector(rbind(x_lo, x_hi))
    ys <- as.vector(rbind(omega, omega))
    return(list(
      mode    = "stepfun",
      step_df = data.frame(x = xs, y = ys, seq_i = seq_along(xs)),
      rect_df = data.frame(x1 = x_lo, x2 = x_hi, lo = l_ci, hi = u_ci),
      x_title = x_title,
      has_prec = FALSE
    ))
  }

  if (fit$type %in% c("trunc", "truncest")) {
    cutoff <- if (identical(fit$type, "trunc")) as.numeric(fit$steps[1L]) else as.numeric(fit$delta[2L])
    rng <- range(c(as.numeric(fit$yi), cutoff), na.rm = TRUE)
    pad <- max(diff(rng) * 0.1, 0.1)
    x_grid <- if (identical(fit$type, "trunc")) {
      c(rng[1L] - pad, cutoff, cutoff, rng[2L] + pad)
    } else {
      sort(unique(c(seq(rng[1L] - pad, rng[2L] + pad, length.out = 201L), cutoff)))
    }
    sel_fn <- function(d) {
      sel <- if (identical(fit$alternative, "greater")) x_grid <= (if (identical(fit$type, "trunc")) cutoff else d[2L])
             else x_grid >= (if (identical(fit$type, "trunc")) cutoff else d[2L])
      ifelse(sel, d[1L], 1)
    }
    y_val <- sel_fn(fit$delta)
    lb <- pmin(sel_fn(ifelse(fit$delta.fix, fit$delta, fit$ci.lb.delta)),
               sel_fn(ifelse(fit$delta.fix, fit$delta, fit$ci.ub.delta)))
    ub <- pmax(sel_fn(ifelse(fit$delta.fix, fit$delta, fit$ci.lb.delta)),
               sel_fn(ifelse(fit$delta.fix, fit$delta, fit$ci.ub.delta)))
    return(list(
      mode = "line",
      df = data.frame(x = x_grid, y = y_val, lo = pmax(0, lb), hi = pmax(0, ub), seq_i = seq_along(x_grid)),
      x_title = "Effect Size", has_prec = FALSE
    ))
  }

  cutoffs <- fit$steps[is.finite(fit$steps) & fit$steps > 0 & fit$steps < 1]
  x_raw <- sort(unique(c(seq(0.001, 0.999, length.out = 201L), cutoffs)))
  prec_vals <- if (isTRUE(fit$precspec)) unique(c(fit$precis["min"], fit$precis["max"])) else 1
  has_prec <- isTRUE(fit$precspec) && length(prec_vals) > 1L

  frames <- lapply(prec_vals, function(pr) {
    wf <- function(d) fit$wi.fun(x_raw, d, yi = 0, vi = 1, preci = pr,
                                 alternative = fit$alternative, steps = fit$steps)
    yv <- as.numeric(wf(fit$delta))
    if (sum(!fit$delta.fix) == 1L) {
      b1 <- as.numeric(wf(ifelse(fit$delta.fix, fit$delta, fit$ci.lb.delta)))
      b2 <- as.numeric(wf(ifelse(fit$delta.fix, fit$delta, fit$ci.ub.delta)))
      lo <- pmax(0, pmin(b1, b2)); hi <- pmax(0, pmax(b1, b2))
    } else {
      lo <- yv; hi <- yv
    }
    x_plot <- x_raw
    if (isTRUE(rescale_x) && length(cutoffs) > 0L) {
      thresholds <- sort(unique(c(0, cutoffs, 1)))
      breaks <- seq(0, 1, length.out = length(thresholds))
      x_plot <- stats::approx(thresholds, breaks, xout = x_raw)$y
    }
    data.frame(
      x = x_plot, y = yv, lo = lo, hi = hi,
      series = sprintf("Precision index: %.3f", pr),
      seq_i = seq_along(x_plot),
      stringsAsFactors = FALSE
    )
  })
  list(
    mode = "line",
    df = do.call(rbind, frames),
    x_title = if (identical(fit$alternative, "two.sided")) "P-value (two-sided)" else "P-value (one-sided)",
    has_prec = has_prec
  )
}

.sm_weight_plot_vl6 <- function(cand_res, rescale_x = TRUE, title = "Weight Function") {
  wfd <- if (isTRUE(rescale_x)) cand_res$wf_data_res else cand_res$wf_data_raw
  if (is.null(wfd)) {
    fit_use <- if (!is.null(cand_res$fit_rds)) unserialize(cand_res$fit_rds) else cand_res$fit
    wfd <- .sm_extract_weight_curve_df(fit_use, rescale_x = rescale_x)
  }

  x_title <- wfd$x_title
  if (identical(wfd$mode, "stepfun")) {
    x_scale <- jaspGraphsNg::vl_scale(domain = list(0, 1))
    y_scale <- jaspGraphsNg::vl_scale(zero = TRUE)
    x_enc <- jaspGraphsNg::vl_q("x", title = x_title, scale = x_scale)
    y_enc <- jaspGraphsNg::vl_q("y", title = "Relative Selection Likelihood", scale = y_scale)
    rect_df <- wfd$rect_df
    rect_df <- rect_df[is.finite(rect_df$lo) & is.finite(rect_df$hi) & rect_df$hi > rect_df$lo, , drop = FALSE]
    layers <- list()
    if (nrow(rect_df) > 0L) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(rect_df) |>
        jaspGraphsNg::vl_mark_rect(opacity = 0.2, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x  = jaspGraphsNg::vl_q("x1", title = x_title, scale = x_scale),
          x2 = jaspGraphsNg::vl_field("x2"),
          y  = jaspGraphsNg::vl_q("lo", title = "Relative Selection Likelihood", scale = y_scale),
          y2 = jaspGraphsNg::vl_field("hi")
        )
    }
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(wfd$step_df) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.2, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, order = jaspGraphsNg::vl_q("seq_i"))
    return(jaspGraphsNg::vl_layer(layers) |> jaspGraphsNg::vl_properties(width = 480L, height = 320L, title = title))
  }

  df <- wfd$df
  x_enc <- jaspGraphsNg::vl_q("x", title = x_title, scale = jaspGraphsNg::vl_scale(zero = FALSE))
  y_enc <- jaspGraphsNg::vl_q("y", title = "Relative Selection Likelihood", scale = jaspGraphsNg::vl_scale(zero = TRUE))

  if (isTRUE(wfd$has_prec)) {
    lvls <- unique(df$series)
    col_enc <- jaspGraphsNg::vl_n(
      "series",
      title  = "Precision",
      scale  = .sm_color_scale(lvls, "colorblind"),
      legend = jaspGraphsNg::vl_legend(title = "Precision", orient = "bottom")
    )
    layers <- list()
    df_ci <- df[is.finite(df$lo) & is.finite(df$hi) & df$hi > df$lo, , drop = FALSE]
    if (nrow(df_ci) > 0L) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_ci) |>
        jaspGraphsNg::vl_mark_area(opacity = 0.16, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = x_enc,
          y = jaspGraphsNg::vl_q("lo", title = "Relative Selection Likelihood", scale = jaspGraphsNg::vl_scale(zero = TRUE)),
          y2 = jaspGraphsNg::vl_field("hi"),
          color = col_enc
        )
    }
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, color = col_enc, order = jaspGraphsNg::vl_q("seq_i"))

    return(jaspGraphsNg::vl_layer(layers) |>
             jaspGraphsNg::vl_resolve_scale(color = "shared") |>
             jaspGraphsNg::vl_resolve_legend(color = "shared") |>
             jaspGraphsNg::vl_properties(width = 480L, height = 340L, title = title))
  }

  layers <- list()
  df_ci <- df[is.finite(df$lo) & is.finite(df$hi) & df$hi > df$lo, , drop = FALSE]
  if (nrow(df_ci) > 0L) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df_ci) |>
      jaspGraphsNg::vl_mark_area(opacity = 0.18, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = x_enc,
        y = jaspGraphsNg::vl_q("lo", title = "Relative Selection Likelihood", scale = jaspGraphsNg::vl_scale(zero = TRUE)),
        y2 = jaspGraphsNg::vl_field("hi")
      )
  }
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.2, clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, order = jaspGraphsNg::vl_q("seq_i"))

  jaspGraphsNg::vl_layer(layers) |> jaspGraphsNg::vl_properties(width = 480L, height = 320L, title = title)
}

# ── 4. Single-Candidate Reporting Helper ──────────────────────────────────────

.sm_emit_candidate_report <- function(target, data, opts, cand_scopes, ref_scopes,
                                      spec, all_rids, id_prefix = "") {
  has_sg   <- ma_nonempty_str(opts$subgroup)
  ci_level <- ma_ci_level(opts$confidence_intervals_level %||% 0.95)
  t_name   <- as.character(opts$transform_effect_size %||% "none")[1L]
  transformed <- !identical(t_name, "none")

  show_names <- names(cand_scopes)
  if (has_sg && !isTRUE(opts$include_full_dataset_in_subgroup_analysis) && length(show_names) > 1L) {
    show_names <- show_names[show_names != "__fullDataset"]
  }
  show_cands <- cand_scopes[show_names]
  if (length(show_cands) == 0L) return(invisible(NULL))

  mk_id <- function(base) if (nzchar(id_prefix)) paste0(id_prefix, "_", base) else base

  # If single scope failed, emit callout
  if (length(show_cands) == 1L && !is.null(show_cands[[1L]]$error)) {
    target$callout(id = mk_id("error"), title = "Model Estimation Failed",
                   content = show_cands[[1L]]$error, level = "error")
    return(invisible(NULL))
  }

  has_es_mr <- length(opts$effect_size_model_terms %||% list()) > 0L

  # Build scope_res objects compatible with ma_emit_classical_report + selection-specific rows
  scope_fits <- list()
  extra_test_rows <- list()
  extra_test_fns <- character(0)

  if (ma_nonempty_str(opts$p_value) && any(vapply(show_cands, function(c) inherits(c$fit, "rma.uni.selmodel"), logical(1L)))) {
    extra_test_fns <- c(extra_test_fns, "Selection p-values were supplied rather than calculated from effect sizes and standard errors.")
  }

  tau_cis <- list()
  need_tau_ci <- isTRUE(opts$confidence_intervals) && (isTRUE(opts$heterogeneity_tau) || isTRUE(opts$heterogeneity_tau2))

  for (sn in show_names) {
    cr <- cand_scopes[[sn]]
    rr <- ref_scopes[[sn]]
    fit <- cr$fit

    if (!is.null(cr$error) || is.null(fit)) {
      scope_fits[[sn]] <- list(error = cr$error %||% "Fit failed.", subgroup = cr$subgroup,
                               n_omitted = rr$n_omitted %||% 0L, fit = NULL, fit_clustered = NULL,
                               is_mv = FALSE, is_uwls = FALSE, has_scale_reg = FALSE,
                               method_code = rr$method_code %||% "ML", test_type = "z")
      next
    }

    if (need_tau_ci && inherits(fit, "rma.uni.selmodel") && .sm_has_est_het(fit)) {
      tau_cis[[sn]] <- sm_tau_ci_step(cr, ci_level)
    }

    scope_fits[[sn]] <- list(
      error         = NULL,
      subgroup      = cr$subgroup,
      fit           = fit,
      fit_clustered = NULL,
      perm          = NULL,
      df_fit        = rr$df_fit,
      row_ids       = rr$row_ids,
      n_omitted     = rr$n_omitted,
      amap          = rr$amap,
      factor_safe   = rr$factor_safe,
      is_mv         = FALSE,
      is_uwls       = FALSE,
      has_scale_reg = FALSE,
      method_code   = rr$method_code,
      test_type     = "z",
      vcov_msgs     = character(0),
      bias_term     = NULL
    )

    if (.sm_has_pub_bias_test(fit, spec)) {
      lr_str <- if (ma_is_finite_scalar(fit$LRTdf) && fit$LRTdf > 0) {
        sprintf("LR(%d) = %.2f", as.integer(round(fit$LRTdf)), fit$LRT)
      } else {
        sprintf("LR = %.2f", fit$LRT)
      }
      extra_test_rows[[length(extra_test_rows) + 1L]] <- data.frame(
        test     = "Publication bias",
        subgroup = cr$subgroup,
        stat     = lr_str,
        pval     = as.numeric(fit$LRTp),
        stringsAsFactors = FALSE
      )
    } else if (inherits(fit, "rma.uni.selmodel")) {
      extra_test_fns <- c(extra_test_fns, "The publication-bias test is not applicable with fixed selection parameters.")
    }

    if (inherits(fit, "rma.uni.selmodel") && .sm_has_est_het(fit) && ma_is_finite_scalar(fit$LRT.tau2)) {
      extra_test_rows[[length(extra_test_rows) + 1L]] <- data.frame(
        test     = if (has_es_mr) "Residual heterogeneity (LRT)" else "Heterogeneity (LRT)",
        subgroup = cr$subgroup,
        stat     = sprintf("LR(1) = %.2f", as.numeric(fit$LRT.tau2)),
        pval     = as.numeric(fit$LRTp.tau2),
        stringsAsFactors = FALSE
      )
    }

    if (length(cr$warnings) > 0L) {
      extra_test_fns <- c(extra_test_fns, if (has_sg) paste0(cr$subgroup, ": ", cr$warnings) else cr$warnings)
    }
    if (inherits(fit, "rma.uni.selmodel") && ma_nonempty_str(opts$no_selection)) {
      extra_test_fns <- c(extra_test_fns, sprintf(
        "Selection applies to %d estimate(s); %d estimate(s) at level '%s' are unaffected.",
        as.integer(fit$k1 %||% 0L), as.integer(fit$k0 %||% 0L), opts$no_selection_level
      ))
    }
  }

  # 1) Meta-Analytic Tests Table
  test_rows <- list()
  for (sn in show_names) {
    sc <- scope_fits[[sn]]
    if (!is.null(sc$error) || is.null(sc$fit)) {
      extra_test_fns <- c(extra_test_fns, sprintf("Subgroup '%s' failed: %s", sc$subgroup, sc$error))
      next
    }
    f <- sc$fit
    if (sc$n_omitted > 0L) {
      extra_test_fns <- c(extra_test_fns, sprintf("%s: %d observation(s) removed due to missing values.", sc$subgroup, sc$n_omitted))
    }
    if (!inherits(f, "rma.uni.selmodel") && ma_is_finite_scalar(f$QE)) {
      test_rows[[length(test_rows) + 1L]] <- data.frame(
        test = if (has_es_mr) "Residual heterogeneity" else "Heterogeneity",
        subgroup = sc$subgroup,
        stat = sprintf("Q\u2091(%d) = %.2f", as.integer(f$k - f$p), f$QE),
        pval = as.numeric(f$QEp), stringsAsFactors = FALSE
      )
    }
    pe <- .ma_extract_pooled_effect(sc, ci_level = ci_level, transform_name = "none")
    if (!is.null(pe) && ma_is_finite_scalar(pe$stat)) {
      test_rows[[length(test_rows) + 1L]] <- data.frame(
        test = "Pooled effect", subgroup = sc$subgroup,
        stat = sprintf("z = %.2f", pe$stat), pval = pe$pval, stringsAsFactors = FALSE
      )
    }
    if (has_es_mr && ma_is_finite_scalar(f$QM)) {
      test_rows[[length(test_rows) + 1L]] <- data.frame(
        test = "Moderation", subgroup = sc$subgroup,
        stat = sprintf("Q\u2098(%s) = %.2f", ma_format_df(f$QMdf[1L]), f$QM),
        pval = as.numeric(f$QMp), stringsAsFactors = FALSE
      )
    }
  }
  test_rows <- c(test_rows, extra_test_rows)
  test_df <- ma_safe_rbind(test_rows)
  t_cols <- list(jaspNg::jasp_col("test", "", "string"))
  if (has_sg) t_cols[[length(t_cols) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
  t_cols <- c(t_cols, list(
    jaspNg::jasp_col("stat", "Test", "string"),
    jaspNg::jasp_col("pval", "p", "pvalue")
  ))
  target$table(
    id        = mk_id("tests_table"),
    title     = "Meta-Analytic Tests",
    columns   = t_cols,
    rows      = ma_df_to_rows(test_df, vapply(t_cols, `[[`, character(1L), "key")),
    footnotes = unique(extra_test_fns)
  )

  # 2) Meta-Analytic Estimates Table (Pooled Effect + tau / tau2 with profile CI)
  est_rows <- list()
  est_fns <- character(0)
  for (sn in show_names) {
    sc <- scope_fits[[sn]]
    if (!is.null(sc$error) || is.null(sc$fit)) next
    f <- sc$fit
    pe <- .ma_extract_pooled_effect(sc, ci_level = ci_level, transform_name = t_name)
    if (!is.null(pe)) {
      est_rows[[length(est_rows) + 1L]] <- data.frame(
        par = "Pooled effect", subgroup = sc$subgroup,
        est = pe$est, se = pe$se, l_ci = pe$l_ci, u_ci = pe$u_ci,
        l_pi = pe$l_pi, u_pi = pe$u_pi, stringsAsFactors = FALSE
      )
    }
    if (.sm_has_est_het(f)) {
      t2 <- as.numeric(f$tau2)
      se_t2 <- as.numeric(f$se.tau2 %||% NA_real_)
      se_t <- if (is.finite(t2) && t2 > 0 && is.finite(se_t2)) se_t2 / (2 * sqrt(t2)) else NA_real_
      tci <- tau_cis[[sn]]
      t2_lb <- if (!is.null(tci) && is.finite(tci$lb)) tci$lb else NA_real_
      t2_ub <- if (!is.null(tci) && is.finite(tci$ub)) tci$ub else NA_real_
      if (!is.null(tci) && !is.null(tci$error)) {
        est_fns <- c(est_fns, sprintf("Heterogeneity confidence interval unavailable: %s", tci$error))
      }
      if (!inherits(f, "rma.uni.selmodel") && isTRUE(opts$confidence_intervals)) {
        ci_r <- tryCatch(as.data.frame(stats::confint(f, level = 100 * ci_level)$random), error = function(e) NULL)
        if (!is.null(ci_r) && nrow(ci_r) >= 1L) {
          t2_lb <- as.numeric(ci_r[1L, "ci.lb"]); t2_ub <- as.numeric(ci_r[1L, "ci.ub"])
        }
      }
      if (isTRUE(opts$heterogeneity_tau)) {
        est_rows[[length(est_rows) + 1L]] <- data.frame(
          par = "\u03c4", subgroup = sc$subgroup, est = sqrt(max(0, t2)), se = se_t,
          l_ci = if (is.finite(t2_lb)) sqrt(max(0, t2_lb)) else NA_real_,
          u_ci = if (is.finite(t2_ub)) sqrt(max(0, t2_ub)) else NA_real_,
          l_pi = NA_real_, u_pi = NA_real_, stringsAsFactors = FALSE
        )
      }
      if (isTRUE(opts$heterogeneity_tau2)) {
        est_rows[[length(est_rows) + 1L]] <- data.frame(
          par = "\u03c4\u00b2", subgroup = sc$subgroup, est = t2, se = se_t2,
          l_ci = t2_lb, u_ci = t2_ub, l_pi = NA_real_, u_pi = NA_real_, stringsAsFactors = FALSE
        )
      }
    }
  }
  est_df <- ma_safe_rbind(est_rows)
  e_cols <- list(jaspNg::jasp_col("par", "", "string"))
  if (has_sg) e_cols[[length(e_cols) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
  e_cols[[length(e_cols) + 1L]] <- jaspNg::jasp_col("est", "Estimate", "number")
  e_cols <- ma_add_stat_columns(
    e_cols,
    include_se  = isTRUE(opts$standard_errors),
    include_ci  = isTRUE(opts$confidence_intervals),
    include_pi  = isTRUE(opts$prediction_intervals),
    ci_level    = ci_level,
    transformed = transformed
  )
  if (transformed) est_fns <- c(est_fns, sprintf("Effect size estimates transformed via %s.", ma_transform_label(t_name)))
  target$table(
    id        = mk_id("pooled_estimates_table"),
    title     = "Meta-Analytic Estimates",
    columns   = e_cols,
    rows      = ma_df_to_rows(est_df, vapply(e_cols, `[[`, character(1L), "key")),
    footnotes = unique(est_fns)
  )

  # 3) Fit Measures
  if (isTRUE(opts$fit_measures)) {
    fm_rows <- lapply(show_names, function(sn) {
      sc <- scope_fits[[sn]]
      if (is.null(sc$fit)) return(NULL)
      st <- .sm_fit_stats(sc$fit)
      data.frame(
        subgroup = sc$subgroup, observations = as.integer(st[["k"]]),
        parameters = as.integer(st[["parameters"]]),
        ll = st[["logLik"]], dev = st[["dev"]],
        AIC = st[["AIC"]], BIC = st[["BIC"]], AICc = st[["AICc"]],
        stringsAsFactors = FALSE
      )
    })
    fm_df <- ma_safe_rbind(fm_rows)
    fm_cols <- list()
    if (has_sg) fm_cols[[length(fm_cols) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
    fm_cols <- c(fm_cols, list(
      jaspNg::jasp_col("observations", "Observations", "int"),
      jaspNg::jasp_col("parameters",   "Parameters",   "int"),
      jaspNg::jasp_col("ll",           "Log Lik.",     "number"),
      jaspNg::jasp_col("dev",          "Deviance",     "number"),
      jaspNg::jasp_col("AIC",          "AIC",          "number"),
      jaspNg::jasp_col("BIC",          "BIC",          "number"),
      jaspNg::jasp_col("AICc",         "AICc",         "number")
    ))
    target$table(id = mk_id("fit_measures_table"), title = "Fit Measures",
                 columns = fm_cols, rows = ma_df_to_rows(fm_df, vapply(fm_cols, `[[`, character(1L), "key")))
  }

  # 4) Meta-Regression Tables (Terms, Coefficients, Correlation Matrix) + EMMs
  if (has_es_mr) {
    if (isTRUE(opts$metaregression_term_tests)) {
      t_mr <- list()
      for (sn in show_names) {
        sc <- scope_fits[[sn]]
        if (is.null(sc$fit) || is.null(sc$fit$formula.mods)) next
        f_form <- sc$fit$formula.mods
        tlbls <- attr(stats::terms(f_form, data = sc$df_fit), "term.labels")
        t_assign <- attr(stats::model.matrix(f_form, data = sc$df_fit), "assign")
        if (!is.null(sc$fit$coef.na) && length(sc$fit$coef.na) == length(t_assign)) t_assign <- t_assign[!sc$fit$coef.na]
        for (ti in seq_along(tlbls)) {
          idx <- which(t_assign == ti)
          if (length(idx) == 0L) next
          av <- tryCatch(stats::anova(sc$fit, btt = idx), error = function(e) NULL)
          if (is.null(av)) next
          t_mr[[length(t_mr) + 1L]] <- data.frame(
            term = ma_format_coef_names(tlbls[ti], sc$amap, data, sc$factor_safe),
            subgroup = sc$subgroup, stat = as.numeric(av$QM),
            df1 = as.integer(av$QMdf[1L]), pval = as.numeric(av$QMp), stringsAsFactors = FALSE
          )
        }
      }
      t_mr_df <- ma_safe_rbind(t_mr)
      if (nrow(t_mr_df) > 0L) {
        tc <- list(jaspNg::jasp_col("term", "", "string"))
        if (has_sg) tc[[length(tc) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
        tc <- c(tc, list(jaspNg::jasp_col("stat", "Q\u2098", "number"),
                         jaspNg::jasp_col("df1", "df", "int"),
                         jaspNg::jasp_col("pval", "p", "pvalue")))
        target$table(id = mk_id("es_terms_table"), title = "Effect Size Meta-Regression Terms Tests",
                     columns = tc, rows = ma_df_to_rows(t_mr_df, vapply(tc, `[[`, character(1L), "key")))
      }
    }

    if (isTRUE(opts$metaregression_coefficient_estimates)) {
      c_mr <- list()
      for (sn in show_names) {
        sc <- scope_fits[[sn]]
        if (is.null(sc$fit)) next
        f <- sc$fit
        rn <- rownames(f$beta)
        c_mr[[length(c_mr) + 1L]] <- data.frame(
          name = ma_format_coef_names(rn, sc$amap, data, sc$factor_safe),
          subgroup = sc$subgroup,
          est = as.numeric(f$beta[, 1L]), se = as.numeric(f$se),
          l_ci = as.numeric(f$ci.lb), u_ci = as.numeric(f$ci.ub),
          stat = as.numeric(f$zval), pval = as.numeric(f$pval),
          stringsAsFactors = FALSE
        )
      }
      c_mr_df <- ma_safe_rbind(c_mr)
      if (nrow(c_mr_df) > 0L) {
        cc <- list(jaspNg::jasp_col("name", "", "string"))
        if (has_sg) cc[[length(cc) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
        cc[[length(cc) + 1L]] <- jaspNg::jasp_col("est", "Estimate", "number")
        cc <- ma_add_stat_columns(cc, include_se = isTRUE(opts$standard_errors),
                                  include_ci = isTRUE(opts$confidence_intervals),
                                  include_pi = FALSE, ci_level = ci_level, transformed = FALSE)
        cc <- c(cc, list(jaspNg::jasp_col("stat", "z", "number"), jaspNg::jasp_col("pval", "p", "pvalue")))
        target$table(id = mk_id("es_coef_table"), title = "Effect Size Meta-Regression Coefficients",
                     columns = cc, rows = ma_df_to_rows(c_mr_df, vapply(cc, `[[`, character(1L), "key")))
      }
    }

    if (isTRUE(opts$estimated_marginal_means_effect_size) || isTRUE(opts$contrasts_effect_size)) {
      sel_raw <- opts$estimated_marginal_means_effect_size_selected_variables %||% list()
      sel_vars <- unique(vapply(sel_raw, function(t) {
        comps <- if (is.list(t) && !is.null(t$components)) as.character(unlist(t$components)) else as.character(unlist(t))
        if (length(comps) == 1L) comps[1L] else ""
      }, character(1L)))
      sel_vars <- sel_vars[nzchar(sel_vars)]
      if (isTRUE(opts$estimated_marginal_means_effect_size_add_adjusted_estimate)) sel_vars <- c("", sel_vars)
      test_val <- if (isTRUE(opts$estimated_marginal_means_effect_size_test_against)) opts$estimated_marginal_means_effect_size_test_against_value else 0.0
      p_adj <- ma_p_adjust_method(opts$contrasts_effect_size_p_value_adjustment)

      for (v_orig in sel_vars) {
        emm_all <- list(); con_all <- list()
        for (sn in show_names) {
          sc <- scope_fits[[sn]]
          if (!is.null(sc$error) || is.null(sc$fit)) next
          er <- ma_compute_emm_for_var_step(sc, v_orig, opts$estimated_marginal_means_effect_size_sd_factor_covariates,
                                            ci_level, test_val, t_name, p_adj)
          if (!is.null(er$error)) next
          if (nrow(er$emm) > 0L) { er$emm$subgroup <- sc$subgroup; emm_all[[length(emm_all) + 1L]] <- er$emm }
          if (nrow(er$contrasts) > 0L) { er$contrasts$subgroup <- sc$subgroup; con_all[[length(con_all) + 1L]] <- er$contrasts }
        }
        v_disp <- if (nzchar(v_orig)) ma_display_name(data, v_orig) else "Adjusted Estimate"
        v_slug <- mk_id(if (nzchar(v_orig)) ma_slug_id(v_disp, prefix = "emm") else "emm_adjusted")
        if (isTRUE(opts$estimated_marginal_means_effect_size) && length(emm_all) > 0L) {
          edf <- ma_safe_rbind(emm_all)
          ec <- list(jaspNg::jasp_col("level", "Level", "string"))
          if (has_sg) ec[[length(ec) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
          ec[[length(ec) + 1L]] <- jaspNg::jasp_col("est", "Estimate", "number")
          ec <- ma_add_stat_columns(ec, include_se = isTRUE(opts$standard_errors),
                                    include_ci = isTRUE(opts$confidence_intervals),
                                    include_pi = isTRUE(opts$prediction_intervals), ci_level = ci_level, transformed = transformed)
          target$table(id = v_slug, title = sprintf("Estimated Marginal Means: %s", v_disp),
                       columns = ec, rows = ma_df_to_rows(edf, vapply(ec, `[[`, character(1L), "key")))
        }
        if (isTRUE(opts$contrasts_effect_size) && nzchar(v_orig) && length(con_all) > 0L) {
          cdf <- ma_safe_rbind(con_all)
          cc <- list(jaspNg::jasp_col("contrast", "Contrast", "string"))
          if (has_sg) cc[[length(cc) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
          cc[[length(cc) + 1L]] <- jaspNg::jasp_col("est", "Estimate", "number")
          cc <- ma_add_stat_columns(cc, include_se = isTRUE(opts$standard_errors),
                                    include_ci = isTRUE(opts$confidence_intervals),
                                    include_pi = FALSE, ci_level = ci_level, transformed = FALSE)
          cc <- c(cc, list(jaspNg::jasp_col("stat", "z", "number"), jaspNg::jasp_col("pval", "p", "pvalue")))
          target$table(id = paste0("con_", v_slug), title = sprintf("Contrasts: %s", v_disp),
                       columns = cc, rows = ma_df_to_rows(cdf, vapply(cc, `[[`, character(1L), "key")))
        }
      }
    }
  }

  # 5) Weight Function Coefficient Estimates Table
  if (isTRUE(opts$weight_function_coefficient_estimates)) {
    if (identical(spec$type, "none")) {
      target$text(id = mk_id("wf_none"), title = "Weight Function Estimates",
                  content = "The unadjusted model has no selection parameters.")
    } else {
      is_step <- identical(spec$type, "stepfun")
      wf_rows <- list()
      wf_fns  <- character(0)
      any_fix <- FALSE
      for (sn in show_names) {
        f <- cand_scopes[[sn]]$fit
        if (!inherits(f, "rma.uni.selmodel")) next
        lbls <- if (is_step) .sm_interval_labels(f$steps) else paste0("\u03b4", seq_along(f$delta))
        if (any(f$delta.fix)) any_fix <- TRUE
        wf_rows[[length(wf_rows) + 1L]] <- data.frame(
          par      = lbls,
          subgroup = cand_scopes[[sn]]$subgroup,
          est      = as.numeric(f$delta),
          se       = ifelse(f$delta.fix, NA_real_, as.numeric(f$se.delta)),
          l_ci     = ifelse(f$delta.fix, NA_real_, as.numeric(f$ci.lb.delta)),
          u_ci     = ifelse(f$delta.fix, NA_real_, as.numeric(f$ci.ub.delta)),
          stringsAsFactors = FALSE
        )
        dir_msg <- if (identical(f$alternative, "two.sided")) {
          "Selection uses two-sided p-values."
        } else {
          sprintf("Expected effect direction: %s.", if (identical(f$alternative, "greater")) "positive" else "negative")
        }
        wf_fns <- c(wf_fns, if (has_sg) paste0(cand_scopes[[sn]]$subgroup, ": ", dir_msg) else dir_msg)
      }
      if (any_fix) wf_fns <- c(wf_fns, "Fixed selection parameters have no standard errors or confidence intervals.")
      wf_df <- ma_safe_rbind(wf_rows)
      w_cols <- list(jaspNg::jasp_col("par", if (is_step) "p-Values Interval" else "", "string"))
      if (has_sg) w_cols[[length(w_cols) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
      w_cols[[length(w_cols) + 1L]] <- jaspNg::jasp_col("est", "Estimate", "number")
      w_cols <- ma_add_stat_columns(w_cols, include_se = isTRUE(opts$standard_errors),
                                    include_ci = isTRUE(opts$confidence_intervals),
                                    include_pi = FALSE, ci_level = ci_level, transformed = FALSE)
      target$table(
        id        = mk_id("weight_function_table"),
        title     = if (is_step) "Weight Function Estimates" else "Selection Parameter Estimates",
        columns   = w_cols,
        rows      = ma_df_to_rows(wf_df, vapply(w_cols, `[[`, character(1L), "key")),
        footnotes = unique(wf_fns)
      )
    }
  }

  # 6) Weight Function Plot (Vega-Lite v6)
  if (isTRUE(opts$weight_function_plot)) {
    for (sn in show_names) {
      cr <- cand_scopes[[sn]]
      if (is.null(cr$fit)) next
      ptitle <- if (has_sg) sprintf("Weight Function (%s)", cr$subgroup) else "Weight Function"
      pid <- mk_id(if (has_sg) ma_slug_id(cr$subgroup, prefix = "wf_plot") else "wf_plot")
      pspec <- .sm_weight_plot_vl6(cr, rescale_x = isTRUE(opts$weight_function_plot_rescale_x_axis), title = ptitle)
      target$plot(id = pid, title = ptitle, spec = pspec)
    }
  }

  # 7) P-Value Frequency Table
  if (isTRUE(opts$weight_function_p_value_frequency_table)) {
    pf_rows <- list()
    for (sn in show_names) {
      pt <- cand_scopes[[sn]]$ptable
      if (is.null(pt) || nrow(pt) == 0L) next
      st_num <- suppressWarnings(as.numeric(sub(".*<= ", "", rownames(pt))))
      ivls <- if (all(is.finite(st_num))) .sm_interval_labels(st_num) else rownames(pt)
      pf_rows[[length(pf_rows) + 1L]] <- data.frame(
        interval = ivls, subgroup = cand_scopes[[sn]]$subgroup, count = as.integer(pt$k),
        stringsAsFactors = FALSE
      )
    }
    pf_df <- ma_safe_rbind(pf_rows)
    if (nrow(pf_df) > 0L) {
      p_cols <- list(jaspNg::jasp_col("interval", "p-Values Interval", "string"))
      if (has_sg) p_cols[[length(p_cols) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
      p_cols[[length(p_cols) + 1L]] <- jaspNg::jasp_col(
        "count",
        if (ma_nonempty_str(opts$no_selection)) "Selected Estimates" else "Estimates",
        "int"
      )
      target$table(
        id        = mk_id("pvalue_freq_table"),
        title     = "P-Value Frequencies",
        columns   = p_cols,
        rows      = ma_df_to_rows(pf_df, vapply(p_cols, `[[`, character(1L), "key")),
        footnotes = if (ma_nonempty_str(opts$no_selection)) c("P-value frequencies include only estimates to which selection applies.") else character(0)
      )
    } else {
      target$text(id = mk_id("pvalue_freq_msg"), title = "P-Value Frequencies",
                  content = "P-value frequencies require valid p-value cutoffs and study p-values.")
    }
  }

  # 8) Forest Plot (reuses ma_plot_forest)
  want_forest <- isTRUE(opts$forest_plot_study_information) || isTRUE(opts$forest_plot_model_information)
  if (want_forest) {
    lbl_col <- if (ma_nonempty_str(opts$study_labels) && opts$study_labels %in% data$columns) opts$study_labels else NULL
    aux_df <- if (!is.null(lbl_col)) data$select(lbl_col)$to_data_frame(include_row_id = TRUE) else NULL
    z_ci <- stats::qnorm(0.5 + ci_level / 2)
    eff_lbl <- if (ma_nonempty_str(opts$forest_plot_auxiliary_effect_label)) opts$forest_plot_auxiliary_effect_label else "Effect Size"
    for (sn in show_names) {
      sc <- scope_fits[[sn]]
      if (is.null(sc$fit)) next
      f <- sc$fit
      parts <- list()
      if (isTRUE(opts$forest_plot_study_information)) {
        yi <- as.numeric(f$yi); se <- sqrt(pmax(0, as.numeric(f$vi)))
        s_lbls <- sprintf("Study %d", seq_along(yi))
        if (!is.null(aux_df)) {
          mi <- match(sc$row_ids, as.integer(aux_df[["__row_id"]]))
          raw_l <- as.character(aux_df[[lbl_col]][mi])
          ok_l <- !is.na(raw_l) & nzchar(trimws(raw_l))
          s_lbls[ok_l] <- raw_l[ok_l]
        }
        parts[[length(parts) + 1L]] <- data.frame(
          label = s_lbls,
          est   = ma_apply_transform(yi, t_name),
          l_ci  = ma_apply_transform(yi - z_ci * se, t_name),
          u_ci  = ma_apply_transform(yi + z_ci * se, t_name),
          l_pi  = NA_real_, u_pi = NA_real_,
          weight = 1 / pmax(1e-12, se^2),
          kind = "study", `_row_id` = sc$row_ids,
          check.names = FALSE, stringsAsFactors = FALSE
        )
      }
      if (isTRUE(opts$forest_plot_model_information) && isTRUE(opts$forest_plot_effect_size_pooled_estimate)) {
        pe <- .ma_extract_pooled_effect(sc, ci_level = ci_level, transform_name = t_name)
        if (!is.null(pe)) {
          parts[[length(parts) + 1L]] <- data.frame(
            label = "Selection-Adjusted Estimate", est = pe$est, l_ci = pe$l_ci, u_ci = pe$u_ci,
            l_pi = if (isTRUE(opts$forest_plot_prediction_intervals)) pe$l_pi else NA_real_,
            u_pi = if (isTRUE(opts$forest_plot_prediction_intervals)) pe$u_pi else NA_real_,
            weight = NA_real_, kind = "estimate", `_row_id` = NA_integer_,
            check.names = FALSE, stringsAsFactors = FALSE
          )
        }
      }
      fp_df <- ma_safe_rbind(parts)
      if (nrow(fp_df) > 0L) {
        p_spec <- ma_plot_forest(
          rows_df = fp_df, effect_label = eff_lbl,
          digits = opts$forest_plot_auxiliary_digits %||% 2L,
          show_weights = isTRUE(opts$forest_plot_study_information_study_weights),
          show_right_text = isTRUE(opts$forest_plot_estimates_and_confidence_intervals),
          palette = opts$color_palette %||% "colorblind"
        )
        target$plot(
          id    = mk_id(if (has_sg) ma_slug_id(sc$subgroup, prefix = "forest") else "forest_plot"),
          title = if (has_sg) sprintf("Forest Plot (%s)", sc$subgroup) else "Forest Plot",
          spec  = p_spec
        )
      }
    }
  }

  # 9) Profile Likelihood Diagnostics (Vega-Lite v6)
  if (isTRUE(opts$diagnostics_plots_profile_likelihood)) {
    for (sn in show_names) {
      cr <- cand_scopes[[sn]]
      pr_res <- sm_profile_step(cr)
      if (!is.null(pr_res$error)) {
        target$callout(id = mk_id(ma_slug_id(cr$subgroup, prefix = "prof_msg")),
                       title = "Profile Likelihood Diagnostics", content = pr_res$error, level = "info")
      } else {
        for (pn in names(pr_res$profiles)) {
          p_it <- pr_res$profiles[[pn]]
          ps <- ma_plot_profile_likelihood(p_it$df, mle_x = p_it$mle_x, x_label = p_it$xlab, title = p_it$title)
          target$plot(
            id    = mk_id(ma_slug_id(paste0("prof_", cr$subgroup, "_", pn), prefix = "p")),
            title = if (has_sg) sprintf("%s (%s)", p_it$title, cr$subgroup) else p_it$title,
            spec  = ps
          )
        }
      }
    }
  }

  # 10) Show Metafor R Code
  if (isTRUE(opts$show_metafor_r_code)) {
    es_d <- ma_display_name(data, opts$effect_size)
    se_d <- ma_display_name(data, opts$effect_size_standard_error)
    base_call <- sprintf("res <- metafor::rma.uni(yi = `%s`, sei = `%s`, method = '%s', data = dataset)",
                         es_d, se_d, ma_method_to_metafor(opts$method, "metaAnalysis"))
    sel_call <- if (identical(spec$type, "none")) {
      "# Unadjusted model (no selmodel call)"
    } else {
      steps_arg <- if (length(spec$steps) > 0L) paste0(", steps = c(", paste(spec$steps, collapse = ", "), ")") else ""
      sprintf("sel <- metafor::selmodel(res, type = '%s'%s)", spec$type, steps_arg)
    }
    target$text(id = mk_id("r_code"), title = "Metafor R Code",
                content = paste0("```r\n", base_call, "\n", sel_call, "\n```"))
  }

  invisible(NULL)
}

# ── 5. Main Analysis Entry Point ──────────────────────────────────────────────

#' Selection Models Publication-Bias Analysis (`SelectionModels`).
#' @export
meta_analysis_selection_models <- jaspNg::jasp_analysis(
  "SelectionModels",
  options    = SelectionModelsOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  if (!ma_nonempty_str(opts$effect_size) || !ma_nonempty_str(opts$effect_size_standard_error)) {
    return(report)
  }
  if (length(opts$effect_size_model_terms) == 0L && !isTRUE(opts$effect_size_model_include_intercept)) {
    return(report)
  }

  specs <- .sm_build_specs(opts)
  if (length(specs) == 0L) {
    report$callout(id = "no_models", title = "No Selection Models Specified",
                   content = "Add at least one weight-function model in the Custom section.", level = "warning")
    return(report)
  }

  pred_cols <- as.character(opts$predictors %||% character(0))
  has_sg <- ma_nonempty_str(opts$subgroup) && opts$subgroup %in% data$columns
  has_ns <- ma_nonempty_str(opts$no_selection) && opts$no_selection %in% data$columns
  has_pv <- ma_nonempty_str(opts$p_value) && opts$p_value %in% data$columns
  ss_cols <- unique(vapply(specs, function(s) if (ma_nonempty_str(s$sample_size)) s$sample_size else "", character(1L)))
  ss_cols <- ss_cols[nzchar(ss_cols)]

  if (length(ss_cols) > 0L && any(!(ss_cols %in% data$columns))) {
    jaspNg::jasp_validation_error("Sample-size variable not found in the data. Assign an available sample-size variable.")
  }

  model_cols <- unique(c(
    opts$effect_size, opts$effect_size_standard_error,
    pred_cols,
    if (has_sg) opts$subgroup,
    if (has_pv) opts$p_value,
    if (has_ns) opts$no_selection,
    ss_cols
  ))
  model_cols <- intersect(model_cols, data$columns)
  model_view <- data$select(model_cols)
  df_meta <- model_view$to_data_frame(include_row_id = TRUE)
  all_rids <- as.integer(df_meta[["__row_id"]])

  if (has_ns) {
    avail_lvls <- jaspNg::jasp_factor_levels(df_meta[[opts$no_selection]])
    if (!(opts$no_selection_level %in% avail_lvls)) {
      jaspNg::jasp_validation_error("The unaffected level is not present in the no-selection variable. Choose an available level.")
    }
  }

  nominal_flags <- vapply(pred_cols, function(p) ma_is_nominal_col(df_meta, p, opts, "predictors"), logical(1L))

  base_opts <- list(
    effect_size                         = opts$effect_size,
    effect_size_standard_error          = opts$effect_size_standard_error,
    method                              = opts$method,
    predictors                          = pred_cols,
    effect_size_model_terms             = opts$effect_size_model_terms,
    effect_size_model_include_intercept = opts$effect_size_model_include_intercept,
    confidence_intervals_level          = opts$confidence_intervals_level,
    p_value                             = if (has_pv) opts$p_value else "",
    no_selection                        = if (has_ns) opts$no_selection else ""
  )
  opt_ctrl <- .sm_build_opt_ctrl(as.list(opts))

  # Scope list: full dataset + each subgroup independently (loop OUTSIDE cached steps!)
  scope_keys <- "__fullDataset"
  sg_levels <- list("__fullDataset" = NULL)
  if (has_sg) {
    lvls <- jaspNg::jasp_factor_levels(df_meta[[opts$subgroup]])
    for (lv in lvls) {
      k <- paste0("subgroup_", lv)
      scope_keys <- c(scope_keys, k)
      sg_levels[[k]] <- lv
    }
  }

  ref_scopes <- list()
  for (sk in scope_keys) {
    ref_scopes[[sk]] <- sm_fit_reference_step(
      view           = model_view,
      base_opts      = base_opts,
      sg_col         = if (identical(sk, "__fullDataset")) "" else opts$subgroup,
      sg_level       = sg_levels[[sk]],
      nominal_flags  = nominal_flags,
      req_extra_cols = ss_cols
    )
  }

  # Fit each candidate independently per scope (loop OUTSIDE cached steps!)
  cand_by_model <- list()
  for (mid in names(specs)) {
    sp <- specs[[mid]]
    cand_by_model[[mid]] <- list()
    for (sk in scope_keys) {
      cand_by_model[[mid]][[sk]] <- sm_fit_candidate_step(
        ref_res       = ref_scopes[[sk]],
        spec          = sp,
        direction_opt = opts$model_expected_direction_of_the_effect,
        pval_orig     = if (has_pv) opts$p_value else "",
        no_sel_orig   = if (has_ns) opts$no_selection else "",
        no_sel_level  = opts$no_selection_level,
        opt_ctrl      = opt_ctrl
      )
    }
  }

  multiple <- identical(opts$publication_bias_adjustment, "custom") && length(specs) > 1L
  vis_scopes <- if (has_sg && !isTRUE(opts$include_full_dataset_in_subgroup_analysis) && length(scope_keys) > 1L) {
    scope_keys[scope_keys != "__fullDataset"]
  } else {
    scope_keys
  }

  # Model comparison table (when multiple custom models)
  if (multiple && isTRUE(opts$model_comparison)) {
    comp_rows <- list()
    comp_fns <- vapply(seq_along(specs), function(i) {
      sprintf("Model %d: %s", i, .sm_spec_label(specs[[i]], data))
    }, character(1L))
    for (sk in vis_scopes) {
      s_rows <- lapply(seq_along(specs), function(i) {
        cr <- cand_by_model[[names(specs)[i]]][[sk]]
        st <- .sm_fit_stats(cr$fit)
        data.frame(
          model      = sprintf("Model %d", i),
          subgroup   = cr$subgroup,
          parameters = as.integer(st[["parameters"]]),
          logLik     = st[["logLik"]],
          dev        = st[["dev"]],
          AIC        = st[["AIC"]],
          AICc       = st[["AICc"]],
          BIC        = st[["BIC"]],
          stringsAsFactors = FALSE
        )
      })
      sdf <- do.call(rbind, s_rows)
      sdf$weightAIC  <- .sm_ic_weights(sdf$AIC)
      sdf$weightAICc <- .sm_ic_weights(sdf$AICc)
      sdf$weightBIC  <- .sm_ic_weights(sdf$BIC)
      comp_rows[[length(comp_rows) + 1L]] <- sdf

      for (i in seq_along(specs)) {
        cr <- cand_by_model[[names(specs)[i]]][[sk]]
        if (!is.null(cr$error)) comp_fns <- c(comp_fns, sprintf("Model %d, %s: %s", i, cr$subgroup, cr$error))
      }
    }
    comp_df <- ma_safe_rbind(comp_rows)
    c_cols <- list(jaspNg::jasp_col("model", "Model", "string"))
    if (has_sg) c_cols[[length(c_cols) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
    c_cols <- c(c_cols, list(
      jaspNg::jasp_col("parameters", "Parameters",  "int"),
      jaspNg::jasp_col("logLik",     "Log Lik.",    "number"),
      jaspNg::jasp_col("dev",        "Deviance",    "number"),
      jaspNg::jasp_col("AIC",        "AIC",         "number"),
      jaspNg::jasp_col("AICc",       "AICc",        "number"),
      jaspNg::jasp_col("BIC",        "BIC",         "number"),
      jaspNg::jasp_col("weightAIC",  "AIC weight",  "number"),
      jaspNg::jasp_col("weightAICc", "AICc weight", "number"),
      jaspNg::jasp_col("weightBIC",  "BIC weight",  "number")
    ))
    report$table(
      id        = "selection_comparison",
      title     = "Model Comparison",
      columns   = c_cols,
      rows      = ma_df_to_rows(comp_df, vapply(c_cols, `[[`, character(1L), "key")),
      footnotes = unique(comp_fns)
    )
  }

  # Determine displayed model indices (respecting showSelectionModels filter)
  show_mode <- as.character(opts$show_selection_models %||% "all")[1L]
  show_idx <- seq_along(specs)
  if (multiple && !identical(show_mode, "all")) {
    if (show_mode %in% c("bestBIC", "bestAIC")) {
      crit <- if (identical(show_mode, "bestBIC")) "BIC" else "AIC"
      first_sk <- vis_scopes[1L]
      vals <- vapply(names(specs), function(mid) .sm_fit_stats(cand_by_model[[mid]][[first_sk]]$fit)[[crit]], numeric(1L))
      elig <- which(is.finite(vals))
      show_idx <- if (length(elig) > 0L) elig[which.min(vals[elig])] else integer(0)
    } else {
      m_i <- match(show_mode, paste0("model", seq_along(specs)))
      show_idx <- if (!is.na(m_i)) m_i else integer(0)
    }
  }

  if (length(show_idx) == 0L) {
    report$callout(id = "no_selected_model", title = "Model Results",
                   content = "No fitted model is available for the requested selection.", level = "warning")
  } else if (!multiple) {
    mid <- names(specs)[1L]
    .sm_emit_candidate_report(report, data, opts, cand_by_model[[mid]], ref_scopes, specs[[mid]], all_rids)
  } else {
    for (i in show_idx) {
      mid <- names(specs)[i]
      sec <- jaspNg::jasp_report()
      .sm_emit_candidate_report(sec, data, opts, cand_by_model[[mid]], ref_scopes, specs[[mid]], all_rids,
                                id_prefix = paste0("m", i))
      if (length(sec$.nodes) > 0L) {
        report$section(id = paste0("model_", i),
                       title = sprintf("Model %d (%s)", i, .sm_spec_label(specs[[mid]], data)),
                       children = sec$.nodes)
      }
    }
  }

  # Exports (all candidates independently of display filter, restoring omitted rows as NA)
  if (isTRUE(opts$export_residuals_raw) || isTRUE(opts$export_predicted_values)) {
    pfx_str <- if (isTRUE(opts$export_column_prefix) && ma_nonempty_str(opts$export_column_prefix_value)) {
      paste0(trimws(opts$export_column_prefix_value), ": ")
    } else {
      ""
    }
    for (sk in vis_scopes) {
      rr <- ref_scopes[[sk]]
      for (i in seq_along(specs)) {
        mid <- names(specs)[i]
        cr <- cand_by_model[[mid]][[sk]]
        if (is.null(cr$fit)) next
        pos <- match(rr$row_ids, all_rids)
        ok <- !is.na(pos)

        if (isTRUE(opts$export_residuals_raw)) {
          rv <- tryCatch(as.numeric(stats::residuals(cr$fit)), error = function(e) NULL)
          if (!is.null(rv) && length(rv) == length(rr$row_ids)) {
            out_v <- rep(NA_real_, length(all_rids))
            out_v[pos[ok]] <- rv[ok]
            report$output_column(
              key         = ma_slug_id(paste0("res_m", i, "_", cr$subgroup), prefix = "sm"),
              name        = sprintf("%sModel %d: %s: Residuals: Raw", pfx_str, i, cr$subgroup),
              values      = out_v,
              target      = data,
              column_type = "scale",
              row_ids     = all_rids
            )
          }
        }
        if (isTRUE(opts$export_predicted_values)) {
          pv <- tryCatch(as.numeric(stats::fitted(cr$fit)), error = function(e) NULL)
          if (!is.null(pv) && length(pv) == length(rr$row_ids)) {
            out_v <- rep(NA_real_, length(all_rids))
            out_v[pos[ok]] <- pv[ok]
            report$output_column(
              key         = ma_slug_id(paste0("pred_m", i, "_", cr$subgroup), prefix = "sm"),
              name        = sprintf("%sModel %d: %s: Predicted Values: Estimate", pfx_str, i, cr$subgroup),
              values      = out_v,
              target      = data,
              column_type = "scale",
              row_ids     = all_rids
            )
          }
        }
      }
    }
  }

  report
}
