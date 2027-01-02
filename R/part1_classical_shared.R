# Shared Classical Meta-Analysis computation engine, cached steps,
# tables, diagnostics, exports, and plot emitters for:
# - ClassicalMetaAnalysis
# - ClassicalMetaAnalysisMultilevelMultivariate
# - ClassicalGeneralizedMetaAnalysis
# - ClassicalMantelHaenszelPeto
# - WaapWls
# - PetPeese
# (Also reusable by Wave 2B Part 2 analyses such as SelectionModels.)

# ── 1. Optimizer Control & Random-Effects Structure Helpers ───────────────────

ma_build_control_list <- function(opts_plain, is_mv = FALSE, is_scale_reg = FALSE, method_code = "REML") {
  out <- list()
  opt_m <- as.character(opts_plain$optimizer_method %||% "nlminb")[1L]

  if (isTRUE(is_scale_reg)) {
    if (!identical(opt_m, "nlminb") || isTRUE(opts_plain$optimizer_maximum_iterations) ||
        isTRUE(opts_plain$optimizer_convergence_relative_tolerance)) {
      out$optimizer <- opt_m
      if (isTRUE(opts_plain$optimizer_maximum_iterations)) out$iter.max <- as.integer(opts_plain$optimizer_maximum_iterations_value)
      if (isTRUE(opts_plain$optimizer_convergence_relative_tolerance)) out$rel.tol <- as.numeric(opts_plain$optimizer_convergence_relative_tolerance_value)
    }
  } else if (isTRUE(is_mv)) {
    if (!identical(opt_m, "nlminb") || isTRUE(opts_plain$optimizer_maximum_evaluations) ||
        isTRUE(opts_plain$optimizer_maximum_iterations) || isTRUE(opts_plain$optimizer_convergence_relative_tolerance) ||
        isTRUE(opts_plain$optimizer_convergence_tolerance) || isTRUE(opts_plain$optimizer_initial_trust_region_radius) ||
        isTRUE(opts_plain$optimizer_final_trust_region_radius)) {
      out$optimizer <- opt_m
      if (opt_m == "nlminb") {
        if (isTRUE(opts_plain$optimizer_maximum_evaluations)) out$eval.max <- as.integer(opts_plain$optimizer_maximum_evaluations_value)
        if (isTRUE(opts_plain$optimizer_maximum_iterations)) out$iter.max <- as.integer(opts_plain$optimizer_maximum_iterations_value)
        if (isTRUE(opts_plain$optimizer_convergence_relative_tolerance)) out$rel.tol <- as.numeric(opts_plain$optimizer_convergence_relative_tolerance_value)
      } else if (opt_m %in% c("Nelder-Mead", "BFGS")) {
        if (isTRUE(opts_plain$optimizer_maximum_iterations)) out$maxit <- as.integer(opts_plain$optimizer_maximum_iterations_value)
        if (isTRUE(opts_plain$optimizer_convergence_relative_tolerance)) out$reltol <- as.numeric(opts_plain$optimizer_convergence_relative_tolerance_value)
      } else if (opt_m %in% c("uobyqa", "newuoa", "bobyqa")) {
        if (isTRUE(opts_plain$optimizer_maximum_evaluations)) out$maxfun <- as.integer(opts_plain$optimizer_maximum_evaluations_value)
        if (isTRUE(opts_plain$optimizer_initial_trust_region_radius)) out$rhobeg <- as.numeric(opts_plain$optimizer_initial_trust_region_radius_value)
        if (isTRUE(opts_plain$optimizer_final_trust_region_radius)) out$rhoend <- as.numeric(opts_plain$optimizer_final_trust_region_radius_value)
      } else if (opt_m %in% c("nloptr", "nlm")) {
        if (isTRUE(opts_plain$optimizer_maximum_iterations)) out$iterlim <- as.integer(opts_plain$optimizer_maximum_iterations_value)
      } else if (opt_m %in% c("hjk", "nmk", "mads")) {
        if (isTRUE(opts_plain$optimizer_convergence_tolerance)) out$tol <- as.numeric(opts_plain$optimizer_convergence_tolerance_value)
        if (isTRUE(opts_plain$optimizer_maximum_evaluations)) out$maxfeval <- as.integer(opts_plain$optimizer_maximum_evaluations_value)
      }
    }
  } else {
    if (method_code %in% c("REML", "ML", "EB")) {
      if (isTRUE(opts_plain$optimizer_initial_tau2)) out$tau2.init <- as.numeric(opts_plain$optimizer_initial_tau2_value)
      if (isTRUE(opts_plain$optimizer_maximum_iterations)) out$iter.max <- as.integer(opts_plain$optimizer_maximum_iterations_value)
      if (isTRUE(opts_plain$optimizer_convergence_tolerance)) out$threshold <- as.numeric(opts_plain$optimizer_convergence_tolerance_value)
      if (isTRUE(opts_plain$optimizer_step_adjustment)) out$stepadj <- as.numeric(opts_plain$optimizer_step_adjustment_value)
    } else if (method_code %in% c("PM", "PMM", "GENQM")) {
      if (isTRUE(opts_plain$optimizer_maximum_iterations)) out$iter.max <- as.integer(opts_plain$optimizer_maximum_iterations_value)
      if (isTRUE(opts_plain$optimizer_convergence_tolerance)) out$tol <- as.numeric(opts_plain$optimizer_convergence_tolerance_value)
      if (isTRUE(opts_plain$optimizer_minimum_tau2)) out$tau2.min <- as.numeric(opts_plain$optimizer_minimum_tau2_value)
      if (isTRUE(opts_plain$optimizer_maximum_tau2)) out$tau2.max <- as.numeric(opts_plain$optimizer_maximum_tau2_value)
    } else if (method_code == "SJ") {
      if (isTRUE(opts_plain$optimizer_initial_tau2)) out$tau2.init <- as.numeric(opts_plain$optimizer_initial_tau2_value)
    }
  }
  out
}

.ma_struct_code <- function(s) {
  switch(
    as.character(s %||% "compoundSymmetry")[1L],
    compoundSymmetry                = "CS",
    heteroscedasticCompoundSymmetry = "HCS",
    unstructured                    = "UN",
    identity                        = "ID",
    diagonal                        = "DIAG",
    ar1                             = "AR",
    heteroskedasticAr1              = "HAR",
    continuousTimeAr                = "CAR",
    exponential                     = "SPEXP",
    gaussian                        = "SPGAU",
    linear                          = "SPLIN",
    rationalQuadratic               = "SPRAT",
    spherical                       = "SPSPH",
    "CS"
  )
}

ma_extract_random_col_names <- function(opts_plain) {
  specs <- opts_plain$random_effects_specification %||% list()
  cols <- character(0)
  for (sp in specs) {
    sp <- as.list(sp)
    cols <- c(
      cols,
      sp$grouping_factor, sp$factor_levels,
      sp$level1, sp$level2, sp$level3, sp$level4, sp$level5,
      sp$time, sp$longitude, sp$latitude, sp$location_identifier,
      as.character(unlist(sp$spatial_coordinates, use.names = FALSE)),
      as.character(unlist(lapply(sp$random_slope_terms %||% list(), function(t) {
        if (is.list(t) && !is.null(t$components)) t$components else t
      }), use.names = FALSE))
    )
  }
  cols <- as.character(unlist(cols, use.names = FALSE))
  unique(cols[!is.na(cols) & nzchar(cols)])
}

ma_extract_vcov_col_names <- function(opts_plain) {
  cols <- c(
    opts_plain$variance_covariance_matrix_correlation_matrix,
    opts_plain$variance_covariance_matrix_construct,
    opts_plain$variance_covariance_matrix_construct_type,
    opts_plain$variance_covariance_matrix_time1, opts_plain$variance_covariance_matrix_time2,
    opts_plain$variance_covariance_matrix_group1, opts_plain$variance_covariance_matrix_group2,
    opts_plain$variance_covariance_matrix_group_size1, opts_plain$variance_covariance_matrix_group_size2,
    opts_plain$variance_covariance_matrix_subcluster, opts_plain$variance_covariance_matrix_cluster
  )
  cols <- as.character(unlist(cols, use.names = FALSE))
  unique(cols[!is.na(cols) & nzchar(cols)])
}

ma_build_random_structure <- function(df_safe, opts_plain, amap, slots = list()) {
  re_list <- opts_plain$random_effects %||% list()
  sp_list <- opts_plain$random_effects_specification %||% list()
  n_comp <- min(length(re_list), length(sp_list))
  if (n_comp == 0L) {
    return(list(data = df_safe, random = NULL, struct = NULL, dist = NULL, R = NULL, nested_levels = list()))
  }

  map_v <- function(v) {
    if (!ma_nonempty_str(v)) return(NULL)
    sc <- amap$to_safe[[v]]
    if (!is.null(sc) && sc %in% names(df_safe)) sc else NULL
  }

  formulas <- list()
  structs <- character(0)
  dists <- list()
  R_mats <- list()
  nested_levels <- list()
  need_constant <- FALSE

  for (i in seq_len(n_comp)) {
    re <- as.list(re_list[[i]])
    sp <- as.list(sp_list[[i]])
    tp <- as.character(re$type %||% "nested")[1L]

    if (identical(tp, "simple")) {
      g <- map_v(sp$grouping_factor)
      if (!is.null(g)) {
        formulas[[length(formulas) + 1L]] <- stats::as.formula(paste0("~ 1 | ", g), env = baseenv())
      }
    } else if (identical(tp, "nested")) {
      lvls <- vapply(c("level1", "level2", "level3", "level4", "level5"),
                     function(k) map_v(sp[[k]]) %||% "", character(1L))
      lvls <- lvls[nzchar(lvls)]
      if (length(lvls) > 0L) {
        if (length(lvls) > 1L) {
          for (j in seq_along(lvls)[-1L]) {
            df_safe[[lvls[j]]] <- paste0(as.character(df_safe[[lvls[j - 1L]]]), "-", as.character(df_safe[[lvls[j]]]))
          }
          nested_levels[[length(nested_levels) + 1L]] <- lvls
        }
        formulas[[length(formulas) + 1L]] <- stats::as.formula(paste0("~ 1 | ", paste(lvls, collapse = "/")), env = baseenv())
      }
    } else if (identical(tp, "randomSlopes")) {
      g <- map_v(sp$grouping_factor)
      raw_terms <- sp$random_slope_terms %||% list()
      slope_vars <- character(0)
      for (t in raw_terms) {
        comps <- if (is.list(t) && !is.null(t$components)) as.character(unlist(t$components)) else as.character(unlist(t))
        mapped <- vapply(comps, function(x) map_v(x) %||% "", character(1L))
        mapped <- mapped[nzchar(mapped)]
        if (length(mapped) > 0L) slope_vars <- c(slope_vars, paste(mapped, collapse = ":"))
      }
      if (length(slope_vars) > 0L && !is.null(g)) {
        formulas[[length(formulas) + 1L]] <- stats::as.formula(paste0("~ ", paste(slope_vars, collapse = " + "), " | ", g), env = baseenv())
        structs <- c(structs, "GEN")
      }
    } else if (tp %in% c("structured", "autoregressive")) {
      inner <- if (identical(tp, "structured")) map_v(sp$factor_levels) else map_v(sp$time)
      outer <- map_v(sp$grouping_factor)
      if (!is.null(inner) && !is.null(outer)) {
        formulas[[length(formulas) + 1L]] <- stats::as.formula(paste0("~ ", inner, " | ", outer), env = baseenv())
        structs <- c(structs, .ma_struct_code(re$structure))
      }
    } else if (identical(tp, "spatial")) {
      dmetric <- as.character(sp$distance_metric %||% "euclidean")[1L]
      outer <- map_v(sp$grouping_factor)
      if (is.null(outer)) {
        outer <- ".ma_const"
        need_constant <- TRUE
      }
      if (!identical(dmetric, "loadFromFile")) {
        inner_vars <- if (identical(dmetric, "greatCircle")) {
          c(map_v(sp$longitude), map_v(sp$latitude))
        } else {
          vapply(as.character(unlist(sp$spatial_coordinates %||% character(0))), function(x) map_v(x) %||% "", character(1L))
        }
        inner_vars <- inner_vars[nzchar(inner_vars)]
        if ((identical(dmetric, "greatCircle") && length(inner_vars) == 2L) ||
            (!identical(dmetric, "greatCircle") && length(inner_vars) > 0L)) {
          formulas[[length(formulas) + 1L]] <- stats::as.formula(paste0("~ ", paste(inner_vars, collapse = " + "), " | ", outer), env = baseenv())
          structs <- c(structs, .ma_struct_code(re$structure))
          dists[[length(dists) + 1L]] <- if (identical(dmetric, "greatCircle")) "gcd" else dmetric
        }
      } else {
        loc <- map_v(sp$location_identifier)
        dmat <- NULL
        dist_ds <- jaspNg::jasp_resolve_dataset(slots, slot = "distanceMatrix", fallback_first = FALSE)
        if (!is.null(dist_ds)) {
          dmat <- ma_read_matrix_slot(
            dist_ds,
            cols         = sp$distance_matrix_columns %||% character(0),
            row_name_col = sp$distance_matrix_row_names,
            named        = TRUE,
            check_square = TRUE
          )
        } else if (ma_nonempty_str(sp$distance_matrix_file) &&
                   tolower(gsub(" ", "", sp$distance_matrix_file)) == "examplemaire2019distancematrix") {
          dmat <- ma_get_example_maire2019_distance_matrix()
        }
        if (!is.null(loc) && !is.null(dmat)) {
          formulas[[length(formulas) + 1L]] <- stats::as.formula(paste0("~ ", loc, " | ", outer), env = baseenv())
          structs <- c(structs, .ma_struct_code(re$structure))
          d_entry <- list(dmat)
          names(d_entry) <- loc
          dists <- c(dists, d_entry)
        }
      }
    } else if (identical(tp, "knownCorrelation")) {
      outer <- map_v(sp$grouping_factor)
      corr_ds <- jaspNg::jasp_resolve_dataset(slots, slot = "correlationMatrix", fallback_first = FALSE)
      cmat <- if (!is.null(corr_ds)) {
        ma_read_matrix_slot(
          corr_ds,
          cols         = sp$correlation_matrix_columns %||% character(0),
          row_name_col = sp$correlation_matrix_row_names,
          named        = TRUE,
          check_square = TRUE
        )
      } else {
        NULL
      }
      if (!is.null(outer) && !is.null(cmat)) {
        formulas[[length(formulas) + 1L]] <- stats::as.formula(paste0("~ 1 | ", outer), env = baseenv())
        r_entry <- list(cmat)
        names(r_entry) <- outer
        R_mats <- c(R_mats, r_entry)
      }
    }
  }

  if (need_constant) df_safe$.ma_const <- 1L
  list(
    data          = df_safe,
    random        = if (length(formulas) > 0L) unname(formulas) else NULL,
    struct        = if (length(structs) > 0L) structs else NULL,
    dist          = if (length(dists) > 0L) dists else NULL,
    R             = if (length(R_mats) > 0L) R_mats else NULL,
    nested_levels = nested_levels
  )
}

# ── 2. Shared Data Prep & Model-Fitting Cached Steps ──────────────────────────

.ma_prepare_predictors_safe <- function(df_safe, pred_origs, amap, nominal_flags) {
  factor_safe <- character(0)
  for (i in seq_along(pred_origs)) {
    orig <- pred_origs[i]
    sc <- amap$to_safe[[orig]]
    if (is.null(sc) || !(sc %in% names(df_safe))) next
    if (isTRUE(nominal_flags[i])) {
      lvls <- jaspNg::jasp_factor_levels(df_safe[[sc]])
      df_safe[[sc]] <- ma_to_factor(df_safe[[sc]], levels = lvls)
      factor_safe <- c(factor_safe, sc)
    } else {
      df_safe[[sc]] <- ma_to_numeric(df_safe[[sc]])
    }
  }
  list(df = df_safe, factor_safe = factor_safe)
}

.ma_terms_to_formula <- function(terms_list, include_intercept, amap, extra_safe_terms = character(0)) {
  rhs <- character(0)
  for (t in (terms_list %||% list())) {
    comps <- if (is.list(t) && !is.null(t$components)) as.character(unlist(t$components)) else as.character(unlist(t))
    comps <- comps[!is.na(comps) & nzchar(comps)]
    if (length(comps) == 0L) next
    mapped <- vapply(comps, function(x) {
      if (!is.null(amap) && x %in% names(amap$to_safe)) amap$to_safe[[x]] else x
    }, character(1L), USE.NAMES = FALSE)
    rhs <- c(rhs, paste(mapped, collapse = ":"))
  }
  rhs <- unique(c(rhs, extra_safe_terms[nzchar(extra_safe_terms)]))
  if (length(rhs) == 0L) return(NULL)
  f_str <- if (isTRUE(include_intercept)) {
    paste("~", paste(rhs, collapse = " + "))
  } else {
    paste("~ 0 +", paste(rhs, collapse = " + "))
  }
  stats::as.formula(f_str, env = baseenv())
}

#' Fit a single scope (full dataset or one subgroup) for Classical / Multilevel / WAAP / PET-PEESE.
ma_fit_single_scope <- function(df_raw, row_ids, keep_orig_mask, opts_plain, analysis_type,
                                subgroup_label, nominal_flags = logical(0),
                                slots = list(), V_override = NULL,
                                extra_bias_col = NULL, extra_bias_vec = NULL) {
  n_raw <- nrow(df_raw)
  es_col <- opts_plain$effect_size
  se_col <- opts_plain$effect_size_standard_error
  cl_col <- opts_plain$clustering %||% ""
  wt_col <- if (isTRUE(opts_plain$fix_parameters_weights)) (opts_plain$fix_parameters_weights_variable %||% "") else ""
  pred_cols <- as.character(opts_plain$predictors %||% character(0))

  is_mv <- identical(analysis_type, "metaAnalysisMultilevelMultivariate") ||
    (analysis_type %in% c("waapWls", "petPeese") && isTRUE(opts_plain$multilevel_multivariate))
  is_uwls <- !is_mv && identical(opts_plain$method, "unrestrictedWeightedLeastSquares")
  has_scale_reg <- identical(analysis_type, "metaAnalysis") && !is_uwls && length(opts_plain$heterogeneity_model_terms %||% list()) > 0L

  amap <- ma_alias_map(names(df_raw), prefix = "v")
  df_safe <- ma_rename_to_safe(df_raw, amap)
  s_es <- amap$to_safe[[es_col]]
  s_se <- amap$to_safe[[se_col]]
  df_safe[[s_es]] <- ma_to_numeric(df_safe[[s_es]])
  df_safe[[s_se]] <- ma_to_numeric(df_safe[[s_se]])
  df_safe$.ma_vi  <- df_safe[[s_se]]^2

  prep <- .ma_prepare_predictors_safe(df_safe, pred_cols, amap, nominal_flags)
  df_safe <- prep$df
  factor_safe <- prep$factor_safe

  if (!is.null(extra_bias_col) && !is.null(extra_bias_vec)) {
    df_safe[[extra_bias_col]] <- as.numeric(extra_bias_vec)
  }

  # Build complete-case filter on modeling columns
  check_cols <- c(s_es, s_se)
  if (length(pred_cols) > 0L) check_cols <- c(check_cols, unname(amap$to_safe[intersect(pred_cols, names(amap$to_safe))]))
  if (ma_nonempty_str(cl_col) && cl_col %in% names(amap$to_safe)) check_cols <- c(check_cols, amap$to_safe[[cl_col]])
  if (ma_nonempty_str(wt_col) && wt_col %in% names(amap$to_safe)) {
    df_safe[[amap$to_safe[[wt_col]]]] <- ma_to_numeric(df_safe[[amap$to_safe[[wt_col]]]])
    check_cols <- c(check_cols, amap$to_safe[[wt_col]])
  }
  if (is_mv) {
    re_cols <- ma_extract_random_col_names(opts_plain)
    check_cols <- c(check_cols, unname(amap$to_safe[intersect(re_cols, names(amap$to_safe))]))
    if (!identical(opts_plain$variance_covariance_matrix_type, "correlationMatrix")) {
      vc_cols <- ma_extract_vcov_col_names(opts_plain)
      check_cols <- c(check_cols, unname(amap$to_safe[intersect(vc_cols, names(amap$to_safe))]))
    } else {
      for (cc in c(opts_plain$variance_covariance_matrix_cluster, opts_plain$variance_covariance_matrix_subcluster)) {
        if (ma_nonempty_str(cc) && cc %in% names(amap$to_safe)) check_cols <- c(check_cols, amap$to_safe[[cc]])
      }
    }
  }
  check_cols <- unique(check_cols[check_cols %in% names(df_safe)])

  cc_mask <- stats::complete.cases(df_safe[, check_cols, drop = FALSE]) &
    is.finite(df_safe[[s_es]]) & is.finite(df_safe[[s_se]])
  if (any(df_safe[[s_se]][cc_mask] <= 0)) {
    return(list(error = "All standard errors must be strictly positive.", subgroup = subgroup_label,
                n_omitted = as.integer(sum(!cc_mask)), fit = NULL, fit_clustered = NULL))
  }

  n_omitted <- as.integer(sum(!cc_mask))
  df_fit <- droplevels(df_safe[cc_mask, , drop = FALSE])
  fit_rids <- row_ids[cc_mask]
  if (nrow(df_fit) < 2L) {
    return(list(error = "Fewer than two complete estimates.", subgroup = subgroup_label,
                n_omitted = n_omitted, fit = NULL, fit_clustered = NULL))
  }

  method_code <- ma_method_to_metafor(opts_plain$method, analysis_type)
  test_type <- if (is_uwls) "knha" else as.character(opts_plain$fixed_effect_test %||% if (is_mv) "t" else "knha")[1L]
  ci_lvl <- 100 * ma_ci_level(opts_plain$confidence_intervals_level %||% 0.95)

  mods_f <- .ma_terms_to_formula(
    opts_plain$effect_size_model_terms,
    isTRUE(opts_plain$effect_size_model_include_intercept),
    amap,
    extra_safe_terms = if (!is.null(extra_bias_col)) extra_bias_col else character(0)
  )
  scale_f <- if (has_scale_reg) {
    .ma_terms_to_formula(opts_plain$heterogeneity_model_terms,
                         isTRUE(opts_plain$heterogeneity_model_include_intercept), amap)
  } else {
    NULL
  }

  V_mat <- NULL
  vcov_msgs <- character(0)
  re_spec <- NULL

  if (is_mv) {
    if (!is.null(V_override)) {
      V_mat <- V_override[cc_mask, cc_mask, drop = FALSE]
    } else {
      vres <- ma_build_vcov_matrix(df_fit, df_fit$.ma_vi, opts_plain, slots = slots,
                                   keep_mask = if (!is.null(keep_orig_mask)) keep_orig_mask & cc_mask else cc_mask,
                                   alias_map = amap)
      vcov_msgs <- vres$messages
      if (isTRUE(vres$ready) && !is.null(vres$V)) V_mat <- vres$V
    }
    re_spec <- ma_build_random_structure(df_fit, opts_plain, amap, slots = slots)
    df_fit <- re_spec$data

    rma_args <- list(
      yi     = as.name(s_es),
      V      = if (!is.null(V_mat)) V_mat else as.name(".ma_vi"),
      data   = df_fit,
      method = method_code,
      test   = test_type,
      level  = ci_lvl
    )
    if (!is.null(mods_f)) rma_args$mods <- mods_f
    if (!is.null(re_spec$random)) {
      rma_args$random <- re_spec$random
      if (!is.null(re_spec$struct)) rma_args$struct <- re_spec$struct
      if (!is.null(re_spec$dist))   rma_args$dist   <- re_spec$dist
      if (!is.null(re_spec$R))      rma_args$R      <- re_spec$R
    }
    if (isTRUE(opts_plain$use_sparse_matrices)) rma_args$sparse <- TRUE
    if (!isTRUE(opts_plain$compute_covariance_matrix)) rma_args$cvvc <- FALSE
  } else {
    rma_args <- list(
      yi     = as.name(s_es),
      sei    = as.name(s_se),
      data   = df_fit,
      method = method_code,
      test   = test_type,
      level  = ci_lvl
    )
    if (!is.null(mods_f)) rma_args$mods <- mods_f
    if (!is.null(scale_f)) {
      rma_args$scale <- scale_f
      rma_args$link  <- as.character(opts_plain$heterogeneity_model_link %||% "log")[1L]
    }
    if (!isTRUE(opts_plain$weighted_estimation) && !is_uwls) rma_args$weighted <- FALSE
    if (ma_nonempty_str(wt_col) && !is_uwls && (amap$to_safe[[wt_col]] %in% names(df_fit))) {
      rma_args$weights <- df_fit[[amap$to_safe[[wt_col]]]]
    }
    if (isTRUE(opts_plain$fix_parameters_tau2) && !has_scale_reg) {
      t2v <- suppressWarnings(as.numeric(opts_plain$fix_parameters_tau2_value)[1L])
      if (is.finite(t2v) && t2v >= 0) rma_args$tau2 <- t2v
    }
  }

  ctrl <- ma_build_control_list(opts_plain, is_mv = is_mv, is_scale_reg = has_scale_reg, method_code = method_code)
  if (length(ctrl) > 0L) rma_args$control <- ctrl

  if (isTRUE(opts_plain$advanced_extend_metafor_call) && ma_nonempty_str(opts_plain$advanced_extend_metafor_call_code)) {
    ext <- ma_safe_eval_metafor_ext(opts_plain$advanced_extend_metafor_call_code)
    for (nm in names(ext)) rma_args[[nm]] <- ext[[nm]]
  }

  fit_raw <- tryCatch(
    if (is_mv) do.call(metafor::rma.mv, rma_args) else do.call(metafor::rma, rma_args),
    error = function(e) e
  )
  if (inherits(fit_raw, "error")) {
    return(list(error = ma_clean_metafor_error(fit_raw), subgroup = subgroup_label,
                n_omitted = n_omitted, fit = NULL, fit_clustered = NULL, vcov_msgs = vcov_msgs))
  }

  # Optional cluster-robust variance estimation
  fit_cl <- NULL
  if (ma_nonempty_str(cl_col) && (amap$to_safe[[cl_col]] %in% names(df_fit))) {
    fit_cl <- tryCatch(
      metafor::robust(
        fit_raw,
        cluster      = df_fit[[amap$to_safe[[cl_col]]]],
        clubSandwich = isTRUE(opts_plain$clustering_use_club_sandwich),
        adjust       = isTRUE(opts_plain$clustering_small_sample_correction)
      ),
      error = function(e) e
    )
    if (inherits(fit_cl, "error")) {
      return(list(error = ma_clean_metafor_error(fit_cl), subgroup = subgroup_label,
                  n_omitted = n_omitted, fit = NULL, fit_clustered = NULL, vcov_msgs = vcov_msgs))
    }
  }

  # Optional permutation test (classical univariate non-clustered only; pin parallel = "no")
  perm_res <- NULL
  if (identical(analysis_type, "metaAnalysis") && !is_mv && !ma_nonempty_str(cl_col) && isTRUE(opts_plain$permutation_test)) {
    perm_res <- tryCatch(
      ma_with_seed(opts_plain$set_seed, opts_plain$seed, {
        metafor::permutest(
          fit_raw,
          exact = identical(opts_plain$permutation_test_type, "exact"),
          iter  = as.integer(opts_plain$permutation_test_iteration %||% 1000L),
          progbar = FALSE
        )
      }),
      error = function(e) NULL
    )
  }

  list(
    error          = NULL,
    subgroup       = subgroup_label,
    fit            = ma_strip_env(fit_raw),
    fit_clustered  = if (!is.null(fit_cl)) ma_strip_env(fit_cl) else NULL,
    perm           = perm_res,
    df_fit         = df_fit,
    row_ids        = fit_rids,
    cc_mask        = cc_mask,
    n_omitted      = n_omitted,
    amap           = amap,
    factor_safe    = factor_safe,
    is_mv          = is_mv,
    is_uwls        = is_uwls,
    has_scale_reg  = has_scale_reg,
    method_code    = method_code,
    test_type      = test_type,
    V_mat          = V_mat,
    vcov_msgs      = vcov_msgs,
    re_spec        = re_spec,
    bias_term      = extra_bias_col
  )
}

ma_fit_scope_step <- jaspNg::jasp_step(cache = "auto", max_rows = 500000L) %jasp%
  function(view, opts_plain, analysis_type, sg_col, sg_level, nominal_flags, slots) {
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

    ma_fit_single_scope(
      df_raw         = df_full[keep_sg, , drop = FALSE],
      row_ids        = rids[keep_sg],
      keep_orig_mask = keep_sg,
      opts_plain     = opts_plain,
      analysis_type  = analysis_type,
      subgroup_label = sg_lbl,
      nominal_flags  = nominal_flags,
      slots          = slots
    )
  }

# ── 3. Cached Diagnostics & EMM Steps ─────────────────────────────────────────

# Format a `metafor` profile component's parameter symbol into a clean UTF-8 string
# (never passing raw R `expression`/`call` objects into Vega-Lite axis titles or CAS).
.ma_format_profile_symbol <- function(pr, fallback = "\u03c4\u00b2") {
  par_nm <- if (is.list(pr) && length(names(pr)) >= 1L) as.character(names(pr)[1L]) else ""
  raw_txt <- if (!is.null(pr$xlab)) paste(deparse(pr$xlab), collapse = " ") else ""
  sub_digits <- ""
  m_sub <- regexpr("\\[([0-9]+)\\]", raw_txt, perl = TRUE)
  if (m_sub > 0L) {
    d <- gsub("[^0-9]", "", regmatches(raw_txt, m_sub))
    sub_map <- c("0" = "\u2080", "1" = "\u2081", "2" = "\u2082", "3" = "\u2083", "4" = "\u2084",
                 "5" = "\u2085", "6" = "\u2086", "7" = "\u2087", "8" = "\u2088", "9" = "\u2089")
    chars <- strsplit(d, "", fixed = TRUE)[[1L]]
    sub_digits <- paste0(unname(sub_map[chars]), collapse = "")
  }
  switch(
    par_nm,
    tau2   = paste0("\u03c4", sub_digits, "\u00b2"),
    sigma2 = paste0("\u03c3", sub_digits, "\u00b2"),
    gamma2 = paste0("\u03b3", sub_digits, "\u00b2"),
    rho    = paste0("\u03c1", sub_digits),
    phi    = paste0("\u03c6", sub_digits),
    fallback
  )
}

.ma_extract_profile_component <- function(pr, default_vc = NA_real_) {
  if (!is.list(pr)) return(NULL)
  x_vec  <- pr$tau2 %||% pr$sigma2 %||% pr$rho %||% pr$gamma2 %||% pr$phi %||% pr[[1L]]
  ll_vec <- pr$ll
  if (is.null(x_vec) || is.null(ll_vec)) return(NULL)
  x_num  <- as.numeric(x_vec)
  ll_num <- as.numeric(ll_vec)
  ok <- is.finite(x_num) & is.finite(ll_num)
  if (sum(ok) < 2L) return(NULL)
  vc_val <- if (!is.null(pr$vc) && length(pr$vc) >= 1L && is.finite(as.numeric(pr$vc[1L]))) {
    as.numeric(pr$vc[1L])
  } else if (ma_is_finite_scalar(default_vc)) {
    as.numeric(default_vc)
  } else {
    NA_real_
  }
  maxll_val <- if (!is.null(pr$maxll) && length(pr$maxll) >= 1L && any(is.finite(as.numeric(pr$maxll)))) {
    max(as.numeric(pr$maxll), na.rm = TRUE)
  } else {
    max(ll_num[ok])
  }
  sym <- .ma_format_profile_symbol(pr)
  list(
    x          = x_num[ok],
    ll         = ll_num[ok],
    vc         = vc_val,
    maxll      = maxll_val,
    comp_label = sym,
    x_label    = paste0(sym, " Value")
  )
}

ma_compute_diagnostics_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(scope_res, do_casewise, do_vif, vif_agg, do_profile, do_baujat) {
    fit <- scope_res$fit
    if (is.null(fit)) return(list(error = scope_res$error))
    out <- list(error = NULL)

    if (isTRUE(do_casewise)) {
      out$casewise <- tryCatch({
        if (isTRUE(scope_res$is_mv)) {
          dfbs <- tryCatch(as.data.frame(stats::dfbetas(fit)), error = function(e) data.frame())
          inf_df <- data.frame(
            rstudent = as.numeric(stats::rstudent(fit)$resid),
            cook.d   = as.numeric(stats::cooks.distance(fit)),
            hat      = as.numeric(stats::hatvalues(fit))
          )
          list(inf = inf_df, dfbs = dfbs)
        } else if (isTRUE(scope_res$has_scale_reg)) {
          inf_df <- data.frame(
            rstudent = as.numeric(stats::rstandard(fit)$z),
            hat      = as.numeric(stats::hatvalues(fit)),
            weight   = as.numeric(stats::weights(fit, type = "diagonal"))
          )
          list(inf = inf_df, dfbs = data.frame())
        } else {
          infl <- stats::influence(fit)
          inf_df <- as.data.frame(infl$inf)
          if ("tau2.del" %in% names(inf_df)) inf_df$tau.del <- sqrt(pmax(0, as.numeric(inf_df$tau2.del)))
          if ("inf" %in% names(inf_df)) inf_df$inf <- ifelse(as.character(inf_df$inf) == "*", "Yes", "")
          list(inf = inf_df, dfbs = as.data.frame(infl$dfbs))
        }
      }, error = function(e) list(error = conditionMessage(e)))
    }

    if (isTRUE(do_vif)) {
      out$vif_es <- tryCatch({
        if (isTRUE(vif_agg)) {
          v <- metafor::vif(fit, btt = "all")
          # Use term-level if available
          v_tab <- metafor::vif(fit)
          v_tab
        } else {
          metafor::vif(fit)
        }
      }, error = function(e) NULL)
    }

    if (isTRUE(do_profile) && !(scope_res$method_code %in% c("EE", "FE", "MH", "PETO")) && !isTRUE(scope_res$has_scale_reg)) {
      out$profile <- tryCatch({
        raw_prs <- jaspNg::jasp_with_sandbox_guards({
          if (isTRUE(scope_res$is_mv)) {
            pr <- metafor::profile.rma.mv(fit, plot = FALSE, progbar = FALSE, parallel = "no", ncpus = 1L)
            if (!is.null(pr$comps) && as.integer(pr$comps) == 1L) list(pr) else pr[seq_len(as.integer(pr$comps %||% 1L))]
          } else {
            t2 <- if (ma_is_finite_scalar(fit$tau2)) as.numeric(fit$tau2) else 0.05
            x_ticks <- jaspGraphsNg::jg_pretty_breaks(0, max(0.1, 2 * t2))
            pr <- stats::profile(
              fit,
              xlim     = range(x_ticks),
              plot     = FALSE,
              progbar  = FALSE,
              parallel = "no",
              ncpus    = 1L
            )
            list(pr)
          }
        }, single_core = TRUE, null_device = TRUE)
        clean_prs <- Filter(
          Negate(is.null),
          lapply(raw_prs, .ma_extract_profile_component, default_vc = fit$tau2 %||% NA_real_)
        )
        if (length(clean_prs) > 0L) clean_prs else NULL
      }, error = function(e) NULL)
    }

    if (isTRUE(do_baujat) && !isTRUE(scope_res$is_mv) && !isTRUE(scope_res$has_scale_reg)) {
      out$baujat <- tryCatch({
        bj <- jaspNg::jasp_with_sandbox_guards(metafor::baujat(fit), single_core = FALSE, null_device = TRUE)
        data.frame(x = as.numeric(bj$x), y = as.numeric(bj$y), ids = as.integer(bj$ids))
      }, error = function(e) NULL)
    }

    out
  }

ma_compute_emm_for_var_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(scope_res, var_orig, sd_factor, ci_level, test_against_val, transform_name, p_adj_method) {
    fit <- scope_res$fit_clustered %||% scope_res$fit
    if (is.null(fit)) return(list(error = scope_res$error))
    amap <- scope_res$amap
    df_fit <- scope_res$df_fit
    mm <- tryCatch({
      m <- stats::model.matrix(fit)
      if (is.list(m) && !is.null(m$location)) m$location else m
    }, error = function(e) NULL)
    if (is.null(mm)) return(list(error = "Model matrix unavailable."))

    # Handle adjusted estimate (empty var_orig) vs specific predictor
    pred_fn <- function(new_row_mm) {
      if (!is.null(scope_res$bias_term) && scope_res$bias_term %in% colnames(new_row_mm)) {
        new_row_mm[, scope_res$bias_term] <- 0
      }
      if (isTRUE(fit$int.incl)) new_row_mm <- new_row_mm[, -1L, drop = FALSE]
      pr <- stats::predict(fit, newmods = new_row_mm, level = 100 * ci_level)
      as.data.frame(pr)
    }

    if (!ma_nonempty_str(var_orig)) {
      base_mm <- matrix(colMeans(mm), nrow = 1L, dimnames = list(NULL, colnames(mm)))
      pr <- pred_fn(base_mm)
      est <- as.numeric(pr$pred[1L]); se <- as.numeric(pr$se[1L])
      stat <- (est - test_against_val) / se
      is_t <- !is.null(fit$test) && fit$test %in% c("t", "knha", "adhoc")
      ddf <- if (!is.null(fit$ddf)) as.numeric(fit$ddf[1L]) else as.numeric(fit$k - fit$p)
      pval <- if (is_t && is.finite(ddf) && ddf > 0) 2 * stats::pt(abs(stat), df = ddf, lower.tail = FALSE) else 2 * stats::pnorm(abs(stat), lower.tail = FALSE)
      emm_df <- data.frame(
        level = "Adjusted",
        est   = ma_apply_transform(est, transform_name),
        se    = se,
        l_ci  = ma_apply_transform(as.numeric(pr$ci.lb[1L]), transform_name),
        u_ci  = ma_apply_transform(as.numeric(pr$ci.ub[1L]), transform_name),
        l_pi  = if ("pi.lb" %in% names(pr)) ma_apply_transform(as.numeric(pr$pi.lb[1L]), transform_name) else NA_real_,
        u_pi  = if ("pi.ub" %in% names(pr)) ma_apply_transform(as.numeric(pr$pi.ub[1L]), transform_name) else NA_real_,
        stat  = stat, df = if (is_t) ddf else NA_real_, pval = pval,
        stringsAsFactors = FALSE
      )
      return(list(emm = emm_df, contrasts = data.frame(), error = NULL))
    }

    sv <- amap$to_safe[[var_orig]]
    if (is.null(sv) || !(sv %in% names(df_fit))) return(list(error = "Selected variable not in model."))

    vec <- df_fit[[sv]]
    is_fac <- sv %in% scope_res$factor_safe || is.factor(vec)
    grid_vals <- if (is_fac) {
      jaspNg::jasp_factor_levels(vec)
    } else {
      m <- mean(vec, na.rm = TRUE)
      s <- stats::sd(vec, na.rm = TRUE)
      c(m - sd_factor * s, m, m + sd_factor * s)
    }
    grid_labels <- if (is_fac) as.character(grid_vals) else sprintf("%.2f", grid_vals)

    # Build grid model matrices holding all other predictors at their sample averages
    f_mods <- fit$formula.mods
    if (is.null(f_mods)) return(list(error = "No moderator formula available."))

    # Average design matrix per level of var_orig by evaluating model.matrix over df_fit with sv set to level
    mm_rows <- lapply(grid_vals, function(gv) {
      tmp <- df_fit
      tmp[[sv]] <- if (is_fac) factor(rep(gv, nrow(tmp)), levels = levels(vec)) else rep(as.numeric(gv), nrow(tmp))
      m_tmp <- stats::model.matrix(f_mods, data = tmp)
      if (!is.null(fit$coef.na) && length(fit$coef.na) == ncol(m_tmp)) {
        m_tmp <- m_tmp[, !fit$coef.na, drop = FALSE]
      }
      colMeans(m_tmp)
    })
    M <- do.call(rbind, mm_rows)
    colnames(M) <- colnames(mm)
    if (!is.null(scope_res$bias_term) && scope_res$bias_term %in% colnames(M)) {
      M[, scope_res$bias_term] <- 0
    }

    pr <- pred_fn(M)
    est_raw <- as.numeric(pr$pred)
    se_raw  <- as.numeric(pr$se)
    is_t <- !is.null(fit$test) && fit$test %in% c("t", "knha", "adhoc")
    ddf <- if (!is.null(fit$ddf)) as.numeric(fit$ddf[1L]) else as.numeric(fit$k - fit$p)
    stat <- (est_raw - test_against_val) / se_raw
    pval <- if (is_t && is.finite(ddf) && ddf > 0) 2 * stats::pt(abs(stat), df = ddf, lower.tail = FALSE) else 2 * stats::pnorm(abs(stat), lower.tail = FALSE)

    emm_df <- data.frame(
      level = grid_labels,
      est   = ma_apply_transform(est_raw, transform_name),
      se    = se_raw,
      l_ci  = ma_apply_transform(as.numeric(pr$ci.lb), transform_name),
      u_ci  = ma_apply_transform(as.numeric(pr$ci.ub), transform_name),
      l_pi  = if ("pi.lb" %in% names(pr)) ma_apply_transform(as.numeric(pr$pi.lb), transform_name) else rep(NA_real_, length(est_raw)),
      u_pi  = if ("pi.ub" %in% names(pr)) ma_apply_transform(as.numeric(pr$pi.ub), transform_name) else rep(NA_real_, length(est_raw)),
      stat  = stat,
      df    = rep(if (is_t) ddf else NA_real_, length(est_raw)),
      pval  = pval,
      stringsAsFactors = FALSE
    )

    # Pairwise contrasts
    c_rows <- list()
    k_g <- nrow(M)
    if (k_g >= 2L) {
      beta <- as.numeric(fit$beta)
      vb   <- as.matrix(fit$vb)
      crit <- if (is_t && is.finite(ddf) && ddf > 0) stats::qt(0.5 + ci_level / 2, df = ddf) else stats::qnorm(0.5 + ci_level / 2)
      for (a in seq_len(k_g - 1L)) {
        for (b in seq.int(a + 1L, k_g)) {
          L <- M[a, ] - M[b, ]
          diff_est <- sum(L * beta)
          diff_se  <- sqrt(max(0, as.numeric(t(L) %*% vb %*% L)))
          z_c <- if (diff_se > 0) diff_est / diff_se else NA_real_
          p_c <- if (is.finite(z_c)) {
            if (is_t && is.finite(ddf) && ddf > 0) 2 * stats::pt(abs(z_c), df = ddf, lower.tail = FALSE) else 2 * stats::pnorm(abs(z_c), lower.tail = FALSE)
          } else {
            NA_real_
          }
          c_rows[[length(c_rows) + 1L]] <- data.frame(
            contrast = sprintf("%s - %s", grid_labels[a], grid_labels[b]),
            est      = diff_est,
            se       = diff_se,
            l_ci     = diff_est - crit * diff_se,
            u_ci     = diff_est + crit * diff_se,
            stat     = z_c,
            df       = if (is_t) ddf else NA_real_,
            pval     = p_c,
            stringsAsFactors = FALSE
          )
        }
      }
    }
    con_df <- if (length(c_rows) > 0L) do.call(rbind, c_rows) else data.frame()
    if (nrow(con_df) > 0L && !identical(p_adj_method, "none")) {
      con_df$pval <- jaspStatsNg::js_p_adjust(con_df$pval, method = p_adj_method)
    }

    list(emm = emm_df, contrasts = con_df, error = NULL)
  }

# ── 4. Pooled Effect, Heterogeneity, Moderation & Fit Measure Extractors ──────

.ma_extract_pooled_effect <- function(scope_res, ci_level = 0.95, transform_name = "none") {
  fit <- scope_res$fit_clustered %||% scope_res$fit
  if (is.null(fit)) return(NULL)
  is_t <- !is.null(fit$test) && fit$test %in% c("t", "knha", "adhoc")
  ddf <- if (!is.null(fit$ddf)) as.numeric(fit$ddf[1L]) else as.numeric(fit$k - fit$p)
  ref_fit <- scope_res$reference_fit %||% fit

  # Location-scale model without effect size moderators
  if (isTRUE(scope_res$has_scale_reg) && is.null(fit$formula.mods)) {
    ps <- tryCatch(stats::predict(fit, newscale = matrix(colMeans(stats::model.matrix(fit)$scale), nrow = 1L), level = 100 * ci_level),
                   error = function(e) NULL)
    t2_pred <- if (!is.null(ps)) {
      if (identical(fit$link, "identity")) max(0, as.numeric(ps$pred[1L])) else exp(as.numeric(ps$pred[1L]))
    } else {
      0
    }
    crit <- if (is_t && is.finite(ddf) && ddf > 0) stats::qt(0.5 + ci_level / 2, df = ddf) else stats::qnorm(0.5 + ci_level / 2)
    est <- as.numeric(fit$beta[1L]); se <- as.numeric(fit$se[1L])
    pi_se <- sqrt(se^2 + t2_pred)
    raw <- list(est = est, se = se, l_ci = as.numeric(fit$ci.lb[1L]), u_ci = as.numeric(fit$ci.ub[1L]),
                l_pi = est - crit * pi_se, u_pi = est + crit * pi_se, ddf = ddf)
  } else {
    pred_args <- list(object = fit, level = 100 * ci_level)
    if (isTRUE(scope_res$has_scale_reg)) {
      mm_loc <- stats::model.matrix(fit)$location
      mm_sc  <- stats::model.matrix(fit)$scale
      nm_loc <- matrix(colMeans(mm_loc), nrow = 1L, dimnames = list(NULL, colnames(mm_loc)))
      nm_sc  <- matrix(colMeans(mm_sc),  nrow = 1L, dimnames = list(NULL, colnames(mm_sc)))
      if (isTRUE(fit$int.incl)) nm_loc <- nm_loc[, -1L, drop = FALSE]
      if (isTRUE(fit$Z.int.incl)) nm_sc <- nm_sc[, -1L, drop = FALSE]
      pred_args$newmods  <- nm_loc
      pred_args$newscale <- nm_sc
    } else if (!is.null(fit$formula.mods) || !is.null(scope_res$bias_term)) {
      mm_ref <- stats::model.matrix(ref_fit)
      nm <- matrix(colMeans(mm_ref), nrow = 1L, dimnames = list(NULL, colnames(mm_ref)))
      if (!is.null(scope_res$bias_term) && scope_res$bias_term %in% colnames(nm)) {
        nm[, scope_res$bias_term] <- 0
      }
      if (isTRUE(fit$int.incl)) nm <- nm[, -1L, drop = FALSE]
      pred_args$newmods <- nm
    }
    pr <- tryCatch(as.data.frame(do.call(stats::predict, pred_args)), error = function(e) NULL)
    if (is.null(pr) || nrow(pr) == 0L) return(NULL)
    raw <- list(
      est  = as.numeric(pr$pred[1L]),
      se   = as.numeric(pr$se[1L]),
      l_ci = as.numeric(pr$ci.lb[1L]),
      u_ci = as.numeric(pr$ci.ub[1L]),
      l_pi = if ("pi.lb" %in% names(pr)) as.numeric(pr$pi.lb[1L]) else NA_real_,
      u_pi = if ("pi.ub" %in% names(pr)) as.numeric(pr$pi.ub[1L]) else NA_real_,
      ddf  = if ("ddf" %in% names(pr) && is.finite(pr$ddf[1L])) as.numeric(pr$ddf[1L]) else ddf
    )
  }

  stat <- if (is.finite(raw$se) && raw$se > 0) raw$est / raw$se else NA_real_
  pval <- if (is.finite(stat)) {
    if (is_t && is.finite(raw$ddf) && raw$ddf > 0) 2 * stats::pt(abs(stat), df = raw$ddf, lower.tail = FALSE)
    else 2 * stats::pnorm(abs(stat), lower.tail = FALSE)
  } else {
    NA_real_
  }

  list(
    raw_est = raw$est,
    est     = ma_apply_transform(raw$est, transform_name),
    se      = raw$se,
    l_ci    = ma_apply_transform(raw$l_ci, transform_name),
    u_ci    = ma_apply_transform(raw$u_ci, transform_name),
    l_pi    = ma_apply_transform(raw$l_pi, transform_name),
    u_pi    = ma_apply_transform(raw$u_pi, transform_name),
    stat    = stat,
    df      = if (is_t) raw$ddf else NA_real_,
    pval    = pval,
    is_t    = is_t
  )
}

.ma_extract_heterogeneity_rows <- function(scope_res, opts, analysis_type) {
  fit <- scope_res$fit
  if (is.null(fit)) return(data.frame())
  ci_lvl <- 100 * ma_ci_level(opts$confidence_intervals_level %||% 0.95)
  sg <- scope_res$subgroup

  # UWLS multiplicative heterogeneity
  if (isTRUE(scope_res$is_uwls)) {
    rows <- list()
    s2w <- as.numeric(fit$s2w %||% NA_real_)
    if (isTRUE(opts$heterogeneity_gamma))      rows[[length(rows) + 1L]] <- data.frame(par = "\u03b3",       subgroup = sg, est = s2w,        se = NA_real_, l_ci = NA_real_, u_ci = NA_real_, l_pi = NA_real_, u_pi = NA_real_, stringsAsFactors = FALSE)
    if (isTRUE(opts$heterogeneity_sqrt_gamma)) rows[[length(rows) + 1L]] <- data.frame(par = "\u221a\u03b3", subgroup = sg, est = sqrt(s2w),  se = NA_real_, l_ci = NA_real_, u_ci = NA_real_, l_pi = NA_real_, u_pi = NA_real_, stringsAsFactors = FALSE)
    return(ma_safe_rbind(rows))
  }

  # Mantel-Haenszel / Peto (I2 & H2 only)
  if (identical(analysis_type, "mantelHaenszelPeto")) {
    rows <- list()
    if (isTRUE(opts$heterogeneity_i2)) rows[[length(rows) + 1L]] <- data.frame(par = "I\u00b2", subgroup = sg, est = as.numeric(fit$I2), se = NA_real_, l_ci = NA_real_, u_ci = NA_real_, l_pi = NA_real_, u_pi = NA_real_, stringsAsFactors = FALSE)
    if (isTRUE(opts$heterogeneity_h2)) rows[[length(rows) + 1L]] <- data.frame(par = "H\u00b2", subgroup = sg, est = as.numeric(fit$H2), se = NA_real_, l_ci = NA_real_, u_ci = NA_real_, l_pi = NA_real_, u_pi = NA_real_, stringsAsFactors = FALSE)
    return(ma_safe_rbind(rows))
  }

  if (scope_res$method_code %in% c("EE", "FE") || isTRUE(scope_res$is_mv)) return(data.frame())

  # GLMM heterogeneity
  if (identical(analysis_type, "generalizedMetaAnalysis")) {
    t2 <- as.numeric(fit$tau2 %||% NA_real_)
    se_t2 <- as.numeric(fit$se.tau2 %||% NA_real_)
    se_t <- if (is.finite(t2) && t2 > 0 && is.finite(se_t2)) se_t2 / (2 * sqrt(t2)) else NA_real_
    vt <- as.numeric(fit$vt %||% NA_real_)
    t2_l <- as.numeric(fit$ci.lb.tau2 %||% NA_real_)
    t2_u <- as.numeric(fit$ci.ub.tau2 %||% NA_real_)
    h2_l <- if (is.finite(t2_l) && is.finite(vt) && vt > 0) t2_l / vt + 1 else NA_real_
    h2_u <- if (is.finite(t2_u) && is.finite(vt) && vt > 0) t2_u / vt + 1 else NA_real_
    i2_l <- if (is.finite(h2_l) && h2_l > 0) 100 * (h2_l - 1) / h2_l else NA_real_
    i2_u <- if (is.finite(h2_u) && h2_u > 0) 100 * (h2_u - 1) / h2_u else NA_real_
    all_h <- data.frame(
      par      = c("\u03c4", "\u03c4\u00b2", "I\u00b2", "H\u00b2"),
      subgroup = sg,
      est      = c(sqrt(max(0, t2)), t2, as.numeric(fit$I2 %||% NA_real_), as.numeric(fit$H2 %||% NA_real_)),
      se       = c(se_t, se_t2, NA_real_, NA_real_),
      l_ci     = c(if (is.finite(t2_l)) sqrt(max(0, t2_l)) else NA_real_, t2_l, i2_l, h2_l),
      u_ci     = c(if (is.finite(t2_u)) sqrt(max(0, t2_u)) else NA_real_, t2_u, i2_u, h2_u),
      l_pi     = NA_real_, u_pi = NA_real_,
      stringsAsFactors = FALSE
    )
    keep <- c(isTRUE(opts$heterogeneity_tau), isTRUE(opts$heterogeneity_tau2),
              isTRUE(opts$heterogeneity_i2), isTRUE(opts$heterogeneity_h2))
    out <- all_h[keep, , drop = FALSE]
    if (identical(fit$model, "UM.RS")) {
      s2 <- as.numeric(fit$sigma2 %||% NA_real_)
      rho <- as.numeric(fit$rho %||% NA_real_)
      extra <- list()
      if (isTRUE(opts$heterogeneity_tau) && is.finite(s2))  extra[[length(extra) + 1L]] <- data.frame(par = "\u03c3", subgroup = sg, est = sqrt(s2), se = NA_real_, l_ci = NA_real_, u_ci = NA_real_, l_pi = NA_real_, u_pi = NA_real_, stringsAsFactors = FALSE)
      if (isTRUE(opts$heterogeneity_tau2) && is.finite(s2)) extra[[length(extra) + 1L]] <- data.frame(par = "\u03c3\u00b2", subgroup = sg, est = s2, se = NA_real_, l_ci = NA_real_, u_ci = NA_real_, l_pi = NA_real_, u_pi = NA_real_, stringsAsFactors = FALSE)
      if (is.finite(rho)) extra[[length(extra) + 1L]] <- data.frame(par = "\u03c1", subgroup = sg, est = rho, se = NA_real_, l_ci = NA_real_, u_ci = NA_real_, l_pi = NA_real_, u_pi = NA_real_, stringsAsFactors = FALSE)
      if (length(extra) > 0L) out <- rbind(out, do.call(rbind, extra))
    }
    return(out)
  }

  # Location-scale heterogeneity
  if (isTRUE(scope_res$has_scale_reg)) {
    ps <- tryCatch(stats::predict(fit, newscale = matrix(colMeans(stats::model.matrix(fit)$scale), nrow = 1L), level = ci_lvl),
                   error = function(e) NULL)
    if (is.null(ps)) return(data.frame())
    if (identical(fit$link, "log")) {
      ests <- exp(c(ps$pred[1L] / 2, ps$pred[1L]))
      lci  <- exp(c(ps$ci.lb[1L] / 2, ps$ci.lb[1L]))
      uci  <- exp(c(ps$ci.ub[1L] / 2, ps$ci.ub[1L]))
    } else {
      ests <- c(sqrt(max(0, ps$pred[1L])), ps$pred[1L])
      lci  <- c(sqrt(max(0, ps$ci.lb[1L])), ps$ci.lb[1L])
      uci  <- c(sqrt(max(0, ps$ci.ub[1L])), ps$ci.ub[1L])
    }
    all_h <- data.frame(par = c("\u03c4", "\u03c4\u00b2"), subgroup = sg, est = ests,
                        se = NA_real_, l_ci = lci, u_ci = uci, l_pi = NA_real_, u_pi = NA_real_, stringsAsFactors = FALSE)
    return(all_h[c(isTRUE(opts$heterogeneity_tau), isTRUE(opts$heterogeneity_tau2)), , drop = FALSE])
  }

  # Standard univariate rma heterogeneity
  if (isTRUE(fit$tau2.fix)) {
    t2 <- as.numeric(fit$tau2)
    all_h <- data.frame(par = c("\u03c4", "\u03c4\u00b2"), subgroup = sg, est = c(sqrt(max(0, t2)), t2),
                        se = NA_real_, l_ci = NA_real_, u_ci = NA_real_, l_pi = NA_real_, u_pi = NA_real_, stringsAsFactors = FALSE)
    return(all_h[c(isTRUE(opts$heterogeneity_tau), isTRUE(opts$heterogeneity_tau2)), , drop = FALSE])
  }

  ci_r <- tryCatch(as.data.frame(stats::confint(fit, level = ci_lvl)$random), error = function(e) NULL)
  se_t2 <- as.numeric(fit$se.tau2 %||% NA_real_)
  se_t  <- if (is.finite(fit$tau2) && fit$tau2 > 0 && is.finite(se_t2)) se_t2 / (2 * sqrt(fit$tau2)) else NA_real_
  if (!is.null(ci_r) && nrow(ci_r) >= 4L) {
    ord <- c(2L, 1L, 3L, 4L)
    all_h <- data.frame(
      par      = c("\u03c4", "\u03c4\u00b2", "I\u00b2", "H\u00b2"),
      subgroup = sg,
      est      = as.numeric(ci_r[ord, "estimate"]),
      se       = c(se_t, se_t2, NA_real_, NA_real_),
      l_ci     = as.numeric(ci_r[ord, "ci.lb"]),
      u_ci     = as.numeric(ci_r[ord, "ci.ub"]),
      l_pi     = NA_real_, u_pi = NA_real_,
      stringsAsFactors = FALSE
    )
  } else {
    all_h <- data.frame(
      par      = c("\u03c4", "\u03c4\u00b2", "I\u00b2", "H\u00b2"),
      subgroup = sg,
      est      = c(sqrt(max(0, as.numeric(fit$tau2))), as.numeric(fit$tau2), as.numeric(fit$I2), as.numeric(fit$H2)),
      se       = c(se_t, se_t2, NA_real_, NA_real_),
      l_ci     = NA_real_, u_ci = NA_real_, l_pi = NA_real_, u_pi = NA_real_,
      stringsAsFactors = FALSE
    )
  }
  keep <- c(isTRUE(opts$heterogeneity_tau), isTRUE(opts$heterogeneity_tau2),
            isTRUE(opts$heterogeneity_i2), isTRUE(opts$heterogeneity_h2))
  all_h[keep, , drop = FALSE]
}

.ma_glmm_wald_test <- function(fit, btt) {
  beta <- as.numeric(fit$beta[btt])
  vb   <- as.matrix(fit$vb[btt, btt, drop = FALSE])
  qm   <- as.numeric(t(beta) %*% solve(vb) %*% beta)
  m    <- length(btt)
  if (identical(fit$test, "t")) {
    ddf <- fit$k - fit$p
    list(QM = qm / m, QMdf = c(m, ddf), QMp = stats::pf(qm / m, df1 = m, df2 = ddf, lower.tail = FALSE))
  } else {
    list(QM = qm, QMdf = c(m, NA_real_), QMp = stats::pchisq(qm, df = m, lower.tail = FALSE))
  }
}

# ── 5. Master Neo-v2 Classical Report Emitter ─────────────────────────────────

ma_emit_classical_report <- function(report, data, opts, scope_fits, analysis_type,
                                     all_row_ids = NULL, extra_test_rows = list(),
                                     extra_test_footnotes = character(0),
                                     r_code_text = NULL) {
  has_sg <- ma_nonempty_str(opts$subgroup)
  show_scopes <- scope_fits
  if (has_sg && !isTRUE(opts$include_full_dataset_in_subgroup_analysis) && length(show_scopes) > 1L) {
    show_scopes <- show_scopes[names(show_scopes) != "__fullDataset"]
  }
  if (length(show_scopes) == 0L) return(report)

  ci_level <- ma_ci_level(opts$confidence_intervals_level %||% 0.95)
  t_name   <- as.character(opts$transform_effect_size %||% "none")[1L]
  transformed <- !identical(t_name, "none")

  # Check single-scope failure
  if (length(show_scopes) == 1L && !is.null(show_scopes[[1L]]$error)) {
    report$callout(
      id      = "model_error",
      title   = "Model Estimation Failed",
      content = show_scopes[[1L]]$error,
      level   = "error"
    )
    return(report)
  }

  has_perm <- any(vapply(show_scopes, function(s) !is.null(s$perm), logical(1L)))
  first_valid <- Filter(function(s) !is.null(s$fit), show_scopes)[[1L]]
  is_mv <- isTRUE(first_valid$is_mv)
  is_uwls <- isTRUE(first_valid$is_uwls)
  has_es_mr <- length(opts$effect_size_model_terms %||% list()) > 0L
  has_het_mr <- isTRUE(first_valid$has_scale_reg)
  is_f_test <- (first_valid$test_type %||% "z") %in% c("t", "knha")

  # ── Table 1: Meta-Analytic Tests ────────────────────────────────────────────
  test_rows <- list()
  test_fns  <- extra_test_footnotes

  for (sc in show_scopes) {
    sg <- sc$subgroup
    if (!is.null(sc$error)) {
      test_fns <- c(test_fns, sprintf("Subgroup '%s' failed: %s", sg, sc$error))
      next
    }
    if (sc$n_omitted > 0L) {
      test_fns <- c(test_fns, sprintf("%s: %d observation(s) removed due to missing values.", sg, sc$n_omitted))
    }
    if (length(sc$vcov_msgs) > 0L) test_fns <- c(test_fns, sc$vcov_msgs)

    fit_use <- sc$fit_clustered %||% sc$fit
    fit_raw <- sc$fit
    het_lbl <- if (has_es_mr || identical(analysis_type, "petPeese")) "Residual heterogeneity" else "Heterogeneity"

    # Heterogeneity Q test
    if (identical(analysis_type, "generalizedMetaAnalysis")) {
      if (ma_is_finite_scalar(fit_raw$QE.Wld)) {
        test_rows[[length(test_rows) + 1L]] <- data.frame(
          test = paste0(het_lbl, " (Wald)"), subgroup = sg,
          stat = sprintf("Q(%d) = %.2f", as.integer(fit_raw$QE.df), fit_raw$QE.Wld),
          pval = as.numeric(fit_raw$QEp.Wld), stringsAsFactors = FALSE
        )
      }
      if (ma_is_finite_scalar(fit_raw$QE.LRT)) {
        test_rows[[length(test_rows) + 1L]] <- data.frame(
          test = paste0(het_lbl, " (LRT)"), subgroup = sg,
          stat = sprintf("Q(%d) = %.2f", as.integer(fit_raw$QE.df), fit_raw$QE.LRT),
          pval = as.numeric(fit_raw$QEp.LRT), stringsAsFactors = FALSE
        )
      }
    } else if (ma_is_finite_scalar(fit_raw$QE)) {
      test_rows[[length(test_rows) + 1L]] <- data.frame(
        test = het_lbl, subgroup = sg,
        stat = sprintf("Q\u2091(%d) = %.2f", as.integer(fit_raw$k - fit_raw$p), fit_raw$QE),
        pval = as.numeric(fit_raw$QEp), stringsAsFactors = FALSE
      )
    }

    # Pooled effect test
    pe <- .ma_extract_pooled_effect(sc, ci_level = ci_level, transform_name = "none")
    if (!is.null(pe) && ma_is_finite_scalar(pe$stat)) {
      st_str <- if (isTRUE(pe$is_t) && ma_is_finite_scalar(pe$df)) {
        sprintf("t(%s) = %.2f", ma_format_df(pe$df), pe$stat)
      } else {
        sprintf("z = %.2f", pe$stat)
      }
      r_eff <- data.frame(test = "Pooled effect", subgroup = sg, stat = st_str, pval = pe$pval, stringsAsFactors = FALSE)
      if (has_perm) r_eff$pval2 <- if (!is.null(sc$perm)) as.numeric(sc$perm$pval[1L]) else NA_real_
      test_rows[[length(test_rows) + 1L]] <- r_eff
    }

    # Effect size omnibus moderation test
    if (has_es_mr) {
      qm_out <- if (!is.null(sc$bias_term)) {
        mod_idx <- which(!(rownames(fit_use$beta) %in% c("intrcpt", sc$bias_term)))
        if (length(mod_idx) > 0L) tryCatch(stats::anova(fit_use, btt = mod_idx), error = function(e) NULL) else NULL
      } else {
        fit_use
      }
      if (!is.null(qm_out) && ma_is_finite_scalar(qm_out$QM)) {
        st_m <- if (is_f_test && length(qm_out$QMdf) >= 2L && is.finite(qm_out$QMdf[2L])) {
          sprintf("F\u2098(%s, %s) = %.2f", ma_format_df(qm_out$QMdf[1L]), ma_format_df(qm_out$QMdf[2L]), qm_out$QM)
        } else {
          sprintf("Q\u2098(%s) = %.2f", ma_format_df(qm_out$QMdf[1L]), qm_out$QM)
        }
        r_m <- data.frame(test = if (has_het_mr) "Moderation (effect size)" else "Moderation",
                          subgroup = sg, stat = st_m, pval = as.numeric(qm_out$QMp), stringsAsFactors = FALSE)
        if (has_perm) r_m$pval2 <- if (!is.null(sc$perm)) as.numeric(sc$perm$QMp) else NA_real_
        test_rows[[length(test_rows) + 1L]] <- r_m
      }

      # Optional custom omnibus moderator test
      if (isTRUE(opts$add_omnibus_moderator_test_effect_size_coefficients)) {
        idx <- ma_parse_int_vec(opts$add_omnibus_moderator_test_effect_size_coefficients_values)
        if (length(idx) > 0L && all(idx >= 1L & idx <= nrow(fit_use$beta))) {
          an <- tryCatch(
            if (identical(analysis_type, "generalizedMetaAnalysis")) .ma_glmm_wald_test(fit_use, idx) else stats::anova(fit_use, btt = idx),
            error = function(e) NULL
          )
          if (!is.null(an) && ma_is_finite_scalar(an$QM)) {
            st_c <- if (is_f_test && length(an$QMdf) >= 2L && is.finite(an$QMdf[2L])) {
              sprintf("F\u2098(%s, %s) = %.2f", ma_format_df(an$QMdf[1L]), ma_format_df(an$QMdf[2L]), an$QM)
            } else {
              sprintf("Q\u2098(%s) = %.2f", ma_format_df(an$QMdf[1L]), an$QM)
            }
            test_rows[[length(test_rows) + 1L]] <- data.frame(
              test = sprintf("Moderation (coef: %s)", paste(idx, collapse = ", ")),
              subgroup = sg, stat = st_c, pval = as.numeric(an$QMp), stringsAsFactors = FALSE
            )
          }
        }
      }
    }

    # Heterogeneity omnibus moderation test
    if (has_het_mr && ma_is_finite_scalar(fit_raw$QS)) {
      st_h <- if (is_f_test && length(fit_raw$QSdf) >= 2L && is.finite(fit_raw$QSdf[2L])) {
        sprintf("F\u2098(%s, %s) = %.2f", ma_format_df(fit_raw$QSdf[1L]), ma_format_df(fit_raw$QSdf[2L]), fit_raw$QS)
      } else {
        sprintf("Q\u2098(%s) = %.2f", ma_format_df(fit_raw$QSdf[1L]), fit_raw$QS)
      }
      test_rows[[length(test_rows) + 1L]] <- data.frame(
        test = "Moderation (heterogeneity)", subgroup = sg, stat = st_h,
        pval = as.numeric(fit_raw$QSp), stringsAsFactors = FALSE
      )
    }

    # Mantel-Haenszel & Tarone tests
    if (identical(analysis_type, "mantelHaenszelPeto")) {
      if (ma_is_finite_scalar(fit_raw$MH)) {
        test_rows[[length(test_rows) + 1L]] <- data.frame(
          test = if (identical(opts$effect_size_measure, "OR")) "Cochran-Mantel-Haenszel" else "Mantel-Haenszel",
          subgroup = sg, stat = sprintf("CMH(1) = %.2f", fit_raw$MH),
          pval = as.numeric(fit_raw$MHp), stringsAsFactors = FALSE
        )
      }
      if (ma_is_finite_scalar(fit_raw$TA)) {
        test_rows[[length(test_rows) + 1L]] <- data.frame(
          test = "Tarone", subgroup = sg,
          stat = sprintf("X\u2091(%d) = %.2f", as.integer(fit_raw$k - 1L), fit_raw$TA),
          pval = as.numeric(fit_raw$TAp), stringsAsFactors = FALSE
        )
      }
    }
  }

  # Subgroup difference test (across subgroups, excluding __fullDataset)
  if (has_sg) {
    sg_only <- scope_fits[names(scope_fits) != "__fullDataset"]
    sg_ests <- Filter(Negate(is.null), lapply(sg_only, .ma_extract_pooled_effect, ci_level = ci_level, transform_name = "none"))
    if (length(sg_ests) >= 2L) {
      sub_fit <- tryCatch(
        metafor::rma(
          yi     = vapply(sg_ests, `[[`, numeric(1L), "raw_est"),
          sei    = vapply(sg_ests, `[[`, numeric(1L), "se"),
          mods   = ~ factor(seq_along(sg_ests)),
          method = "FE"
        ),
        error = function(e) NULL
      )
      if (!is.null(sub_fit) && ma_is_finite_scalar(sub_fit$QM)) {
        test_rows[[length(test_rows) + 1L]] <- data.frame(
          test = "Subgroup differences", subgroup = "",
          stat = sprintf("Q\u2098(%d) = %.2f", length(sg_ests) - 1L, sub_fit$QM),
          pval = as.numeric(sub_fit$QMp), stringsAsFactors = FALSE
        )
      }
    }
  }

  if (length(extra_test_rows) > 0L) test_rows <- c(test_rows, extra_test_rows)

  test_df <- ma_safe_rbind(test_rows)
  test_cols <- list(jaspNg::jasp_col("test", "", "string"))
  if (has_sg) test_cols[[length(test_cols) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
  test_cols[[length(test_cols) + 1L]] <- jaspNg::jasp_col("stat", "Test", "string")
  test_cols[[length(test_cols) + 1L]] <- jaspNg::jasp_col("pval", "p", "pvalue")
  if (has_perm) test_cols[[length(test_cols) + 1L]] <- jaspNg::jasp_col("pval2", "p (permutation)", "pvalue")

  report$table(
    id        = "tests_table",
    title     = "Meta-Analytic Tests",
    columns   = test_cols,
    rows      = ma_df_to_rows(test_df, vapply(test_cols, `[[`, character(1L), "key")),
    footnotes = unique(test_fns)
  )

  # ── Table 2: Meta-Analytic Estimates ────────────────────────────────────────
  est_rows <- list()
  for (sc in show_scopes) {
    if (!is.null(sc$error)) next
    pe <- .ma_extract_pooled_effect(sc, ci_level = ci_level, transform_name = t_name)
    if (!is.null(pe)) {
      est_rows[[length(est_rows) + 1L]] <- data.frame(
        par = "Pooled effect", subgroup = sc$subgroup,
        est = pe$est, se = pe$se, l_ci = pe$l_ci, u_ci = pe$u_ci,
        l_pi = pe$l_pi, u_pi = pe$u_pi, stringsAsFactors = FALSE
      )
    }
    het_df <- .ma_extract_heterogeneity_rows(sc, opts, analysis_type)
    if (nrow(het_df) > 0L) est_rows[[length(est_rows) + 1L]] <- het_df
  }
  est_df <- ma_safe_rbind(est_rows)
  show_pi <- isTRUE(opts$prediction_intervals) && !is_uwls && !identical(analysis_type, "mantelHaenszelPeto")
  est_cols <- list(jaspNg::jasp_col("par", "", "string"))
  if (has_sg) est_cols[[length(est_cols) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
  est_cols[[length(est_cols) + 1L]] <- jaspNg::jasp_col("est", "Estimate", "number")
  est_cols <- ma_add_stat_columns(
    est_cols,
    include_se  = isTRUE(opts$standard_errors),
    include_ci  = isTRUE(opts$confidence_intervals),
    include_pi  = show_pi,
    ci_level    = ci_level,
    transformed = transformed
  )
  est_fns <- character(0)
  if (transformed) est_fns <- c(est_fns, sprintf("Effect size estimates transformed via %s.", ma_transform_label(t_name)))
  report$table(
    id        = "pooled_estimates_table",
    title     = "Meta-Analytic Estimates",
    columns   = est_cols,
    rows      = ma_df_to_rows(est_df, vapply(est_cols, `[[`, character(1L), "key")),
    footnotes = est_fns
  )

  # ── Multilevel/Multivariate Random Effects Tables ───────────────────────────
  if (is_mv) {
    re_rows <- list()
    for (sc in show_scopes) {
      f <- sc$fit
      if (is.null(f)) next
      if (isTRUE(f$withS) && length(f$sigma2) > 0L) {
        s_nms <- vapply(as.character(f$s.names), function(nm) {
          parts <- strsplit(nm, "/", fixed = TRUE)[[1L]]
          paste(vapply(parts, function(p) ma_decode_aliases(p, sc$amap, data), character(1L)), collapse = " / ")
        }, character(1L))
        re_rows[[length(re_rows) + 1L]] <- data.frame(
          component = s_nms, subgroup = sc$subgroup,
          sigma2 = as.numeric(f$sigma2), sigma = sqrt(pmax(0, as.numeric(f$sigma2))),
          nlvls = as.integer(f$s.nlevels), stringsAsFactors = FALSE
        )
      }
      if (isTRUE(f$withG) && length(f$tau2) > 0L) {
        g_nms <- paste0(paste(vapply(f$g.names, function(p) ma_decode_aliases(p, sc$amap, data), character(1L)), collapse = " | "),
                        " (G", seq_along(f$tau2), ")")
        re_rows[[length(re_rows) + 1L]] <- data.frame(
          component = g_nms, subgroup = sc$subgroup,
          sigma2 = as.numeric(f$tau2), sigma = sqrt(pmax(0, as.numeric(f$tau2))),
          nlvls = as.integer(rep(f$g.nlevels[2L] %||% NA_integer_, length(f$tau2))), stringsAsFactors = FALSE
        )
      }
    }
    re_df <- ma_safe_rbind(re_rows)
    if (nrow(re_df) > 0L) {
      re_cols <- list(jaspNg::jasp_col("component", "Component", "string"))
      if (has_sg) re_cols[[length(re_cols) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
      re_cols <- c(re_cols, list(
        jaspNg::jasp_col("sigma2", "\u03c3\u00b2", "number"),
        jaspNg::jasp_col("sigma",  "\u03c3",       "number"),
        jaspNg::jasp_col("nlvls",  "Levels",       "int")
      ))
      report$table(
        id      = "random_effects_table",
        title   = "Random Effects / Variance Components",
        columns = re_cols,
        rows    = ma_df_to_rows(re_df, vapply(re_cols, `[[`, character(1L), "key"))
      )
    }

    # Optional profile CIs for random effects
    if (isTRUE(opts$random_effects_confidence_intervals)) {
      ci_rows <- list()
      for (sc in show_scopes) {
        if (is.null(sc$fit) || is.null(sc$re_spec$random)) next
        ci_mv <- tryCatch(stats::confint(sc$fit, level = 100 * ci_level), error = function(e) NULL)
        if (!is.null(ci_mv)) {
          parts <- if (is.list(ci_mv) && !("random" %in% names(ci_mv))) ci_mv[names(ci_mv) != "digits"] else list(ci_mv)
          for (pt in parts) {
            if (is.list(pt) && !is.null(pt$random)) {
              df_c <- as.data.frame(pt$random)
              ci_rows[[length(ci_rows) + 1L]] <- data.frame(
                parameter = rownames(df_c), subgroup = sc$subgroup,
                est = as.numeric(df_c$estimate), l_ci = as.numeric(df_c$ci.lb), u_ci = as.numeric(df_c$ci.ub),
                stringsAsFactors = FALSE
              )
            }
          }
        }
      }
      ci_df <- ma_safe_rbind(ci_rows)
      if (nrow(ci_df) > 0L) {
        c_cols <- list(jaspNg::jasp_col("parameter", "Parameter", "string"))
        if (has_sg) c_cols[[length(c_cols) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
        c_cols <- c(c_cols, list(
          jaspNg::jasp_col("est",  "Estimate", "number"),
          jaspNg::jasp_col("l_ci", "Lower",    "number"),
          jaspNg::jasp_col("u_ci", "Upper",    "number")
        ))
        report$table(id = "random_effects_ci_table", title = "Random Effects Confidence Intervals",
                     columns = c_cols, rows = ma_df_to_rows(ci_df, vapply(c_cols, `[[`, character(1L), "key")))
      }
    }

    # Optional component inclusion LRT tests
    if (isTRUE(opts$random_effects_test_inclusion)) {
      inc_rows <- list()
      for (sc in show_scopes) {
        if (is.null(sc$fit) || is.null(sc$re_spec$random)) next
        rfs <- sc$re_spec$random
        for (i in seq_along(rfs)) {
          red_r <- if (length(rfs) > 1L) rfs[-i] else NULL
          red_fit <- tryCatch(stats::update(sc$fit, random = red_r), error = function(e) NULL)
          if (!is.null(red_fit)) {
            av <- tryCatch(as.data.frame(stats::anova(sc$fit, red_fit)), error = function(e) NULL)
            if (!is.null(av) && nrow(av) >= 2L) {
              inc_rows[[length(inc_rows) + 1L]] <- data.frame(
                model = sprintf("Drop Component %d", i), subgroup = sc$subgroup,
                logLik = as.numeric(av$logLik[2L]), df = as.integer(av$df[2L]),
                AIC = as.numeric(av$AIC[2L]), BIC = as.numeric(av$BIC[2L]),
                LRT = as.numeric(av$LRT[2L]), pval = as.numeric(av$pval[2L]),
                stringsAsFactors = FALSE
              )
            }
          }
        }
      }
      inc_df <- ma_safe_rbind(inc_rows)
      if (nrow(inc_df) > 0L) {
        i_cols <- list(jaspNg::jasp_col("model", "Removed Component", "string"))
        if (has_sg) i_cols[[length(i_cols) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
        i_cols <- c(i_cols, list(
          jaspNg::jasp_col("logLik", "Log Lik.", "number"),
          jaspNg::jasp_col("df",     "df",       "int"),
          jaspNg::jasp_col("AIC",    "AIC",      "number"),
          jaspNg::jasp_col("BIC",    "BIC",      "number"),
          jaspNg::jasp_col("LRT",    "LRT",      "number"),
          jaspNg::jasp_col("pval",   "p",        "pvalue")
        ))
        report$table(id = "random_effects_inclusion_table", title = "Component Inclusion Tests",
                     columns = i_cols, rows = ma_df_to_rows(inc_df, vapply(i_cols, `[[`, character(1L), "key")))
      }
    }
  }

  # ── Table 3: Fit Measures ───────────────────────────────────────────────────
  if (isTRUE(opts$fit_measures)) {
    fm_rows <- list()
    has_r2 <- has_es_mr && !is_uwls && !is_mv && !identical(analysis_type, "generalizedMetaAnalysis") && !identical(analysis_type, "petPeese")
    for (sc in show_scopes) {
      f <- sc$fit
      if (is.null(f) || is.null(f$fit.stats)) next
      fs <- f$fit.stats
      if (identical(analysis_type, "generalizedMetaAnalysis") && "ML" %in% colnames(fs)) {
        fs <- fs[, "ML", drop = FALSE]
      }
      if (is_uwls) {
        yi <- f$yi; vi <- f$vi; k <- f$k; np <- f$p + 1L
        sig2 <- sum((1 / vi) * stats::resid(f)^2) / k
        ll <- sum(stats::dnorm(yi, mean = stats::fitted(f), sd = sqrt(sig2 * vi), log = TRUE))
        fm_rows[[length(fm_rows) + 1L]] <- data.frame(
          subgroup = sc$subgroup, model = "UWLS", observations = as.integer(k),
          ll = ll, dev = NA_real_, AIC = -2 * ll + 2 * np, BIC = -2 * ll + log(k) * np,
          AICc = NA_real_, R2 = NA_real_, stringsAsFactors = FALSE
        )
      } else {
        for (cn in colnames(fs)) {
          fm_rows[[length(fm_rows) + 1L]] <- data.frame(
            subgroup     = sc$subgroup,
            model        = cn,
            observations = as.integer(f$k),
            ll           = as.numeric(fs["ll", cn]),
            dev          = if ("dev" %in% rownames(fs)) as.numeric(fs["dev", cn]) else NA_real_,
            AIC          = as.numeric(fs["AIC", cn]),
            BIC          = as.numeric(fs["BIC", cn]),
            AICc         = if ("AICc" %in% rownames(fs)) as.numeric(fs["AICc", cn]) else NA_real_,
            R2           = if (has_r2) as.numeric(f$R2 %||% NA_real_) else NA_real_,
            stringsAsFactors = FALSE
          )
        }
      }
    }
    fm_df <- ma_safe_rbind(fm_rows)
    fm_cols <- list(jaspNg::jasp_col("model", "Model", "string"))
    if (has_sg) fm_cols[[length(fm_cols) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
    fm_cols <- c(fm_cols, list(
      jaspNg::jasp_col("observations", "Observations", "int"),
      jaspNg::jasp_col("ll",           "Log Lik.",     "number"),
      jaspNg::jasp_col("dev",          "Deviance",     "number"),
      jaspNg::jasp_col("AIC",          "AIC",          "number"),
      jaspNg::jasp_col("BIC",          "BIC",          "number"),
      jaspNg::jasp_col("AICc",         "AICc",         "number")
    ))
    if (has_r2) fm_cols[[length(fm_cols) + 1L]] <- jaspNg::jasp_col("R2", "R\u00b2", "number")
    report$table(id = "fit_measures_table", title = "Fit Measures",
                 columns = fm_cols, rows = ma_df_to_rows(fm_df, vapply(fm_cols, `[[`, character(1L), "key")))
  }

  # ── Table 4: Meta-Regression Tables (Terms, Coefficients, Correlation Matrix) ─
  if (has_es_mr || has_het_mr) {
    params_to_emit <- c(if (has_es_mr) "effectSize", if (has_het_mr) "heterogeneity")
    for (param in params_to_emit) {
      is_es <- identical(param, "effectSize")
      pfx   <- if (is_es) "es" else "het"
      lbl   <- if (is_es) "Effect Size" else "Heterogeneity"

      # Term tests
      if (isTRUE(opts$metaregression_term_tests)) {
        t_rows <- list()
        for (sc in show_scopes) {
          fit_u <- if (is_es) (sc$fit_clustered %||% sc$fit) else sc$fit
          if (is.null(fit_u)) next
          f_form <- if (is_es) fit_u$formula.mods else fit_u$formula.scale
          if (is.null(f_form)) next
          tlbls <- attr(stats::terms(f_form, data = sc$df_fit), "term.labels")
          if (is_es && !is.null(sc$bias_term)) tlbls <- setdiff(tlbls, sc$bias_term)
          t_assign <- attr(stats::model.matrix(f_form, data = sc$df_fit), "assign")
          na_drop <- if (is_es) fit_u$coef.na else fit_u$coef.na.Z
          if (!is.null(na_drop) && length(na_drop) == length(t_assign)) t_assign <- t_assign[!na_drop]
          all_tlbls <- attr(stats::terms(f_form, data = sc$df_fit), "term.labels")

          for (tm in tlbls) {
            ti <- match(tm, all_tlbls)
            idx <- which(t_assign == ti)
            if (length(idx) == 0L) next
            av <- tryCatch(
              if (is_es && identical(analysis_type, "generalizedMetaAnalysis")) {
                .ma_glmm_wald_test(fit_u, idx)
              } else if (is_es) {
                stats::anova(fit_u, btt = idx)
              } else {
                stats::anova(fit_u, att = idx)
              },
              error = function(e) NULL
            )
            if (is.null(av)) next
            stat_v <- if (is_es) as.numeric(av$QM) else as.numeric(av$QS)
            dfs    <- if (is_es) av$QMdf else av$QSdf
            pv     <- if (is_es) as.numeric(av$QMp) else as.numeric(av$QSp)
            t_rows[[length(t_rows) + 1L]] <- data.frame(
              term = ma_format_coef_names(tm, sc$amap, data, sc$factor_safe),
              subgroup = sc$subgroup,
              stat = stat_v, df1 = as.integer(dfs[1L]),
              df2 = if (length(dfs) >= 2L) as.numeric(dfs[2L]) else NA_real_,
              pval = pv, stringsAsFactors = FALSE
            )
          }
        }
        t_df <- ma_safe_rbind(t_rows)
        if (nrow(t_df) > 0L) {
          tc <- list(jaspNg::jasp_col("term", "", "string"))
          if (has_sg) tc[[length(tc) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
          tc[[length(tc) + 1L]] <- jaspNg::jasp_col("stat", if (is_f_test) "F" else "Q\u2098", "number")
          tc[[length(tc) + 1L]] <- jaspNg::jasp_col("df1",  if (is_f_test) "df\u2081" else "df", "int")
          if (is_f_test) tc[[length(tc) + 1L]] <- jaspNg::jasp_col("df2", "df\u2082", "number")
          tc[[length(tc) + 1L]] <- jaspNg::jasp_col("pval", "p", "pvalue")
          report$table(id = paste0(pfx, "_terms_table"), title = paste(lbl, "Meta-Regression Terms Tests"),
                       columns = tc, rows = ma_df_to_rows(t_df, vapply(tc, `[[`, character(1L), "key")))
        }
      }

      # Coefficient estimates
      if (isTRUE(opts$metaregression_coefficient_estimates)) {
        c_rows <- list()
        for (sc in show_scopes) {
          fit_u <- if (is_es) (sc$fit_clustered %||% sc$fit) else sc$fit
          if (is.null(fit_u)) next
          if (is_es) {
            rn <- rownames(fit_u$beta)
            keep_c <- if (!is.null(sc$bias_term)) which(rn != sc$bias_term) else seq_along(rn)
            ddf <- if (!is.null(fit_u$ddf)) fit_u$ddf else rep(fit_u$k - fit_u$p, length(rn))
            if (length(ddf) == 1L) ddf <- rep(ddf, length(rn))
            c_rows[[length(c_rows) + 1L]] <- data.frame(
              name     = ma_format_coef_names(rn[keep_c], sc$amap, data, sc$factor_safe),
              subgroup = sc$subgroup,
              est      = as.numeric(fit_u$beta[keep_c, 1L]),
              se       = as.numeric(fit_u$se[keep_c]),
              l_ci     = as.numeric(fit_u$ci.lb[keep_c]),
              u_ci     = as.numeric(fit_u$ci.ub[keep_c]),
              stat     = as.numeric(fit_u$zval[keep_c]),
              df       = if (is_f_test) as.numeric(ddf[keep_c]) else NA_real_,
              pval     = as.numeric(fit_u$pval[keep_c]),
              stringsAsFactors = FALSE
            )
          } else {
            rn <- rownames(fit_u$alpha)
            c_rows[[length(c_rows) + 1L]] <- data.frame(
              name     = ma_format_coef_names(rn, sc$amap, data, sc$factor_safe),
              subgroup = sc$subgroup,
              est      = as.numeric(fit_u$alpha[, 1L]),
              se       = as.numeric(fit_u$se.alpha),
              l_ci     = as.numeric(fit_u$ci.lb.alpha),
              u_ci     = as.numeric(fit_u$ci.ub.alpha),
              stat     = as.numeric(fit_u$zval.alpha),
              df       = NA_real_,
              pval     = as.numeric(fit_u$pval.alpha),
              stringsAsFactors = FALSE
            )
          }
        }
        c_df <- ma_safe_rbind(c_rows)
        if (nrow(c_df) > 0L) {
          cc <- list(jaspNg::jasp_col("name", "", "string"))
          if (has_sg) cc[[length(cc) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
          cc[[length(cc) + 1L]] <- jaspNg::jasp_col("est", "Estimate", "number")
          cc <- ma_add_stat_columns(cc, include_se = isTRUE(opts$standard_errors),
                                    include_ci = isTRUE(opts$confidence_intervals),
                                    include_pi = FALSE, ci_level = ci_level, transformed = FALSE)
          cc[[length(cc) + 1L]] <- jaspNg::jasp_col("stat", if (is_f_test && is_es) "t" else "z", "number")
          if (is_f_test && is_es) cc[[length(cc) + 1L]] <- jaspNg::jasp_col("df", "df", "number")
          cc[[length(cc) + 1L]] <- jaspNg::jasp_col("pval", "p", "pvalue")
          report$table(id = paste0(pfx, "_coef_table"), title = paste(lbl, "Meta-Regression Coefficients"),
                       columns = cc, rows = ma_df_to_rows(c_df, vapply(cc, `[[`, character(1L), "key")))
        }
      }

      # Coefficient correlation matrix
      if (isTRUE(opts$metaregression_coefficient_correlation_matrix)) {
        for (idx_sc in seq_along(show_scopes)) {
          sc <- show_scopes[[idx_sc]]
          fit_u <- if (is_es) (sc$fit_clustered %||% sc$fit) else sc$fit
          if (is.null(fit_u)) next
          vmat <- if (is_es) fit_u$vb else fit_u$va
          if (is.null(vmat)) next
          if (is_es && !is.null(sc$bias_term)) {
            keep_m <- !(rownames(vmat) %in% sc$bias_term)
            vmat <- vmat[keep_m, keep_m, drop = FALSE]
          }
          cm <- tryCatch(stats::cov2cor(as.matrix(vmat)), error = function(e) NULL)
          if (is.null(cm)) next
          cn_lbls <- ma_format_coef_names(colnames(cm), sc$amap, data, sc$factor_safe)
          cn_keys <- paste0("c", seq_along(cn_lbls))
          cm_df <- as.data.frame(cm)
          names(cm_df) <- cn_keys
          cm_df$name <- cn_lbls
          cor_cols <- c(
            list(jaspNg::jasp_col("name", "", "string")),
            lapply(seq_along(cn_lbls), function(j) jaspNg::jasp_col(cn_keys[j], cn_lbls[j], "number"))
          )
          tid <- if (has_sg) ma_slug_id(paste0(pfx, "_cor_", sc$subgroup), prefix = "t") else paste0(pfx, "_cor_table")
          ttl <- if (has_sg) sprintf("%s Meta-Regression Correlation Matrix (%s)", lbl, sc$subgroup) else paste(lbl, "Meta-Regression Correlation Matrix")
          report$table(id = tid, title = ttl, columns = cor_cols,
                       rows = ma_df_to_rows(cm_df, c("name", cn_keys)))
        }
      }
    }
  }

  # ── Estimated Marginal Means & Contrasts (loop OUTSIDE cached step!) ────────
  if (has_es_mr && (isTRUE(opts$estimated_marginal_means_effect_size) || isTRUE(opts$contrasts_effect_size))) {
    sel_raw <- opts$estimated_marginal_means_effect_size_selected_variables %||% list()
    sel_vars <- unique(vapply(sel_raw, function(t) {
      comps <- if (is.list(t) && !is.null(t$components)) as.character(unlist(t$components)) else as.character(unlist(t))
      if (length(comps) == 1L) comps[1L] else ""
    }, character(1L)))
    sel_vars <- sel_vars[nzchar(sel_vars)]
    if (isTRUE(opts$estimated_marginal_means_effect_size_add_adjusted_estimate)) {
      sel_vars <- c("", sel_vars)
    }
    test_val <- if (isTRUE(opts$estimated_marginal_means_effect_size_test_against)) opts$estimated_marginal_means_effect_size_test_against_value else 0.0
    p_adj <- ma_p_adjust_method(opts$contrasts_effect_size_p_value_adjustment)

    for (v_orig in sel_vars) {
      emm_all <- list()
      con_all <- list()
      for (sc in show_scopes) {
        if (!is.null(sc$error)) next
        er <- ma_compute_emm_for_var_step(
          sc, v_orig,
          opts$estimated_marginal_means_effect_size_sd_factor_covariates,
          ci_level, test_val, t_name, p_adj
        )
        if (!is.null(er$error)) next
        if (nrow(er$emm) > 0L) {
          er$emm$subgroup <- sc$subgroup
          emm_all[[length(emm_all) + 1L]] <- er$emm
        }
        if (nrow(er$contrasts) > 0L) {
          er$contrasts$subgroup <- sc$subgroup
          con_all[[length(con_all) + 1L]] <- er$contrasts
        }
      }
      v_disp <- if (nzchar(v_orig)) ma_display_name(data, v_orig) else "Adjusted Estimate"
      v_slug <- if (nzchar(v_orig)) ma_slug_id(v_disp, prefix = "emm") else "emm_adjusted"

      if (isTRUE(opts$estimated_marginal_means_effect_size) && length(emm_all) > 0L) {
        edf <- ma_safe_rbind(emm_all)
        ec <- list(jaspNg::jasp_col("level", "Level", "string"))
        if (has_sg) ec[[length(ec) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
        ec[[length(ec) + 1L]] <- jaspNg::jasp_col("est", "Estimate", "number")
        ec <- ma_add_stat_columns(ec, include_se = isTRUE(opts$standard_errors),
                                  include_ci = isTRUE(opts$confidence_intervals),
                                  include_pi = show_pi, ci_level = ci_level, transformed = transformed)
        if (isTRUE(opts$estimated_marginal_means_effect_size_test_against)) {
          ec[[length(ec) + 1L]] <- jaspNg::jasp_col("stat", if (is_f_test) "t" else "z", "number")
          ec[[length(ec) + 1L]] <- jaspNg::jasp_col("pval", "p", "pvalue")
        }
        report$table(id = v_slug, title = sprintf("Estimated Marginal Means: %s", v_disp),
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
        cc[[length(cc) + 1L]] <- jaspNg::jasp_col("stat", if (is_f_test) "t" else "z", "number")
        cc[[length(cc) + 1L]] <- jaspNg::jasp_col("pval", "p", "pvalue")
        report$table(
          id        = paste0("con_", v_slug),
          title     = sprintf("Contrasts: %s", v_disp),
          columns   = cc,
          rows      = ma_df_to_rows(cdf, vapply(cc, `[[`, character(1L), "key")),
          footnotes = c(sprintf("P-value adjustment: %s.", ma_p_adjust_label(opts$contrasts_effect_size_p_value_adjustment)))
        )
      }
    }
  }

  # ── Forest Plot ─────────────────────────────────────────────────────────────
  want_forest <- isTRUE(opts$forest_plot_study_information) ||
    isTRUE(opts$forest_plot_model_information) ||
    (has_es_mr && isTRUE(opts$forest_plot_estimated_marginal_means))
  if (want_forest) {
    lbl_col <- if (ma_nonempty_str(opts$study_labels) && opts$study_labels %in% data$columns) opts$study_labels else NULL
    lbl_sel <- intersect(opts$forest_plot_study_information_selected_variables %||% character(0), data$columns)
    color_col <- if (ma_nonempty_str(opts$forest_plot_mapping_color) && opts$forest_plot_mapping_color %in% data$columns) opts$forest_plot_mapping_color else NULL
    aux_cols <- unique(c(lbl_col, lbl_sel, color_col))
    aux_df <- if (length(aux_cols) > 0L) data$select(aux_cols)$to_data_frame(include_row_id = TRUE) else NULL

    ref_lines <- numeric(0)
    if (isTRUE(opts$forest_plot_auxiliary_add_vertical_line))  ref_lines <- c(ref_lines, opts$forest_plot_auxiliary_add_vertical_line_value)
    if (isTRUE(opts$forest_plot_auxiliary_add_vertical_line2)) ref_lines <- c(ref_lines, opts$forest_plot_auxiliary_add_vertical_line_value2)
    if (length(ref_lines) == 0L) ref_lines <- 0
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
    eff_lbl <- if (ma_nonempty_str(opts$forest_plot_auxiliary_effect_label)) opts$forest_plot_auxiliary_effect_label else "Effect Size"
    if (transformed && identical(eff_lbl, "Effect Size")) eff_lbl <- paste0("Effect Size (", ma_transform_label(t_name), ")")

    z_ci <- stats::qnorm(0.5 + ci_level / 2)
    z_ci2 <- stats::qnorm(0.5 + ma_ci_level(opts$forest_plot_study_information_secondary_confidence_interval_level %||% 0.89) / 2)

    for (sc in show_scopes) {
      if (is.null(sc$fit)) next
      f <- sc$fit
      rows_parts <- list()

      if (isTRUE(opts$forest_plot_study_information)) {
        yi <- as.numeric(f$yi)
        vi <- as.numeric(f$vi)
        se <- sqrt(pmax(0, vi))
        wts <- tryCatch(as.numeric(stats::weights(f, type = if (isTRUE(sc$is_mv)) "diagonal" else "default")),
                        error = function(e) ifelse(vi > 0, 1 / vi, 1))
        if (length(wts) != length(yi)) wts <- ifelse(vi > 0, 1 / vi, 1)

        # Study labels from study_labels or selected variables
        s_lbls <- sprintf("Study %d", seq_along(yi))
        if (!is.null(aux_df) && length(sc$row_ids) == length(yi)) {
          m_idx <- match(sc$row_ids, as.integer(aux_df[["__row_id"]]))
          use_l <- if (length(lbl_sel) > 0L) lbl_sel else lbl_col
          if (length(use_l) > 0L) {
            s_lbls <- vapply(m_idx, function(ri) {
              if (is.na(ri)) return("")
              vals <- as.character(unlist(aux_df[ri, use_l, drop = FALSE]))
              vals <- vals[!is.na(vals) & nzchar(trimws(vals))]
              if (length(vals) > 0L) paste(vals, collapse = " | ") else ""
            }, character(1L))
            emp <- !nzchar(s_lbls)
            if (any(emp)) s_lbls[emp] <- sprintf("Study %d", which(emp))
          }
        }

        st_part <- data.frame(
          label     = s_lbls,
          est       = ma_apply_transform(yi, t_name),
          l_ci      = ma_apply_transform(yi - z_ci * se, t_name),
          u_ci      = ma_apply_transform(yi + z_ci * se, t_name),
          l_pi      = rep(NA_real_, length(yi)),
          u_pi      = rep(NA_real_, length(yi)),
          weight    = wts,
          kind      = rep("study", length(yi)),
          `_row_id` = sc$row_ids,
          check.names = FALSE,
          stringsAsFactors = FALSE
        )
        if (isTRUE(opts$forest_plot_study_information_secondary_confidence_interval)) {
          st_part$l_ci2 <- ma_apply_transform(yi - z_ci2 * se, t_name)
          st_part$u_ci2 <- ma_apply_transform(yi + z_ci2 * se, t_name)
        }
        if (isTRUE(opts$forest_plot_study_information_predicted_effects)) {
          pr_st <- tryCatch(as.numeric(stats::fitted(f)), error = function(e) rep(NA_real_, length(yi)))
          st_part$pred <- ma_apply_transform(pr_st, t_name)
        }
        if (!is.null(color_col) && !is.null(aux_df)) {
          m_idx <- match(sc$row_ids, as.integer(aux_df[["__row_id"]]))
          st_part$group <- ma_to_factor(aux_df[[color_col]][m_idx])
        }
        rows_parts[[length(rows_parts) + 1L]] <- st_part
      }

      if (isTRUE(opts$forest_plot_model_information) && isTRUE(opts$forest_plot_effect_size_pooled_estimate)) {
        pe <- .ma_extract_pooled_effect(sc, ci_level = ci_level, transform_name = t_name)
        if (!is.null(pe)) {
          rows_parts[[length(rows_parts) + 1L]] <- data.frame(
            label  = if (identical(analysis_type, "waapWls") && !is.null(sc$selected_model)) sprintf("Pooled (%s)", toupper(sc$selected_model))
                     else if (identical(analysis_type, "petPeese") && !is.null(sc$selected_model)) sprintf("Adjusted (%s)", toupper(sc$selected_model))
                     else "Pooled Estimate",
            est    = pe$est,
            l_ci   = pe$l_ci,
            u_ci   = pe$u_ci,
            l_pi   = if (isTRUE(opts$forest_plot_prediction_intervals) && show_pi) pe$l_pi else NA_real_,
            u_pi   = if (isTRUE(opts$forest_plot_prediction_intervals) && show_pi) pe$u_pi else NA_real_,
            weight = NA_real_,
            kind   = "estimate",
            `_row_id` = NA_integer_,
            check.names = FALSE,
            stringsAsFactors = FALSE
          )
        }
      }

      fp_df <- ma_safe_rbind(rows_parts)
      if (nrow(fp_df) > 0L) {
        p_spec <- ma_plot_forest(
          rows_df         = fp_df,
          effect_label    = eff_lbl,
          digits          = opts$forest_plot_auxiliary_digits %||% 2L,
          show_weights    = isTRUE(opts$forest_plot_study_information_study_weights),
          show_right_text = isTRUE(opts$forest_plot_estimates_and_confidence_intervals),
          ref_lines       = ref_lines,
          xlim            = xlim,
          ticks           = ticks,
          color_title     = if (!is.null(color_col)) ma_display_name(data, color_col) else NULL,
          palette         = opts$color_palette %||% "colorblind"
        )
        p_id  <- if (has_sg) ma_slug_id(sc$subgroup, prefix = "forest_plot") else "forest_plot"
        p_ttl <- if (has_sg) sprintf("Forest Plot (%s)", sc$subgroup) else "Forest Plot"
        report$plot(id = p_id, title = p_ttl, spec = p_spec)
      }
    }
  }

  # ── Bubble Plot ─────────────────────────────────────────────────────────────
  if (has_es_mr && ma_nonempty_str(opts$bubble_plot_selected_variable)) {
    bx_orig <- opts$bubble_plot_selected_variable
    bx_disp <- ma_display_name(data, bx_orig)
    sep_line_var <- if (length(opts$bubble_plot_separate_lines %||% character(0)) > 0L) opts$bubble_plot_separate_lines[1L] else ""

    for (sc in show_scopes) {
      f <- sc$fit_clustered %||% sc$fit
      if (is.null(f) || is.null(f$formula.mods)) next
      sx <- sc$amap$to_safe[[bx_orig]]
      if (is.null(sx) || !(sx %in% names(sc$df_fit))) next

      x_vec <- sc$df_fit[[sx]]
      is_cat <- sx %in% sc$factor_safe || is.factor(x_vec)
      x_grid <- if (is_cat) jaspNg::jasp_factor_levels(x_vec) else seq(min(x_vec, na.rm = TRUE), max(x_vec, na.rm = TRUE), length.out = 50L)

      sl_safe <- if (ma_nonempty_str(sep_line_var)) sc$amap$to_safe[[sep_line_var]] else NULL
      has_sl  <- !is.null(sl_safe) && sl_safe %in% names(sc$df_fit) && !identical(sl_safe, sx)
      sl_vals <- if (has_sl) {
        sv <- sc$df_fit[[sl_safe]]
        if (sl_safe %in% sc$factor_safe || is.factor(sv)) {
          jaspNg::jasp_factor_levels(sv)
        } else {
          m <- mean(sv, na.rm = TRUE); s <- stats::sd(sv, na.rm = TRUE)
          c(m - opts$bubble_plot_sd_factor_covariates * s, m, m + opts$bubble_plot_sd_factor_covariates * s)
        }
      } else {
        list(NULL)
      }

      pred_parts <- list()
      for (slv in sl_vals) {
        mm_list <- lapply(x_grid, function(xv) {
          tmp <- sc$df_fit
          tmp[[sx]] <- if (is_cat) factor(rep(xv, nrow(tmp)), levels = levels(x_vec)) else rep(as.numeric(xv), nrow(tmp))
          if (has_sl) {
            sv <- sc$df_fit[[sl_safe]]
            tmp[[sl_safe]] <- if (is.factor(sv)) factor(rep(slv, nrow(tmp)), levels = levels(sv)) else rep(as.numeric(slv), nrow(tmp))
          }
          m_t <- stats::model.matrix(f$formula.mods, data = tmp)
          if (!is.null(f$coef.na) && length(f$coef.na) == ncol(m_t)) m_t <- m_t[, !f$coef.na, drop = FALSE]
          colMeans(m_t)
        })
        M <- do.call(rbind, mm_list)
        if (!is.null(sc$bias_term) && sc$bias_term %in% colnames(M)) M[, sc$bias_term] <- 0
        if (isTRUE(f$int.incl)) M <- M[, -1L, drop = FALSE]
        pr <- tryCatch(as.data.frame(stats::predict(f, newmods = M, level = 100 * ci_level)), error = function(e) NULL)
        if (is.null(pr)) next
        pd <- data.frame(
          x    = x_grid,
          pred = ma_apply_transform(as.numeric(pr$pred), t_name),
          l_ci = ma_apply_transform(as.numeric(pr$ci.lb), t_name),
          u_ci = ma_apply_transform(as.numeric(pr$ci.ub), t_name),
          l_pi = if ("pi.lb" %in% names(pr)) ma_apply_transform(as.numeric(pr$pi.lb), t_name) else NA_real_,
          u_pi = if ("pi.ub" %in% names(pr)) ma_apply_transform(as.numeric(pr$pi.ub), t_name) else NA_real_,
          stringsAsFactors = FALSE
        )
        if (has_sl) pd$line_group <- if (is.numeric(slv)) sprintf("%.2f", slv) else as.character(slv)
        pred_parts[[length(pred_parts) + 1L]] <- pd
      }
      pred_df <- ma_safe_rbind(pred_parts)
      if (nrow(pred_df) > 0L) {
        wts <- if (identical(opts$bubble_plot_bubbles_size, "equal")) rep(1, length(f$yi)) else 1 / pmax(1e-12, as.numeric(f$vi))
        st_b <- data.frame(
          x         = if (is_cat) as.character(x_vec) else as.numeric(x_vec),
          y         = ma_apply_transform(as.numeric(f$yi), t_name),
          weight    = wts,
          `_row_id` = sc$row_ids,
          check.names = FALSE,
          stringsAsFactors = FALSE
        )
        if (has_sl && (sl_safe %in% sc$factor_safe || is.factor(sc$df_fit[[sl_safe]]))) {
          st_b$line_group <- as.character(sc$df_fit[[sl_safe]])
        }
        b_spec <- ma_plot_bubble(
          studies_df       = st_b,
          pred_df          = pred_df,
          x_label          = bx_disp,
          y_label          = if (transformed) paste0("Effect Size (", ma_transform_label(t_name), ")") else "Effect Size",
          is_categorical   = is_cat,
          x_order          = if (is_cat) x_grid else NULL,
          line_group_title = if (has_sl) ma_display_name(data, sep_line_var) else NULL,
          show_bubbles     = isTRUE(opts$bubble_plot_bubbles),
          show_ci          = isTRUE(opts$bubble_plot_confidence_intervals),
          show_pi          = isTRUE(opts$bubble_plot_prediction_intervals) && show_pi,
          ci_opacity       = opts$bubble_plot_confidence_intervals_transparency %||% 0.3,
          pi_opacity       = opts$bubble_plot_prediction_intervals_transparency %||% 0.1,
          bubble_opacity   = opts$bubble_plot_bubbles_transparency %||% 0.85,
          legend_pos       = opts$bubble_plot_legend_position %||% "right",
          palette          = opts$color_palette %||% "colorblind"
        )
        b_id  <- if (has_sg) ma_slug_id(paste0("bubble_", sc$subgroup), prefix = "p") else "bubble_plot"
        b_ttl <- if (has_sg) sprintf("Bubble Plot: %s (%s)", bx_disp, sc$subgroup) else sprintf("Bubble Plot: %s", bx_disp)
        report$plot(id = b_id, title = b_ttl, spec = b_spec)
      }
    }
  }

  # ── Diagnostics (VIF, Casewise Table, Profile Likelihood, Baujat, Residual Funnel) ─
  want_diag <- isTRUE(opts$diagnostics_variance_inflation_factor) ||
    isTRUE(opts$diagnostics_casewise_diagnostics) ||
    isTRUE(opts$diagnostics_plots_profile_likelihood) ||
    isTRUE(opts$diagnostics_plots_baujat) ||
    isTRUE(opts$diagnostics_residual_funnel)

  if (want_diag) {
    diag_list <- lapply(show_scopes, function(sc) {
      ma_compute_diagnostics_step(
        sc,
        do_casewise = isTRUE(opts$diagnostics_casewise_diagnostics) && !identical(analysis_type, "generalizedMetaAnalysis"),
        do_vif      = isTRUE(opts$diagnostics_variance_inflation_factor) && has_es_mr,
        vif_agg     = isTRUE(opts$diagnostics_variance_inflation_factor_aggregate),
        do_profile  = isTRUE(opts$diagnostics_plots_profile_likelihood) && !identical(analysis_type, "generalizedMetaAnalysis"),
        do_baujat   = isTRUE(opts$diagnostics_plots_baujat) && !identical(analysis_type, "generalizedMetaAnalysis")
      )
    })
    names(diag_list) <- names(show_scopes)

    # VIF table
    if (isTRUE(opts$diagnostics_variance_inflation_factor) && has_es_mr) {
      v_rows <- list()
      for (nm in names(show_scopes)) {
        sc <- show_scopes[[nm]]
        vt <- diag_list[[nm]]$vif_es
        if (is.null(vt) || is.null(vt$vif)) next
        vn <- ma_format_coef_names(names(vt$vif), sc$amap, data, sc$factor_safe)
        v_rows[[length(v_rows) + 1L]] <- data.frame(
          term = vn, subgroup = sc$subgroup,
          vif = as.numeric(vt$vif), sif = as.numeric(vt$sif),
          stringsAsFactors = FALSE
        )
      }
      v_df <- ma_safe_rbind(v_rows)
      if (nrow(v_df) > 0L) {
        vc <- list(jaspNg::jasp_col("term", "", "string"))
        if (has_sg) vc[[length(vc) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
        vc <- c(vc, list(jaspNg::jasp_col("vif", "VIF", "number"), jaspNg::jasp_col("sif", "SIF", "number")))
        report$table(id = "vif_table", title = "Effect Size Meta-Regression Variance Inflation",
                     columns = vc, rows = ma_df_to_rows(v_df, vapply(vc, `[[`, character(1L), "key")))
      }
    }

    # Casewise diagnostics table
    if (isTRUE(opts$diagnostics_casewise_diagnostics) && !identical(analysis_type, "generalizedMetaAnalysis")) {
      cw_rows <- list()
      for (nm in names(show_scopes)) {
        sc <- show_scopes[[nm]]
        cw <- diag_list[[nm]]$casewise
        if (is.null(cw) || !is.null(cw$error) || nrow(cw$inf) == 0L) next
        df_c <- cw$inf
        df_c$study <- sprintf("Study %d", seq_len(nrow(df_c)))
        df_c$subgroup <- sc$subgroup
        if (isTRUE(opts$diagnostics_casewise_diagnostics_show_influential_only) && "inf" %in% names(df_c)) {
          df_c <- df_c[df_c$inf == "Yes", , drop = FALSE]
        }
        if (nrow(df_c) > 0L) cw_rows[[length(cw_rows) + 1L]] <- df_c
      }
      cw_df <- ma_safe_rbind(cw_rows)
      if (nrow(cw_df) > 0L) {
        cw_cols <- list(jaspNg::jasp_col("study", "Study", "string"))
        if (has_sg) cw_cols[[length(cw_cols) + 1L]] <- jaspNg::jasp_col("subgroup", "Subgroup", "string")
        known_map <- c(rstudent = "Std. Residual", dffits = "DFFITS", cook.d = "Cook's d",
                       cov.r = "Cov. Ratio", tau.del = "\u03c4 (del)", tau2.del = "\u03c4\u00b2 (del)",
                       QE.del = "Q\u2091 (del)", hat = "Hat", weight = "Weight", inf = "Influential")
        for (kn in names(known_map)) {
          if (kn %in% names(cw_df)) {
            cw_cols[[length(cw_cols) + 1L]] <- jaspNg::jasp_col(kn, known_map[[kn]], if (kn == "inf") "string" else "number")
          }
        }
        report$table(id = "casewise_diagnostics_table", title = "Casewise Diagnostics",
                     columns = cw_cols, rows = ma_df_to_rows(cw_df, vapply(cw_cols, `[[`, character(1L), "key")))
      }
    }

    # Profile likelihood plot
    if (isTRUE(opts$diagnostics_plots_profile_likelihood)) {
      for (nm in names(show_scopes)) {
        sc <- show_scopes[[nm]]
        prs <- diag_list[[nm]]$profile
        if (is.null(prs) || length(prs) == 0L) next
        multi_comp <- length(prs) > 1L
        for (pi in seq_along(prs)) {
          pr <- prs[[pi]]
          x_vec <- pr$x %||% pr$tau2 %||% pr$sigma2 %||% pr$rho %||% pr$gamma2 %||% pr[[1L]]
          ll_vec <- pr$ll
          if (is.null(x_vec) || is.null(ll_vec)) next
          mle_x <- if (!is.null(pr$vc)) as.numeric(pr$vc[1L]) else sc$fit$tau2
          max_ll <- if (!is.null(pr$maxll)) as.numeric(pr$maxll[1L]) else max(as.numeric(ll_vec), na.rm = TRUE)
          x_lbl <- if (is.character(pr$x_label) && nzchar(pr$x_label[1L])) pr$x_label[1L] else "\u03c4\u00b2 Value"
          comp_lbl <- if (is.character(pr$comp_label) && nzchar(pr$comp_label[1L])) pr$comp_label[1L] else sprintf("Component %d", pi)
          ps <- ma_plot_profile_likelihood(
            data.frame(x = as.numeric(x_vec), ll = as.numeric(ll_vec)),
            mle_x   = mle_x,
            max_ll  = max_ll,
            x_label = x_lbl,
            y_label = "Profile Likelihood"
          )
          pid <- if (!has_sg && !multi_comp) {
            "profile_likelihood_plot"
          } else if (!has_sg && multi_comp) {
            ma_slug_id(paste0("profile_likelihood_", pi), prefix = "p")
          } else if (has_sg && !multi_comp) {
            ma_slug_id(paste0("profile_likelihood_", sc$subgroup), prefix = "p")
          } else {
            ma_slug_id(paste0("profile_likelihood_", sc$subgroup, "_", pi), prefix = "p")
          }
          ptitle <- if (!has_sg && !multi_comp) {
            "Profile Likelihood Plot"
          } else if (!has_sg && multi_comp) {
            sprintf("Profile Likelihood Plot (%s)", comp_lbl)
          } else if (has_sg && !multi_comp) {
            sprintf("Profile Likelihood Plot (%s)", sc$subgroup)
          } else {
            sprintf("Profile Likelihood Plot (%s - %s)", sc$subgroup, comp_lbl)
          }
          report$plot(id = pid, title = ptitle, spec = ps)
        }
      }
    }

    # Baujat plot
    if (isTRUE(opts$diagnostics_plots_baujat)) {
      bj_lbl_col <- if (ma_nonempty_str(opts$study_labels) && opts$study_labels %in% data$columns) opts$study_labels else NULL
      bj_lbl_df  <- if (!is.null(bj_lbl_col)) data$select(bj_lbl_col)$to_data_frame(include_row_id = TRUE) else NULL
      for (nm in names(show_scopes)) {
        sc <- show_scopes[[nm]]
        bj <- diag_list[[nm]]$baujat
        if (is.null(bj) || nrow(bj) == 0L) next
        rids_bj <- sc$row_ids[seq_len(nrow(bj))]
        bj_labels <- sprintf("Study %d", bj$ids)
        if (!is.null(bj_lbl_df) && length(rids_bj) == nrow(bj)) {
          m_idx <- match(rids_bj, as.integer(bj_lbl_df[["__row_id"]]))
          raw_l <- ifelse(is.na(m_idx), "", trimws(as.character(bj_lbl_df[[bj_lbl_col]][m_idx])))
          ok_l  <- !is.na(raw_l) & nzchar(raw_l)
          bj_labels[ok_l] <- raw_l[ok_l]
        }
        bj$label <- bj_labels
        bj[["_row_id"]] <- rids_bj
        bs <- ma_plot_baujat(bj, show_labels = TRUE)
        pid <- if (has_sg) ma_slug_id(paste0("baujat_", sc$subgroup), prefix = "p") else "baujat_plot"
        report$plot(id = pid, title = if (has_sg) sprintf("Baujat Plot (%s)", sc$subgroup) else "Baujat Plot", spec = bs)
      }
    }

    # Residual funnel plot (matches metafor::funnel.rma(type = "rstandard"): rstandard$resid vs rstandard$se)
    if (isTRUE(opts$diagnostics_residual_funnel)) {
      for (sc in show_scopes) {
        f <- sc$fit
        if (is.null(f)) next
        rs <- tryCatch(stats::rstandard(f), error = function(e) NULL)
        r_vals <- if (!is.null(rs) && !is.null(rs$resid)) as.numeric(rs$resid) else tryCatch(as.numeric(stats::resid(f)), error = function(e) NULL)
        if (is.null(r_vals)) next
        se_vals <- if (!is.null(rs) && !is.null(rs$se) && length(rs$se) == length(r_vals) && any(is.finite(rs$se))) {
          as.numeric(rs$se)
        } else {
          tau2_v <- if (ma_is_finite_scalar(f$tau2)) max(0, as.numeric(f$tau2)) else 0
          sqrt(pmax(0, as.numeric(f$vi) + tau2_v))
        }
        st_rf <- data.frame(yi = r_vals, sei = se_vals, `_row_id` = sc$row_ids, check.names = FALSE)
        rf_spec <- ma_plot_funnel(
          studies_df   = st_rf,
          funnels      = list(list(mu = 0, tau = 0, levels = c(0.90, 0.95, 0.99), fill = TRUE, line_type = "solid")),
          effect_label = "Residual Value",
          se_label     = "Standard Error"
        )
        pid <- if (has_sg) ma_slug_id(paste0("res_funnel_", sc$subgroup), prefix = "p") else "residual_funnel_plot"
        report$plot(id = pid, title = if (has_sg) sprintf("Residual Funnel Plot (%s)", sc$subgroup) else "Residual Funnel Plot", spec = rf_spec)
      }
    }
  }

  # ── Computed Column Exports ─────────────────────────────────────────────────
  export_scopes <- if (has_sg) scope_fits[names(scope_fits) != "__fullDataset"] else scope_fits
  pfx_str <- if (isTRUE(opts$export_column_prefix) && ma_nonempty_str(opts$export_column_prefix_value)) {
    paste0(trimws(opts$export_column_prefix_value), ": ")
  } else {
    ""
  }
  emit_vec_col <- function(key, label, fn_extract) {
    vals_by_rid <- numeric(0)
    rids_all <- integer(0)
    for (sc in export_scopes) {
      if (is.null(sc$fit)) next
      v <- tryCatch(fn_extract(sc), error = function(e) NULL)
      if (!is.null(v) && length(v) == length(sc$row_ids)) {
        vals_by_rid <- c(vals_by_rid, as.numeric(v))
        rids_all <- c(rids_all, as.integer(sc$row_ids))
      }
    }
    if (length(rids_all) == 0L) return(invisible(NULL))
    base_rids <- all_row_ids %||% rids_all
    out_v <- rep(NA_real_, length(base_rids))
    pos <- match(rids_all, base_rids)
    ok <- !is.na(pos)
    out_v[pos[ok]] <- vals_by_rid[ok]
    jaspNg::jasp_emit_output_column(
      report = report, target = data, key = key, name = label,
      values = out_v, row_ids = base_rids, column_type = "scale",
      prefix = if (nzchar(pfx_str)) pfx_str else NULL
    )
  }

  if (isTRUE(opts$export_residuals_raw))          emit_vec_col("resid_raw",   "Residuals: Raw",          function(sc) stats::resid(sc$fit))
  if (isTRUE(opts$export_residuals_pearson))      emit_vec_col("resid_pears", "Residuals: Pearson",      function(sc) stats::resid(sc$fit, type = "pearson"))
  if (isTRUE(opts$export_residuals_standardized)) emit_vec_col("resid_std",   "Residuals: Standardized", function(sc) stats::rstandard(sc$fit)$z)
  if (isTRUE(opts$export_residuals_studentized))  emit_vec_col("resid_stud",  "Residuals: Studentized",  function(sc) stats::rstudent(sc$fit)$z)
  if (isTRUE(opts$export_predicted_values))       emit_vec_col("pred_vals",   "Predicted Values: Estimate", function(sc) stats::fitted(sc$fit))
  if (isTRUE(opts$export_true_effect_estimates))  emit_vec_col("blups",       "True Effect Estimates (BLUPs): Estimate", function(sc) metafor::blup(sc$fit)$pred)
  if (isTRUE(opts$export_weights))                emit_vec_col("weights",     "Weights",                 function(sc) stats::weights(sc$fit))

  # Optional output_dataset for computed working VCOV matrix (no disk I/O!)
  if (is_mv && isTRUE(opts$variance_covariance_matrix_save_computed_variance_covariance_matrix)) {
    v_mat <- scope_fits[[1L]]$V_mat
    if (!is.null(v_mat)) {
      v_df <- as.data.frame(v_mat, check.names = FALSE)
      names(v_df) <- paste0("V", seq_len(ncol(v_df)))
      title_v <- if (ma_nonempty_str(opts$variance_covariance_matrix_output_title)) opts$variance_covariance_matrix_output_title else "Computed Variance-Covariance Matrix"
      report$output_dataset(key = "computed_vcov", title = title_v, data = v_df)
    }
  }

  # Optional reproducible Metafor R Code
  if (isTRUE(opts$show_metafor_r_code) && ma_nonempty_str(r_code_text)) {
    report$text(id = "metafor_r_code", title = "Metafor R Code", content = paste0("```r\n", r_code_text, "\n```"))
  }

  report
}
