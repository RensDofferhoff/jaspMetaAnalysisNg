# Effect Size Aggregation (`EffectSizeAggregation` -> `meta_analysis_effect_size_aggregation`)
# Ported from jaspMetaAnalysis PR #506 (`effectsizeaggregation.R`).
# Uses `input_mode = "multi"` so optional precomputed/construct correlation matrices
# are supplied via NEO dataset slots with zero host disk I/O.

EffectSizeAggregationOptions <- do.call(
  jaspNg::jasp_options,
  c(
    list(
      effect_size                               = jaspNg::opt_var(default = NULL),
      effect_size_standard_error                = jaspNg::opt_var(default = NULL),
      cluster                                   = jaspNg::opt_var(default = NULL),
      show_metafor_r_code                       = jaspNg::opt_bool(default = FALSE, alias = "showMetaforRCode"),
      compute_sampling_variance                 = jaspNg::opt_bool(default = FALSE),
      weighted                                  = jaspNg::opt_bool(default = TRUE),
      add_cluster_size                          = jaspNg::opt_bool(default = FALSE),
      aggregated_column_names_effect_size       = jaspNg::opt_string(default = "aggregated effect size"),
      aggregated_column_names_standard_error    = jaspNg::opt_string(default = "aggregated standard error"),
      aggregated_column_names_sampling_variance = jaspNg::opt_string(default = "aggregated sampling variance"),
      aggregated_column_names_cluster_size      = jaspNg::opt_string(default = "cluster size")
    ),
    ma_opts_multivariate_section(default_type = "simple")
  )
)

#' Shared working VCOV matrix builder (used by EffectSizeAggregation,
#' ClassicalMetaAnalysisMultilevelMultivariate, WaapWls, and PetPeese).
ma_build_vcov_matrix <- function(df, vi_vec, opts_plain, slots = list(),
                                 keep_mask = NULL, alias_map = NULL) {
  vtype <- as.character(opts_plain$variance_covariance_matrix_type %||% "correlationMatrix")[1L]
  messages <- character(0)

  if (identical(vtype, "precomputed")) {
    slot_ds <- jaspNg::jasp_resolve_dataset(slots, slot = "varianceCovarianceMatrix", fallback_first = FALSE)
    if (is.null(slot_ds)) {
      return(list(V = NULL, ready = FALSE,
                  messages = c("Bind a dataset to the 'varianceCovarianceMatrix' slot for a precomputed variance-covariance matrix.")))
    }
    V <- ma_read_matrix_slot(slot_ds, cols = opts_plain$variance_covariance_matrix_columns %||% character(0),
                             named = FALSE, check_square = TRUE)
    if (is.null(V)) {
      return(list(V = NULL, ready = FALSE, messages = c("The 'varianceCovarianceMatrix' dataset slot has no numeric columns.")))
    }
    if (!is.null(keep_mask) && nrow(V) == length(keep_mask)) {
      V <- V[keep_mask, keep_mask, drop = FALSE]
    }
    if (nrow(V) != nrow(df)) {
      jaspNg::jasp_validation_error(sprintf(
        "Precomputed variance-covariance matrix dimension (%d x %d) does not match complete observations (%d).",
        nrow(V), ncol(V), nrow(df)
      ))
    }
    if (isTRUE(opts_plain$variance_covariance_matrix_force_positive_definiteness)) {
      ev <- eigen(V, symmetric = TRUE, only.values = TRUE)$values
      if (any(ev <= .Machine$double.eps)) {
        V <- as.matrix(Matrix::nearPD(V, corr = FALSE)$mat)
      }
    }
    if (isTRUE(opts_plain$variance_covariance_matrix_check_positive_definiteness)) {
      ev <- eigen(V, symmetric = TRUE, only.values = TRUE)$values
      if (any(ev <= .Machine$double.eps)) {
        jaspNg::jasp_validation_error("The supplied variance-covariance matrix is not positive definite.")
      }
    }
    return(list(V = V, ready = TRUE, messages = messages))
  }

  work_df <- df
  work_df$.ma_vi <- as.numeric(vi_vec)
  map_col <- function(col) {
    if (!ma_nonempty_str(col)) return(NULL)
    if (!is.null(alias_map) && col %in% names(alias_map$to_safe)) {
      sc <- alias_map$to_safe[[col]]
      if (sc %in% names(work_df)) return(sc)
    }
    if (col %in% names(work_df)) col else NULL
  }

  if (identical(vtype, "correlationMatrix")) {
    cl_col <- map_col(opts_plain$variance_covariance_matrix_cluster)
    r_cols <- vapply(opts_plain$variance_covariance_matrix_correlation_matrix %||% character(0),
                     function(x) map_col(x) %||% "", character(1L))
    r_cols <- r_cols[nzchar(r_cols)]
    if (is.null(cl_col) || length(r_cols) == 0L) {
      if (is.null(cl_col) && length(r_cols) > 0L) messages <- c(messages, "Please provide a clustering variable for the correlation matrix.")
      if (!is.null(cl_col) && length(r_cols) == 0L) messages <- c(messages, "Please provide correlation matrix variables.")
      return(list(V = NULL, ready = FALSE, messages = messages))
    }
    vargs <- list(
      vi      = as.name(".ma_vi"),
      rvars   = as.call(c(quote(c), lapply(r_cols, as.name))),
      cluster = as.name(cl_col),
      data    = work_df,
      checkpd = isTRUE(opts_plain$variance_covariance_matrix_check_positive_definiteness),
      nearpd  = isTRUE(opts_plain$variance_covariance_matrix_force_positive_definiteness)
    )
    sub_col <- map_col(opts_plain$variance_covariance_matrix_subcluster)
    if (!is.null(sub_col)) vargs$subgroup <- as.name(sub_col)
    V <- tryCatch(do.call(metafor::vcalc, vargs), error = function(e) {
      jaspNg::jasp_validation_error(sprintf("Error computing variance-covariance matrix: %s", conditionMessage(e)))
    })
    return(list(V = as.matrix(V), ready = TRUE, messages = messages))
  }

  if (identical(vtype, "constructsGroupsTimes")) {
    cl_col <- map_col(opts_plain$variance_covariance_matrix_cluster)
    obs_col <- map_col(opts_plain$variance_covariance_matrix_construct)
    typ_col <- map_col(opts_plain$variance_covariance_matrix_construct_type)
    t1_col  <- map_col(opts_plain$variance_covariance_matrix_time1)
    t2_col  <- map_col(opts_plain$variance_covariance_matrix_time2)
    g1_col  <- map_col(opts_plain$variance_covariance_matrix_group1)
    g2_col  <- map_col(opts_plain$variance_covariance_matrix_group2)
    w1_col  <- map_col(opts_plain$variance_covariance_matrix_group_size1)
    w2_col  <- map_col(opts_plain$variance_covariance_matrix_group_size2)
    sub_col <- map_col(opts_plain$variance_covariance_matrix_subcluster)

    has_any_spec <- !is.null(obs_col) || !is.null(typ_col) || !is.null(t1_col) || !is.null(g1_col)
    if (is.null(cl_col) || !has_any_spec) {
      if (is.null(cl_col) && has_any_spec) messages <- c(messages, "Please provide a clustering variable for the variance-covariance matrix.")
      return(list(V = NULL, ready = FALSE, messages = messages))
    }

    vargs <- list(
      vi      = as.name(".ma_vi"),
      cluster = as.name(cl_col),
      data    = work_df,
      checkpd = isTRUE(opts_plain$variance_covariance_matrix_check_positive_definiteness),
      nearpd  = isTRUE(opts_plain$variance_covariance_matrix_force_positive_definiteness)
    )
    if (!is.null(sub_col)) vargs$subgroup <- as.name(sub_col)

    rho1 <- NULL
    if (!is.null(obs_col)) {
      vargs$obs <- as.name(obs_col)
      if (identical(opts_plain$variance_covariance_matrix_construct_correlation_matrix, "correlationMatrix")) {
        rmat <- ma_read_matrix_slot(jaspNg::jasp_resolve_dataset(slots, slot = "constructCorrelationMatrix", fallback_first = FALSE),
                                    cols = opts_plain$construct_correlation_matrix_columns %||% character(0),
                                    named = TRUE, check_square = TRUE)
        if (is.null(rmat)) {
          return(list(V = NULL, ready = FALSE, messages = c("Bind a dataset to the 'constructCorrelationMatrix' slot.")))
        }
        rho1 <- rmat
      } else {
        rho1 <- as.numeric(opts_plain$variance_covariance_matrix_construct_correlation_matrix_value %||% 0)
        if (rho1 == 0) messages <- c(messages, "Construct correlation is 0 (no dependency adjustment between constructs).")
      }
      vargs$rho <- rho1
    }

    if (!is.null(typ_col)) {
      vargs$type <- as.name(typ_col)
      if (identical(opts_plain$variance_covariance_matrix_construct_type_correlation_matrix, "correlationMatrix")) {
        rmat2 <- ma_read_matrix_slot(jaspNg::jasp_resolve_dataset(slots, slot = "constructTypeCorrelationMatrix", fallback_first = FALSE),
                                     cols = opts_plain$construct_type_correlation_matrix_columns %||% character(0),
                                     named = TRUE, check_square = TRUE)
        if (is.null(rmat2)) {
          return(list(V = NULL, ready = FALSE, messages = c("Bind a dataset to the 'constructTypeCorrelationMatrix' slot.")))
        }
        rho2 <- rmat2
      } else {
        rho2 <- as.numeric(opts_plain$variance_covariance_matrix_construct_type_correlation_matrix_value %||% 0)
      }
      vargs$rho <- if (!is.null(vargs$rho)) list(vargs$rho, rho2) else rho2
    }

    if (!is.null(t1_col)) {
      vargs$time1 <- as.name(t1_col)
      if (!is.null(t2_col)) vargs$time2 <- as.name(t2_col)
      vargs$phi <- as.numeric(opts_plain$variance_covariance_matrix_time_lag1_correlation %||% 0)
    }

    if (!is.null(g1_col)) {
      vargs$grp1 <- as.name(g1_col)
      if (!is.null(w1_col)) vargs$w1 <- as.name(w1_col)
      if (!is.null(g2_col)) {
        vargs$grp2 <- as.name(g2_col)
        if (!is.null(w2_col)) vargs$w2 <- as.name(w2_col)
      }
    }

    V <- tryCatch(do.call(metafor::vcalc, vargs), error = function(e) {
      jaspNg::jasp_validation_error(sprintf("Error computing variance-covariance matrix: %s", conditionMessage(e)))
    })
    return(list(V = as.matrix(V), ready = TRUE, messages = messages))
  }

  list(V = NULL, ready = FALSE, messages = messages)
}

esa_aggregate_step <- jaspNg::jasp_step(cache = "auto", max_rows = 500000L) %jasp%
  function(view, es_col, se_col, cl_col, weighted, add_k, opts_plain, slots_list) {
    df_full <- view$to_data_frame(include_row_id = TRUE)
    all_rids <- as.integer(df_full[["__row_id"]])
    df_full[["__row_id"]] <- NULL
    n_total <- nrow(df_full)

    # Alias columns safely for CRAN metafor
    amap <- ma_alias_map(names(df_full), prefix = "c")
    df_safe <- ma_rename_to_safe(df_full, amap)
    s_es <- amap$to_safe[[es_col]]
    s_se <- amap$to_safe[[se_col]]
    s_cl <- amap$to_safe[[cl_col]]

    df_safe[[s_es]] <- ma_to_numeric(df_safe[[s_es]])
    df_safe[[s_se]] <- ma_to_numeric(df_safe[[s_se]])
    cl_lvls <- jaspNg::jasp_factor_levels(df_safe[[s_cl]])
    df_safe[[s_cl]] <- ma_to_factor(df_safe[[s_cl]], levels = cl_lvls)

    # Determine complete-case columns
    vtype <- as.character(opts_plain$variance_covariance_matrix_type %||% "simple")[1L]
    s_struct <- as.character(opts_plain$variance_covariance_matrix_simple_structure %||% "ID")[1L]
    omit_cols <- c(s_es, s_se, s_cl)
    if (identical(vtype, "simple")) {
      if (s_struct %in% c("CAR", "CS+CAR", "CS*CAR") && ma_nonempty_str(opts_plain$variance_covariance_matrix_simple_autoregressive_time)) {
        tc <- amap$to_safe[[opts_plain$variance_covariance_matrix_simple_autoregressive_time]]
        if (!is.null(tc)) {
          df_safe[[tc]] <- ma_to_numeric(df_safe[[tc]])
          omit_cols <- c(omit_cols, tc)
        }
      }
      if (identical(s_struct, "CS*CAR") && ma_nonempty_str(opts_plain$variance_covariance_matrix_simple_compound_symmetry_construct)) {
        cc <- amap$to_safe[[opts_plain$variance_covariance_matrix_simple_compound_symmetry_construct]]
        if (!is.null(cc)) omit_cols <- c(omit_cols, cc)
      }
    }

    keep <- stats::complete.cases(df_safe[, unique(omit_cols), drop = FALSE])
    n_omitted <- as.integer(sum(!keep))
    df_clean <- df_safe[keep, , drop = FALSE]
    clean_rids <- all_rids[keep]
    clean_pos  <- which(keep)

    if (nrow(df_clean) < 2L) {
      jaspNg::jasp_validation_error("At least 2 complete observations are required for effect size aggregation.")
    }
    if (any(!is.finite(df_clean[[s_es]])) || any(!is.finite(df_clean[[s_se]]))) {
      jaspNg::jasp_validation_error("Effect sizes and standard errors must be finite.")
    }
    if (any(df_clean[[s_se]] <= 0)) {
      jaspNg::jasp_validation_error("All standard errors must be strictly positive.")
    }

    vi <- df_clean[[s_se]]^2
    dat <- metafor::escalc(measure = "GEN", yi = df_clean[[s_es]], vi = vi, data = df_clean)
    agg_args <- list(
      x        = dat,
      cluster  = df_clean[[s_cl]],
      weighted = isTRUE(weighted),
      na.rm    = TRUE,
      addk     = isTRUE(add_k)
    )

    vcov_messages <- character(0)
    V_mat <- NULL

    if (identical(vtype, "simple")) {
      uses_cs  <- s_struct %in% c("CS", "CS+CAR", "CS*CAR")
      uses_car <- s_struct %in% c("CAR", "CS+CAR", "CS*CAR")
      rho <- as.numeric(opts_plain$variance_covariance_matrix_simple_compound_symmetry_within_cluster_correlation %||% 0)
      phi <- as.numeric(opts_plain$variance_covariance_matrix_simple_autoregressive_lag1_correlation %||% 0)
      if (uses_cs && rho == 0) {
        vcov_messages <- c(vcov_messages, "The within-cluster correlation is set to 0 (no dependency adjustment within clusters).")
      }
      if (uses_car) {
        t_orig <- opts_plain$variance_covariance_matrix_simple_autoregressive_time
        if (!ma_nonempty_str(t_orig) || is.null(amap$to_safe[[t_orig]])) {
          return(list(ready = FALSE, n_total = n_total, n_clean = nrow(df_clean), n_omitted = n_omitted,
                      messages = c(vcov_messages, "Please provide a time variable for autoregressive correlation structures."),
                      all_rids = all_rids))
        }
        agg_args$time <- df_clean[[amap$to_safe[[t_orig]]]]
        if (phi == 0) vcov_messages <- c(vcov_messages, "The lag-1 correlation is set to 0.")
      }
      if (identical(s_struct, "CS*CAR")) {
        c_orig <- opts_plain$variance_covariance_matrix_simple_compound_symmetry_construct
        if (!ma_nonempty_str(c_orig) || is.null(amap$to_safe[[c_orig]])) {
          return(list(ready = FALSE, n_total = n_total, n_clean = nrow(df_clean), n_omitted = n_omitted,
                      messages = c(vcov_messages, "Please provide a construct variable for CS*CAR correlation structure."),
                      all_rids = all_rids))
        }
        agg_args$obs <- df_clean[[amap$to_safe[[c_orig]]]]
      }
      agg_args$struct <- s_struct
      agg_args$rho <- rho
      agg_args$phi <- phi
    } else {
      vres <- ma_build_vcov_matrix(df_clean, vi, opts_plain, slots = slots_list, keep_mask = keep, alias_map = amap)
      vcov_messages <- c(vcov_messages, vres$messages)
      if (!isTRUE(vres$ready) || is.null(vres$V)) {
        return(list(ready = FALSE, n_total = n_total, n_clean = nrow(df_clean), n_omitted = n_omitted,
                    messages = vcov_messages, all_rids = all_rids))
      }
      V_mat <- vres$V
      agg_args$V <- V_mat
    }

    agg_res <- tryCatch(
      do.call(metafor::aggregate.escalc, agg_args),
      error = function(e) jaspNg::jasp_validation_error(conditionMessage(e))
    )

    # Map aggregated values back to first row of each cluster in original dataset
    agg_clusters <- as.character(agg_res[[s_cl]])
    clean_clusters <- as.character(df_clean[[s_cl]])
    yi_out <- rep(NA_real_, n_total)
    vi_out <- rep(NA_real_, n_total)
    ki_out <- rep(NA_integer_, n_total)
    for (i in seq_len(nrow(agg_res))) {
      first_idx <- which(clean_clusters == agg_clusters[i])[1L]
      if (!is.na(first_idx)) {
        orig_row <- clean_pos[first_idx]
        yi_out[orig_row] <- as.numeric(agg_res$yi[i])
        vi_out[orig_row] <- as.numeric(agg_res$vi[i])
        if ("ki" %in% names(agg_res)) ki_out[orig_row] <- as.integer(agg_res$ki[i])
      }
    }

    list(
      ready         = TRUE,
      n_total       = n_total,
      n_clean       = nrow(df_clean),
      n_clusters    = nrow(agg_res),
      n_omitted     = n_omitted,
      clusters      = agg_clusters,
      agg_yi        = as.numeric(agg_res$yi),
      agg_vi        = as.numeric(agg_res$vi),
      agg_ki        = if ("ki" %in% names(agg_res)) as.integer(agg_res$ki) else rep(NA_integer_, nrow(agg_res)),
      yi_out        = yi_out,
      vi_out        = vi_out,
      ki_out        = ki_out,
      all_rids      = all_rids,
      messages      = vcov_messages,
      V_mat         = V_mat
    )
  }

#' Effect Size Aggregation analysis (`EffectSizeAggregation`).
#' @export
meta_analysis_effect_size_aggregation <- jaspNg::jasp_analysis(
  "EffectSizeAggregation",
  options    = EffectSizeAggregationOptions,
  input_mode = "multi"
) %jasp% function(datasets, opts) {
  report <- jaspNg::jasp_report()
  ps <- ma_extract_primary_and_slots(datasets)
  data <- ps$primary
  slots <- ps$slots

  if (is.null(data) || !ma_nonempty_str(opts$effect_size) ||
      !ma_nonempty_str(opts$effect_size_standard_error) ||
      !ma_nonempty_str(opts$cluster)) {
    report$table(
      id      = "summary_table",
      title   = "Aggregation Summary",
      columns = list(
        jaspNg::jasp_col("n_input",    "Input Rows", "int"),
        jaspNg::jasp_col("n_clusters", "Clusters",   "int"),
        jaspNg::jasp_col("method",     "Method",     "string")
      ),
      rows      = list(),
      footnotes = c("Effect size aggregation was not run yet.")
    )
    return(report)
  }

  opts_plain <- as.list(opts)
  needed_cols <- unique(c(
    opts$effect_size, opts$effect_size_standard_error, opts$cluster,
    opts$variance_covariance_matrix_simple_compound_symmetry_construct,
    opts$variance_covariance_matrix_simple_autoregressive_time,
    opts$variance_covariance_matrix_correlation_matrix,
    opts$variance_covariance_matrix_construct,
    opts$variance_covariance_matrix_construct_type,
    opts$variance_covariance_matrix_time1, opts$variance_covariance_matrix_time2,
    opts$variance_covariance_matrix_group1, opts$variance_covariance_matrix_group2,
    opts$variance_covariance_matrix_group_size1, opts$variance_covariance_matrix_group_size2,
    opts$variance_covariance_matrix_subcluster, opts$variance_covariance_matrix_cluster
  ))
  needed_cols <- intersect(as.character(unlist(needed_cols, use.names = FALSE)), data$columns)

  res <- esa_aggregate_step(
    view       = data$select(needed_cols),
    es_col     = opts$effect_size,
    se_col     = opts$effect_size_standard_error,
    cl_col     = opts$cluster,
    weighted   = opts$weighted,
    add_k      = opts$add_cluster_size,
    opts_plain = opts_plain,
    slots_list = slots
  )

  vtype <- opts$variance_covariance_matrix_type
  method_lbl <- if (identical(vtype, "simple")) {
    switch(
      opts$variance_covariance_matrix_simple_structure,
      "ID"     = "Independent",
      "CS"     = "Compound symmetry",
      "CAR"    = "Autoregressive",
      "CS+CAR" = "Compound symmetry + autoregressive",
      "CS*CAR" = "Compound symmetry \u00d7 autoregressive",
      opts$variance_covariance_matrix_simple_structure
    )
  } else {
    switch(
      vtype,
      precomputed           = "Precomputed variance-covariance matrix",
      correlationMatrix     = "Correlation matrix",
      constructsGroupsTimes = "Constructs/groups/times",
      vtype
    )
  }

  fns <- character(0)
  if (res$n_omitted > 0L) {
    fns <- c(fns, sprintf("%d observation(s) removed due to missing values.", res$n_omitted))
  }
  fns <- c(fns, res$messages)

  if (!isTRUE(res$ready)) {
    report$table(
      id      = "summary_table",
      title   = "Aggregation Summary",
      columns = list(
        jaspNg::jasp_col("n_input",    "Input Rows", "int"),
        jaspNg::jasp_col("n_clusters", "Clusters",   "int"),
        jaspNg::jasp_col("method",     "Method",     "string")
      ),
      rows      = list(),
      footnotes = fns
    )
    return(report)
  }

  fns <- c(
    sprintf(
      "%d input rows were aggregated into %d cluster-level estimates. Aggregated columns were added at the first row of each cluster.",
      res$n_clean, res$n_clusters
    ),
    fns
  )

  report$table(
    id      = "summary_table",
    title   = "Aggregation Summary",
    columns = list(
      jaspNg::jasp_col("n_input",    "Input Rows", "int"),
      jaspNg::jasp_col("n_clusters", "Clusters",   "int"),
      jaspNg::jasp_col("method",     "Method",     "string")
    ),
    rows = list(list(
      n_input    = res$n_clean,
      n_clusters = res$n_clusters,
      method     = method_lbl
    )),
    footnotes = fns
  )

  # Cluster-level preview table
  cl_cols <- list(
    jaspNg::jasp_col("cluster", ma_display_name(data, opts$cluster), "string"),
    jaspNg::jasp_col("yi",      "Aggregated Effect Size", "number"),
    jaspNg::jasp_col("unc",     if (isTRUE(opts$compute_sampling_variance)) "Sampling Variance" else "Standard Error", "number")
  )
  if (isTRUE(opts$add_cluster_size)) {
    cl_cols[[length(cl_cols) + 1L]] <- jaspNg::jasp_col("ki", "Cluster Size", "int")
  }
  cl_df <- data.frame(
    cluster = res$clusters,
    yi      = res$agg_yi,
    unc     = if (isTRUE(opts$compute_sampling_variance)) res$agg_vi else sqrt(res$agg_vi),
    ki      = res$agg_ki,
    stringsAsFactors = FALSE
  )
  report$table(
    id      = "cluster_estimates",
    title   = "Aggregated Cluster Estimates",
    columns = cl_cols,
    rows    = ma_df_to_rows(cl_df, vapply(cl_cols, `[[`, character(1L), "key"))
  )

  # Emit computed columns back onto the primary dataset
  es_out_nm <- if (ma_nonempty_str(opts$aggregated_column_names_effect_size)) opts$aggregated_column_names_effect_size else "aggregated effect size"
  jaspNg::jasp_emit_output_column(
    report = report, target = data, key = "aggregated_effect_size",
    name = es_out_nm, values = res$yi_out, row_ids = res$all_rids, column_type = "scale"
  )

  if (isTRUE(opts$compute_sampling_variance)) {
    v_out_nm <- if (ma_nonempty_str(opts$aggregated_column_names_sampling_variance)) opts$aggregated_column_names_sampling_variance else "aggregated sampling variance"
    jaspNg::jasp_emit_output_column(
      report = report, target = data, key = "aggregated_sampling_variance",
      name = v_out_nm, values = res$vi_out, row_ids = res$all_rids, column_type = "scale"
    )
  } else {
    se_out_nm <- if (ma_nonempty_str(opts$aggregated_column_names_standard_error)) opts$aggregated_column_names_standard_error else "aggregated standard error"
    jaspNg::jasp_emit_output_column(
      report = report, target = data, key = "aggregated_standard_error",
      name = se_out_nm, values = sqrt(res$vi_out), row_ids = res$all_rids, column_type = "scale"
    )
  }

  if (isTRUE(opts$add_cluster_size)) {
    k_out_nm <- if (ma_nonempty_str(opts$aggregated_column_names_cluster_size)) opts$aggregated_column_names_cluster_size else "cluster size"
    jaspNg::jasp_emit_output_column(
      report = report, target = data, key = "aggregated_cluster_size",
      name = k_out_nm, values = as.numeric(res$ki_out), row_ids = res$all_rids, column_type = "scale"
    )
  }

  # Optional live output_dataset for computed working VCOV matrix (no disk I/O!)
  if (isTRUE(opts$variance_covariance_matrix_save_computed_variance_covariance_matrix) && !is.null(res$V_mat)) {
    v_df <- as.data.frame(res$V_mat, check.names = FALSE)
    names(v_df) <- paste0("V", seq_len(ncol(v_df)))
    ds_title <- if (ma_nonempty_str(opts$variance_covariance_matrix_output_title)) {
      opts$variance_covariance_matrix_output_title
    } else {
      "Computed Variance-Covariance Matrix"
    }
    report$output_dataset(
      key         = "computed_vcov",
      title       = ds_title,
      data        = v_df,
      description = sprintf("%d x %d working variance-covariance matrix", nrow(v_df), ncol(v_df))
    )
  }

  if (isTRUE(opts$show_metafor_r_code)) {
    code_txt <- sprintf(
      "dat <- metafor::escalc(measure = 'GEN', yi = `%s`, vi = `%s`^2, data = dataset)\nagg <- metafor::aggregate.escalc(dat, cluster = `%s`, struct = '%s', weighted = %s, addk = %s)",
      ma_display_name(data, opts$effect_size),
      ma_display_name(data, opts$effect_size_standard_error),
      ma_display_name(data, opts$cluster),
      opts$variance_covariance_matrix_simple_structure,
      if (isTRUE(opts$weighted)) "TRUE" else "FALSE",
      if (isTRUE(opts$add_cluster_size)) "TRUE" else "FALSE"
    )
    report$text(id = "metafor_r_code", title = "Metafor R Code", content = paste0("```r\n", code_txt, "\n```"))
  }

  report
}
