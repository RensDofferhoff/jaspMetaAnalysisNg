# Standalone Forest Plot (`ForestPlot` -> `meta_analysis_forest_plot`)
# Ported from jaspMetaAnalysis PR #506 (`forestplot.R`).

ForestPlotOptions <- do.call(
  jaspNg::jasp_options,
  c(
    list(
      effect_size                 = jaspNg::opt_var(default = NULL),
      effect_size_standard_error  = jaspNg::opt_var(default = NULL),
      confidence_interval         = jaspNg::opt_pairs(default = list()),
      prediction_interval         = jaspNg::opt_pairs(default = list()),
      weight                      = jaspNg::opt_var(default = NULL),
      row                         = jaspNg::opt_var(default = NULL),
      visualization_type          = jaspNg::opt_var(default = NULL),
      visualization_type_study    = jaspNg::opt_string(default = ""),
      visualization_type_estimate = jaspNg::opt_string(default = ""),
      subgroup                    = jaspNg::opt_var(default = NULL),
      transform_effect_size       = jaspNg::opt_enum(MA_OPT_TRANSFORM_CHOICES, default = "none")
    ),
    ma_opts_forest_section()
  )
)

.fp_pair_cols <- function(pair_opt) {
  if (is.null(pair_opt) || length(pair_opt) == 0L) return(character(0))
  cols <- as.character(unlist(pair_opt[[1L]], use.names = FALSE))
  cols <- cols[!is.na(cols) & nzchar(cols)]
  if (length(cols) >= 2L) cols[1:2] else character(0)
}

fp_prepare_standalone_step <- jaspNg::jasp_step(cache = "auto", max_rows = 500000L) %jasp%
  function(view, es_col, se_col, ci_cols, pi_cols, wt_col, row_col, viz_col,
           viz_study, viz_est, label_cols, order_col, order_asc, color_col,
           transform_name, sg_col, sg_level) {
    df <- view$to_data_frame(include_row_id = TRUE)
    rids <- as.integer(df[["__row_id"]])

    if (ma_nonempty_str(sg_col) && !is.null(sg_level)) {
      sv <- as.character(df[[sg_col]])
      keep_sg <- !is.na(sv) & sv == as.character(sg_level)
      df <- df[keep_sg, , drop = FALSE]
      rids <- rids[keep_sg]
    }
    n <- nrow(df)
    if (n == 0L) return(data.frame())

    es <- ma_to_numeric(df[[es_col]])
    se <- if (ma_nonempty_str(se_col) && se_col %in% names(df)) ma_to_numeric(df[[se_col]]) else rep(NA_real_, n)

    if (length(ci_cols) == 2L && all(ci_cols %in% names(df))) {
      l_ci <- ma_to_numeric(df[[ci_cols[1L]]])
      u_ci <- ma_to_numeric(df[[ci_cols[2L]]])
    } else if (any(is.finite(se))) {
      z <- stats::qnorm(0.975)
      l_ci <- es - z * se
      u_ci <- es + z * se
    } else {
      l_ci <- rep(NA_real_, n)
      u_ci <- rep(NA_real_, n)
    }

    if (length(pi_cols) == 2L && all(pi_cols %in% names(df))) {
      l_pi <- ma_to_numeric(df[[pi_cols[1L]]])
      u_pi <- ma_to_numeric(df[[pi_cols[2L]]])
    } else {
      l_pi <- rep(NA_real_, n)
      u_pi <- rep(NA_real_, n)
    }

    if (ma_nonempty_str(wt_col) && wt_col %in% names(df)) {
      wts <- ma_to_numeric(df[[wt_col]])
    } else if (any(is.finite(se) & se > 0)) {
      wts <- ifelse(is.finite(se) & se > 0, 1 / se^2, 1)
    } else {
      wts <- rep(1, n)
    }

    kind <- rep("study", n)
    if (ma_nonempty_str(viz_col) && viz_col %in% names(df)) {
      vc <- as.character(df[[viz_col]])
      if (nzchar(viz_est)) kind[!is.na(vc) & vc == viz_est] <- "estimate"
      if (nzchar(viz_study)) {
        keep_v <- (!is.na(vc) & vc == viz_study) | (nzchar(viz_est) & !is.na(vc) & vc == viz_est)
        if (any(keep_v)) {
          df <- df[keep_v, , drop = FALSE]; rids <- rids[keep_v]
          es <- es[keep_v]; se <- se[keep_v]; l_ci <- l_ci[keep_v]; u_ci <- u_ci[keep_v]
          l_pi <- l_pi[keep_v]; u_pi <- u_pi[keep_v]; wts <- wts[keep_v]; kind <- kind[keep_v]
          n <- nrow(df)
        }
      }
    }

    # Build study/row labels from selected info columns (or fallback to Study 1..n)
    use_lbl_cols <- intersect(label_cols, names(df))
    if (length(use_lbl_cols) > 0L) {
      lbl <- apply(df[, use_lbl_cols, drop = FALSE], 1L, function(r) {
        parts <- as.character(r)
        parts <- parts[!is.na(parts) & nzchar(trimws(parts))]
        if (length(parts) > 0L) paste(parts, collapse = " | ") else ""
      })
      empty_l <- !nzchar(lbl)
      if (any(empty_l)) lbl[empty_l] <- sprintf("Row %d", which(empty_l))
    } else {
      lbl <- ifelse(kind == "estimate", sprintf("Estimate %d", seq_len(n)), sprintf("Study %d", seq_len(n)))
    }

    # Apply effect-size transformation
    if (!identical(transform_name, "none")) {
      es   <- ma_apply_transform(es, transform_name)
      l_ci <- ma_apply_transform(l_ci, transform_name)
      u_ci <- ma_apply_transform(u_ci, transform_name)
      l_pi <- ma_apply_transform(l_pi, transform_name)
      u_pi <- ma_apply_transform(u_pi, transform_name)
    }

    out <- data.frame(
      label     = as.character(lbl),
      est       = es,
      l_ci      = l_ci,
      u_ci      = u_ci,
      l_pi      = l_pi,
      u_pi      = u_pi,
      weight    = wts,
      kind      = kind,
      `_row_id` = rids,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )

    if (ma_nonempty_str(color_col) && color_col %in% names(df)) {
      out$group <- ma_to_factor(df[[color_col]])
    }

    # Ordering: explicit row column > orderBy > original dataset order
    if (ma_nonempty_str(row_col) && row_col %in% names(df)) {
      ord <- order(ma_to_numeric(df[[row_col]]), na.last = TRUE)
      out <- out[ord, , drop = FALSE]
    } else if (ma_nonempty_str(order_col) && order_col %in% names(df)) {
      ov <- df[[order_col]]
      if (is.numeric(ov)) {
        ord <- order(ov, decreasing = !isTRUE(order_asc), na.last = TRUE)
      } else {
        ord <- order(as.character(ov), decreasing = !isTRUE(order_asc), na.last = TRUE)
      }
      out <- out[ord, , drop = FALSE]
    }

    out
  }

#' Standalone Forest Plot analysis (`ForestPlot`).
#' @export
meta_analysis_forest_plot <- jaspNg::jasp_analysis(
  "ForestPlot",
  options    = ForestPlotOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  if (!ma_nonempty_str(opts$effect_size)) {
    return(report)
  }

  ci_cols <- .fp_pair_cols(opts$confidence_interval)
  pi_cols <- .fp_pair_cols(opts$prediction_interval)
  lbl_cols <- unique(c(
    opts$forest_plot_study_information_selected_variables,
    opts$forest_plot_estimate_information_selected_variables
  ))
  has_sg <- ma_nonempty_str(opts$subgroup) && opts$subgroup %in% data$columns

  needed <- unique(c(
    opts$effect_size, opts$effect_size_standard_error, ci_cols, pi_cols,
    opts$weight, opts$row, opts$visualization_type, opts$subgroup,
    lbl_cols, opts$forest_plot_study_information_order_by, opts$forest_plot_mapping_color
  ))
  needed <- intersect(as.character(unlist(needed, use.names = FALSE)), data$columns)
  view <- data$select(needed)

  sg_levels <- if (has_sg) {
    jaspNg::jasp_factor_levels(view$to_data_frame(include_row_id = FALSE)[[opts$subgroup]])
  } else {
    list(NULL)
  }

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

  eff_lbl <- if (ma_nonempty_str(opts$forest_plot_auxiliary_effect_label)) {
    opts$forest_plot_auxiliary_effect_label
  } else {
    ma_display_name(data, opts$effect_size)
  }
  t_lbl <- ma_transform_label(opts$transform_effect_size)
  if (!is.null(t_lbl) && identical(eff_lbl, "Effect Size")) eff_lbl <- paste0("Effect Size (", t_lbl, ")")

  for (idx in seq_along(sg_levels)) {
    sg_lv <- sg_levels[[idx]]
    df_fp <- fp_prepare_standalone_step(
      view           = view,
      es_col         = opts$effect_size,
      se_col         = opts$effect_size_standard_error %||% "",
      ci_cols        = ci_cols,
      pi_cols        = pi_cols,
      wt_col         = opts$weight %||% "",
      row_col        = opts$row %||% "",
      viz_col        = opts$visualization_type %||% "",
      viz_study      = opts$visualization_type_study %||% "",
      viz_est        = opts$visualization_type_estimate %||% "",
      label_cols     = lbl_cols,
      order_col      = opts$forest_plot_study_information_order_by %||% "",
      order_asc      = isTRUE(opts$forest_plot_study_information_order_ascending),
      color_col      = opts$forest_plot_mapping_color %||% "",
      transform_name = opts$transform_effect_size,
      sg_col         = if (has_sg) opts$subgroup else "",
      sg_level       = sg_lv
    )
    if (nrow(df_fp) == 0L) next

    spec <- ma_plot_forest(
      rows_df         = df_fp,
      effect_label    = eff_lbl,
      digits          = opts$forest_plot_auxiliary_digits,
      show_weights    = isTRUE(opts$forest_plot_study_information_study_weights) && ma_nonempty_str(opts$weight),
      show_right_text = isTRUE(opts$forest_plot_estimates_and_confidence_intervals),
      ref_lines       = ref_lines,
      xlim            = xlim,
      ticks           = ticks,
      color_title     = if (ma_nonempty_str(opts$forest_plot_mapping_color)) ma_display_name(data, opts$forest_plot_mapping_color) else NULL
    )

    p_id    <- if (has_sg) ma_slug_id(sg_lv, prefix = "forest_plot") else "forest_plot"
    p_title <- if (has_sg && isTRUE(opts$forest_plot_subgroup_show_titles)) {
      sprintf("Forest Plot (%s: %s)", ma_display_name(data, opts$subgroup), as.character(sg_lv))
    } else {
      "Forest Plot"
    }
    report$plot(id = p_id, title = p_title, spec = spec)
  }

  report
}
