# Risk of Bias Plot (`RiskOfBiasPlot` -> `meta_analysis_risk_of_bias_plot`)
# Ported from jaspMetaAnalysis PR #506 (`riskofbiasplot.R`) with pure-R calculations
# and theme-free Vega-Lite v6 plots (ZERO ggplot2).

RiskOfBiasPlotOptions <- jaspNg::jasp_options(
  rob_tool                     = jaspNg::opt_enum(c("rob2", "robinsI", "quadas2"), default = "rob2"),
  study_label                  = jaspNg::opt_var(default = NULL),
  rob2_d1                      = jaspNg::opt_var(default = NULL),
  rob2_d2                      = jaspNg::opt_var(default = NULL),
  rob2_d3                      = jaspNg::opt_var(default = NULL),
  rob2_d4                      = jaspNg::opt_var(default = NULL),
  rob2_d5                      = jaspNg::opt_var(default = NULL),
  robins_i_d1                  = jaspNg::opt_var(default = NULL),
  robins_i_d2                  = jaspNg::opt_var(default = NULL),
  robins_i_d3                  = jaspNg::opt_var(default = NULL),
  robins_i_d4                  = jaspNg::opt_var(default = NULL),
  robins_i_d5                  = jaspNg::opt_var(default = NULL),
  robins_i_d6                  = jaspNg::opt_var(default = NULL),
  robins_i_d7                  = jaspNg::opt_var(default = NULL),
  quadas2_d1                   = jaspNg::opt_var(default = NULL),
  quadas2_d2                   = jaspNg::opt_var(default = NULL),
  quadas2_d3                   = jaspNg::opt_var(default = NULL),
  quadas2_d4                   = jaspNg::opt_var(default = NULL),
  overall_judgment             = jaspNg::opt_var(default = NULL),
  study_weights                = jaspNg::opt_var(default = NULL),
  summary_plot                 = jaspNg::opt_bool(default = TRUE),
  summary_plot_weighted        = jaspNg::opt_bool(default = FALSE),
  traffic_light_plot           = jaspNg::opt_bool(default = TRUE),
  traffic_light_plot_point_size = jaspNg::opt_int(default = 10L, min = 1L, max = 30L),
  color_scheme                 = jaspNg::opt_enum(c("cochrane", "colourblind"), default = "cochrane")
)

.rob_tool_spec <- function(tool) {
  switch(
    tool,
    rob2 = list(
      name = "RoB 2",
      keys = c("rob2_d1", "rob2_d2", "rob2_d3", "rob2_d4", "rob2_d5"),
      labels = c(
        "D1: Randomisation",
        "D2: Deviations from interventions",
        "D3: Missing outcome data",
        "D4: Measurement of outcome",
        "D5: Selection of reported result"
      ),
      levels = c("Low", "Some concerns", "High"),
      symbols = c("Low" = "+", "Some concerns" = "-", "High" = "X"),
      cochrane = c("Low" = "#02c100", "Some concerns" = "#e2df07", "High" = "#bf0000"),
      colourblind = c("Low" = "#2b83ba", "Some concerns" = "#fdae61", "High" = "#d7191c")
    ),
    robinsI = list(
      name = "ROBINS-I",
      keys = c("robins_i_d1", "robins_i_d2", "robins_i_d3", "robins_i_d4", "robins_i_d5", "robins_i_d6", "robins_i_d7"),
      labels = c(
        "D1: Confounding",
        "D2: Selection of participants",
        "D3: Classification of interventions",
        "D4: Deviations from interventions",
        "D5: Missing data",
        "D6: Measurement of outcomes",
        "D7: Selection of reported result"
      ),
      levels = c("Low", "Moderate", "Serious", "Critical"),
      symbols = c("Low" = "+", "Moderate" = "-", "Serious" = "X", "Critical" = "!"),
      cochrane = c("Low" = "#02c100", "Moderate" = "#e2df07", "Serious" = "#bf0000", "Critical" = "#820000"),
      colourblind = c("Low" = "#2b83ba", "Moderate" = "#abdda4", "Serious" = "#fdae61", "Critical" = "#d7191c")
    ),
    quadas2 = list(
      name = "QUADAS-2",
      keys = c("quadas2_d1", "quadas2_d2", "quadas2_d3", "quadas2_d4"),
      labels = c(
        "D1: Patient selection",
        "D2: Index test",
        "D3: Reference standard",
        "D4: Flow & timing"
      ),
      levels = c("Low", "Some concerns", "High"),
      symbols = c("Low" = "+", "Some concerns" = "-", "High" = "X"),
      cochrane = c("Low" = "#02c100", "Some concerns" = "#e2df07", "High" = "#bf0000"),
      colourblind = c("Low" = "#2b83ba", "Some concerns" = "#fdae61", "High" = "#d7191c")
    )
  )
}

rob_compute_step <- jaspNg::jasp_step(cache = "auto", max_rows = 200000L) %jasp%
  function(view, tool, domain_cols, domain_labels, study_col, overall_col, weight_col, weighted) {
    spec <- .rob_tool_spec(tool)
    df <- view$to_data_frame(include_row_id = FALSE)
    n <- nrow(df)
    if (n == 0L) jaspNg::jasp_validation_error("Dataset has no rows.")

    studies <- if (ma_nonempty_str(study_col) && study_col %in% names(df)) {
      as.character(df[[study_col]])
    } else {
      sprintf("Study %d", seq_len(n))
    }
    if (anyDuplicated(studies)) studies <- make.unique(studies, sep = " ")

    # Normalize & validate judgment strings case-insensitively
    valid_lower <- tolower(spec$levels)
    norm_col <- function(raw_vec, col_lbl) {
      s <- trimws(as.character(raw_vec))
      sl <- tolower(s)
      bad <- !is.na(sl) & nzchar(sl) & !(sl %in% valid_lower)
      if (any(bad)) {
        jaspNg::jasp_validation_error(sprintf(
          "Column '%s' contains invalid values (%s). Expected values for %s: %s.",
          col_lbl, paste(unique(s[bad]), collapse = ", "), spec$name, paste(spec$levels, collapse = ", ")
        ))
      }
      idx <- match(sl, valid_lower)
      ifelse(is.na(idx), NA_character_, spec$levels[idx])
    }

    use_cols <- domain_cols
    use_lbls <- domain_labels
    if (ma_nonempty_str(overall_col) && overall_col %in% names(df)) {
      use_cols <- c(use_cols, overall_col)
      use_lbls <- c(use_lbls, "Overall")
    }

    wts <- if (isTRUE(weighted) && ma_nonempty_str(weight_col) && weight_col %in% names(df)) {
      w <- ma_to_numeric(df[[weight_col]])
      if (any(!is.finite(w) | w < 0) || sum(w, na.rm = TRUE) <= 0) {
        jaspNg::jasp_validation_error("Weights must be finite non-negative numbers with a positive sum.")
      }
      w
    } else {
      rep(1, n)
    }

    tl_rows <- list()
    sum_rows <- list()

    for (j in seq_along(use_cols)) {
      col_nm <- use_cols[j]
      dom_lbl <- use_lbls[j]
      vals <- norm_col(df[[col_nm]], dom_lbl)

      # Traffic light entries
      valid_i <- !is.na(vals)
      if (any(valid_i)) {
        tl_rows[[length(tl_rows) + 1L]] <- data.frame(
          study    = studies[valid_i],
          domain   = rep(dom_lbl, sum(valid_i)),
          judgment = vals[valid_i],
          symbol   = unname(spec$symbols[vals[valid_i]]),
          stringsAsFactors = FALSE
        )
      }

      # Summary percentages (weighted or unweighted)
      w_tot <- sum(wts[valid_i], na.rm = TRUE)
      for (lv in spec$levels) {
        w_lv <- sum(wts[valid_i & vals == lv], na.rm = TRUE)
        pct <- if (w_tot > 0) w_lv / w_tot else 0
        sum_rows[[length(sum_rows) + 1L]] <- data.frame(
          domain   = dom_lbl,
          judgment = lv,
          pct      = pct,
          pct_100  = 100 * pct,
          count    = as.integer(sum(valid_i & vals == lv)),
          stringsAsFactors = FALSE
        )
      }
    }

    list(
      tl_df        = if (length(tl_rows) > 0L) do.call(rbind, tl_rows) else data.frame(),
      summary_df   = if (length(sum_rows) > 0L) do.call(rbind, sum_rows) else data.frame(),
      study_order  = studies,
      domain_order = use_lbls,
      level_order  = spec$levels,
      tool_name    = spec$name
    )
  }

#' Risk of Bias Plot analysis (`RiskOfBiasPlot`).
#' @export
meta_analysis_risk_of_bias_plot <- jaspNg::jasp_analysis(
  "RiskOfBiasPlot",
  options    = RiskOfBiasPlotOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  spec <- .rob_tool_spec(opts$rob_tool)

  domain_cols <- character(0)
  domain_lbls <- character(0)
  for (i in seq_along(spec$keys)) {
    v <- opts[[spec$keys[i]]]
    if (ma_nonempty_str(v) && v %in% data$columns) {
      domain_cols <- c(domain_cols, v)
      domain_lbls <- c(domain_lbls, spec$labels[i])
    }
  }
  if (length(domain_cols) == 0L) {
    return(report)
  }

  study_col   <- if (ma_nonempty_str(opts$study_label) && opts$study_label %in% data$columns) opts$study_label else ""
  overall_col <- if (ma_nonempty_str(opts$overall_judgment) && opts$overall_judgment %in% data$columns) opts$overall_judgment else ""
  weight_col  <- if (ma_nonempty_str(opts$study_weights) && opts$study_weights %in% data$columns) opts$study_weights else ""
  use_weights <- isTRUE(opts$summary_plot_weighted) && nzchar(weight_col)

  needed <- unique(c(domain_cols, if (nzchar(study_col)) study_col, if (nzchar(overall_col)) overall_col, if (use_weights) weight_col))
  res <- rob_compute_step(
    view          = data$select(needed),
    tool          = opts$rob_tool,
    domain_cols   = domain_cols,
    domain_labels = domain_lbls,
    study_col     = study_col,
    overall_col   = overall_col,
    weight_col    = weight_col,
    weighted      = use_weights
  )

  # Summary table of domain judgment percentages
  tbl_cols <- list(jaspNg::jasp_col("domain", "Domain", "string"))
  for (lv in res$level_order) {
    k <- ma_slug_id(lv, prefix = "lvl")
    tbl_cols[[length(tbl_cols) + 1L]] <- jaspNg::jasp_col(k, paste0(lv, " (%)"), "number")
  }
  tbl_rows <- lapply(res$domain_order, function(dom) {
    sub <- res$summary_df[res$summary_df$domain == dom, , drop = FALSE]
    r <- list(domain = dom)
    for (lv in res$level_order) {
      k <- ma_slug_id(lv, prefix = "lvl")
      v <- sub$pct_100[sub$judgment == lv]
      r[[k]] <- if (length(v) == 1L) v else 0
    }
    r
  })
  report$table(
    id      = "rob_summary_table",
    title   = sprintf("Risk of Bias Summary (%s)", res$tool_name),
    columns = tbl_cols,
    rows    = tbl_rows,
    footnotes = c(
      "McGuinness LA, Higgins JPT (2021). Risk-of-bias VISualization (robvis). Research Synthesis Methods, 12(1), 55-61.",
      if (use_weights) sprintf("Summary proportions weighted by %s.", ma_display_name(data, weight_col))
    )
  )

  cmap <- if (identical(opts$color_scheme, "colourblind")) spec$colourblind else spec$cochrane

  if (isTRUE(opts$summary_plot) && nrow(res$summary_df) > 0L) {
    p_sum <- ma_plot_rob_summary(
      summary_df   = res$summary_df,
      domain_order = res$domain_order,
      level_order  = res$level_order,
      color_map    = cmap,
      weighted     = use_weights
    )
    report$plot(id = "rob_summary_plot", title = "Summary", spec = p_sum)
  }

  if (isTRUE(opts$traffic_light_plot) && nrow(res$tl_df) > 0L) {
    p_tl <- ma_plot_rob_traffic_light(
      tl_df        = res$tl_df,
      study_order  = res$study_order,
      domain_order = res$domain_order,
      level_order  = res$level_order,
      color_map    = cmap,
      point_size   = opts$traffic_light_plot_point_size
    )
    report$plot(id = "rob_traffic_light_plot", title = "Traffic Light", spec = p_tl)
  }

  report
}
