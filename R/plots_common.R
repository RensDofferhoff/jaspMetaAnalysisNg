# Reusable theme-free Vega-Lite v6 plot builders for `jaspMetaAnalysisNg`
# (designed for Parts 1, 2, AND 3).
#
# Rules enforced across every builder:
# - Pure `jaspGraphsNg::vl_*` DSL (zero ggplot2, zero hardcoded fonts/backgrounds).
# - Never emit `jasp_zoom` (NEO Results UI injects zoom/pan centrally).
# - Always set `clip = TRUE` on points, rules, lines, ribbons, areas, bars.
# - Always use `vl_text()` (never `vl_t()`) for text channels and `vl_field()` for x2/y2.
# - Keep `data.frame`s lazy inside `vl_chart()` / `vl_layer()` for >3,000 row Arrow sidecars.
# - Consistent shared `color` encoding + `vl_resolve_scale(color = "shared") |> vl_resolve_legend(color = "shared")`
#   so multi-series / grouped plots always compile with `legends.length >= 1` and 0 VL6 warnings.

.ma_legend_orient <- function(pos) {
  p <- as.character(pos %||% "right")[1L]
  if (p %in% c("none", "")) return(NULL)
  if (p %in% c("top", "bottom", "left", "right")) p else "right"
}

.ma_color_scale <- function(levels_vec, palette = "colorblind") {
  pal <- tryCatch(
    jaspGraphsNg::jg_resolve_discrete_palette(palette, n = max(1L, length(levels_vec))),
    error = function(e) c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#D55E00", "#56B4E9")[seq_len(max(1L, length(levels_vec)))]
  )
  jaspGraphsNg::vl_scale(
    domain = as.list(as.character(levels_vec)),
    range  = as.list(as.character(pal[seq_len(length(levels_vec))]))
  )
}

# ── 1. Forest Plot (Study CIs + Weighted Points + Pooled Diamonds + Right Panel) ─

#' Build a theme-free Vega-Lite v6 forest plot.
#'
#' @param rows_df data.frame with columns:
#'   `label` (character, unique row label), `est` (numeric), `l_ci` (numeric), `u_ci` (numeric),
#'   `kind` (`"study"` or `"estimate"`), optional `l_pi`, `u_pi`, `l_ci2`, `u_ci2`, `weight`,
#'   `pred`, `group` (color grouping), `shape_grp`, `_row_id`, `right_text`.
#' @param effect_label X-axis title.
#' @param digits Decimal digits for right-panel summary text.
#' @param show_weights Logical; include weight column in right-panel text.
#' @param show_right_text Logical; concatenate right-hand estimate/CI summary panel.
#' @param ref_lines Numeric vector of vertical reference line x-positions (first solid/dashed, second dotted).
#' @param xlim Optional length-2 numeric vector for explicit x-axis limits.
#' @param ticks Optional numeric vector of explicit x-axis tick values.
#' @param color_title Legend title when `group` column is present.
#' @param palette Palette name for discrete color grouping.
#' @param title Optional chart title.
ma_plot_forest <- function(rows_df,
                           effect_label = "Effect Size",
                           digits = 2L,
                           show_weights = FALSE,
                           show_right_text = TRUE,
                           ref_lines = 0,
                           xlim = NULL,
                           ticks = NULL,
                           color_title = NULL,
                           palette = "colorblind",
                           title = NULL) {
  df <- as.data.frame(rows_df, stringsAsFactors = FALSE, check.names = FALSE)
  if (nrow(df) == 0L) {
    df <- data.frame(label = "No data", est = 0, l_ci = 0, u_ci = 0, kind = "study", stringsAsFactors = FALSE)
  }

  # Ensure unique row labels preserving top-to-bottom order
  df$label <- as.character(df$label)
  if (anyDuplicated(df$label)) {
    df$label <- make.unique(df$label, sep = " ")
  }
  y_order <- as.character(df$label)
  if (!("kind" %in% names(df))) df$kind <- "study"
  if (!("weight" %in% names(df))) df$weight <- rep(1, nrow(df))
  if (!("l_ci" %in% names(df))) df$l_ci <- df$est
  if (!("u_ci" %in% names(df))) df$u_ci <- df$est

  # Compute normalized point size (for study rows)
  study_mask <- df$kind == "study"
  w_num <- suppressWarnings(as.numeric(df$weight))
  w_num[!is.finite(w_num) | w_num <= 0] <- NA_real_
  w_pct <- rep(NA_real_, nrow(df))
  if (any(study_mask & !is.na(w_num))) {
    sw <- sum(w_num[study_mask], na.rm = TRUE)
    if (is.finite(sw) && sw > 0) w_pct[study_mask] <- 100 * w_num[study_mask] / sw
  }
  df$.pt_size <- 65
  if (any(study_mask & !is.na(w_pct))) {
    r <- range(w_pct[study_mask], na.rm = TRUE)
    if (diff(r) > 0) {
      df$.pt_size[study_mask] <- 35 + 110 * (w_pct[study_mask] - r[1L]) / diff(r)
    } else {
      df$.pt_size[study_mask] <- 75
    }
  }

  # Format right-hand text if not supplied
  if (!("right_text" %in% names(df))) {
    df$right_text <- vapply(seq_len(nrow(df)), function(i) {
      txt <- ma_format_ci(df$est[i], df$l_ci[i], df$u_ci[i], digits = digits)
      if (isTRUE(show_weights) && study_mask[i] && is.finite(w_pct[i])) {
        if (nzchar(txt)) sprintf("%.1f%%   %s", w_pct[i], txt) else sprintf("%.1f%%", w_pct[i])
      } else {
        txt
      }
    }, character(1L))
  }

  # X-axis scale & axis
  x_scale_args <- list(zero = FALSE)
  if (!is.null(xlim) && length(xlim) == 2L && all(is.finite(xlim)) && xlim[1L] < xlim[2L]) {
    x_scale_args$domain <- I(as.numeric(xlim))
  }
  x_scale <- do.call(jaspGraphsNg::vl_scale, x_scale_args)
  x_axis <- if (!is.null(ticks) && length(ticks) > 0L && all(is.finite(ticks))) {
    jaspGraphsNg::vl_axis(values = as.numeric(ticks))
  } else {
    jaspGraphsNg::vl_axis()
  }

  y_scale <- jaspGraphsNg::vl_scale(domain = I(y_order))
  y_enc_main <- jaspGraphsNg::vl_n("label", title = NULL, sort = I(y_order), scale = y_scale)
  x_enc_est  <- jaspGraphsNg::vl_q("est", title = effect_label, scale = x_scale, axis = x_axis)
  x_enc_lci  <- jaspGraphsNg::vl_q("l_ci", title = effect_label, scale = x_scale, axis = x_axis)

  has_group <- "group" %in% names(df) && any(!is.na(df$group) & nzchar(as.character(df$group)))
  grp_levels <- if (has_group) jaspNg::jasp_factor_levels(df$group) else character(0)
  col_enc <- if (has_group) {
    jaspGraphsNg::vl_n(
      "group",
      title  = color_title %||% "Group",
      scale  = .ma_color_scale(grp_levels, palette),
      legend = jaspGraphsNg::vl_legend(title = color_title %||% "Group")
    )
  } else {
    NULL
  }

  layers <- list()

  # Reference vertical lines
  if (!is.null(ref_lines) && length(ref_lines) > 0L) {
    rf <- as.numeric(ref_lines)
    rf <- rf[is.finite(rf)]
    for (k in seq_along(rf)) {
      dash <- if (k == 1L) c(4, 4) else c(2, 3)
      ref_df <- data.frame(ref_x = rf[k])
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ref_df) |>
        jaspGraphsNg::vl_mark_rule(strokeDash = dash, opacity = 0.65, clip = TRUE) |>
        jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("ref_x", title = effect_label, scale = x_scale, axis = x_axis))
    }
  }

  # Prediction interval bars (for estimate rows where l_pi / u_pi present)
  if (all(c("l_pi", "u_pi") %in% names(df))) {
    pi_df <- df[is.finite(df$l_pi) & is.finite(df$u_pi), c("label", "l_pi", "u_pi", if (has_group) "group"), drop = FALSE]
    if (nrow(pi_df) > 0L) {
      pi_layer <- jaspGraphsNg::vl_chart(pi_df) |>
        jaspGraphsNg::vl_mark_rule(strokeDash = c(3, 3), strokeWidth = 1.6, opacity = 0.7, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          y  = y_enc_main,
          x  = jaspGraphsNg::vl_q("l_pi", title = effect_label, scale = x_scale, axis = x_axis),
          x2 = jaspGraphsNg::vl_field("u_pi")
        )
      if (has_group) pi_layer <- jaspGraphsNg::vl_encode(pi_layer, color = col_enc)
      layers[[length(layers) + 1L]] <- pi_layer
    }
  }

  # Study CI rules + weighted squares (with _row_id brushing)
  study_df <- df[study_mask & is.finite(df$est), , drop = FALSE]
  if (nrow(study_df) > 0L) {
    study_ci_df <- study_df[is.finite(study_df$l_ci) & is.finite(study_df$u_ci), , drop = FALSE]
    if (nrow(study_ci_df) > 0L) {
      ci_layer <- jaspGraphsNg::vl_chart(study_ci_df) |>
        jaspGraphsNg::vl_mark_rule(strokeWidth = 1.4, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          y  = y_enc_main,
          x  = x_enc_lci,
          x2 = jaspGraphsNg::vl_field("u_ci")
        )
      if (has_group) ci_layer <- jaspGraphsNg::vl_encode(ci_layer, color = col_enc)
      layers[[length(layers) + 1L]] <- ci_layer
    }

    # Optional secondary CI
    if (all(c("l_ci2", "u_ci2") %in% names(study_df))) {
      ci2_df <- study_df[is.finite(study_df$l_ci2) & is.finite(study_df$u_ci2), , drop = FALSE]
      if (nrow(ci2_df) > 0L) {
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ci2_df) |>
          jaspGraphsNg::vl_mark_rule(strokeWidth = 3.0, opacity = 0.45, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            y  = y_enc_main,
            x  = jaspGraphsNg::vl_q("l_ci2", title = effect_label, scale = x_scale, axis = x_axis),
            x2 = jaspGraphsNg::vl_field("u_ci2")
          )
      }
    }

    has_rid <- "_row_id" %in% names(study_df)
    pt_layer <- jaspGraphsNg::vl_chart(study_df) |>
      jaspGraphsNg::vl_mark_point(shape = "square", filled = TRUE, clip = TRUE)
    if (has_rid) pt_layer <- jaspGraphsNg::vl_params(pt_layer, jaspGraphsNg::vl_select_points())
    pt_args <- list(
      y       = y_enc_main,
      x       = x_enc_est,
      size    = jaspGraphsNg::vl_q(".pt_size", legend = NULL, scale = jaspGraphsNg::vl_scale(range = c(30, 140))),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("label:N", title = "Study"),
        jaspGraphsNg::vl_tooltip("est:Q", title = effect_label, format = paste0(".", digits, "f")),
        jaspGraphsNg::vl_tooltip("l_ci:Q", title = "Lower CI", format = paste0(".", digits, "f")),
        jaspGraphsNg::vl_tooltip("u_ci:Q", title = "Upper CI", format = paste0(".", digits, "f"))
      )
    )
    if (has_rid) pt_args$opacity <- jaspGraphsNg::vl_cond("jasp_select", 0.92, 0.25)
    if (has_group) pt_args$color <- col_enc
    pt_layer <- do.call(jaspGraphsNg::vl_encode, c(list(pt_layer), pt_args))
    layers[[length(layers) + 1L]] <- pt_layer

    # Optional predicted effect ticks
    if ("pred" %in% names(study_df) && any(is.finite(study_df$pred))) {
      pred_df <- study_df[is.finite(study_df$pred), c("label", "pred"), drop = FALSE]
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pred_df) |>
        jaspGraphsNg::vl_mark_point(shape = "diamond", filled = FALSE, size = 45, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          y = y_enc_main,
          x = jaspGraphsNg::vl_q("pred", title = effect_label, scale = x_scale, axis = x_axis)
        )
    }
  }

  # Summary / pooled estimate CI rules + diamonds
  est_df <- df[!study_mask & is.finite(df$est), , drop = FALSE]
  if (nrow(est_df) > 0L) {
    est_ci_df <- est_df[is.finite(est_df$l_ci) & is.finite(est_df$u_ci), , drop = FALSE]
    if (nrow(est_ci_df) > 0L) {
      eci_layer <- jaspGraphsNg::vl_chart(est_ci_df) |>
        jaspGraphsNg::vl_mark_rule(strokeWidth = 2.4, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          y  = y_enc_main,
          x  = x_enc_lci,
          x2 = jaspGraphsNg::vl_field("u_ci")
        )
      if (has_group) eci_layer <- jaspGraphsNg::vl_encode(eci_layer, color = col_enc)
      layers[[length(layers) + 1L]] <- eci_layer
    }
    ed_layer <- jaspGraphsNg::vl_chart(est_df) |>
      jaspGraphsNg::vl_mark_point(shape = "diamond", filled = TRUE, size = 160, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        y       = y_enc_main,
        x       = x_enc_est,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("label:N", title = "Estimate"),
          jaspGraphsNg::vl_tooltip("est:Q", title = effect_label, format = paste0(".", digits, "f")),
          jaspGraphsNg::vl_tooltip("l_ci:Q", title = "Lower CI", format = paste0(".", digits, "f")),
          jaspGraphsNg::vl_tooltip("u_ci:Q", title = "Upper CI", format = paste0(".", digits, "f"))
        )
      )
    if (has_group) ed_layer <- jaspGraphsNg::vl_encode(ed_layer, color = col_enc)
    layers[[length(layers) + 1L]] <- ed_layer
  }

  plot_height <- as.integer(max(180L, min(1400L, 45L + 24L * nrow(df))))
  main_panel <- jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = 380L, height = plot_height)

  if (has_group) {
    main_panel <- main_panel |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }

  if (isTRUE(show_right_text) && any(nzchar(df$right_text))) {
    txt_df <- data.frame(label = df$label, right_text = df$right_text, stringsAsFactors = FALSE)
    right_panel <- jaspGraphsNg::vl_chart(txt_df) |>
      jaspGraphsNg::vl_mark_text(align = "left", dx = 4, fontSize = 11) |>
      jaspGraphsNg::vl_encode(
        y    = jaspGraphsNg::vl_n("label", title = NULL, sort = I(y_order), scale = y_scale, axis = NULL),
        text = jaspGraphsNg::vl_text("right_text")
      ) |>
      jaspGraphsNg::vl_properties(width = 165L, height = plot_height)

    spec <- jaspGraphsNg::vl_hconcat(main_panel, right_panel, spacing = 6L)
    if (has_group) {
      spec <- spec |>
        jaspGraphsNg::vl_resolve_scale(color = "shared") |>
        jaspGraphsNg::vl_resolve_legend(color = "shared")
    }
    if (!is.null(title) && nzchar(title)) spec <- jaspGraphsNg::vl_properties(spec, title = title)
    return(spec)
  }

  if (!is.null(title) && nzchar(title)) main_panel <- jaspGraphsNg::vl_properties(main_panel, title = title)
  main_panel
}

# ── 2. Funnel Plot (Classic, Contour-Enhanced H0/H1, Power-Enhanced, Trim-and-Fill) ─

#' Build a theme-free Vega-Lite v6 funnel plot.
#'
#' @param studies_df data.frame with `yi`, `sei`, optional `label`, `group`, `shape_grp`, `_row_id`.
#' @param funnels Optional list of funnel configs: each `list(mu, tau, levels, fill, line_type, name)`.
#' @param imputed_df Optional data.frame (`yi`, `sei`) of trim-and-fill imputed studies.
#' @param power_bands Optional data.frame (`se_lo`, `se_hi`, `band`) for horizontal power shading.
#' @param effect_label X-axis title.
#' @param se_label Y-axis title.
#' @param color_title Optional legend title for color grouping.
#' @param shape_title Optional legend title for shape grouping.
#' @param legend_pos `"right"`, `"bottom"`, `"top"`, `"left"`, or `"none"`.
#' @param palette Discrete palette name.
#' @param show_labels Logical; draw text labels beside points when `label` column exists.
#' @param title Optional chart title.
ma_plot_funnel <- function(studies_df,
                           funnels = list(),
                           imputed_df = NULL,
                           power_bands = NULL,
                           effect_label = "Effect Size",
                           se_label = "Standard Error",
                           color_title = NULL,
                           shape_title = NULL,
                           legend_pos = "right",
                           palette = "colorblind",
                           show_labels = FALSE,
                           title = NULL) {
  df <- as.data.frame(studies_df, stringsAsFactors = FALSE, check.names = FALSE)
  df <- df[is.finite(df$yi) & is.finite(df$sei) & df$sei >= 0, , drop = FALSE]
  if (nrow(df) == 0L) {
    df <- data.frame(yi = 0, sei = 0.1, stringsAsFactors = FALSE)
  }

  all_se <- c(df$sei, if (!is.null(imputed_df) && nrow(imputed_df) > 0L) imputed_df$sei)
  max_se <- max(c(0.1, all_se), na.rm = TRUE) * 1.06
  se_grid <- seq(0, max_se, length.out = 60L)

  y_scale <- jaspGraphsNg::vl_scale(reverse = TRUE, domain = I(c(0, max_se)), zero = TRUE)
  y_enc <- jaspGraphsNg::vl_q("sei", title = se_label, scale = y_scale)
  x_enc <- jaspGraphsNg::vl_q("yi", title = effect_label, scale = jaspGraphsNg::vl_scale(zero = FALSE))

  layers <- list()

  # Optional power-enhancement horizontal bands
  if (!is.null(power_bands) && is.data.frame(power_bands) && nrow(power_bands) > 0L) {
    pb <- power_bands
    pb$se_lo <- pmax(0, pmin(max_se, pb$se_lo))
    pb$se_hi <- pmax(0, pmin(max_se, pb$se_hi))
    pb <- pb[pb$se_hi > pb$se_lo, , drop = FALSE]
    if (nrow(pb) > 0L) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pb) |>
        jaspGraphsNg::vl_mark_rect(opacity = 0.18, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          y  = jaspGraphsNg::vl_q("se_lo", title = se_label, scale = y_scale),
          y2 = jaspGraphsNg::vl_field("se_hi")
        )
    }
  }

  # Funnel envelopes (H0 and/or H1) using horizontal x..x2 area ribbons (sorted by sei, no order/line!)
  # plus boundary rays
  for (fn in funnels) {
    mu  <- as.numeric(fn$mu %||% 0)[1L]
    tau <- max(0, as.numeric(fn$tau %||% 0)[1L])
    lvls <- sort(as.numeric(fn$levels %||% c(0.95)), decreasing = TRUE)
    lvls <- lvls[is.finite(lvls) & lvls > 0 & lvls < 1]
    if (length(lvls) == 0L) lvls <- 0.95
    do_fill <- isTRUE(fn$fill)
    ltype <- as.character(fn$line_type %||% "solid")[1L]
    dash <- switch(ltype, dashed = c(6, 4), dotted = c(2, 3), NULL)

    for (idx in seq_along(lvls)) {
      z_crit <- stats::qnorm(0.5 + lvls[idx] / 2)
      half_w <- z_crit * sqrt(tau^2 + se_grid^2)
      env_df <- data.frame(
        sei = se_grid,
        lo  = mu - half_w,
        hi  = mu + half_w
      )
      if (do_fill) {
        op <- 0.08 + 0.05 * (idx - 1L)
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(env_df) |>
          jaspGraphsNg::vl_mark_area(orient = "horizontal", opacity = min(0.28, op), clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            y  = y_enc,
            x  = jaspGraphsNg::vl_q("lo", title = effect_label, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
            x2 = jaspGraphsNg::vl_field("hi")
          )
      }
      if (!identical(ltype, "none")) {
        ray_l <- data.frame(sei = se_grid, yi = mu - half_w)
        ray_r <- data.frame(sei = se_grid, yi = mu + half_w)
        mark_args <- list(strokeWidth = 1.2, opacity = 0.75, clip = TRUE)
        if (!is.null(dash)) mark_args$strokeDash <- dash
        layers[[length(layers) + 1L]] <- do.call(jaspGraphsNg::vl_mark_line, c(list(jaspGraphsNg::vl_chart(ray_l)), mark_args)) |>
          jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, order = jaspGraphsNg::vl_q("sei"))
        layers[[length(layers) + 1L]] <- do.call(jaspGraphsNg::vl_mark_line, c(list(jaspGraphsNg::vl_chart(ray_r)), mark_args)) |>
          jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, order = jaspGraphsNg::vl_q("sei"))
      }
    }

    # Center reference line at mu
    ctr_df <- data.frame(yi = mu)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ctr_df) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 3), opacity = 0.7, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc)
  }

  # Combine observed + optional trim-and-fill imputed points so both appear in a clean legend
  has_imp <- !is.null(imputed_df) && is.data.frame(imputed_df)
  has_col <- "group" %in% names(df) && any(!is.na(df$group) & nzchar(as.character(df$group)))
  has_shp <- "shape_grp" %in% names(df) && any(!is.na(df$shape_grp) & nzchar(as.character(df$shape_grp)))
  leg_orient <- .ma_legend_orient(legend_pos)

  has_rid <- "_row_id" %in% names(df)

  if (has_imp) {
    obs_p <- data.frame(
      yi = df$yi, sei = df$sei,
      point_type = "Observed",
      stringsAsFactors = FALSE
    )
    if (has_rid) obs_p[["_row_id"]] <- df[["_row_id"]]
    if (nrow(imputed_df) > 0L) {
      imp_p <- data.frame(
        yi = imputed_df$yi, sei = imputed_df$sei,
        point_type = "Imputed (Trim & Fill)",
        stringsAsFactors = FALSE
      )
      if (has_rid) imp_p[["_row_id"]] <- rep(NA_integer_, nrow(imp_p))
      comb_p <- rbind(obs_p, imp_p)
    } else {
      comb_p <- obs_p
    }
    pt_lvls <- c("Observed", "Imputed (Trim & Fill)")
    col_enc <- jaspGraphsNg::vl_n(
      "point_type",
      title  = "Studies",
      scale  = .ma_color_scale(pt_lvls, palette),
      legend = if (is.null(leg_orient)) NULL else jaspGraphsNg::vl_legend(title = "Studies", orient = leg_orient)
    )
    shp_enc <- jaspGraphsNg::vl_n(
      "point_type",
      title  = "Studies",
      scale  = jaspGraphsNg::vl_scale(domain = I(pt_lvls), range = I(c("circle", "diamond"))),
      legend = if (is.null(leg_orient)) NULL else jaspGraphsNg::vl_legend(title = "Studies", orient = leg_orient)
    )
    pt_layer <- jaspGraphsNg::vl_chart(comb_p) |>
      jaspGraphsNg::vl_mark_point(size = 65, filled = TRUE, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = x_enc, y = y_enc, color = col_enc, shape = shp_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("point_type:N", title = "Type"),
          jaspGraphsNg::vl_tooltip("yi:Q", title = effect_label, format = ".3f"),
          jaspGraphsNg::vl_tooltip("sei:Q", title = se_label, format = ".3f")
        )
      )
    layers[[length(layers) + 1L]] <- pt_layer
  } else {
    pt_layer <- jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_point(size = 65, filled = TRUE, clip = TRUE)
    if (has_rid) pt_layer <- jaspGraphsNg::vl_params(pt_layer, jaspGraphsNg::vl_select_points())
    pt_args <- list(
      x = x_enc,
      y = y_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("yi:Q", title = effect_label, format = ".3f"),
        jaspGraphsNg::vl_tooltip("sei:Q", title = se_label, format = ".3f")
      )
    )
    if ("label" %in% names(df)) {
      pt_args$tooltip <- c(list(jaspGraphsNg::vl_tooltip("label:N", title = "Study")), pt_args$tooltip)
    }
    if (has_rid) pt_args$opacity <- jaspGraphsNg::vl_cond("jasp_select", 0.9, 0.2)
    if (has_col) {
      lvls <- jaspNg::jasp_factor_levels(df$group)
      pt_args$color <- jaspGraphsNg::vl_n(
        "group",
        title  = color_title %||% "Group",
        scale  = .ma_color_scale(lvls, palette),
        legend = if (is.null(leg_orient)) NULL else jaspGraphsNg::vl_legend(title = color_title %||% "Group", orient = leg_orient)
      )
    }
    if (has_shp) {
      slvls <- jaspNg::jasp_factor_levels(df$shape_grp)
      pt_args$shape <- jaspGraphsNg::vl_n(
        "shape_grp",
        title  = shape_title %||% "Shape",
        sort   = I(slvls),
        legend = if (is.null(leg_orient)) NULL else jaspGraphsNg::vl_legend(title = shape_title %||% "Shape", orient = leg_orient)
      )
    }
    layers[[length(layers) + 1L]] <- do.call(jaspGraphsNg::vl_encode, c(list(pt_layer), pt_args))
  }

  # Optional point text labels
  if (isTRUE(show_labels) && "label" %in% names(df)) {
    lbl_df <- df[!is.na(df$label) & nzchar(as.character(df$label)), c("yi", "sei", "label"), drop = FALSE]
    if (nrow(lbl_df) > 0L) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(lbl_df) |>
        jaspGraphsNg::vl_mark_text(align = "left", dx = 6, dy = -3, fontSize = 10, clip = TRUE) |>
        jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, text = jaspGraphsNg::vl_text("label"))
    }
  }

  spec <- jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = 480L, height = 360L, title = title)
  if (has_imp || has_col) {
    spec <- spec |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  spec
}

# ── 3. Bubble / Meta-Regression Plot ──────────────────────────────────────────

#' Build a theme-free Vega-Lite v6 bubble / meta-regression plot (continuous or categorical moderator).
ma_plot_bubble <- function(studies_df,
                           pred_df,
                           x_label,
                           y_label = "Effect Size",
                           is_categorical = FALSE,
                           x_order = NULL,
                           line_group_title = NULL,
                           show_bubbles = TRUE,
                           show_ci = TRUE,
                           show_pi = FALSE,
                           ci_opacity = 0.28,
                           pi_opacity = 0.12,
                           bubble_opacity = 0.75,
                           legend_pos = "right",
                           palette = "colorblind",
                           title = NULL) {
  has_grp <- "line_group" %in% names(pred_df) && length(unique(pred_df$line_group)) > 1L
  grp_lvls <- if (has_grp) jaspNg::jasp_factor_levels(pred_df$line_group) else character(0)
  leg_orient <- .ma_legend_orient(legend_pos)
  col_enc <- if (has_grp) {
    jaspGraphsNg::vl_n(
      "line_group",
      title  = line_group_title %||% "Moderator",
      scale  = .ma_color_scale(grp_lvls, palette),
      legend = if (is.null(leg_orient)) NULL else jaspGraphsNg::vl_legend(title = line_group_title %||% "Moderator", orient = leg_orient)
    )
  } else {
    NULL
  }

  x_enc <- if (isTRUE(is_categorical)) {
    jaspGraphsNg::vl_n("x", title = x_label, sort = if (!is.null(x_order)) I(as.character(x_order)) else NULL)
  } else {
    jaspGraphsNg::vl_q("x", title = x_label, scale = jaspGraphsNg::vl_scale(zero = FALSE))
  }
  y_enc_pred <- jaspGraphsNg::vl_q("pred", title = y_label, scale = jaspGraphsNg::vl_scale(zero = FALSE))

  layers <- list()

  if (!isTRUE(is_categorical)) {
    # Continuous moderator: PI ribbon, CI ribbon, regression line
    if (isTRUE(show_pi) && all(c("l_pi", "u_pi") %in% names(pred_df))) {
      pi_d <- pred_df[is.finite(pred_df$l_pi) & is.finite(pred_df$u_pi), , drop = FALSE]
      if (nrow(pi_d) > 0L) {
        l <- jaspGraphsNg::vl_chart(pi_d) |>
          jaspGraphsNg::vl_mark_area(opacity = pi_opacity, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x  = x_enc,
            y  = jaspGraphsNg::vl_q("l_pi", title = y_label, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
            y2 = jaspGraphsNg::vl_field("u_pi")
          )
        if (has_grp) l <- jaspGraphsNg::vl_encode(l, color = col_enc)
        layers[[length(layers) + 1L]] <- l
      }
    }
    if (isTRUE(show_ci) && all(c("l_ci", "u_ci") %in% names(pred_df))) {
      ci_d <- pred_df[is.finite(pred_df$l_ci) & is.finite(pred_df$u_ci), , drop = FALSE]
      if (nrow(ci_d) > 0L) {
        l <- jaspGraphsNg::vl_chart(ci_d) |>
          jaspGraphsNg::vl_mark_area(opacity = ci_opacity, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x  = x_enc,
            y  = jaspGraphsNg::vl_q("l_ci", title = y_label, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
            y2 = jaspGraphsNg::vl_field("u_ci")
          )
        if (has_grp) l <- jaspGraphsNg::vl_encode(l, color = col_enc)
        layers[[length(layers) + 1L]] <- l
      }
    }
    l_line <- jaspGraphsNg::vl_chart(pred_df) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc_pred, order = jaspGraphsNg::vl_q("x"))
    if (has_grp) l_line <- jaspGraphsNg::vl_encode(l_line, color = col_enc)
    layers[[length(layers) + 1L]] <- l_line
  } else {
    # Categorical moderator: PI rule, CI rule, mean point
    if (isTRUE(show_pi) && all(c("l_pi", "u_pi") %in% names(pred_df))) {
      pi_d <- pred_df[is.finite(pred_df$l_pi) & is.finite(pred_df$u_pi), , drop = FALSE]
      if (nrow(pi_d) > 0L) {
        l <- jaspGraphsNg::vl_chart(pi_d) |>
          jaspGraphsNg::vl_mark_rule(strokeDash = c(3, 3), strokeWidth = 1.6, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x  = x_enc,
            y  = jaspGraphsNg::vl_q("l_pi", title = y_label, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
            y2 = jaspGraphsNg::vl_field("u_pi")
          )
        if (has_grp) l <- jaspGraphsNg::vl_encode(l, color = col_enc)
        layers[[length(layers) + 1L]] <- l
      }
    }
    if (isTRUE(show_ci) && all(c("l_ci", "u_ci") %in% names(pred_df))) {
      ci_d <- pred_df[is.finite(pred_df$l_ci) & is.finite(pred_df$u_ci), , drop = FALSE]
      if (nrow(ci_d) > 0L) {
        l <- jaspGraphsNg::vl_chart(ci_d) |>
          jaspGraphsNg::vl_mark_rule(strokeWidth = 2.5, clip = TRUE) |>
          jaspGraphsNg::vl_encode(
            x  = x_enc,
            y  = jaspGraphsNg::vl_q("l_ci", title = y_label, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
            y2 = jaspGraphsNg::vl_field("u_ci")
          )
        if (has_grp) l <- jaspGraphsNg::vl_encode(l, color = col_enc)
        layers[[length(layers) + 1L]] <- l
      }
    }
    l_pt <- jaspGraphsNg::vl_chart(pred_df) |>
      jaspGraphsNg::vl_mark_point(shape = "diamond", filled = TRUE, size = 120, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc_pred)
    if (has_grp) l_pt <- jaspGraphsNg::vl_encode(l_pt, color = col_enc)
    layers[[length(layers) + 1L]] <- l_pt
  }

  # Observed study bubbles
  if (isTRUE(show_bubbles) && !is.null(studies_df) && nrow(studies_df) > 0L) {
    sd <- studies_df[is.finite(studies_df$y), , drop = FALSE]
    if (nrow(sd) > 0L) {
      if (!("weight" %in% names(sd))) sd$weight <- rep(1, nrow(sd))
      sd$weight[!is.finite(sd$weight) | sd$weight <= 0] <- 1
      has_rid <- "_row_id" %in% names(sd)
      bl <- jaspGraphsNg::vl_chart(sd) |>
        jaspGraphsNg::vl_mark_circle(clip = TRUE)
      if (has_rid) bl <- jaspGraphsNg::vl_params(bl, jaspGraphsNg::vl_select_points())
      b_args <- list(
        x       = x_enc,
        y       = jaspGraphsNg::vl_q("y", title = y_label, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
        size    = jaspGraphsNg::vl_q("weight", legend = NULL, scale = jaspGraphsNg::vl_scale(range = c(25, 220))),
        opacity = if (has_rid) jaspGraphsNg::vl_cond("jasp_select", bubble_opacity, 0.2) else jaspGraphsNg::vl_value(bubble_opacity),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("y:Q", title = y_label, format = ".3f"),
          jaspGraphsNg::vl_tooltip("weight:Q", title = "Weight", format = ".2f")
        )
      )
      if (has_grp && "line_group" %in% names(sd)) b_args$color <- col_enc
      layers[[length(layers) + 1L]] <- do.call(jaspGraphsNg::vl_encode, c(list(bl), b_args))
    }
  }

  spec <- jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = 480L, height = 340L, title = title)
  if (has_grp) {
    spec <- spec |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  spec
}

# ── 4. Diagnostic Plots (Profile Likelihood, Baujat, Radial/Galbraith, Residuals) ─

ma_plot_profile_likelihood <- function(profile_df,
                                       mle_x = NULL,
                                       x_label = "\u03c4\u00b2",
                                       y_label = "Log-Likelihood",
                                       title = NULL) {
  df <- as.data.frame(profile_df, stringsAsFactors = FALSE)
  df <- df[is.finite(df$x) & is.finite(df$ll), , drop = FALSE]
  if (nrow(df) == 0L) df <- data.frame(x = c(0, 1), ll = c(0, 0))

  x_enc <- jaspGraphsNg::vl_q("x", title = x_label, scale = jaspGraphsNg::vl_scale(zero = FALSE))
  y_enc <- jaspGraphsNg::vl_q("ll", title = y_label, scale = jaspGraphsNg::vl_scale(zero = FALSE))

  layers <- list(
    jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, order = jaspGraphsNg::vl_q("x")),
    jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_circle(size = 32, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = x_enc, y = y_enc,
        tooltip = list(
          jaspGraphsNg::vl_tooltip("x:Q", title = x_label, format = ".4f"),
          jaspGraphsNg::vl_tooltip("ll:Q", title = y_label, format = ".3f")
        )
      )
  )

  if (ma_is_finite_scalar(mle_x)) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(mle_x = mle_x)) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), opacity = 0.75, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("mle_x", title = x_label, scale = jaspGraphsNg::vl_scale(zero = FALSE)))
  }

  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = 460L, height = 320L, title = title)
}

ma_plot_baujat <- function(baujat_df, show_labels = TRUE, title = NULL) {
  df <- as.data.frame(baujat_df, stringsAsFactors = FALSE, check.names = FALSE)
  df <- df[is.finite(df$x) & is.finite(df$y), , drop = FALSE]
  if (nrow(df) == 0L) df <- data.frame(x = 0, y = 0, label = "", stringsAsFactors = FALSE)

  x_enc <- jaspGraphsNg::vl_q("x", title = "Squared Pearson Residual (Contribution to Heterogeneity)")
  y_enc <- jaspGraphsNg::vl_q("y", title = "Influence on Overall Result")
  has_rid <- "_row_id" %in% names(df)

  pt <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_circle(size = 65, clip = TRUE)
  if (has_rid) pt <- jaspGraphsNg::vl_params(pt, jaspGraphsNg::vl_select_points())
  pt_args <- list(
    x = x_enc, y = y_enc,
    tooltip = list(
      jaspGraphsNg::vl_tooltip("label:N", title = "Study"),
      jaspGraphsNg::vl_tooltip("x:Q", title = "Heterogeneity contribution", format = ".3f"),
      jaspGraphsNg::vl_tooltip("y:Q", title = "Influence", format = ".3f")
    )
  )
  if (has_rid) pt_args$opacity <- jaspGraphsNg::vl_cond("jasp_select", 0.9, 0.25)
  layers <- list(do.call(jaspGraphsNg::vl_encode, c(list(pt), pt_args)))

  if (isTRUE(show_labels) && "label" %in% names(df) && any(nzchar(as.character(df$label)))) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_text(align = "left", dx = 6, dy = -3, fontSize = 10, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, text = jaspGraphsNg::vl_text("label"))
  }

  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = 460L, height = 340L, title = title)
}

ma_plot_radial <- function(radial_df, slope = 0, title = NULL) {
  df <- as.data.frame(radial_df, stringsAsFactors = FALSE, check.names = FALSE)
  df <- df[is.finite(df$x) & is.finite(df$y), , drop = FALSE]
  if (nrow(df) == 0L) df <- data.frame(x = c(0, 1), y = c(0, 0), label = c("", ""), stringsAsFactors = FALSE)
  xmax <- max(df$x, na.rm = TRUE) * 1.05
  xg <- seq(0, xmax, length.out = 50L)
  band <- data.frame(x = xg, mid = slope * xg, lo = slope * xg - 1.96, hi = slope * xg + 1.96)
  x_enc <- jaspGraphsNg::vl_q("x", title = "Precision (1 / SE)")
  y_enc <- jaspGraphsNg::vl_q("y", title = "Standardized Effect (z)")

  layers <- list(
    jaspGraphsNg::vl_chart(band) |>
      jaspGraphsNg::vl_mark_area(opacity = 0.16, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("lo", title = "Standardized Effect (z)"), y2 = jaspGraphsNg::vl_field("hi")),
    jaspGraphsNg::vl_chart(band) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 1.6, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("mid", title = "Standardized Effect (z)"), order = jaspGraphsNg::vl_q("x")),
    jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_circle(size = 55, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc)
  )
  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = 460L, height = 340L, title = title)
}

ma_plot_residuals <- function(resid_df, x_label = "Study", y_label = "Standardized Residual", title = NULL) {
  df <- as.data.frame(resid_df, stringsAsFactors = FALSE, check.names = FALSE)
  df <- df[is.finite(df$resid), , drop = FALSE]
  if (nrow(df) == 0L) df <- data.frame(study = "1", resid = 0, stringsAsFactors = FALSE)
  ord <- as.character(df$study)
  x_enc <- jaspGraphsNg::vl_n("study", title = x_label, sort = I(ord))
  y_enc <- jaspGraphsNg::vl_q("resid", title = y_label)
  layers <- list(
    jaspGraphsNg::vl_chart(data.frame(ref = c(-1.96, 0, 1.96))) |>
      jaspGraphsNg::vl_mark_rule(strokeDash = c(4, 4), opacity = 0.6, clip = TRUE) |>
      jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("ref", title = y_label)),
    jaspGraphsNg::vl_chart(df) |>
      jaspGraphsNg::vl_mark_circle(size = 60, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc)
  )
  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = 480L, height = 300L, title = title)
}

# ── 5. PET-PEESE Regression Plot ──────────────────────────────────────────────

ma_plot_pet_peese <- function(studies_df,
                              reg_df,
                              x_label = "Standard Error",
                              y_label = "Effect Size",
                              has_no_selection = FALSE,
                              palette = "colorblind",
                              title = NULL) {
  x_enc <- jaspGraphsNg::vl_q("x", title = x_label, scale = jaspGraphsNg::vl_scale(zero = TRUE))
  y_enc <- jaspGraphsNg::vl_q("y", title = y_label, scale = jaspGraphsNg::vl_scale(zero = FALSE))

  layers <- list(
    jaspGraphsNg::vl_chart(reg_df) |>
      jaspGraphsNg::vl_mark_area(opacity = 0.18, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x  = x_enc,
        y  = jaspGraphsNg::vl_q("lower", title = y_label, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
        y2 = jaspGraphsNg::vl_field("upper")
      ),
    jaspGraphsNg::vl_chart(reg_df) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, order = jaspGraphsNg::vl_q("x"))
  )

  # Study points
  has_rid <- "_row_id" %in% names(studies_df)
  pt <- jaspGraphsNg::vl_chart(studies_df) |>
    jaspGraphsNg::vl_mark_circle(clip = TRUE)
  if (has_rid) pt <- jaspGraphsNg::vl_params(pt, jaspGraphsNg::vl_select_points())
  pt_args <- list(
    x       = x_enc,
    y       = y_enc,
    size    = jaspGraphsNg::vl_q("weight", legend = NULL, scale = jaspGraphsNg::vl_scale(range = c(30, 200))),
    opacity = if (has_rid) jaspGraphsNg::vl_cond("jasp_select", 0.78, 0.2) else jaspGraphsNg::vl_value(0.75),
    tooltip = list(
      jaspGraphsNg::vl_tooltip("x:Q", title = x_label, format = ".3f"),
      jaspGraphsNg::vl_tooltip("y:Q", title = y_label, format = ".3f")
    )
  )
  if (isTRUE(has_no_selection) && "group" %in% names(studies_df)) {
    lvls <- jaspNg::jasp_factor_levels(studies_df$group)
    pt_args$color <- jaspGraphsNg::vl_n(
      "group",
      title  = "Selection Status",
      scale  = .ma_color_scale(lvls, palette),
      legend = jaspGraphsNg::vl_legend(title = "Selection Status", orient = "bottom")
    )
  }
  layers[[length(layers) + 1L]] <- do.call(jaspGraphsNg::vl_encode, c(list(pt), pt_args))

  # Adjusted intercept diamond & CI error bar at x = 0
  adj_pt <- reg_df[1L, , drop = FALSE]
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(adj_pt) |>
    jaspGraphsNg::vl_mark_rule(strokeWidth = 2.2, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x  = x_enc,
      y  = jaspGraphsNg::vl_q("lower", title = y_label, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
      y2 = jaspGraphsNg::vl_field("upper")
    )
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(adj_pt) |>
    jaspGraphsNg::vl_mark_point(shape = "diamond", filled = TRUE, size = 140, clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = x_enc, y = y_enc)

  spec <- jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = 480L, height = 340L, title = title)
  if (isTRUE(has_no_selection)) {
    spec <- spec |>
      jaspGraphsNg::vl_resolve_scale(color = "shared") |>
      jaspGraphsNg::vl_resolve_legend(color = "shared")
  }
  spec
}

# ── 6. Risk of Bias Plots (Summary Stacked Bars & Traffic Light Matrix) ───────

ma_plot_rob_summary <- function(summary_df,
                                domain_order,
                                level_order,
                                color_map,
                                weighted = FALSE,
                                title = NULL) {
  df <- as.data.frame(summary_df, stringsAsFactors = FALSE)
  df$order_idx <- match(df$judgment, level_order)
  cols_vec <- unname(color_map[level_order])
  x_title <- if (isTRUE(weighted)) "Weighted Percentage (%)" else "Percentage (%)"
  height_px <- as.integer(max(180L, 70L + 36L * length(domain_order)))

  jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_bar(clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      y = jaspGraphsNg::vl_n("domain", title = NULL, sort = I(as.character(domain_order))),
      x = jaspGraphsNg::vl_q("pct", title = x_title, stack = "normalize",
                             axis = jaspGraphsNg::vl_axis(format = ".0%")),
      color = jaspGraphsNg::vl_n(
        "judgment",
        title  = "Risk of Bias",
        sort   = I(as.character(level_order)),
        scale  = jaspGraphsNg::vl_scale(domain = I(as.character(level_order)), range = I(as.character(cols_vec))),
        legend = jaspGraphsNg::vl_legend(title = "Risk of Bias", orient = "bottom")
      ),
      order = jaspGraphsNg::vl_o("order_idx"),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("domain:N", title = "Domain"),
        jaspGraphsNg::vl_tooltip("judgment:N", title = "Judgment"),
        jaspGraphsNg::vl_tooltip("pct_100:Q", title = "Percent", format = ".1f")
      )
    ) |>
    jaspGraphsNg::vl_properties(width = 480L, height = height_px, title = title)
}

ma_plot_rob_traffic_light <- function(tl_df,
                                      study_order,
                                      domain_order,
                                      level_order,
                                      color_map,
                                      point_size = 10L,
                                      title = NULL) {
  df <- as.data.frame(tl_df, stringsAsFactors = FALSE)
  cols_vec <- unname(color_map[level_order])
  sz <- max(60, min(900, as.numeric(point_size)^2 * 3.0))

  x_enc <- jaspGraphsNg::vl_n("domain", title = "Domain", sort = I(as.character(domain_order)),
                              axis = jaspGraphsNg::vl_axis(orient = "top", labelAngle = -30))
  y_enc <- jaspGraphsNg::vl_n("study", title = "Study", sort = I(as.character(study_order)))
  col_enc <- jaspGraphsNg::vl_n(
    "judgment",
    title  = "Risk of Bias",
    sort   = I(as.character(level_order)),
    scale  = jaspGraphsNg::vl_scale(domain = I(as.character(level_order)), range = I(as.character(cols_vec))),
    legend = jaspGraphsNg::vl_legend(title = "Risk of Bias", orient = "bottom")
  )

  width_px  <- as.integer(max(240L, min(900L, 60L + 58L * length(domain_order))))
  height_px <- as.integer(max(200L, min(1200L, 70L + 30L * length(study_order))))

  circles <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_circle(size = sz, opacity = 0.92, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = x_enc, y = y_enc, color = col_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("study:N", title = "Study"),
        jaspGraphsNg::vl_tooltip("domain:N", title = "Domain"),
        jaspGraphsNg::vl_tooltip("judgment:N", title = "Judgment")
      )
    )

  syms <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_text(fontSize = max(9L, min(16L, as.integer(point_size))), fontWeight = "bold", clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x    = x_enc,
      y    = y_enc,
      text = jaspGraphsNg::vl_text("symbol")
    )

  jaspGraphsNg::vl_layer(circles, syms) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared") |>
    jaspGraphsNg::vl_properties(width = width_px, height = height_px, title = title)
}

# ── 7. Reusable Wave 2B Plots (Weight Function + Prior/Posterior Density) ─────

#' Build a step-function publication-bias weight plot for SelectionModels & RoBMA (Wave 2B).
#' @param wf_df data.frame with `p_lo`, `p_hi`, `omega`, optional `l_ci`, `u_ci`, `step_idx`.
ma_plot_weight_function <- function(wf_df, rescale_x = TRUE, show_ci = TRUE, title = NULL) {
  df <- as.data.frame(wf_df, stringsAsFactors = FALSE)
  if (nrow(df) == 0L) df <- data.frame(p_lo = 0, p_hi = 1, omega = 1)
  n <- nrow(df)
  if (isTRUE(rescale_x)) {
    x_lo <- seq(0, n - 1L) / n
    x_hi <- seq(1L, n) / n
    x_title <- "p-value Interval (rescaled)"
  } else {
    x_lo <- df$p_lo
    x_hi <- df$p_hi
    x_title <- "p-value"
  }
  # Construct step-function polyline points
  xs <- as.vector(rbind(x_lo, x_hi))
  ys <- as.vector(rbind(df$omega, df$omega))
  step_df <- data.frame(x = xs, y = ys, seq_i = seq_along(xs))

  x_enc <- jaspGraphsNg::vl_q("x", title = x_title, scale = jaspGraphsNg::vl_scale(domain = I(c(0, 1))))
  y_enc <- jaspGraphsNg::vl_q("y", title = "Relative Publication Probability (\u03c9)", scale = jaspGraphsNg::vl_scale(zero = TRUE))

  layers <- list()
  if (isTRUE(show_ci) && all(c("l_ci", "u_ci") %in% names(df))) {
    rect_df <- data.frame(
      x1 = x_lo, x2 = x_hi,
      lo = pmax(0, df$l_ci), hi = df$u_ci
    )
    rect_df <- rect_df[is.finite(rect_df$lo) & is.finite(rect_df$hi), , drop = FALSE]
    if (nrow(rect_df) > 0L) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(rect_df) |>
        jaspGraphsNg::vl_mark_rect(opacity = 0.2, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x  = jaspGraphsNg::vl_q("x1", title = x_title, scale = jaspGraphsNg::vl_scale(domain = I(c(0, 1)))),
          x2 = jaspGraphsNg::vl_field("x2"),
          y  = jaspGraphsNg::vl_q("lo", title = "Relative Publication Probability (\u03c9)", scale = jaspGraphsNg::vl_scale(zero = TRUE)),
          y2 = jaspGraphsNg::vl_field("hi")
        )
    }
  }
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(step_df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.2, clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, order = jaspGraphsNg::vl_q("seq_i"))

  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = 460L, height = 320L, title = title)
}

#' Build a theme-free Vega-Lite v6 prior vs. posterior density plot for Bayesian Meta-Analysis / RoBMA (Wave 2B).
ma_plot_prior_posterior <- function(x,
                                    prior_density = NULL,
                                    posterior_density,
                                    point_est = NULL,
                                    ci_lb = NULL,
                                    ci_ub = NULL,
                                    x_label = "Effect Size",
                                    palette = "colorblind",
                                    title = NULL) {
  post_df <- data.frame(x = as.numeric(x), density = as.numeric(posterior_density), dist = "Posterior", stringsAsFactors = FALSE)
  comb_df <- post_df
  lvls <- "Posterior"
  if (!is.null(prior_density) && length(prior_density) == length(x)) {
    prior_df <- data.frame(x = as.numeric(x), density = as.numeric(prior_density), dist = "Prior", stringsAsFactors = FALSE)
    comb_df <- rbind(prior_df, post_df)
    lvls <- c("Prior", "Posterior")
  }
  comb_df <- comb_df[is.finite(comb_df$x) & is.finite(comb_df$density), , drop = FALSE]

  x_enc <- jaspGraphsNg::vl_q("x", title = x_label, scale = jaspGraphsNg::vl_scale(zero = FALSE))
  y_enc <- jaspGraphsNg::vl_q("density", title = "Density", scale = jaspGraphsNg::vl_scale(zero = TRUE))
  col_enc <- jaspGraphsNg::vl_n(
    "dist",
    title  = "Distribution",
    scale  = .ma_color_scale(lvls, palette),
    legend = jaspGraphsNg::vl_legend(title = "Distribution", orient = "top")
  )

  layers <- list(
    jaspGraphsNg::vl_chart(comb_df) |>
      jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, color = col_enc, order = jaspGraphsNg::vl_q("x"))
  )

  if (ma_is_finite_scalar(point_est) && ma_is_finite_scalar(ci_lb) && ma_is_finite_scalar(ci_ub)) {
    y_bar <- max(comb_df$density, na.rm = TRUE) * 1.06
    ci_df <- data.frame(est = point_est, lo = ci_lb, hi = ci_ub, y = y_bar)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ci_df) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 2.2, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x  = jaspGraphsNg::vl_q("lo", title = x_label, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
        x2 = jaspGraphsNg::vl_field("hi"),
        y  = jaspGraphsNg::vl_q("y", title = "Density", scale = jaspGraphsNg::vl_scale(zero = TRUE))
      )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ci_df) |>
      jaspGraphsNg::vl_mark_circle(size = 75, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("est", title = x_label, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
        y = jaspGraphsNg::vl_q("y", title = "Density", scale = jaspGraphsNg::vl_scale(zero = TRUE))
      )
  }

  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared") |>
    jaspGraphsNg::vl_properties(width = 480L, height = 340L, title = title)
}
