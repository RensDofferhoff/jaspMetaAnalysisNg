# Meta-Analytic Structural Equation Modeling (`MetaAnalyticSem` -> `meta_analysis_meta_analytic_sem`)
# Ported from jaspMetaAnalysis PR #506 (`metaanalyticsem.R` + shared helpers from `sembasedmetaanalysis.R`).
# Uses `metaSEM::tssem1`, `metaSEM::lavaan2RAM`, `metaSEM::Cor2DataFrame`, `metaSEM::osmasem2`,
# `OpenMx`, and `lavaan` (native Vega-Lite v6 path diagrams, no legacy plotting/SEM deps).
# Also provides shared OpenMx initialization, syntax parsing, and VL6 path-diagram helpers used by
# `R/part2_sem_based_meta_analysis.R` (strictly alphabetical load-order safe).

# ── 1. Shared Options Schema Fragments & Analysis Options ─────────────────────

ma_opts_sem_path_diagram_section <- function() {
  list(
    path_diagram                       = jaspNg::opt_bool(default = FALSE),
    path_diagram_layout                = jaspNg::opt_enum(c("tree", "circle", "spring", "tree2", "circle2"), default = "tree"),
    path_diagram_show_parameter_names  = jaspNg::opt_bool(default = FALSE),
    path_diagram_manifest_node_width   = jaspNg::opt_number(default = 6.0, min = 0.1),
    path_diagram_latent_node_width     = jaspNg::opt_number(default = 8.0, min = 0.1),
    path_diagram_unit_vector_node_width = jaspNg::opt_number(default = 8.0, min = 0.1),
    path_diagram_label_size            = jaspNg::opt_number(default = 1.3, min = 0.1),
    path_diagram_edge_label_size       = jaspNg::opt_number(default = 0.9, min = 0.1),
    path_diagram_number_of_digits      = jaspNg::opt_int(default = 4L, min = 0L, max = 10L)
  )
}

MASEM_MODEL_ITEM_SCHEMA <- jaspNg::jasp_options(
  value                    = jaspNg::opt_string(default = "Model 1"),
  syntax                   = jaspNg::opt_any(default = ""),
  fix_latent_variance_to1  = jaspNg::opt_bool(default = TRUE, alias = "fixLatentVarianceTo1"),
  random_effects_sigma     = jaspNg::opt_enum(c("diagonal", "symmetric", "zero"), default = "diagonal"),
  random_effects_mu        = jaspNg::opt_enum(c("symmetric", "diagonal", "zero"), default = "symmetric"),
  random_effects_sigma_mu  = jaspNg::opt_enum(c("zero", "full"), default = "zero")
)

MetaAnalyticSemOptions <- do.call(
  jaspNg::jasp_options,
  c(
    list(
      correlation_covariance_matrix                      = jaspNg::opt_vars(default = character(0)),
      sample_size                                        = jaspNg::opt_var(default = NULL),
      means                                              = jaspNg::opt_vars(default = character(0)),
      data_input_type                                    = jaspNg::opt_enum(c("correlation", "covariance"), default = "correlation"),
      correlation                                        = jaspNg::opt_bool(default = TRUE),
      covariance                                         = jaspNg::opt_bool(default = FALSE),
      variable_name_separator                            = jaspNg::opt_enum(c("_", ".", "-", " "), default = "_"),
      available_variable_names                           = jaspNg::opt_bool(default = FALSE),
      number_of_estimates                                = jaspNg::opt_bool(default = FALSE),
      number_of_observations                             = jaspNg::opt_bool(default = FALSE),
      pooled_correlation_covariance_matrix               = jaspNg::opt_bool(default = FALSE),
      pooled_correlation_covariance_matrix_random_effects = jaspNg::opt_enum(c("diagonal", "symmetric", "zero"), default = "diagonal"),
      models                                             = jaspNg::opt_list(
        default = list(list(
          value                   = "Model 1",
          syntax                  = "",
          fix_latent_variance_to1 = TRUE,
          random_effects_sigma    = "diagonal",
          random_effects_mu       = "symmetric",
          random_effects_sigma_mu = "zero"
        )),
        item_schema = MASEM_MODEL_ITEM_SCHEMA
      ),
      sem_fit_measures                                   = jaspNg::opt_bool(default = FALSE),
      model_fit_measures                                 = jaspNg::opt_bool(default = FALSE),
      model_convergence                                  = jaspNg::opt_bool(default = FALSE),
      pairwise_model_comparison                          = jaspNg::opt_bool(default = FALSE),
      model_summary                                      = jaspNg::opt_bool(default = TRUE),
      model_summary_regression                           = jaspNg::opt_bool(default = TRUE),
      model_summary_means_intercepts                     = jaspNg::opt_bool(default = TRUE),
      model_summary_covariances                          = jaspNg::opt_bool(default = FALSE),
      model_summary_random_effects                       = jaspNg::opt_bool(default = FALSE),
      model_summary_show_matrix_indices                  = jaspNg::opt_bool(default = FALSE)
    ),
    ma_opts_sem_path_diagram_section()
  )
)

# ── 2. Shared OpenMx Init, Syntax Parsing & Diagnostics ───────────────────────

#' Initialize OpenMx options safely for metaSEM (single-threaded for sandbox safety).
masem_init_openmx <- function() {
  # OpenMx::mxRun() evaluates algebra expressions (e.g. %&%, vechs, vec2diag) on the search path.
  if (!("package:OpenMx" %in% search())) {
    suppressPackageStartupMessages(attachNamespace("OpenMx"))
  }
  if (!("package:metaSEM" %in% search())) {
    suppressPackageStartupMessages(attachNamespace("metaSEM"))
  }
  OpenMx::mxSetDefaultOptions()
  OpenMx::mxOption(NULL, "Default optimizer", "SLSQP")
  OpenMx::mxOption(NULL, "Gradient algorithm", "central")
  OpenMx::mxOption(NULL, "Optimality tolerance", "6.3e-14")
  OpenMx::mxOption(NULL, "Gradient iterations", 2L)
  OpenMx::mxOption(NULL, "Number of Threads", 1L)
  OpenMx::mxOption(NULL, "Calculate Hessian", "Yes")
  OpenMx::mxOption(NULL, "Standard Errors", "Yes")
  invisible(TRUE)
}

masem_re_type_code <- function(type) {
  switch(
    as.character(type %||% "diagonal")[1L],
    diagonal  = "Diag",
    symmetric = "Symm",
    zero      = "Zero",
    full      = "Full",
    "Diag"
  )
}

#' Extract clean lavaan syntax text, observed column names, and `data.` definition variables
#' from either a plain character string or a QML TextArea object.
masem_parse_syntax_input <- function(syntax_raw, prefer_original = FALSE) {
  model_txt <- ""
  orig_txt  <- ""
  qml_cols  <- character(0)
  data_mods <- character(0)

  if (is.character(syntax_raw) && length(syntax_raw) >= 1L) {
    model_txt <- paste(syntax_raw, collapse = "\n")
    orig_txt  <- model_txt
  } else if (is.list(syntax_raw)) {
    if (is.character(syntax_raw$model) && length(syntax_raw$model) >= 1L) {
      model_txt <- paste(syntax_raw$model, collapse = "\n")
    }
    if (is.character(syntax_raw$modelOriginal) && length(syntax_raw$modelOriginal) >= 1L) {
      orig_txt <- paste(syntax_raw$modelOriginal, collapse = "\n")
    }
    if (!nzchar(trimws(model_txt)) && nzchar(trimws(orig_txt))) model_txt <- orig_txt
    if (!nzchar(trimws(orig_txt))  && nzchar(trimws(model_txt))) orig_txt  <- model_txt
    if (!is.null(syntax_raw$columns)) {
      qml_cols <- as.character(unlist(syntax_raw$columns, use.names = FALSE))
      qml_cols <- qml_cols[!is.na(qml_cols) & nzchar(qml_cols)]
    }
    if (is.list(syntax_raw$prefixedColumns) && !is.null(syntax_raw$prefixedColumns[["data."]])) {
      data_mods <- as.character(unlist(syntax_raw$prefixedColumns[["data."]], use.names = FALSE))
      data_mods <- data_mods[!is.na(data_mods) & nzchar(data_mods)]
    }
  }

  chosen <- if (isTRUE(prefer_original) && nzchar(trimws(orig_txt))) orig_txt else model_txt

  # Also scan syntax directly for `data.<var>` definition variables (works for plain string input!)
  if (nzchar(trimws(chosen))) {
    dm <- regmatches(chosen, gregexpr("\\bdata\\.([A-Za-z0-9_.]+)", chosen, perl = TRUE))[[1L]]
    if (length(dm) > 0L) {
      data_mods <- unique(c(data_mods, sub("^data\\.", "", dm)))
    }
  }

  # Parse via lavaan::lavParseModelString (inline self-contained parser)
  parsed <- NULL
  parse_err <- NULL
  obs_vars <- character(0)
  lat_vars <- character(0)

  if (nzchar(trimws(chosen))) {
    pt <- tryCatch(lavaan::lavParseModelString(chosen, as.data.frame. = TRUE), error = function(e) e)
    if (inherits(pt, "error")) {
      parse_err <- conditionMessage(pt)
    } else if (is.data.frame(pt) && nrow(pt) > 0L) {
      parsed <- pt
      lat_vars <- unique(as.character(pt$lhs[pt$op == "=~"]))
      def_lhs  <- unique(as.character(pt$lhs[pt$op == ":="]))
      cand_vars <- unique(c(as.character(pt$lhs[pt$op != ":="]), as.character(pt$rhs[pt$op != ":="])))
      cand_vars <- cand_vars[!is.na(cand_vars) & nzchar(cand_vars) & cand_vars != "1"]
      obs_vars <- setdiff(cand_vars, c(lat_vars, def_lhs))
    }
  }

  list(
    text       = chosen,
    model      = model_txt,
    original   = orig_txt,
    qml_cols   = unique(qml_cols),
    data_mods  = unique(data_mods),
    obs_vars   = obs_vars,
    lat_vars   = lat_vars,
    parsed     = parsed,
    parse_err  = parse_err
  )
}

masem_check_openmx_warnings <- function(smry) {
  msgs <- character(0)
  if (is.null(smry) || !is.list(smry)) return(msgs)
  if (!is.null(smry$infoDefinite) && !is.na(smry$infoDefinite) && !isTRUE(smry$infoDefinite)) {
    msgs <- c(msgs, "Information matrix is not positive definite (not at a candidate optimum). Standard errors may be unreliable.")
  }
  if (!is.null(smry$CFI) && !is.null(smry$TLI) && !is.null(smry$RMSEA) && !is.null(smry$fitUnits)) {
    if (!is.null(smry$independence) && !is.na(smry$independence) &&
        !is.null(smry$likelihood) && !is.na(smry$likelihood) &&
        smry$independence < smry$likelihood) {
      msgs <- c(msgs, "Model may be mis-specified (fits worse than independence model).")
    }
  }
  if (!is.null(smry$npsolMessage) && ma_nonempty_str(smry$npsolMessage)) {
    msgs <- c(msgs, smry$npsolMessage)
  }
  unique(msgs)
}

# ── 3. Native Vega-Lite v6 SEM Path Diagram Builder ───────────────────────────

.masem_extract_ram_for_diagram <- function(fit = NULL, syntax_text = NULL, obs_vars = NULL,
                                           std_lv = TRUE, decode_fn = function(x) x) {
  A <- S <- F_mat <- M <- NULL
  A_lbl <- S_lbl <- M_lbl <- NULL
  node_names <- character(0)
  is_manifest <- logical(0)

  if (!is.null(fit)) {
    if (inherits(fit, "osmasem2")) {
      A <- fit$mx.fit$Amatrix$values
      S <- fit$mx.fit$Smatrix$values
      F_mat <- fit$mx.fit$Fmatrix$values
      A_lbl <- fit$mx.fit$Amatrix$labels
      S_lbl <- fit$mx.fit$Smatrix$labels
      if (isTRUE(fit$mean.analysis) && !is.null(fit$mx.fit$Mmatrix)) {
        M <- fit$mx.fit$Mmatrix$values
        M_lbl <- fit$mx.fit$Mmatrix$labels
      }
      node_names <- colnames(A) %||% colnames(F_mat)
      is_manifest <- node_names %in% (rownames(F_mat) %||% fit$data$obslabels)
    } else if (!is.null(fit$mx.fit)) {
      A <- fit$mx.fit@matrices$Amatrix$values
      S <- fit$mx.fit@matrices$Smatrix$values
      F_mat <- fit$mx.fit@matrices$Fmatrix$values
      M <- fit$mx.fit@matrices$Mmatrix$values
      A_lbl <- fit$mx.fit@matrices$Amatrix$labels
      S_lbl <- fit$mx.fit@matrices$Smatrix$labels
      M_lbl <- if (!is.null(fit$mx.fit@matrices$Mmatrix)) fit$mx.fit@matrices$Mmatrix$labels else NULL

      # Evaluate definition variables (data.<col>) at their sample means matching .semmeta2SemPlot
      RAM <- fit$RAM
      if (!is.null(RAM) && !is.null(fit$data)) {
        eval_def <- function(mat, rmat) {
          if (is.null(mat) || is.null(rmat)) return(mat)
          for (i in seq_len(min(nrow(mat), nrow(rmat)))) {
            for (j in seq_len(min(ncol(mat), ncol(rmat)))) {
              cell <- as.character(rmat[i, j])
              if (grepl("data\\.", cell)) {
                cname <- sub("^.*data\\.([A-Za-z0-9_.]+).*$", "\\1", cell, perl = TRUE)
                if (cname %in% names(fit$data)) {
                  mat[i, j] <- mean(as.numeric(fit$data[[cname]]), na.rm = TRUE)
                }
              }
            }
          }
          mat
        }
        A <- eval_def(A, RAM$A)
        S <- eval_def(S, RAM$S)
        if (!is.null(M)) M <- eval_def(M, RAM$M)
      }
      node_names <- colnames(A)
      is_manifest <- colSums(abs(F_mat) > 0) >= 1L
    }
  } else if (ma_nonempty_str(syntax_text)) {
    ram <- tryCatch(
      metaSEM::lavaan2RAM(model = syntax_text, obs.variables = obs_vars, std.lv = std_lv),
      error = function(e) NULL
    )
    if (is.null(ram)) return(NULL)
    parse_ram_mat <- function(rmat) {
      if (is.null(rmat)) return(list(val = NULL, lbl = NULL))
      nr <- nrow(rmat); nc <- ncol(rmat)
      val <- matrix(0, nr, nc, dimnames = dimnames(rmat))
      lbl <- matrix(NA_character_, nr, nc, dimnames = dimnames(rmat))
      for (i in seq_len(nr)) {
        for (j in seq_len(nc)) {
          s <- trimws(as.character(rmat[i, j]))
          if (grepl("\\*", s)) {
            parts <- strsplit(s, "*", fixed = TRUE)[[1L]]
            val[i, j] <- suppressWarnings(as.numeric(parts[1L]))
            if (is.na(val[i, j])) val[i, j] <- 1
            lbl[i, j] <- trimws(parts[2L])
          } else {
            v <- suppressWarnings(as.numeric(s))
            val[i, j] <- if (is.na(v)) 0 else v
            if (!is.na(v) && v != 0) lbl[i, j] <- s
          }
        }
      }
      list(val = val, lbl = lbl)
    }
    ap <- parse_ram_mat(ram$A)
    sp <- parse_ram_mat(ram$S)
    mp <- parse_ram_mat(ram$M)
    A <- ap$val; A_lbl <- ap$lbl
    S <- sp$val; S_lbl <- sp$lbl
    M <- mp$val; M_lbl <- mp$lbl
    F_mat <- ram$F
    node_names <- colnames(A)
    is_manifest <- colSums(abs(F_mat) > 0) >= 1L
  }

  if (is.null(A) || is.null(S) || length(node_names) == 0L) return(NULL)

  # Decode manifest/definition labels cleanly
  disp_names <- vapply(node_names, decode_fn, character(1L), USE.NAMES = FALSE)
  decode_mat <- function(lm) {
    if (is.null(lm)) return(NULL)
    out <- lm
    for (i in seq_len(nrow(out))) {
      for (j in seq_len(ncol(out))) {
        v <- out[i, j]
        if (!is.na(v) && nzchar(v)) out[i, j] <- decode_fn(v)
      }
    }
    out
  }

  list(
    A           = A,
    S           = S,
    M           = M,
    A_lbl       = decode_mat(A_lbl),
    S_lbl       = decode_mat(S_lbl),
    M_lbl       = decode_mat(M_lbl),
    node_names  = node_names,
    disp_names  = disp_names,
    is_manifest = as.logical(is_manifest)
  )
}

#' Build a crisp theme-free Vega-Lite v6 SEM Path Diagram.
masem_plot_path_diagram_vl6 <- function(ram_info,
                                        layout = "tree",
                                        show_param_names = FALSE,
                                        digits = 4L,
                                        manifest_width = 6.0,
                                        latent_width = 8.0,
                                        unit_width = 8.0,
                                        label_size = 1.3,
                                        edge_label_size = 0.9,
                                        title = "Path Diagram") {
  if (is.null(ram_info)) return(NULL)
  A <- ram_info$A; S <- ram_info$S; M <- ram_info$M
  n <- length(ram_info$disp_names)
  has_means <- !is.null(M) && any(abs(M) > 1e-10 | (!is.na(ram_info$M_lbl) & nzchar(ram_info$M_lbl)))

  # Build node table (including optional Intercept unit triangle node "1")
  n_tot <- if (has_means) n + 1L else n
  node_ids   <- c(ram_info$disp_names, if (has_means) "1")
  node_types <- c(ifelse(ram_info$is_manifest, "Manifest", "Latent"), if (has_means) "Intercept")

  # Compute deterministic coordinates per requested layout
  pos_x <- numeric(n_tot)
  pos_y <- numeric(n_tot)

  if (layout %in% c("circle", "circle2")) {
    ang <- seq(0, 2 * pi, length.out = n_tot + 1L)[seq_len(n_tot)] + if (identical(layout, "circle2")) pi / 4 else pi / 2
    pos_x <- cos(ang)
    pos_y <- sin(ang)
  } else if (identical(layout, "spring")) {
    # Deterministic Fruchterman-Reingold spring layout (no RNG)
    ang <- seq(0, 2 * pi, length.out = n_tot + 1L)[seq_len(n_tot)]
    pos_x <- cos(ang); pos_y <- sin(ang)
    adj <- matrix(0, n_tot, n_tot)
    adj[seq_len(n), seq_len(n)] <- ((abs(A) > 1e-10) | (abs(t(A)) > 1e-10) | (abs(S) > 1e-10)) * 1
    diag(adj) <- 0
    if (has_means) {
      m_on <- which(abs(as.numeric(M)) > 1e-10 | (!is.na(as.character(ram_info$M_lbl)) & nzchar(as.character(ram_info$M_lbl))))
      adj[n_tot, m_on] <- 1; adj[m_on, n_tot] <- 1
    }
    k_opt <- sqrt(4 / max(1L, n_tot))
    for (it in seq_len(60L)) {
      dx <- numeric(n_tot); dy <- numeric(n_tot)
      temp <- 0.35 * (1 - it / 65)
      for (i in seq_len(n_tot)) {
        for (j in seq_len(n_tot)) {
          if (i == j) next
          vx <- pos_x[i] - pos_x[j]; vy <- pos_y[i] - pos_y[j]
          d <- max(0.05, sqrt(vx^2 + vy^2))
          f_rep <- (k_opt^2) / d
          dx[i] <- dx[i] + (vx / d) * f_rep
          dy[i] <- dy[i] + (vy / d) * f_rep
          if (adj[i, j] > 0) {
            f_att <- (d^2) / k_opt
            dx[i] <- dx[i] - (vx / d) * f_att
            dy[i] <- dy[i] - (vy / d) * f_att
          }
        }
      }
      for (i in seq_len(n_tot)) {
        dl <- max(1e-6, sqrt(dx[i]^2 + dy[i]^2))
        pos_x[i] <- pos_x[i] + (dx[i] / dl) * min(dl, temp)
        pos_y[i] <- pos_y[i] + (dy[i] / dl) * min(dl, temp)
      }
    }
    # Normalize to [-1, 1]
    rx <- range(pos_x); ry <- range(pos_y)
    if (diff(rx) > 1e-6) pos_x <- 2 * (pos_x - rx[1L]) / diff(rx) - 1
    if (diff(ry) > 1e-6) pos_y <- 2 * (pos_y - ry[1L]) / diff(ry) - 1
  } else {
    # Hierarchical tree / tree2 layout (top-down for tree, left-right for tree2)
    has_in  <- rowSums(abs(A) > 1e-10) > 0L
    has_out <- colSums(abs(A) > 1e-10) > 0L
    tier <- integer(n)
    for (i in seq_len(n)) {
      if (!ram_info$is_manifest[i]) {
        tier[i] <- if (has_in[i] && has_out[i]) 2L else if (has_in[i]) 3L else 1L
      } else {
        tier[i] <- if (has_in[i] && !has_out[i]) 3L else if (!has_in[i] && has_out[i]) 1L else 2L
      }
    }
    u_tiers <- sort(unique(tier))
    y_lvls <- seq(0.85, -0.55, length.out = max(1L, length(u_tiers)))
    for (ti in seq_along(u_tiers)) {
      idx <- which(tier == u_tiers[ti])
      xs <- if (length(idx) == 1L) 0 else seq(-0.85, 0.85, length.out = length(idx))
      pos_x[idx] <- xs
      pos_y[idx] <- y_lvls[ti]
    }
    if (has_means) {
      pos_x[n_tot] <- 0
      pos_y[n_tot] <- -0.95
    }
    if (identical(layout, "tree2")) {
      tmp <- pos_x; pos_x <- -pos_y; pos_y <- tmp
    }
  }

  fmt_edge <- function(val, lbl) {
    if (isTRUE(show_param_names) && !is.na(lbl) && nzchar(trimws(lbl))) return(as.character(lbl))
    if (ma_is_finite_scalar(val)) sprintf(paste0("%.", as.integer(digits), "f"), val) else ""
  }

  width_px  <- 560.0
  height_px <- 400.0
  edge_font <- max(9.5, min(14, round(10.5 * as.numeric(edge_label_size), 1)))
  node_font <- max(9, min(16, round(9 * as.numeric(label_size))))

  # Collect off-diagonal covariance arcs (curved quadratic Bezier polylines) first so domain includes them
  cov_curves <- list()
  cov_lbls <- list()
  edge_counter <- 0L
  if (n >= 2L) {
    for (i in seq_len(n - 1L)) {
      for (j in seq.int(i + 1L, n)) {
        v <- S[j, i]
        lb <- if (!is.null(ram_info$S_lbl)) ram_info$S_lbl[j, i] else NA_character_
        active <- (is.finite(v) && abs(v) > 1e-10) || (isTRUE(show_param_names) && !is.na(lb) && nzchar(lb))
        if (!active) next
        edge_counter <- edge_counter + 1L
        x1 <- pos_x[i]; y1 <- pos_y[i]; x2 <- pos_x[j]; y2 <- pos_y[j]
        dx <- x2 - x1; dy <- y2 - y1
        len <- max(1e-6, sqrt(dx^2 + dy^2))
        nx <- -dy / len; ny <- dx / len
        cx <- 0.5 * (x1 + x2) + 0.25 * len * nx
        cy <- 0.5 * (y1 + y2) + 0.25 * len * ny
        t_seq <- seq(0.08, 0.92, length.out = 21L)
        bx <- (1 - t_seq)^2 * x1 + 2 * (1 - t_seq) * t_seq * cx + t_seq^2 * x2
        by <- (1 - t_seq)^2 * y1 + 2 * (1 - t_seq) * t_seq * cy + t_seq^2 * y2
        eid <- paste0("cov_", edge_counter)
        cov_curves[[length(cov_curves) + 1L]] <- data.frame(
          edge_id = eid, seq_i = seq_along(t_seq), x = bx, y = by,
          stringsAsFactors = FALSE
        )
        cov_lbls[[length(cov_lbls) + 1L]] <- data.frame(
          x = bx[11L], y = by[11L], label = fmt_edge(v, lb), stringsAsFactors = FALSE
        )
      }
    }
  }
  cov_df <- ma_safe_rbind(cov_curves)
  cov_lbl_df <- ma_safe_rbind(cov_lbls)

  # Diagonal variances annotated neatly beside each node
  var_lbls <- character(n_tot)
  for (i in seq_len(n)) {
    v <- S[i, i]
    lb <- if (!is.null(ram_info$S_lbl)) ram_info$S_lbl[i, i] else NA_character_
    if ((is.finite(v) && abs(v) > 1e-10) || (isTRUE(show_param_names) && !is.na(lb) && nzchar(lb))) {
      var_lbls[i] <- paste0("\u03c3\u00b2=", fmt_edge(v, lb))
    }
  }

  # Deterministic node area in px^2 (scale = NULL avoids collapsing single-type nodes)
  raw_w <- ifelse(node_types == "Manifest", manifest_width,
                  ifelse(node_types == "Latent", latent_width, unit_width))
  node_areas <- pmax(520, pmin(1500, as.numeric(raw_w) * 145))
  node_half_px <- 0.5 * sqrt(node_areas)

  nodes_df <- data.frame(
    name      = node_ids,
    node_type = node_types,
    x         = pos_x,
    y         = pos_y,
    var_y     = pos_y - 0.17,
    var_lbl   = var_lbls,
    size      = node_areas,
    stringsAsFactors = FALSE
  )

  # Compute padded symmetric domain before pixel-space edge geometry
  all_x <- c(nodes_df$x, if (nrow(cov_df) > 0L) cov_df$x)
  all_y <- c(nodes_df$y, nodes_df$var_y, if (nrow(cov_df) > 0L) cov_df$y)
  xlim <- range(all_x) + c(-0.38, 0.38)
  ylim <- range(all_y) + c(-0.32, 0.36)
  x_span <- max(1e-6, diff(xlim))
  y_span <- max(1e-6, diff(ylim))
  cent_x <- mean(pos_x)
  cent_y <- mean(pos_y)

  # Helper: build one directed edge row with pixel-accurate arrowhead angle + outward perpendicular label offset
  make_dir_edge <- function(i_from, i_to, val, lb) {
    x1 <- pos_x[i_from]; y1 <- pos_y[i_from]
    x2 <- pos_x[i_to];   y2 <- pos_y[i_to]
    dx_px <- (x2 - x1) / x_span * width_px
    dy_px <- -(y2 - y1) / y_span * height_px
    len_px <- max(1e-6, sqrt(dx_px^2 + dy_px^2))
    ux_px <- dx_px / len_px
    uy_px <- dy_px / len_px

    # Back off cleanly from node borders (leave room for enlarged directional arrowhead entering target)
    start_pad_px <- min(node_half_px[i_from] + 5.0, 0.25 * len_px)
    arrow_tip_pad_px <- min(node_half_px[i_to] + 7.5, 0.30 * len_px)
    line_end_pad_px <- min(arrow_tip_pad_px + 5.5, 0.35 * len_px)

    sx1 <- x1 + (start_pad_px * ux_px) / width_px * x_span
    sy1 <- y1 - (start_pad_px * uy_px) / height_px * y_span
    ax  <- x2 - (arrow_tip_pad_px * ux_px) / width_px * x_span
    ay  <- y2 + (arrow_tip_pad_px * uy_px) / height_px * y_span
    sx2 <- x2 - (line_end_pad_px * ux_px) / width_px * x_span
    sy2 <- y2 + (line_end_pad_px * uy_px) / height_px * y_span

    # Directional triangle-up rotation angle in screen coordinates (0 = up, 90 = right, 180 = down)
    ang <- (atan2(dy_px, dx_px) * 180.0 / pi + 90.0) %% 360.0

    # Crisp perpendicular outward offset so path lines never strike through diagonal edge labels
    lbl_txt <- fmt_edge(val, lb)
    mid_x <- 0.5 * (sx1 + sx2)
    mid_y <- 0.5 * (sy1 + sy2)
    nx_px <- -uy_px
    ny_px <- ux_px
    out_x_px <- (mid_x - cent_x) / x_span * width_px
    out_y_px <- -(mid_y - cent_y) / y_span * height_px
    dot_out <- out_x_px * nx_px + out_y_px * ny_px
    if (abs(dot_out) > 1e-4) {
      if (dot_out < 0) { nx_px <- -nx_px; ny_px <- -ny_px }
    } else if (ny_px > 0 || (abs(ny_px) < 1e-6 && nx_px < 0)) {
      nx_px <- -nx_px; ny_px <- -ny_px
    }
    w_lbl <- max(24.0, nchar(lbl_txt) * edge_font * 0.62)
    h_lbl <- edge_font + 2.0
    clear_px <- 0.5 * w_lbl * abs(nx_px) + 0.5 * h_lbl * abs(ny_px) + 7.0
    mx <- mid_x + (clear_px * nx_px) / width_px * x_span
    my <- mid_y - (clear_px * ny_px) / height_px * y_span

    data.frame(
      from = node_ids[i_from], to = node_ids[i_to],
      x = sx1, y = sy1, x2 = sx2, y2 = sy2,
      mx = mx, my = my,
      ax = ax, ay = ay, angle = ang,
      label = lbl_txt,
      stringsAsFactors = FALSE
    )
  }

  # Collect directed edges (A: col -> row; M: Intercept -> col)
  dir_rows <- list()
  for (r in seq_len(n)) {
    for (c_i in seq_len(n)) {
      v <- A[r, c_i]
      lb <- if (!is.null(ram_info$A_lbl)) ram_info$A_lbl[r, c_i] else NA_character_
      active <- (is.finite(v) && abs(v) > 1e-10) || (isTRUE(show_param_names) && !is.na(lb) && nzchar(lb))
      if (!active) next
      dir_rows[[length(dir_rows) + 1L]] <- make_dir_edge(c_i, r, v, lb)
    }
  }
  if (has_means) {
    for (c_i in seq_len(n)) {
      v <- M[1L, c_i]
      lb <- if (!is.null(ram_info$M_lbl)) ram_info$M_lbl[1L, c_i] else NA_character_
      active <- (is.finite(v) && abs(v) > 1e-10) || (isTRUE(show_param_names) && !is.na(lb) && nzchar(lb))
      if (!active) next
      dir_rows[[length(dir_rows) + 1L]] <- make_dir_edge(n_tot, c_i, v, lb)
    }
  }
  dir_df <- ma_safe_rbind(dir_rows)

  x_scale <- jaspGraphsNg::vl_scale(domain = as.numeric(xlim), zero = FALSE, nice = FALSE)
  y_scale <- jaspGraphsNg::vl_scale(domain = as.numeric(ylim), zero = FALSE, nice = FALSE)
  x_enc <- jaspGraphsNg::vl_q("x", title = NULL, scale = x_scale, axis = NULL)
  y_enc <- jaspGraphsNg::vl_q("y", title = NULL, scale = y_scale, axis = NULL)

  type_lvls <- as.character(unique(nodes_df$node_type))
  shape_map <- c(Manifest = "square", Latent = "circle", Intercept = "triangle-up")
  node_leg <- jaspGraphsNg::vl_legend(
    title             = "Node Type",
    orient            = "bottom",
    symbolOpacity     = 1.0,
    symbolFillOpacity = 0.45,
    symbolStrokeWidth = 2.0,
    symbolSize        = 150L
  )
  col_scale <- jaspGraphsNg::jg_discrete_color_scale(type_lvls, "colorblind")
  fill_enc <- jaspGraphsNg::vl_n("node_type", title = "Node Type", scale = col_scale, legend = node_leg)
  stroke_enc <- jaspGraphsNg::vl_n("node_type", title = "Node Type", scale = col_scale, legend = node_leg)
  shp_enc <- jaspGraphsNg::vl_n(
    "node_type",
    title  = "Node Type",
    scale  = jaspGraphsNg::vl_scale(domain = type_lvls, range = unname(shape_map[type_lvls])),
    legend = node_leg
  )

  layers <- list()

  # Covariance curves
  if (nrow(cov_df) > 0L) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(cov_df) |>
      jaspGraphsNg::vl_mark_line(strokeDash = c(4, 3), strokeWidth = 1.5, opacity = 0.78, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = x_enc, y = y_enc,
        detail = jaspGraphsNg::vl_n("edge_id"),
        order  = jaspGraphsNg::vl_q("seq_i")
      )
    if (nrow(cov_lbl_df) > 0L && any(nzchar(cov_lbl_df$label))) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(cov_lbl_df) |>
        jaspGraphsNg::vl_mark_text(fontSize = edge_font, dy = -8, clip = TRUE) |>
        jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, text = jaspGraphsNg::vl_text("label"))
    }
  }

  # Directed paths + enlarged directional arrowheads + cleanly offset labels
  if (nrow(dir_df) > 0L) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(dir_df) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 1.8, opacity = 0.88, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x  = x_enc, y = y_enc,
        x2 = jaspGraphsNg::vl_field("x2"),
        y2 = jaspGraphsNg::vl_field("y2"),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("from:N", title = "From"),
          jaspGraphsNg::vl_tooltip("to:N",   title = "To"),
          jaspGraphsNg::vl_tooltip("label:N", title = "Path")
        )
      )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(dir_df) |>
      jaspGraphsNg::vl_mark_point(shape = "triangle-up", filled = TRUE, size = 155, opacity = 0.95, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x     = jaspGraphsNg::vl_q("ax", title = NULL, scale = x_scale, axis = NULL),
        y     = jaspGraphsNg::vl_q("ay", title = NULL, scale = y_scale, axis = NULL),
        angle = jaspGraphsNg::vl_q("angle", scale = NULL)
      )
    lbl_d <- dir_df[nzchar(dir_df$label), , drop = FALSE]
    if (nrow(lbl_d) > 0L) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(lbl_d) |>
        jaspGraphsNg::vl_mark_text(fontSize = edge_font, baseline = "middle", clip = FALSE) |>
        jaspGraphsNg::vl_encode(
          x    = jaspGraphsNg::vl_q("mx", title = NULL, scale = x_scale, axis = NULL),
          y    = jaspGraphsNg::vl_q("my", title = NULL, scale = y_scale, axis = NULL),
          text = jaspGraphsNg::vl_text("label")
        )
    }
  }

  # Nodes (translucent fill + crisp 2px full-opacity stroke so both nodes and legend swatch pop in Light & Dark)
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(nodes_df) |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, fillOpacity = 0.28, strokeWidth = 2.0, strokeOpacity = 1.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x      = x_enc,
      y      = y_enc,
      fill   = fill_enc,
      stroke = stroke_enc,
      shape  = shp_enc,
      size   = jaspGraphsNg::vl_q("size", legend = NULL, scale = NULL),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("name:N", title = "Variable"),
        jaspGraphsNg::vl_tooltip("node_type:N", title = "Type"),
        jaspGraphsNg::vl_tooltip("var_lbl:N", title = "Variance")
      )
    )
  layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(nodes_df) |>
    jaspGraphsNg::vl_mark_text(fontSize = node_font, fontWeight = "bold", baseline = "middle", clip = TRUE) |>
    jaspGraphsNg::vl_encode(x = x_enc, y = y_enc, text = jaspGraphsNg::vl_text("name"))

  v_nodes <- nodes_df[nzchar(nodes_df$var_lbl), , drop = FALSE]
  if (nrow(v_nodes) > 0L) {
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(v_nodes) |>
      jaspGraphsNg::vl_mark_text(fontSize = max(8.5, edge_font - 1), opacity = 0.85, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x    = x_enc,
        y    = jaspGraphsNg::vl_q("var_y", title = NULL, scale = y_scale, axis = NULL),
        text = jaspGraphsNg::vl_text("var_lbl")
      )
  }

  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_resolve_scale(fill = "shared", stroke = "shared", shape = "shared") |>
    jaspGraphsNg::vl_resolve_legend(fill = "shared", stroke = "shared", shape = "shared") |>
    jaspGraphsNg::vl_properties(width = as.integer(width_px), height = as.integer(height_px), title = title)
}

# ── 4. MASEM Data Reconstruction & Cached Steps ───────────────────────────────

.masem_reconstruct_matrices <- function(data, opts, needed_mods = character(0)) {
  cc_cols <- as.character(opts$correlation_covariance_matrix %||% character(0))
  ss_col  <- opts$sample_size
  if (length(cc_cols) == 0L || !ma_nonempty_str(ss_col)) return(NULL)
  if (!(ss_col %in% data$columns) || any(!(cc_cols %in% data$columns))) return(NULL)

  mean_cols <- intersect(as.character(opts$means %||% character(0)), data$columns)
  sep <- as.character(opts$variable_name_separator %||% "_")[1L]

  # Resolve moderator columns by encoded name OR display name
  disp_all <- vapply(data$columns, function(c) ma_display_name(data, c), character(1L))
  mod_cols <- character(0)
  mod_disp <- character(0)
  for (m in unique(needed_mods)) {
    if (m %in% data$columns) {
      mod_cols <- c(mod_cols, m)
      mod_disp <- c(mod_disp, ma_display_name(data, m))
    } else {
      idx <- match(m, disp_all)
      if (!is.na(idx)) {
        mod_cols <- c(mod_cols, data$columns[idx])
        mod_disp <- c(mod_disp, m)
      }
    }
  }
  mod_cols <- setdiff(unique(mod_cols), c(cc_cols, mean_cols))

  sel_cols <- unique(c(cc_cols, ss_col, mean_cols, mod_cols))
  df <- data$select(sel_cols)$to_data_frame(include_row_id = FALSE)

  dec_cc <- vapply(cc_cols, function(c) ma_display_name(data, c), character(1L), USE.NAMES = FALSE)
  split_nms <- strsplit(dec_cc, sep, fixed = TRUE)
  for (i in seq_along(split_nms)) {
    if (length(split_nms[[i]]) != 2L) {
      jaspNg::jasp_validation_error(sprintf(
        "The 'Correlation/Covariance Matrix' variable '%s' does not split into exactly two variable names using separator '%s'.",
        dec_cc[i], sep
      ))
    }
  }
  var_names <- unique(unlist(split_nms, use.names = FALSE))
  p <- length(var_names)
  n_st <- nrow(df)

  cc_num <- as.data.frame(lapply(cc_cols, function(cn) ma_to_numeric(df[[cn]])), check.names = FALSE)
  names(cc_num) <- dec_cc

  is_cor <- !(identical(opts$data_input_type, "covariance") || isTRUE(opts$covariance))
  mats <- vector("list", n_st)
  for (i in seq_len(n_st)) {
    tm <- matrix(NA_real_, nrow = p, ncol = p, dimnames = list(var_names, var_names))
    for (j in seq_len(p)) {
      for (k in seq_len(p)) {
        if (j > k) {
          jk <- paste0(var_names[j], sep, var_names[k])
          kj <- paste0(var_names[k], sep, var_names[j])
          if (jk %in% dec_cc) {
            tm[j, k] <- cc_num[[jk]][i]
            tm[k, j] <- tm[j, k]
          } else if (kj %in% dec_cc) {
            tm[j, k] <- cc_num[[kj]][i]
            tm[k, j] <- tm[j, k]
          }
        }
      }
    }
    if (is_cor) {
      diag(tm) <- 1
      if (any(abs(tm) > 1, na.rm = TRUE)) {
        jaspNg::jasp_validation_error("The correlation matrix contains values outside [-1, 1]. Please check your input.")
      }
    } else {
      for (j in seq_len(p)) {
        jj <- paste0(var_names[j], sep, var_names[j])
        if (jj %in% dec_cc) tm[j, j] <- cc_num[[jj]][i]
      }
    }
    mats[[i]] <- tm
  }

  n_vec <- ma_to_numeric(df[[ss_col]])

  means_df <- NULL
  if (length(mean_cols) > 0L) {
    dec_m <- vapply(mean_cols, function(c) ma_display_name(data, c), character(1L), USE.NAMES = FALSE)
    extra_m <- setdiff(dec_m, var_names)
    if (length(extra_m) > 0L) {
      jaspNg::jasp_validation_error(sprintf(
        "The 'Means' variable input contains variable(s) not present in the Correlation/Covariance Matrix: %s.",
        paste(extra_m, collapse = ", ")
      ))
    }
    mdf <- as.data.frame(lapply(mean_cols, function(cn) ma_to_numeric(df[[cn]])), check.names = FALSE)
    names(mdf) <- dec_m
    for (miss in setdiff(var_names, dec_m)) mdf[[miss]] <- rep(NA_real_, n_st)
    means_df <- mdf[, var_names, drop = FALSE]
  }

  mod_df <- NULL
  if (length(mod_cols) > 0L) {
    mod_df <- as.data.frame(lapply(mod_cols, function(cn) ma_to_numeric(df[[cn]])), check.names = FALSE)
    names(mod_df) <- vapply(mod_cols, function(c) ma_display_name(data, c), character(1L), USE.NAMES = FALSE)
  }

  list(
    matrices  = mats,
    n         = n_vec,
    var_names = var_names,
    means     = means_df,
    mods      = mod_df,
    is_cor    = is_cor
  )
}

masem_tssem1_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(matrices, n_vec, is_cor, re_type_code) {
    masem_init_openmx()
    fit <- tryCatch(
      suppressWarnings(metaSEM::tssem1(
        Cov          = matrices,
        n            = n_vec,
        method       = if (identical(re_type_code, "Zero")) "FEM" else "REM",
        cor.analysis = is_cor,
        RE.type      = re_type_code
      )),
      error = function(e) e
    )
    if (inherits(fit, "error")) return(list(error = conditionMessage(fit)))
    sm <- tryCatch(summary(fit), error = function(e) e)
    if (inherits(sm, "error")) return(list(error = conditionMessage(sm)))
    list(error = NULL, coefficients = as.data.frame(sm$coefficients), re_type = re_type_code)
  }

masem_fit_model_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(matrices, n_vec, means_df, mod_df, var_names, syntax_text, is_cor,
           fix_lv, re_sigma, re_mu, re_sigma_mu) {
    if (!ma_nonempty_str(syntax_text)) {
      return(list(empty = TRUE, error = NULL, fit = NULL))
    }
    masem_init_openmx()

    ram <- tryCatch(
      metaSEM::lavaan2RAM(
        model         = syntax_text,
        obs.variables = var_names,
        std.lv        = if (isTRUE(is_cor)) TRUE else isTRUE(fix_lv)
      ),
      error = function(e) e
    )
    if (inherits(ram, "error")) {
      return(list(empty = FALSE, error = conditionMessage(ram), fit = NULL))
    }

    data_call <- list(x = matrices, n = n_vec, cor.analysis = is_cor)
    if (!is.null(means_df)) data_call$Means <- means_df
    cor_df <- tryCatch(do.call(metaSEM::Cor2DataFrame, data_call), error = function(e) e)
    if (inherits(cor_df, "error")) {
      return(list(empty = FALSE, error = conditionMessage(cor_df), fit = NULL))
    }
    if (!is.null(mod_df) && ncol(mod_df) > 0L) {
      for (mn in names(mod_df)) cor_df$data[[mn]] <- mod_df[[mn]]
    }

    fit <- tryCatch(
      suppressWarnings(metaSEM::osmasem2(
        RAM                 = ram,
        data                = cor_df,
        cor.analysis        = is_cor,
        mean.analysis       = !is.null(means_df),
        RE.type.Sigma       = masem_re_type_code(re_sigma),
        RE.type.Mu          = masem_re_type_code(re_mu),
        RE.type.SigmaMu     = masem_re_type_code(re_sigma_mu),
        replace.constraints = TRUE
      )),
      error = function(e) e
    )
    if (inherits(fit, "error")) {
      return(list(empty = FALSE, error = conditionMessage(fit), fit = NULL))
    }
    if (inherits(fit$mx.fit, "condition") || inherits(fit$mx.fit, "try-error")) {
      return(list(empty = FALSE, error = conditionMessage(fit$mx.fit), fit = NULL))
    }

    sm <- tryCatch(suppressWarnings(summary(fit)), error = function(e) NULL)
    ll <- tryCatch(stats::logLik(fit$mx.fit), error = function(e) NULL)
    aic_v <- tryCatch(as.numeric(stats::AIC(fit$mx.fit)), error = function(e) NA_real_)
    bic_v <- tryCatch(as.numeric(stats::BIC(fit$mx.fit)), error = function(e) NA_real_)
    ram_diag <- .masem_extract_ram_for_diagram(fit = fit)

    list(
      empty      = FALSE,
      error      = NULL,
      fit        = fit,
      params     = if (!is.null(sm) && is.data.frame(sm$parameters)) sm$parameters else NULL,
      status     = if (!is.null(sm$statusCode)) paste(sm$statusCode, collapse = ", ") else "",
      warnings   = masem_check_openmx_warnings(sm),
      logLik     = if (!is.null(ll)) as.numeric(ll) else NA_real_,
      df         = if (!is.null(ll)) as.integer(attr(ll, "df")) else NA_integer_,
      AIC        = aic_v,
      BIC        = bic_v,
      ram_diag   = ram_diag
    )
  }

masem_sem_fit_indices_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(fit_res) {
    if (is.null(fit_res$fit)) return(list(error = fit_res$error))
    masem_init_openmx()
    sm <- tryCatch(suppressWarnings(summary(fit_res$fit, fitIndices = TRUE)), error = function(e) e)
    if (inherits(sm, "error")) return(list(error = conditionMessage(sm)))
    list(
      error  = NULL,
      chi2   = as.numeric(sm$Chi %||% NA_real_),
      df     = as.integer(sm$ChiDoF %||% NA_integer_),
      p      = as.numeric(sm$p %||% NA_real_),
      cfi    = as.numeric(sm$CFI %||% NA_real_),
      tli    = as.numeric(sm$TLI %||% NA_real_),
      rmsea  = as.numeric(sm$RMSEA %||% NA_real_),
      prmsea = as.numeric(sm$RMSEAClose %||% NA_real_)
    )
  }

# ── 5. Main Analysis Entry Point ──────────────────────────────────────────────

#' Meta-Analytic Structural Equation Modeling (`MetaAnalyticSem`).
#' @export
meta_analysis_meta_analytic_sem <- jaspNg::jasp_analysis(
  "MetaAnalyticSem",
  options    = MetaAnalyticSemOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  models_raw <- opts$models %||% list()
  parsed_models <- lapply(seq_along(models_raw), function(i) {
    m <- as.list(models_raw[[i]])
    p <- masem_parse_syntax_input(m$syntax, prefer_original = TRUE)
    list(
      title        = if (ma_nonempty_str(m$value)) m$value else sprintf("Model %d", i),
      parsed       = p,
      fix_lv       = isTRUE(m$fix_latent_variance_to1),
      re_sigma     = as.character(m$random_effects_sigma %||% "diagonal")[1L],
      re_mu        = as.character(m$random_effects_mu %||% "symmetric")[1L],
      re_sigma_mu  = as.character(m$random_effects_sigma_mu %||% "zero")[1L]
    )
  })
  needed_mods <- unique(unlist(lapply(parsed_models, function(x) x$parsed$data_mods), use.names = FALSE))

  ds <- .masem_reconstruct_matrices(data, opts, needed_mods = needed_mods)
  if (is.null(ds)) {
    return(report)
  }

  vnames <- ds$var_names
  p <- length(vnames)
  mat_lbl <- if (ds$is_cor) "Correlation" else "Covariance"

  # 1) Available variable names
  if (isTRUE(opts$available_variable_names)) {
    report$text(
      id      = "available_variable_names",
      title   = "Available Variable Names",
      content = paste(paste0("- `", vnames, "`"), collapse = "\n")
    )
  }

  # 2) Descriptives: Number of estimates / observations
  emit_desc_mat <- function(kind) {
    is_est <- identical(kind, "estimates")
    mat <- matrix(NA_integer_, nrow = p, ncol = p)
    for (j in seq_len(p)) {
      for (k in seq_len(p)) {
        if (j > k) {
          pres <- !is.na(vapply(ds$matrices, function(m) m[j, k], numeric(1L)))
          mat[j, k] <- if (is_est) as.integer(sum(pres)) else as.integer(round(sum(ds$n[pres], na.rm = TRUE)))
        }
      }
      if (!ds$is_cor) {
        pres <- !is.na(vapply(ds$matrices, function(m) m[j, j], numeric(1L)))
        mat[j, j] <- if (is_est) as.integer(sum(pres)) else as.integer(round(sum(ds$n[pres], na.rm = TRUE)))
      }
    }
    col_keys <- paste0("v", seq_len(p))
    df_out <- as.data.frame(mat)
    names(df_out) <- col_keys
    df_out$variable <- vnames
    cols <- c(
      list(jaspNg::jasp_col("variable", "Variable", "string")),
      lapply(seq_len(p), function(j) jaspNg::jasp_col(col_keys[j], vnames[j], "int"))
    )
    ttl <- sprintf("%s: %s Matrix", if (is_est) "Number of Estimates" else "Number of Observations", mat_lbl)
    report$table(id = paste0("desc_", kind, "_mat"), title = ttl,
                 columns = cols, rows = ma_df_to_rows(df_out, c("variable", col_keys)))

    if (!is.null(ds$means)) {
      cnts <- vapply(vnames, function(vn) {
        pres <- !is.na(ds$means[[vn]])
        if (is_est) as.integer(sum(pres)) else as.integer(round(sum(ds$n[pres], na.rm = TRUE)))
      }, integer(1L))
      m_df <- data.frame(variable = vnames, count = cnts, stringsAsFactors = FALSE)
      m_cols <- list(
        jaspNg::jasp_col("variable", "Variable", "string"),
        jaspNg::jasp_col("count", if (is_est) "Estimates" else "Observations", "int")
      )
      report$table(id = paste0("desc_", kind, "_means"),
                   title = sprintf("%s: Means", if (is_est) "Number of Estimates" else "Number of Observations"),
                   columns = m_cols, rows = ma_df_to_rows(m_df, c("variable", "count")))
    }
  }
  if (isTRUE(opts$number_of_estimates))    emit_desc_mat("estimates")
  if (isTRUE(opts$number_of_observations)) emit_desc_mat("observations")

  # 3) Pooled Correlation/Covariance Matrix (Stage-1 TSSEM1)
  if (isTRUE(opts$pooled_correlation_covariance_matrix)) {
    re_code <- masem_re_type_code(opts$pooled_correlation_covariance_matrix_random_effects)
    ts1 <- masem_tssem1_step(ds$matrices, ds$n, ds$is_cor, re_code)
    if (!is.null(ts1$error)) {
      report$callout(id = "pooled_mat_error", title = sprintf("Pooled %s Matrix", mat_lbl),
                     content = paste("The pooled matrix could not be computed:", ts1$error), level = "error")
    } else {
      cf <- ts1$coefficients
      colnames(cf)[seq_len(min(6L, ncol(cf)))] <- c("estimate", "se", "lCi", "uCi", "z", "p")[seq_len(min(6L, ncol(cf)))]
      cf_mat <- cf[grepl("^Intercept|^S", rownames(cf)), , drop = FALSE]
      cf_ran <- cf[grepl("^Tau", rownames(cf)), , drop = FALSE]

      cov_m <- matrix(NA_real_, nrow = p, ncol = p)
      idx_mat <- if (ds$is_cor) which(lower.tri(cov_m), arr.ind = TRUE) else which(!upper.tri(cov_m), arr.ind = TRUE)
      n_fill <- min(nrow(idx_mat), nrow(cf_mat))
      if (n_fill > 0L) {
        for (ii in seq_len(n_fill)) cov_m[idx_mat[ii, 1L], idx_mat[ii, 2L]] <- cf_mat$estimate[ii]
      }
      col_keys <- paste0("c", seq_len(p))
      pm_df <- as.data.frame(cov_m)
      names(pm_df) <- col_keys
      pm_df$variable <- vnames
      pm_cols <- c(
        list(jaspNg::jasp_col("variable", "Variable", "string")),
        lapply(seq_len(p), function(j) jaspNg::jasp_col(col_keys[j], vnames[j], "number"))
      )
      report$table(id = "pooled_matrix_table", title = sprintf("Pooled %s Matrix", mat_lbl),
                   columns = pm_cols, rows = ma_df_to_rows(pm_df, c("variable", col_keys)))

      # Pooled parameters table
      if (n_fill > 0L) {
        par_df <- cf_mat[seq_len(n_fill), , drop = FALSE]
        par_df$name <- mat_lbl
        par_df$row  <- vnames[idx_mat[seq_len(n_fill), 1L]]
        par_df$col  <- vnames[idx_mat[seq_len(n_fill), 2L]]
        if (nrow(cf_ran) > 0L && !identical(re_code, "Zero")) {
          if (identical(re_code, "Diag") && nrow(cf_ran) == n_fill) {
            cf_ran$name <- "Random Effect"
            cf_ran$row  <- vnames[idx_mat[seq_len(n_fill), 1L]]
            cf_ran$col  <- vnames[idx_mat[seq_len(n_fill), 2L]]
          } else {
            cf_ran$name <- "Random Effect"
            cf_ran$row  <- rownames(cf_ran)
            cf_ran$col  <- ""
          }
          par_df <- rbind(par_df, cf_ran)
        }
        pp_cols <- list(
          jaspNg::jasp_col("name",     "",               "string"),
          jaspNg::jasp_col("row",      "Row",            "string"),
          jaspNg::jasp_col("col",      "Column",         "string"),
          jaspNg::jasp_col("estimate", "Estimate",       "number"),
          jaspNg::jasp_col("se",       "Standard Error", "number"),
          jaspNg::jasp_col("lCi",      "Lower",          "number", overtitle = "95% CI"),
          jaspNg::jasp_col("uCi",      "Upper",          "number", overtitle = "95% CI"),
          jaspNg::jasp_col("z",        "z",              "number"),
          jaspNg::jasp_col("p",        "p",              "pvalue")
        )
        report$table(id = "pooled_parameters_table", title = sprintf("Pooled %s Matrix Parameters", mat_lbl),
                     columns = pp_cols, rows = ma_df_to_rows(par_df, vapply(pp_cols, `[[`, character(1L), "key")))
      }
    }
  }

  # 4) Fit each OSMASEM2 model independently (loop OUTSIDE cached step; tab title excluded from CAS key!)
  fits <- lapply(parsed_models, function(pm) {
    masem_fit_model_step(
      matrices    = ds$matrices,
      n_vec       = ds$n,
      means_df    = ds$means,
      mod_df      = ds$mods,
      var_names   = vnames,
      syntax_text = pm$parsed$text,
      is_cor      = ds$is_cor,
      fix_lv      = pm$fix_lv,
      re_sigma    = pm$re_sigma,
      re_mu       = pm$re_mu,
      re_sigma_mu = pm$re_sigma_mu
    )
  })
  has_any_fit <- any(vapply(fits, function(f) !isTRUE(f$empty), logical(1L)))

  # 5) SEM Fit Measures table (separate cached step for expensive fitIndices = TRUE)
  if (isTRUE(opts$sem_fit_measures) && has_any_fit) {
    sfi_rows <- lapply(seq_along(fits), function(i) {
      fi <- masem_sem_fit_indices_step(fits[[i]])
      data.frame(
        name   = parsed_models[[i]]$title,
        chi2   = fi$chi2 %||% NA_real_,
        df     = fi$df %||% NA_integer_,
        p      = fi$p %||% NA_real_,
        cfi    = fi$cfi %||% NA_real_,
        tli    = fi$tli %||% NA_real_,
        rmsea  = fi$rmsea %||% NA_real_,
        prmsea = fi$prmsea %||% NA_real_,
        stringsAsFactors = FALSE
      )
    })
    sfi_df <- ma_safe_rbind(sfi_rows)
    sfi_cols <- list(
      jaspNg::jasp_col("name",   "",               "string"),
      jaspNg::jasp_col("chi2",   "\u03c7\u00b2",   "number"),
      jaspNg::jasp_col("df",     "df",             "int"),
      jaspNg::jasp_col("p",      "p",              "pvalue"),
      jaspNg::jasp_col("cfi",    "CFI",            "number"),
      jaspNg::jasp_col("tli",    "TLI",            "number"),
      jaspNg::jasp_col("rmsea",  "RMSEA",          "number"),
      jaspNg::jasp_col("prmsea", "p(RMSEA < 0.05)", "number")
    )
    report$table(id = "sem_fit_measures", title = "SEM Fit Measures",
                 columns = sfi_cols, rows = ma_df_to_rows(sfi_df, vapply(sfi_cols, `[[`, character(1L), "key")))
  }

  # 6) Model Fit Measures table
  if (isTRUE(opts$model_fit_measures) && has_any_fit) {
    mf_rows <- list()
    mf_fns  <- character(0)
    for (i in seq_along(fits)) {
      fr <- fits[[i]]
      ttl <- parsed_models[[i]]$title
      if (!is.null(fr$error)) mf_fns <- c(mf_fns, sprintf("%s fit failed: %s", ttl, fr$error))
      if (length(fr$warnings) > 0L) mf_fns <- c(mf_fns, sprintf("%s: %s", ttl, fr$warnings))
      mf_rows[[length(mf_rows) + 1L]] <- data.frame(
        name   = ttl,
        logLik = fr$logLik %||% NA_real_,
        df     = fr$df %||% NA_integer_,
        aic    = fr$AIC %||% NA_real_,
        bic    = fr$BIC %||% NA_real_,
        stringsAsFactors = FALSE
      )
    }
    mf_df <- ma_safe_rbind(mf_rows)
    mf_cols <- list(
      jaspNg::jasp_col("name",   "",         "string"),
      jaspNg::jasp_col("logLik", "Log Lik.", "number"),
      jaspNg::jasp_col("df",     "df",       "int"),
      jaspNg::jasp_col("aic",    "AIC",      "number"),
      jaspNg::jasp_col("bic",    "BIC",      "number")
    )
    report$table(id = "model_fit_measures", title = "Model Fit Measures",
                 columns = mf_cols, rows = ma_df_to_rows(mf_df, vapply(mf_cols, `[[`, character(1L), "key")),
                 footnotes = unique(mf_fns))
  }

  # 7) Model Convergence table
  if (isTRUE(opts$model_convergence) && has_any_fit) {
    mc_rows <- lapply(seq_along(fits), function(i) {
      fr <- fits[[i]]
      data.frame(name = parsed_models[[i]]$title, status = fr$status %||% "", stringsAsFactors = FALSE)
    })
    mc_df <- ma_safe_rbind(mc_rows)
    report$table(
      id = "model_convergence", title = "Model Convergence",
      columns = list(jaspNg::jasp_col("name", "", "string"), jaspNg::jasp_col("status", "Status", "string")),
      rows = ma_df_to_rows(mc_df, c("name", "status"))
    )
  }

  # 8) Pairwise Model Comparison
  if (isTRUE(opts$pairwise_model_comparison) && has_any_fit) {
    pc_rows <- list()
    pc_fns  <- character(0)
    if (length(fits) < 2L) {
      pc_fns <- c("At least two models are required for pairwise model comparison.")
    } else {
      masem_init_openmx()
      for (i in seq_along(fits)) {
        for (j in seq_along(fits)) {
          if (i == j || is.null(fits[[i]]$fit) || is.null(fits[[j]]$fit)) next
          av <- tryCatch(as.data.frame(suppressWarnings(stats::anova(fits[[i]]$fit, fits[[j]]$fit))), error = function(e) NULL)
          if (!is.null(av) && nrow(av) >= 2L && "diffdf" %in% names(av)) {
            ddf <- suppressWarnings(as.numeric(av$diffdf[2L]))
            if (isTRUE(is.finite(ddf) && ddf > 0)) {
              pc_rows[[length(pc_rows) + 1L]] <- data.frame(
                comparison = sprintf("%s vs %s", parsed_models[[i]]$title, parsed_models[[j]]$title),
                difChi2    = as.numeric(av$diffLL[2L]),
                difDf      = jaspNg::jasp_cell_int(ddf) %||% NA_integer_,
                p          = as.numeric(av$p[2L]),
                stringsAsFactors = FALSE
              )
            }
          }
        }
      }
      if (length(pc_rows) == 0L) pc_fns <- c("No pairwise model comparison with at least one degree of freedom difference available.")
    }
    pc_df <- ma_safe_rbind(pc_rows)
    pc_cols <- list(
      jaspNg::jasp_col("comparison", "",            "string"),
      jaspNg::jasp_col("difChi2",    "2\u0394LL",   "number"),
      jaspNg::jasp_col("difDf",      "\u0394 df",   "int"),
      jaspNg::jasp_col("p",          "p",           "pvalue")
    )
    report$table(id = "pairwise_comparison", title = "Pairwise Model Comparison",
                 columns = pc_cols, rows = ma_df_to_rows(pc_df, vapply(pc_cols, `[[`, character(1L), "key")),
                 footnotes = pc_fns)
  }

  # 9) Per-model summaries & Vega-Lite v6 Path Diagrams
  for (i in seq_along(fits)) {
    fr <- fits[[i]]
    pm <- parsed_models[[i]]
    if (isTRUE(fr$empty) && !isTRUE(opts$path_diagram)) next
    sec <- jaspNg::jasp_report()

    if (!is.null(fr$error)) {
      sec$callout(id = paste0("m", i, "_err"), title = "Model Fit Failed", content = fr$error, level = "error")
    } else if (isTRUE(opts$model_summary) && !is.null(fr$params)) {
      par_all <- fr$params
      if (ncol(par_all) >= 12L) {
        colnames(par_all)[1:12] <- c("name", "matrix", "row", "col", "estimate", "se", "lCi", "uCi", "lCiMet", "uCiMet", "z", "p")
      } else {
        colnames(par_all)[seq_len(min(ncol(par_all), 6L))] <- c("name", "matrix", "row", "col", "estimate", "se")[seq_len(min(ncol(par_all), 6L))]
      }
      par_all$lCi <- as.numeric(par_all$estimate) - stats::qnorm(0.975) * as.numeric(par_all$se)
      par_all$uCi <- as.numeric(par_all$estimate) + stats::qnorm(0.975) * as.numeric(par_all$se)

      emit_sub_tbl <- function(key, title, mat_types) {
        sub <- par_all[par_all$matrix %in% mat_types, , drop = FALSE]
        if (nrow(sub) == 0L) return(invisible(NULL))
        cols <- list(jaspNg::jasp_col("name", "", "string"))
        if (isTRUE(opts$model_summary_show_matrix_indices)) {
          cols <- c(cols, list(jaspNg::jasp_col("row", "Row", "string"), jaspNg::jasp_col("col", "Column", "string")))
        }
        cols <- c(cols, list(
          jaspNg::jasp_col("estimate", "Estimate",       "number"),
          jaspNg::jasp_col("se",       "Standard Error", "number"),
          jaspNg::jasp_col("lCi",      "Lower",          "number", overtitle = "95% CI"),
          jaspNg::jasp_col("uCi",      "Upper",          "number", overtitle = "95% CI"),
          jaspNg::jasp_col("z",        "z",              "number"),
          jaspNg::jasp_col("p",        "p",              "pvalue")
        ))
        sec$table(id = paste0("m", i, "_", key), title = title,
                  columns = cols, rows = ma_df_to_rows(sub, vapply(cols, `[[`, character(1L), "key")))
      }

      if (isTRUE(opts$model_summary_regression)) {
        emit_sub_tbl("regression", "Regression Estimates", c("Amatrix", "Amatrixvars"))
      }
      if (isTRUE(opts$model_summary_means_intercepts) && !is.null(ds$means)) {
        emit_sub_tbl("means", "Mean/Intercept Estimates", c("Mmatrix", "Mmatrixvars"))
      }
      if (isTRUE(opts$model_summary_covariances)) {
        emit_sub_tbl("covariances", "Covariance Estimates", "Smatrix")
      }
      if (isTRUE(opts$model_summary_random_effects)) {
        emit_sub_tbl("random_effects", "Random Effects Estimates", c("TauCov", "TauMean"))
      }
    }

    if (isTRUE(opts$path_diagram)) {
      ram_d <- if (!is.null(fr$ram_diag)) {
        fr$ram_diag
      } else if (isTRUE(opts$path_diagram_show_parameter_names) && ma_nonempty_str(pm$parsed$text)) {
        .masem_extract_ram_for_diagram(syntax_text = pm$parsed$text, obs_vars = vnames, std_lv = ds$is_cor || pm$fix_lv)
      } else {
        NULL
      }
      if (!is.null(ram_d)) {
        pd_spec <- masem_plot_path_diagram_vl6(
          ram_info         = ram_d,
          layout           = opts$path_diagram_layout,
          show_param_names = isTRUE(opts$path_diagram_show_parameter_names),
          digits           = opts$path_diagram_number_of_digits,
          manifest_width   = opts$path_diagram_manifest_node_width,
          latent_width     = opts$path_diagram_latent_node_width,
          unit_width       = opts$path_diagram_unit_vector_node_width,
          label_size       = opts$path_diagram_label_size,
          edge_label_size  = opts$path_diagram_edge_label_size,
          title            = sprintf("Path Diagram (%s)", pm$title)
        )
        if (!is.null(pd_spec)) {
          sec$plot(id = paste0("m", i, "_path_diagram"), title = "Path Diagram", spec = pd_spec)
        }
      }
    }
    if (length(sec$.nodes) > 0L) {
      report$section(id = paste0("model_", i), title = pm$title, children = sec$.nodes)
    }
  }

  report
}
