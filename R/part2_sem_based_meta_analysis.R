# SEM-Based Meta-Analysis (`SemBasedMetaAnalysis` -> `meta_analysis_sem_based_meta_analysis`)
# Ported from jaspMetaAnalysis PR #506 (`sembasedmetaanalysis.R`) using `metaSEM::lavaan2RAM`
# and `metaSEM::sem` with `OpenMx` and `lavaan` (native Vega-Lite v6 path diagrams).
# Depends only on `common.R`, `plots_common.R`, and `part2_meta_analytic_sem.R` (alphabetically earlier).

SEMMETA_MODEL_ITEM_SCHEMA <- jaspNg::jasp_options(
  value  = jaspNg::opt_string(default = "Model 1"),
  syntax = jaspNg::opt_any(default = "")
)

SemBasedMetaAnalysisOptions <- do.call(
  jaspNg::jasp_options,
  c(
    list(
      models                                 = jaspNg::opt_list(
        default = list(list(value = "Model 1", syntax = "")),
        item_schema = SEMMETA_MODEL_ITEM_SCHEMA
      ),
      model_fit_measures                     = jaspNg::opt_bool(default = FALSE),
      model_convergence                      = jaspNg::opt_bool(default = FALSE),
      pairwise_model_comparison              = jaspNg::opt_bool(default = FALSE),
      model_summary                          = jaspNg::opt_bool(default = TRUE),
      model_summary_confidence_interval_type = jaspNg::opt_enum(c("standardErrors", "likelihoodBased"), default = "standardErrors")
    ),
    ma_opts_sem_path_diagram_section()
  )
)

# ── 1. Safe D11 Column Aliasing & Syntax Translation Helpers ──────────────────

.semmeta_escape_regex <- function(s) {
  gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", s)
}

#' Rewrite column tokens (both raw D11 tokens and display names, including `data.<col>` prefixes)
#' in a lavaan syntax string to short safe aliases (`v1`, `v2`, ...) so OpenMx/lavaan never see
#' D11 tokens or spaces/punctuation.
.semmeta_build_safe_context <- function(data) {
  df_raw <- data$select(data$columns)$to_data_frame(include_row_id = FALSE)
  real_cols <- names(df_raw)
  amap <- ma_alias_map(real_cols, prefix = "v")
  disp_names <- vapply(real_cols, function(c) ma_display_name(data, c), character(1L), USE.NAMES = FALSE)
  names(disp_names) <- real_cols
  safe_to_disp <- stats::setNames(disp_names[real_cols], unname(amap$to_safe[real_cols]))

  # Map all column aliases (view-cast tokens, raw tokens, display names) -> physical safe alias
  alias_to_safe <- list()
  for (rc in real_cols) {
    sc <- amap$to_safe[[rc]]
    dp <- disp_names[[rc]]
    alias_to_safe[[rc]] <- sc
    if (nzchar(dp)) alias_to_safe[[dp]] <- sc
  }
  for (ac in data$columns) {
    if (!(ac %in% names(alias_to_safe))) {
      dp <- ma_display_name(data, ac)
      if (nzchar(dp) && dp %in% names(alias_to_safe)) {
        alias_to_safe[[ac]] <- alias_to_safe[[dp]]
      }
    }
  }

  df_safe <- ma_rename_to_safe(df_raw, amap)
  for (cn in names(df_safe)) {
    df_safe[[cn]] <- suppressWarnings(ma_to_numeric(df_safe[[cn]]))
  }

  list(
    amap          = amap,
    disp_names    = disp_names,
    safe_to_disp  = safe_to_disp,
    alias_to_safe = alias_to_safe,
    df_safe       = df_safe
  )
}

.semmeta_translate_syntax_to_safe <- function(syntax_info, ctx) {
  txt <- syntax_info$text
  if (!ma_nonempty_str(txt)) {
    return(list(syntax_safe = "", obs_safe = character(0), error = NULL))
  }

  # Lookup pairs: every alias token and display name -> physical safe column name (longest first!)
  pairs <- ctx$alias_to_safe
  keys <- names(pairs)[order(nchar(names(pairs)), decreasing = TRUE)]

  out_txt <- txt
  for (k in keys) {
    sc <- pairs[[k]]
    ek <- .semmeta_escape_regex(k)
    # First replace `data.<k>` definition variable references
    out_txt <- gsub(paste0("(?<![A-Za-z0-9_.])data\\.", ek, "(?![A-Za-z0-9_.])"),
                    paste0("data.", sc), out_txt, perl = TRUE)
    # Then replace standalone variable identifiers (skipping anything immediately preceded by `data.`)
    out_txt <- gsub(paste0("(?<![A-Za-z0-9_.])", ek, "(?![A-Za-z0-9_.])"),
                    sc, out_txt, perl = TRUE)
  }

  # Determine observed variables in safe space
  parsed_safe <- masem_parse_syntax_input(out_txt, prefer_original = FALSE)
  if (!is.null(parsed_safe$parse_err)) {
    return(list(syntax_safe = out_txt, obs_safe = character(0), error = parsed_safe$parse_err))
  }

  # Prefer QML-declared columns if provided, intersected with safe columns; otherwise use parsed observed vars
  qml_safe <- character(0)
  for (qc in syntax_info$qml_cols) {
    if (qc %in% names(pairs)) qml_safe <- c(qml_safe, pairs[[qc]])
  }
  obs_safe <- if (length(qml_safe) > 0L) {
    unique(intersect(qml_safe, names(ctx$df_safe)))
  } else {
    unique(intersect(parsed_safe$obs_vars, names(ctx$df_safe)))
  }

  if (length(obs_safe) == 0L) {
    return(list(
      syntax_safe = out_txt,
      obs_safe    = character(0),
      error       = "No observed dataset variables were recognized in the model syntax."
    ))
  }

  list(syntax_safe = out_txt, obs_safe = obs_safe, error = NULL)
}

.semmeta_decode_text <- function(txt, safe_to_disp) {
  if (!ma_nonempty_str(txt)) return(txt %||% "")
  out <- as.character(txt)
  keys <- names(safe_to_disp)[order(nchar(names(safe_to_disp)), decreasing = TRUE)]
  for (k in keys) {
    ek <- .semmeta_escape_regex(k)
    disp <- safe_to_disp[[k]]
    out <- gsub(paste0("(?<![A-Za-z0-9_])", ek, "(?![A-Za-z0-9_])"), disp, out, perl = TRUE)
  }
  out
}

# ── 2. Cached Per-Model Fit Step ──────────────────────────────────────────────

semmeta_fit_model_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(df_safe, obs_safe, syntax_safe, intervals_type, safe_to_disp) {
    if (!ma_nonempty_str(syntax_safe)) {
      return(list(empty = TRUE, error = NULL, fit = NULL))
    }
    masem_init_openmx()

    ram <- tryCatch(
      metaSEM::lavaan2RAM(
        model         = syntax_safe,
        obs.variables = obs_safe,
        std.lv        = FALSE
      ),
      error = function(e) e
    )
    if (inherits(ram, "error")) {
      return(list(empty = FALSE, error = conditionMessage(ram), fit = NULL))
    }

    iv_code <- if (identical(intervals_type, "likelihoodBased")) "LB" else "z"
    fit <- tryCatch(
      suppressWarnings(metaSEM::sem(
        RAM                 = ram,
        data                = df_safe,
        intervals.type      = iv_code,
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

    coefs <- NULL
    if (!is.null(sm) && !is.null(sm$coefficients)) {
      cdf <- as.data.frame(sm$coefficients)
      colnames(cdf)[seq_len(min(6L, ncol(cdf)))] <- c("estimate", "se", "lCi", "uCi", "z", "p")[seq_len(min(6L, ncol(cdf)))]
      cdf$parameter <- vapply(rownames(cdf), .semmeta_decode_text, character(1L), safe_to_disp = safe_to_disp, USE.NAMES = FALSE)
      coefs <- cdf
    }

    mxalg <- NULL
    if (!is.null(fit$mxalgebras) && !is.null(sm) && !is.null(sm$mxalgebras)) {
      adf <- as.data.frame(sm$mxalgebras)
      if (ncol(adf) >= 3L) {
        colnames(adf)[1:3] <- c("lCi", "estimate", "uCi")
        adf$parameter <- vapply(rownames(adf), .semmeta_decode_text, character(1L), safe_to_disp = safe_to_disp, USE.NAMES = FALSE)
        mxalg <- adf
      }
    }

    ram_diag <- .masem_extract_ram_for_diagram(
      fit = fit,
      decode_fn = function(s) .semmeta_decode_text(s, safe_to_disp)
    )

    list(
      empty    = FALSE,
      error    = NULL,
      fit      = fit,
      coefs    = coefs,
      mxalg    = mxalg,
      warnings = masem_check_openmx_warnings(sm),
      logLik   = if (!is.null(ll)) as.numeric(ll) else NA_real_,
      df       = if (!is.null(ll)) as.integer(attr(ll, "df")) else NA_integer_,
      AIC      = aic_v,
      BIC      = bic_v,
      ram_diag = ram_diag
    )
  }

# ── 3. Main Analysis Entry Point ──────────────────────────────────────────────

#' SEM-Based Meta-Analysis (`SemBasedMetaAnalysis`).
#' @export
meta_analysis_sem_based_meta_analysis <- jaspNg::jasp_analysis(
  "SemBasedMetaAnalysis",
  options    = SemBasedMetaAnalysisOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  if (is.null(data) || length(data$columns) == 0L) {
    return(report)
  }

  models_raw <- opts$models %||% list()
  if (length(models_raw) == 0L) return(report)

  ctx <- .semmeta_build_safe_context(data)
  ci_type <- as.character(opts$model_summary_confidence_interval_type %||% "standardErrors")[1L]

  # Parse and fit each model independently (loop OUTSIDE cached step; tab title excluded from CAS key!)
  model_titles <- character(length(models_raw))
  translations <- vector("list", length(models_raw))
  fits         <- vector("list", length(models_raw))

  for (i in seq_along(models_raw)) {
    m <- as.list(models_raw[[i]])
    model_titles[i] <- if (ma_nonempty_str(m$value)) m$value else sprintf("Model %d", i)
    si <- masem_parse_syntax_input(m$syntax, prefer_original = FALSE)
    tr <- .semmeta_translate_syntax_to_safe(si, ctx)
    translations[[i]] <- tr

    if (!ma_nonempty_str(tr$syntax_safe)) {
      fits[[i]] <- list(empty = TRUE, error = NULL, fit = NULL)
    } else if (!is.null(tr$error)) {
      fits[[i]] <- list(empty = FALSE, error = tr$error, fit = NULL)
    } else {
      # Project only columns needed for this model (obs + definition vars) for tight CAS key
      parsed_def <- masem_parse_syntax_input(tr$syntax_safe, prefer_original = FALSE)$data_mods
      need_safe <- unique(intersect(c(tr$obs_safe, parsed_def), names(ctx$df_safe)))
      df_m <- ctx$df_safe[, need_safe, drop = FALSE]
      fits[[i]] <- semmeta_fit_model_step(
        df_safe        = df_m,
        obs_safe       = tr$obs_safe,
        syntax_safe    = tr$syntax_safe,
        intervals_type = ci_type,
        safe_to_disp   = ctx$safe_to_disp[need_safe]
      )
    }
  }

  has_any_fit <- any(vapply(fits, function(f) !isTRUE(f$empty), logical(1L)))
  if (!has_any_fit) return(report)

  # 1) Model Fit Measures Table
  if (isTRUE(opts$model_fit_measures)) {
    mf_rows <- list()
    mf_fns  <- character(0)
    for (i in seq_along(fits)) {
      fr <- fits[[i]]
      ttl <- model_titles[i]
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

  # 2) Pairwise Model Comparison Table
  if (isTRUE(opts$pairwise_model_comparison)) {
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
                comparison = sprintf("%s vs %s", model_titles[i], model_titles[j]),
                difChi2    = as.numeric(av$diffLL[2L]),
                difDf      = as.integer(round(ddf)),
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
      jaspNg::jasp_col("comparison", "",          "string"),
      jaspNg::jasp_col("difChi2",    "2\u0394LL", "number"),
      jaspNg::jasp_col("difDf",      "\u0394 df", "int"),
      jaspNg::jasp_col("p",          "p",         "pvalue")
    )
    report$table(id = "pairwise_comparison", title = "Pairwise Model Comparison",
                 columns = pc_cols, rows = ma_df_to_rows(pc_df, vapply(pc_cols, `[[`, character(1L), "key")),
                 footnotes = pc_fns)
  }

  # 3) Per-Model Coefficient Summary, Computed Estimates & Vega-Lite v6 Path Diagram
  is_lb <- identical(ci_type, "likelihoodBased")
  for (i in seq_along(fits)) {
    fr <- fits[[i]]
    if (isTRUE(fr$empty)) next
    sec <- jaspNg::jasp_report()

    if (!is.null(fr$error)) {
      sec$callout(id = paste0("m", i, "_err"), title = "Model Fit Failed", content = fr$error, level = "error")
    } else if (isTRUE(opts$model_summary)) {
      if (!is.null(fr$coefs) && nrow(fr$coefs) > 0L) {
        c_cols <- list(
          jaspNg::jasp_col("parameter", "",         "string"),
          jaspNg::jasp_col("estimate",  "Estimate", "number")
        )
        if (!is_lb) c_cols[[length(c_cols) + 1L]] <- jaspNg::jasp_col("se", "Standard Error", "number")
        c_cols <- c(c_cols, list(
          jaspNg::jasp_col("lCi", "Lower", "number", overtitle = "95% CI"),
          jaspNg::jasp_col("uCi", "Upper", "number", overtitle = "95% CI")
        ))
        if (!is_lb) {
          c_cols <- c(c_cols, list(
            jaspNg::jasp_col("z", "z", "number"),
            jaspNg::jasp_col("p", "p", "pvalue")
          ))
        }
        sec$table(
          id        = paste0("m", i, "_coef_summary"),
          title     = "Coefficient Summary",
          columns   = c_cols,
          rows      = ma_df_to_rows(fr$coefs, vapply(c_cols, `[[`, character(1L), "key")),
          footnotes = unique(fr$warnings %||% character(0))
        )
      }

      if (!is.null(fr$mxalg) && nrow(fr$mxalg) > 0L) {
        a_cols <- list(
          jaspNg::jasp_col("parameter", "",         "string"),
          jaspNg::jasp_col("estimate",  "Estimate", "number"),
          jaspNg::jasp_col("lCi",       "Lower",    "number", overtitle = "95% CI"),
          jaspNg::jasp_col("uCi",       "Upper",    "number", overtitle = "95% CI")
        )
        sec$table(
          id      = paste0("m", i, "_computed_estimates"),
          title   = "Computed Estimates Summary",
          columns = a_cols,
          rows    = ma_df_to_rows(fr$mxalg, vapply(a_cols, `[[`, character(1L), "key"))
        )
      }
    }

    if (isTRUE(opts$path_diagram)) {
      ram_d <- if (!is.null(fr$ram_diag)) {
        fr$ram_diag
      } else if (isTRUE(opts$path_diagram_show_parameter_names) && ma_nonempty_str(translations[[i]]$syntax_safe)) {
        .masem_extract_ram_for_diagram(
          syntax_text = translations[[i]]$syntax_safe,
          obs_vars    = translations[[i]]$obs_safe,
          std_lv      = FALSE,
          decode_fn   = function(s) .semmeta_decode_text(s, ctx$safe_to_disp)
        )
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
          title            = sprintf("Path Diagram (%s)", model_titles[i])
        )
        if (!is.null(pd_spec)) {
          sec$plot(id = paste0("m", i, "_path_diagram"), title = "Path Diagram", spec = pd_spec)
        }
      }
    }
    if (length(sec$.nodes) > 0L) {
      report$section(id = paste0("model_", i), title = model_titles[i], children = sec$.nodes)
    }
  }

  report
}
