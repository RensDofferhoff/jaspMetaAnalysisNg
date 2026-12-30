# Shared infrastructure, CRAN-bridge helpers, statistical formatting,
# multi-dataset matrix slot readers, and reusable QML option schema fragments
# for `jaspMetaAnalysisNg` (Parts 1, 2, and 3).

`%||%` <- function(a, b) if (is.null(a)) b else a

# ── 1. D11 / CRAN Bridge Helpers (wrapping `jaspNg`) ──────────────────────────

ma_bt <- function(x) jaspNg::jasp_backtick(x)

ma_alias_map <- function(cols, prefix = "v") jaspNg::jasp_alias_map(cols, prefix = prefix)

ma_rename_to_safe <- function(df, alias_map) jaspNg::jasp_rename_to_safe(df, alias_map)

ma_decode_aliases <- function(text, alias_map, data = NULL) {
  jaspNg::jasp_decode_aliases(text, alias_map, data = data)
}

ma_safe_formula <- function(lhs = NULL, rhs_terms = character(0), alias_map = NULL,
                            intercept = TRUE, env = baseenv()) {
  jaspNg::jasp_safe_formula(
    lhs       = lhs,
    rhs_terms = rhs_terms,
    alias_map = alias_map,
    intercept = intercept,
    env       = env
  )
}

ma_to_numeric <- function(x) jaspNg::jasp_to_numeric(x)

ma_to_factor <- function(x, levels = NULL, ordered = FALSE) {
  jaspNg::jasp_to_factor(x, levels = levels, ordered = ordered)
}

ma_with_seed <- function(set_seed, seed, expr) {
  jaspNg::jasp_with_optional_seed(set_seed, seed, expr)
}

ma_strip_env <- function(obj) jaspNg::jasp_strip_model_env(obj)

ma_display_name <- function(data, col) {
  if (is.null(col) || length(col) == 0L) return("")
  c1 <- as.character(col)[1L]
  if (is.na(c1) || !nzchar(c1)) return("")
  if (!is.null(data) && (is.environment(data) || is.list(data)) && is.function(data[["display_name"]])) {
    d <- tryCatch(data$display_name(c1), error = function(e) NULL)
    if (is.character(d) && length(d) == 1L && !is.na(d) && nzchar(d)) {
      if (grepl("jasp_enc_hex_", d, fixed = TRUE)) {
        dec <- tryCatch(jaspNg::decode_jasp_token(d), error = function(e) NULL)
        if (!is.null(dec) && nzchar(dec)) return(dec)
      }
      return(d)
    }
  }
  dec <- tryCatch(jaspNg::decode_jasp_token(c1), error = function(e) NULL)
  if (!is.null(dec) && nzchar(dec)) dec else c1
}

ma_slug_id <- function(x, prefix = "n") {
  raw <- paste(as.character(unlist(x, use.names = FALSE)), collapse = "_")
  if (grepl("jasp_enc_hex_", raw, fixed = TRUE)) {
    dec <- tryCatch(jaspNg::decode_jasp_token(raw), error = function(e) raw)
    if (!is.null(dec) && nzchar(dec)) raw <- dec
  }
  s <- tolower(gsub("[^A-Za-z0-9]+", "_", raw, perl = TRUE))
  s <- gsub("^_+|_+$", "", s)
  if (!nzchar(s)) s <- "item"
  if (nzchar(prefix)) paste0(prefix, "_", s) else s
}

# ── 2. Multi-Dataset Slot & Matrix Helpers (Zero Host Disk I/O) ───────────────

#' Extract primary dataset and optional named secondary dataset slots.
#' Works uniformly for `input_mode = "single"` (receives `jasp_dataset`) and
#' `input_mode = "multi"` (receives named list of `jasp_dataset` objects).
ma_extract_primary_and_slots <- function(datasets) {
  if (is.null(datasets)) {
    return(list(primary = NULL, slots = list()))
  }
  if (inherits(datasets, "jasp_dataset")) {
    return(list(primary = datasets, slots = list()))
  }
  if (is.list(datasets) && length(datasets) > 0L) {
    primary_key <- if ("primary" %in% names(datasets)) {
      "primary"
    } else if ("data" %in% names(datasets)) {
      "data"
    } else {
      names(datasets)[1L]
    }
    primary <- datasets[[primary_key]]
    sec_keys <- setdiff(names(datasets), primary_key)
    secondary <- if (length(sec_keys) > 0L) datasets[sec_keys] else list()
    return(list(primary = primary, slots = secondary))
  }
  list(primary = NULL, slots = list())
}

#' Extract a numeric matrix from an optional secondary `jasp_dataset` slot.
#' Never performs any host disk I/O.
ma_read_matrix_slot <- function(slot_ds,
                                cols = character(0),
                                row_name_col = NULL,
                                named = FALSE,
                                check_square = TRUE) {
  if (is.null(slot_ds) || !inherits(slot_ds, "jasp_dataset")) return(NULL)
  all_cols <- slot_ds$columns
  if (length(all_cols) == 0L) return(NULL)
  df <- slot_ds$select(all_cols)$to_data_frame(include_row_id = FALSE)
  if (nrow(df) == 0L || ncol(df) == 0L) return(NULL)

  disp_names <- vapply(names(df), function(cn) ma_display_name(slot_ds, cn), character(1L), USE.NAMES = FALSE)
  rnames <- NULL

  # Resolve explicit row_name_col or auto-detect leading non-numeric label column
  use_cols <- if (length(cols) > 0L) intersect(cols, names(df)) else names(df)
  if (ma_nonempty_str(row_name_col) && row_name_col %in% names(df)) {
    rnames <- as.character(df[[row_name_col]])
    use_cols <- setdiff(use_cols, row_name_col)
  } else if (isTRUE(named) && length(use_cols) >= 2L) {
    first_col <- df[[use_cols[1L]]]
    if (is.factor(first_col) || is.character(first_col)) {
      rnames <- as.character(first_col)
      use_cols <- use_cols[-1L]
    }
  }

  # Keep only columns convertible to numeric when cols not explicitly restricted
  if (length(cols) == 0L) {
    is_num <- vapply(use_cols, function(cn) {
      v <- df[[cn]]
      is.numeric(v) || is.integer(v) || (is.character(v) && all(is.na(v) | !is.na(suppressWarnings(as.numeric(v)))))
    }, logical(1L))
    use_cols <- use_cols[is_num]
  }
  if (length(use_cols) == 0L) return(NULL)

  mat_list <- lapply(use_cols, function(cn) ma_to_numeric(df[[cn]]))
  mat <- do.call(cbind, mat_list)
  cnames <- vapply(use_cols, function(cn) ma_display_name(slot_ds, cn), character(1L), USE.NAMES = FALSE)
  colnames(mat) <- cnames
  if (!is.null(rnames)) {
    rownames(mat) <- rnames
  } else if (isTRUE(named) && nrow(mat) == ncol(mat)) {
    rownames(mat) <- cnames
  }

  if (isTRUE(check_square) && nrow(mat) != ncol(mat)) {
    jaspNg::jasp_validation_error(sprintf(
      "The matrix dataset must be square (%d rows vs %d columns).",
      nrow(mat), ncol(mat)
    ))
  }
  mat
}

ma_get_example_maire2019_distance_matrix <- function() {
  env <- new.env(parent = emptyenv())
  tryCatch({
    utils::data("exampleMaire2019DistanceMatrix", package = "jaspMetaAnalysisNg", envir = env)
    env[["exampleMaire2019DistanceMatrix"]]
  }, error = function(e) NULL)
}

# ── 3. Scalar / Vector / Option Helpers ───────────────────────────────────────

ma_nonempty_str <- function(x) {
  is.character(x) && length(x) == 1L && !is.na(x) && nzchar(trimws(x))
}

ma_is_finite_scalar <- function(x) {
  is.numeric(x) && length(x) == 1L && !is.na(x) && is.finite(x)
}

ma_ci_level <- function(x, default = 0.95) {
  v <- suppressWarnings(as.numeric(x)[1L])
  if (is.na(v) || !is.finite(v) || v <= 0) return(default)
  if (v > 1 && v < 100) v <- v / 100
  if (v <= 0 || v >= 1) return(default)
  v
}

ma_parse_num_vec <- function(text, default = numeric(0)) {
  if (is.numeric(text)) {
    vals <- text[is.finite(text)]
    return(if (length(vals) > 0L) vals else default)
  }
  if (!ma_nonempty_str(text)) return(default)
  cleaned <- gsub("[()\\[\\]c]", "", trimws(text), perl = TRUE)
  parts <- trimws(strsplit(cleaned, "[,;\\s]+", perl = TRUE)[[1L]])
  parts <- parts[nzchar(parts)]
  if (length(parts) == 0L) return(default)
  vals <- vapply(parts, function(p) {
    if (grepl("^[-+]?[0-9.]+/[-+]?[0-9.]+$", p)) {
      ab <- as.numeric(strsplit(p, "/", fixed = TRUE)[[1L]])
      if (length(ab) == 2L && is.finite(ab[1L]) && is.finite(ab[2L]) && ab[2L] != 0) ab[1L] / ab[2L] else NA_real_
    } else {
      suppressWarnings(as.numeric(p))
    }
  }, numeric(1L))
  if (any(is.na(vals))) return(default)
  unname(vals)
}

ma_parse_int_vec <- function(text, default = integer(0)) {
  v <- ma_parse_num_vec(text, default = numeric(0))
  if (length(v) == 0L || any(abs(v - round(v)) > 1e-8)) return(default)
  as.integer(round(v))
}

ma_method_to_metafor <- function(method, analysis = "metaAnalysis") {
  m <- as.character(method %||% "restrictedML")[1L]
  if (identical(analysis, "generalizedMetaAnalysis")) {
    return(switch(
      m,
      maximumLikelihood = "ML",
      equalEffects      = "FE",
      fixedEffects      = "FE",
      "ML"
    ))
  }
  switch(
    m,
    equalEffects                     = "EE",
    fixedEffects                     = "FE",
    unrestrictedWeightedLeastSquares = "FE",
    maximumLikelihood                = "ML",
    restrictedML                     = "REML",
    derSimonianLaird                 = "DL",
    hedges                           = "HE",
    hunterSchmidt                    = "HS",
    hunterSchmidtSsc                 = "HSk",
    sidikJonkman                     = "SJ",
    empiricalBayes                   = "EB",
    pauleMandel                      = "PM",
    pauleMandelMu                    = "PMM",
    qeneralizedQStat                 = "GENQ",
    qeneralizedQStatMu               = "GENQM",
    mantelHaenszelFrequencies        = "MH",
    mantelHaenszelEvents             = "MH",
    peto                             = "PETO",
    "REML"
  )
}

ma_to_metafor_zero_rule <- function(to) {
  switch(
    as.character(to %||% "onlyZero")[1L],
    all       = "all",
    onlyZero  = "only0",
    only0     = "only0",
    ifAnyZero = "if0all",
    if0all    = "if0all",
    none      = "none",
    "only0"
  )
}

ma_transform_fn <- function(name) {
  nm <- as.character(name %||% "none")[1L]
  switch(
    nm,
    none                          = function(x) x,
    fishersZToCorrelation         = metafor::transf.ztor,
    exponential                   = exp,
    logOddsToProportions          = function(x) vapply(x, function(v) if (is.na(v)) NA_real_ else metafor::transf.ilogit(v), numeric(1L)),
    logOddsToSmdNormal            = metafor::transf.lnortod.norm,
    logOddsToSmdLogistic          = metafor::transf.lnortod.logis,
    smdToLogOddsNormal            = metafor::transf.dtolnor.norm,
    smdToLogOddsLogistic          = metafor::transf.dtolnor.logis,
    hakstianAndWhalenInverseAlpha = function(x) vapply(x, function(v) if (is.na(v)) NA_real_ else metafor::transf.iahw(v), numeric(1L)),
    bonettInverseAlpha            = function(x) vapply(x, function(v) if (is.na(v)) NA_real_ else metafor::transf.iabt(v), numeric(1L)),
    zToR2                         = metafor::transf.ztor2,
    smdToCohensU1                 = function(x) vapply(x, function(v) if (is.na(v)) NA_real_ else metafor::transf.dtou1(v), numeric(1L)),
    smdToCohensU2                 = function(x) vapply(x, function(v) if (is.na(v)) NA_real_ else metafor::transf.dtou2(v), numeric(1L)),
    smdToCohensU3                 = function(x) vapply(x, function(v) if (is.na(v)) NA_real_ else metafor::transf.dtou3(v), numeric(1L)),
    smdToCles                     = function(x) vapply(x, function(v) if (is.na(v)) NA_real_ else metafor::transf.dtocles(v), numeric(1L)),
    function(x) x
  )
}

ma_apply_transform <- function(x, name) {
  nm <- as.character(name %||% "none")[1L]
  if (identical(nm, "none")) return(x)
  fn <- ma_transform_fn(nm)
  if (is.data.frame(x)) {
    for (cn in names(x)) x[[cn]] <- suppressWarnings(fn(as.numeric(x[[cn]])))
    return(x)
  }
  suppressWarnings(fn(as.numeric(x)))
}

ma_transform_label <- function(name) {
  switch(
    as.character(name %||% "none")[1L],
    none                          = NULL,
    fishersZToCorrelation         = "Fisher's z to r",
    exponential                   = "Exponential",
    logOddsToProportions          = "Log odds to proportions",
    logOddsToSmdNormal            = "Log odds to SMD (normal)",
    logOddsToSmdLogistic          = "Log odds to SMD (logistic)",
    smdToLogOddsNormal            = "SMD to log odds (normal)",
    smdToLogOddsLogistic          = "SMD to log odds (logistic)",
    hakstianAndWhalenInverseAlpha = "Hakstian & Whalen inverse \u03b1",
    bonettInverseAlpha            = "Bonett inverse \u03b1",
    zToR2                         = "z to R\u00b2",
    smdToCohensU1                 = "SMD to Cohen's U\u2081",
    smdToCohensU2                 = "SMD to Cohen's U\u2082",
    smdToCohensU3                 = "SMD to Cohen's U\u2083",
    smdToCles                     = "SMD to CLES, Pr(superiority)",
    NULL
  )
}

ma_p_adjust_method <- function(name) {
  switch(
    as.character(name %||% "none")[1L],
    none               = "none",
    bonferroni         = "bonferroni",
    holm               = "holm",
    hochberg           = "hochberg",
    hommel             = "hommel",
    benjaminiHochberg  = "BH",
    benjaminiYekutieli = "BY",
    "none"
  )
}

ma_p_adjust_label <- function(name) {
  switch(
    as.character(name %||% "none")[1L],
    none               = "None",
    bonferroni         = "Bonferroni",
    holm               = "Holm",
    hochberg           = "Hochberg",
    hommel             = "Hommel",
    benjaminiHochberg  = "Benjamini-Hochberg",
    benjaminiYekutieli = "Benjamini-Yekutieli",
    "None"
  )
}

# ── 4. Statistical Formatting & Bayes Factor Helpers ──────────────────────────

ma_format_p <- function(p) {
  if (!ma_is_finite_scalar(p)) return("p = NA")
  if (p < 0.001) "p < 0.001" else sprintf("p = %.3f", p)
}

ma_format_df <- function(df) {
  if (!ma_is_finite_scalar(df)) return("NA")
  if (abs(df - round(df)) < 1e-6) sprintf("%d", as.integer(round(df))) else sprintf("%.2f", df)
}

ma_format_ci <- function(est, lb, ub, digits = 2L) {
  fmt <- paste0("%.", as.integer(digits), "f")
  if (!ma_is_finite_scalar(est)) return("")
  if (ma_is_finite_scalar(lb) && ma_is_finite_scalar(ub)) {
    sprintf(paste0(fmt, " [", fmt, ", ", fmt, "]"), est, lb, ub)
  } else {
    sprintf(fmt, est)
  }
}

ma_format_bf <- function(bf10, bf_type = "BF10") {
  jaspBayesNg::jb_recode_bf(bf10, bf_type = bf_type)
}

ma_bf_header <- function(bf_type = "BF10", hypothesis = "two-sided") {
  jaspBayesNg::jb_bf_header(bf_type = bf_type)
}

ma_clean_metafor_error <- function(err) {
  msg <- if (inherits(err, "condition")) {
    conditionMessage(err)
  } else if (inherits(err, "try-error") && !is.null(attr(err, "condition"))) {
    conditionMessage(attr(err, "condition"))
  } else {
    paste(as.character(err), collapse = " ")
  }
  msg <- gsub("\\s+", " ", trimws(msg))
  if (grepl("Number of parameters to be estimated is larger than the number of observations|Processing terminated since k <= 1", msg)) {
    return("There are too few estimates to estimate the model.")
  }
  if (grepl("singular matrix", msg)) {
    return(sprintf("The model estimation failed (%s). Consider simplifying the model.", msg))
  }
  if (grepl("Could not obtain the cluster-robust variance-covariance matrix", msg)) {
    return("Cluster-robust standard errors could not be computed. Consider modifying clustering settings.")
  }
  if (grepl("Must specify the 'weights' argument when method=", msg)) {
    return("The selected method requires specifying a Weights variable in the Advanced section.")
  }
  if (grepl("Cannot fit ML model", msg)) {
    return("The GLMM could not be estimated for the selected model. Try simplifying moderators, switching to UM.FS, or scaling continuous predictors.")
  }
  msg
}

#' Decode metafor/model.matrix coefficient labels cleanly back to display names.
#' Never leaks D11 tokens or internal safe aliases (`v1`, `v2`, ...).
ma_format_coef_names <- function(coef_names, alias_map = NULL, data = NULL,
                                 factor_vars = character(0)) {
  if (length(coef_names) == 0L) return(character(0))
  to_orig <- if (is.list(alias_map)) alias_map$to_orig else NULL
  safe_keys <- if (!is.null(to_orig) && length(to_orig) > 0L) {
    names(to_orig)[order(nchar(names(to_orig)), decreasing = TRUE)]
  } else {
    character(0)
  }
  orig_to_disp <- function(orig) ma_display_name(data, orig)

  format_part <- function(part) {
    if (part %in% c("intrcpt", "(Intercept)", "intercept")) return("Intercept")
    if (identical(part, "petBias")) return("Standard error (PET)")
    if (identical(part, "peeseBias")) return("Standard error\u00b2 (PEESE)")
    if (length(safe_keys) > 0L) {
      for (sk in safe_keys) {
        if (identical(part, sk)) {
          return(orig_to_disp(to_orig[[sk]]))
        }
        if (startsWith(part, sk)) {
          rest <- substring(part, nchar(sk) + 1L)
          orig <- to_orig[[sk]]
          # Avoid matching v1 against v10 when rest starts with a digit AND orig is not a factor
          if (nzchar(rest) && !(grepl("^[0-9]", rest) && !(orig %in% factor_vars) && !(sk %in% factor_vars))) {
            return(sprintf("%s (%s)", orig_to_disp(orig), rest))
          }
        }
      }
    }
    ma_decode_aliases(part, alias_map, data = data)
  }

  vapply(as.character(coef_names), function(cn) {
    if (cn %in% c("intrcpt", "(Intercept)", "intercept")) return("Intercept")
    if (identical(cn, "petBias")) return("Standard error (PET)")
    if (identical(cn, "peeseBias")) return("Standard error\u00b2 (PEESE)")
    parts <- strsplit(cn, ":", fixed = TRUE)[[1L]]
    paste(vapply(parts, format_part, character(1L), USE.NAMES = FALSE), collapse = " \u273b ")
  }, character(1L), USE.NAMES = FALSE)
}

#' Sandbox-safe parser for `advancedExtendMetaforCallCode`: evaluates ONLY pure literal
#' values (`list`, `c`, numbers, strings, booleans, `NA`, `NULL`, basic arithmetic).
ma_safe_eval_metafor_ext <- function(code_str) {
  if (!ma_nonempty_str(code_str)) return(list())
  txt <- trimws(code_str)
  if (!startsWith(txt, "list(")) txt <- paste0("list(", txt, ")")
  safe_env <- new.env(parent = emptyenv())
  safe_env$list <- base::list
  safe_env$c    <- base::c
  safe_env$`+`  <- base::`+`
  safe_env$`-`  <- base::`-`
  safe_env$`*`  <- base::`*`
  safe_env$`/`  <- base::`/`
  safe_env$`^`  <- base::`^`
  safe_env$`(`  <- base::`(`
  safe_env$seq  <- base::seq
  safe_env$rep  <- base::rep
  safe_env[["T"]] <- TRUE
  safe_env[["F"]] <- FALSE
  safe_env[["NA_real_"]] <- NA_real_
  res <- tryCatch(
    eval(parse(text = txt), envir = safe_env),
    error = function(e) {
      jaspNg::jasp_validation_error(sprintf(
        "Could not parse 'Extend metafor call' arguments (only literal values, vectors, and lists are allowed): %s",
        conditionMessage(e)
      ))
    }
  )
  if (!is.list(res)) {
    jaspNg::jasp_validation_error("'Extend metafor call' must specify named arguments (e.g., tau2 = 0.5).")
  }
  res
}

# ── 5. Table & Report Builders ────────────────────────────────────────────────

ma_df_to_rows <- function(df, col_keys = names(df)) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) return(list())
  n <- nrow(df)
  out <- vector("list", n)
  for (i in seq_len(n)) {
    row <- vector("list", length(col_keys))
    names(row) <- col_keys
    for (k in col_keys) {
      if (!(k %in% names(df))) {
        row[k] <- list(NULL)
      } else {
        v <- df[[k]][i]
        if (is.factor(v)) v <- as.character(v)
        if (is.numeric(v) && is.nan(v)) {
          row[[k]] <- "NaN"
        } else if (is.numeric(v) && is.infinite(v)) {
          row[[k]] <- if (v > 0) "Inf" else "-Inf"
        } else if (length(v) == 0L || is.na(v)) {
          row[k] <- list(NULL)
        } else {
          row[[k]] <- v
        }
      }
    }
    out[[i]] <- row
  }
  out
}

ma_safe_rbind <- function(dfs) {
  dfs <- Filter(function(x) is.data.frame(x) && nrow(x) > 0L, dfs)
  if (length(dfs) == 0L) return(data.frame())
  all_cols <- unique(unlist(lapply(dfs, names)))
  norm_dfs <- lapply(dfs, function(d) {
    miss <- setdiff(all_cols, names(d))
    for (m in miss) d[[m]] <- NA
    d[, all_cols, drop = FALSE]
  })
  do.call(rbind, norm_dfs)
}

ma_add_stat_columns <- function(cols,
                                include_se = TRUE,
                                include_ci = TRUE,
                                include_pi = FALSE,
                                ci_level = 0.95,
                                transformed = FALSE) {
  pct <- round(100 * ma_ci_level(ci_level), 1)
  pct_str <- if (abs(pct - round(pct)) < 1e-6) sprintf("%d%%", as.integer(round(pct))) else sprintf("%.1f%%", pct)
  if (isTRUE(include_se) && !isTRUE(transformed)) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("se", "Standard Error", "number")
  }
  if (isTRUE(include_ci)) {
    ot_ci <- paste(pct_str, "CI")
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("l_ci", "Lower", "number", overtitle = ot_ci)
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("u_ci", "Upper", "number", overtitle = ot_ci)
  }
  if (isTRUE(include_pi)) {
    ot_pi <- paste(pct_str, "PI")
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("l_pi", "Lower", "number", overtitle = ot_pi)
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("u_pi", "Upper", "number", overtitle = ot_pi)
  }
  cols
}

ma_is_nominal_col <- function(df, col, opts = NULL, list_opt_name = "predictors") {
  if (!is.null(opts)) {
    tmap <- tryCatch(jaspNg::jasp_qml_type_map(opts, list_opt_name), error = function(e) NULL)
    if (!is.null(tmap) && col %in% names(tmap)) {
      return(tmap[[col]] %in% c("nominal", "ordinal"))
    }
  }
  vec <- df[[col]]
  is.factor(vec) || is.character(vec) || is.logical(vec)
}

# ── 6. Reusable QML Option Schema Fragments (Shared across Parts 1, 2, 3) ─────

MA_OPT_METHOD_CHOICES <- c(
  "equalEffects", "fixedEffects", "maximumLikelihood", "restrictedML",
  "derSimonianLaird", "hedges", "hunterSchmidt", "hunterSchmidtSsc",
  "sidikJonkman", "empiricalBayes", "pauleMandel", "pauleMandelMu",
  "qeneralizedQStat", "qeneralizedQStatMu",
  "unrestrictedWeightedLeastSquares", "randomEffects"
)

MA_OPT_TRANSFORM_CHOICES <- c(
  "none", "fishersZToCorrelation", "exponential", "logOddsToProportions",
  "logOddsToSmdNormal", "logOddsToSmdLogistic",
  "smdToLogOddsNormal", "smdToLogOddsLogistic",
  "hakstianAndWhalenInverseAlpha", "bonettInverseAlpha",
  "zToR2", "smdToCohensU1", "smdToCohensU2", "smdToCohensU3", "smdToCles"
)

MA_OPT_P_ADJUST_CHOICES <- c(
  "none", "bonferroni", "holm", "hochberg", "hommel",
  "benjaminiHochberg", "benjaminiYekutieli"
)

MA_OPT_PALETTE_CHOICES <- c(
  "default", "colorblind", "colorblindalt", "viridis", "ggplot2", "gray",
  "colorblindAlt", "colorblind2", "colorblind3", "grandBudapest"
)

MA_OPT_LEGEND_POS_CHOICES <- c("none", "bottom", "right", "top", "left")

MA_FOREST_VAR_SETTING_SCHEMA <- jaspNg::jasp_options(
  title     = jaspNg::opt_string(default = ""),
  width     = jaspNg::opt_number(default = 1.0),
  alignment = jaspNg::opt_enum(c("left", "middle", "right"), default = "left")
)

MA_RANDOM_EFFECT_ROW_SCHEMA <- jaspNg::jasp_options(
  type = jaspNg::opt_enum(
    c("simple", "nested", "randomSlopes", "structured", "autoregressive", "spatial", "knownCorrelation"),
    default = "nested"
  ),
  structure = jaspNg::opt_enum(
    c(
      "", "compoundSymmetry", "heteroscedasticCompoundSymmetry", "unstructured",
      "identity", "diagonal", "ar1", "heteroskedasticAr1", "continuousTimeAr",
      "exponential", "gaussian", "linear", "rationalQuadratic", "spherical"
    ),
    default = "compoundSymmetry"
  )
)

MA_RANDOM_EFFECT_SPEC_SCHEMA <- jaspNg::jasp_options(
  random_slope_terms         = jaspNg::opt_terms(default = list()),
  factor_levels              = jaspNg::opt_var(default = NULL),
  level1                     = jaspNg::opt_var(default = NULL),
  level2                     = jaspNg::opt_var(default = NULL),
  level3                     = jaspNg::opt_var(default = NULL),
  level4                     = jaspNg::opt_var(default = NULL),
  level5                     = jaspNg::opt_var(default = NULL),
  time                       = jaspNg::opt_var(default = NULL),
  spatial_coordinates        = jaspNg::opt_vars(default = character(0)),
  longitude                  = jaspNg::opt_var(default = NULL),
  latitude                   = jaspNg::opt_var(default = NULL),
  location_identifier        = jaspNg::opt_var(default = NULL),
  grouping_factor            = jaspNg::opt_var(default = NULL),
  distance_metric            = jaspNg::opt_enum(
    c("euclidean", "manhattan", "maximum", "greatCircle", "loadFromFile"),
    default = "euclidean"
  ),
  distance_matrix_row_names    = jaspNg::opt_var(default = NULL, dataset_slot = "distanceMatrix"),
  distance_matrix_columns      = jaspNg::opt_vars(default = character(0), dataset_slot = "distanceMatrix"),
  correlation_matrix_row_names = jaspNg::opt_var(default = NULL, dataset_slot = "correlationMatrix"),
  correlation_matrix_columns   = jaspNg::opt_vars(default = character(0), dataset_slot = "correlationMatrix"),
  # Backward-compatible optional string aliases (no host disk I/O performed; accepts built-in example name)
  distance_matrix_file         = jaspNg::opt_string(default = ""),
  correlation_matrix_file      = jaspNg::opt_string(default = "")
)

ma_opts_model_section <- function() {
  list(
    effect_size_model_terms             = jaspNg::opt_terms(default = list()),
    effect_size_model_include_intercept = jaspNg::opt_bool(default = TRUE),
    heterogeneity_model_terms           = jaspNg::opt_terms(default = list()),
    heterogeneity_model_include_intercept = jaspNg::opt_bool(default = TRUE),
    heterogeneity_model_link            = jaspNg::opt_enum(c("log", "identity"), default = "log")
  )
}

ma_opts_statistics_section <- function(default_i2 = FALSE) {
  list(
    heterogeneity_tau                          = jaspNg::opt_bool(default = TRUE),
    heterogeneity_tau2                         = jaspNg::opt_bool(default = TRUE),
    heterogeneity_i2                           = jaspNg::opt_bool(default = default_i2, alias = "heterogeneityI2"),
    heterogeneity_h2                           = jaspNg::opt_bool(default = FALSE, alias = "heterogeneityH2"),
    heterogeneity_gamma                        = jaspNg::opt_bool(default = TRUE),
    heterogeneity_sqrt_gamma                   = jaspNg::opt_bool(default = TRUE),
    random_effects_confidence_intervals        = jaspNg::opt_bool(default = FALSE),
    random_effects_test_inclusion              = jaspNg::opt_bool(default = FALSE),
    metaregression_term_tests                  = jaspNg::opt_bool(default = TRUE),
    metaregression_coefficient_estimates       = jaspNg::opt_bool(default = TRUE),
    metaregression_coefficient_correlation_matrix = jaspNg::opt_bool(default = FALSE),
    standard_errors                            = jaspNg::opt_bool(default = TRUE),
    confidence_intervals                       = jaspNg::opt_bool(default = TRUE),
    confidence_intervals_level                 = jaspNg::opt_ci(default = 0.95),
    prediction_intervals                       = jaspNg::opt_bool(default = TRUE),
    transform_effect_size                      = jaspNg::opt_enum(MA_OPT_TRANSFORM_CHOICES, default = "none"),
    pet_peese_coefficient_estimates            = jaspNg::opt_bool(default = TRUE),
    pet_peese_regression_plot                  = jaspNg::opt_bool(default = FALSE),
    weight_function_coefficient_estimates      = jaspNg::opt_bool(default = TRUE),
    weight_function_p_value_frequency_table    = jaspNg::opt_bool(default = FALSE),
    weight_function_plot                       = jaspNg::opt_bool(default = FALSE),
    weight_function_plot_rescale_x_axis        = jaspNg::opt_bool(default = TRUE),
    fit_measures                               = jaspNg::opt_bool(default = FALSE)
  )
}

ma_opts_emm_section <- function() {
  list(
    estimated_marginal_means_effect_size_selected_variables        = jaspNg::opt_terms(default = list()),
    estimated_marginal_means_effect_size                           = jaspNg::opt_bool(default = TRUE),
    estimated_marginal_means_effect_size_add_adjusted_estimate     = jaspNg::opt_bool(default = FALSE),
    estimated_marginal_means_effect_size_sd_factor_covariates      = jaspNg::opt_number(default = 1.0, min = 0),
    estimated_marginal_means_effect_size_test_against              = jaspNg::opt_bool(default = FALSE),
    estimated_marginal_means_effect_size_test_against_value        = jaspNg::opt_number(default = 0.0),
    contrasts_effect_size                                          = jaspNg::opt_bool(default = FALSE),
    contrasts_effect_size_p_value_adjustment                       = jaspNg::opt_enum(MA_OPT_P_ADJUST_CHOICES, default = "none"),
    estimated_marginal_means_heterogeneity_selected_variables      = jaspNg::opt_terms(default = list()),
    estimated_marginal_means_heterogeneity                         = jaspNg::opt_bool(default = TRUE),
    estimated_marginal_means_heterogeneity_add_adjusted_estimate   = jaspNg::opt_bool(default = FALSE),
    estimated_marginal_means_heterogeneity_sd_factor_covariates    = jaspNg::opt_number(default = 1.0, min = 0),
    estimated_marginal_means_heterogeneity_transformation          = jaspNg::opt_enum(c("tau", "tau2"), default = "tau"),
    contrasts_heterogeneity                                        = jaspNg::opt_bool(default = FALSE),
    contrasts_heterogeneity_p_value_adjustment                     = jaspNg::opt_enum(MA_OPT_P_ADJUST_CHOICES, default = "none")
  )
}

ma_opts_forest_section <- function() {
  list(
    forest_plot_study_information                                  = jaspNg::opt_bool(default = FALSE),
    forest_plot_study_information_selected_variables               = jaspNg::opt_vars(default = character(0)),
    forest_plot_study_information_selected_variables_settings      = jaspNg::opt_list(default = list(), item_schema = MA_FOREST_VAR_SETTING_SCHEMA),
    forest_plot_study_information_predicted_effects                = jaspNg::opt_bool(default = FALSE),
    forest_plot_study_information_study_weights                    = jaspNg::opt_bool(default = FALSE),
    forest_plot_study_information_boxplot_weights_percentage       = jaspNg::opt_bool(default = TRUE),
    forest_plot_study_information_boxplot_weights_normalized       = jaspNg::opt_bool(default = TRUE),
    forest_plot_study_information_secondary_confidence_interval    = jaspNg::opt_bool(default = FALSE),
    forest_plot_study_information_secondary_confidence_interval_level = jaspNg::opt_ci(default = 0.89),
    forest_plot_study_information_order_by                         = jaspNg::opt_var(default = NULL),
    forest_plot_study_information_order_ascending                  = jaspNg::opt_bool(default = FALSE),
    forest_plot_study_information_aggregate_by                     = jaspNg::opt_var(default = NULL),
    forest_plot_study_information_aggregate_method                 = jaspNg::opt_enum(c("boxplot", "bubbles"), default = "boxplot"),
    forest_plot_study_information_aggregate_method_bubble_relative_size = jaspNg::opt_number(default = 1.0, min = 0),
    forest_plot_estimate_information_selected_variables            = jaspNg::opt_vars(default = character(0)),
    forest_plot_estimate_information_selected_variables_settings   = jaspNg::opt_list(default = list(), item_schema = MA_FOREST_VAR_SETTING_SCHEMA),
    forest_plot_estimated_marginal_means                           = jaspNg::opt_bool(default = FALSE),
    forest_plot_estimated_marginal_means_selected_variables        = jaspNg::opt_vars(default = character(0)),
    forest_plot_estimated_marginal_means_term_tests                = jaspNg::opt_bool(default = TRUE),
    forest_plot_estimated_marginal_means_coefficient_tests         = jaspNg::opt_bool(default = TRUE),
    forest_plot_estimated_marginal_means_coefficient_tests_against = jaspNg::opt_number(default = 0.0),
    forest_plot_estimated_marginal_means_coefficient_tests_against0 = jaspNg::opt_bool(default = TRUE),
    forest_plot_estimated_marginal_means_adjusted_effect_size_estimate = jaspNg::opt_bool(default = FALSE),
    forest_plot_model_information                                  = jaspNg::opt_bool(default = FALSE),
    forest_plot_heterogeneity_test                                 = jaspNg::opt_bool(default = TRUE),
    forest_plot_heterogeneity_test_wald                            = jaspNg::opt_bool(default = TRUE),
    forest_plot_heterogeneity_test_lrt                             = jaspNg::opt_bool(default = TRUE, alias = "forestPlotHeterogeneityTestLRT"),
    forest_plot_heterogeneity_estimate_tau                         = jaspNg::opt_bool(default = TRUE),
    forest_plot_heterogeneity_estimate_tau2                        = jaspNg::opt_bool(default = FALSE),
    forest_plot_heterogeneity_estimate_i2                          = jaspNg::opt_bool(default = FALSE, alias = "forestPlotHeterogeneityEstimateI2"),
    forest_plot_heterogeneity_estimate_h2                          = jaspNg::opt_bool(default = FALSE, alias = "forestPlotHeterogeneityEstimateH2"),
    forest_plot_heterogeneity_moderation_test                      = jaspNg::opt_bool(default = FALSE),
    forest_plot_effect_size_fixed_effect_estimate                  = jaspNg::opt_bool(default = FALSE),
    forest_plot_effect_size_fixed_effect_test                      = jaspNg::opt_bool(default = TRUE),
    forest_plot_effect_size_unadjusted_fixed_effect_estimate       = jaspNg::opt_bool(default = FALSE),
    forest_plot_effect_size_unadjusted_fixed_effect_test           = jaspNg::opt_bool(default = TRUE),
    forest_plot_effect_size_unadjusted_random_effects_estimate     = jaspNg::opt_bool(default = FALSE),
    forest_plot_effect_size_unadjusted_random_effects_test         = jaspNg::opt_bool(default = TRUE),
    forest_plot_effect_size_pooled_estimate                        = jaspNg::opt_bool(default = TRUE),
    forest_plot_effect_size_pooled_estimate_test                   = jaspNg::opt_bool(default = TRUE),
    forest_plot_effect_size_moderation_test                        = jaspNg::opt_bool(default = FALSE),
    forest_plot_publication_bias_test                              = jaspNg::opt_bool(default = FALSE),
    forest_plot_prediction_intervals                               = jaspNg::opt_bool(default = TRUE),
    forest_plot_estimates_and_confidence_intervals                 = jaspNg::opt_bool(default = TRUE),
    forest_plot_conditional_estimates                              = jaspNg::opt_bool(default = FALSE),
    forest_plot_tests_in_right_panel                               = jaspNg::opt_bool(default = FALSE),
    forest_plot_align_left_panel                                   = jaspNg::opt_enum(c("left", "middle", "right"), default = "right"),
    forest_plot_subgroup_show_titles                               = jaspNg::opt_bool(default = TRUE),
    forest_plot_subgroup_panels_within_subgroup                    = jaspNg::opt_bool(default = FALSE),
    forest_plot_subgroup_full_dataset_estimated_marginal_means     = jaspNg::opt_bool(default = TRUE),
    forest_plot_subgroup_full_dataset_model_information            = jaspNg::opt_bool(default = TRUE),
    forest_plot_auxiliary_digits                                   = jaspNg::opt_int(default = 2L, min = 1L),
    forest_plot_auxiliary_tests_information                        = jaspNg::opt_enum(c("statisticAndPValue", "pValue"), default = "statisticAndPValue"),
    forest_plot_auxiliary_plot_color                               = jaspNg::opt_enum(c("black", "blue", "red"), default = "black"),
    forest_plot_auxiliary_add_vertical_line                        = jaspNg::opt_bool(default = FALSE),
    forest_plot_auxiliary_add_vertical_line_value                  = jaspNg::opt_number(default = 0.0),
    forest_plot_auxiliary_add_vertical_line2                       = jaspNg::opt_bool(default = FALSE),
    forest_plot_auxiliary_add_vertical_line_value2                 = jaspNg::opt_number(default = 0.0),
    forest_plot_auxiliary_effect_label                             = jaspNg::opt_string(default = "Effect Size"),
    forest_plot_auxiliary_set_x_axis_limit                         = jaspNg::opt_bool(default = FALSE, alias = "forestPlotAuxiliarySetXAxisLimit"),
    forest_plot_auxiliary_set_x_axis_limit_lower                   = jaspNg::opt_number(default = -1.0, alias = "forestPlotAuxiliarySetXAxisLimitLower"),
    forest_plot_auxiliary_set_x_axis_limit_upper                   = jaspNg::opt_number(default = 1.0, alias = "forestPlotAuxiliarySetXAxisLimitUpper"),
    forest_plot_auxiliary_set_x_axis_ticks                         = jaspNg::opt_bool(default = FALSE, alias = "forestPlotAuxiliarySetXAxisTicks"),
    forest_plot_auxiliary_set_x_axis_ticks_values                  = jaspNg::opt_string(default = "-1, -0.5, 0, 0.5, 1", alias = "forestPlotAuxiliarySetXAxisTicksValues"),
    forest_plot_auxiliary_x_axis_transform_labels_only             = jaspNg::opt_bool(default = TRUE, alias = "forestPlotAuxiliaryXAxisTransformLabelsOnly"),
    forest_plot_size_estimates                                     = jaspNg::opt_number(default = 1.0, min = 0),
    forest_plot_size_text                                          = jaspNg::opt_number(default = 1.0, min = 0),
    forest_plot_size_axis_labels                                   = jaspNg::opt_number(default = 1.0, min = 0),
    forest_plot_size_row                                           = jaspNg::opt_number(default = 1.0, min = 0),
    forest_plot_size_left_panel                                    = jaspNg::opt_number(default = 1.0, min = 0),
    forest_plot_size_plot_area                                     = jaspNg::opt_number(default = 1.0, min = 0),
    forest_plot_size_right_panel                                   = jaspNg::opt_number(default = 1.0, min = 0),
    forest_plot_mapping_color                                      = jaspNg::opt_var(default = NULL),
    forest_plot_mapping_shape                                      = jaspNg::opt_var(default = NULL)
  )
}

ma_opts_bubble_section <- function() {
  list(
    bubble_plot_selected_variable                  = jaspNg::opt_var(default = NULL),
    bubble_plot_separate_lines                     = jaspNg::opt_vars(default = character(0)),
    bubble_plot_separate_plots                     = jaspNg::opt_vars(default = character(0)),
    bubble_plot_sd_factor_covariates               = jaspNg::opt_number(default = 1.0, min = 0),
    bubble_plot_bubbles                            = jaspNg::opt_bool(default = TRUE),
    bubble_plot_bubbles_size                       = jaspNg::opt_enum(c("weight", "inverseVariance", "equal", "sampleSize"), default = "weight"),
    bubble_plot_bubbles_relative_size              = jaspNg::opt_number(default = 1.0, min = 0),
    bubble_plot_bubbles_transparency               = jaspNg::opt_number(default = 0.9, min = 0, max = 1),
    bubble_plot_bubbles_jitter                     = jaspNg::opt_number(default = 1.0, min = 0),
    bubble_plot_confidence_intervals               = jaspNg::opt_bool(default = TRUE),
    bubble_plot_confidence_intervals_transparency  = jaspNg::opt_number(default = 0.3, min = 0, max = 1),
    bubble_plot_prediction_intervals               = jaspNg::opt_bool(default = TRUE),
    bubble_plot_prediction_intervals_transparency  = jaspNg::opt_number(default = 0.1, min = 0, max = 1),
    color_palette                                  = jaspNg::opt_enum(MA_OPT_PALETTE_CHOICES, default = "colorblind"),
    bubble_plot_theme                              = jaspNg::opt_enum(c("jasp", "whiteBackground", "light", "minimal", "apa", "pubr"), default = "jasp"),
    bubble_plot_relative_size_text                 = jaspNg::opt_number(default = 1.5, min = 0),
    bubble_plot_legend_position                    = jaspNg::opt_enum(MA_OPT_LEGEND_POS_CHOICES, default = "right")
  )
}

ma_opts_diagnostics_section <- function() {
  list(
    diagnostics_variance_inflation_factor                       = jaspNg::opt_bool(default = FALSE),
    diagnostics_variance_inflation_factor_aggregate             = jaspNg::opt_bool(default = TRUE),
    diagnostics_casewise_diagnostics                            = jaspNg::opt_bool(default = FALSE),
    diagnostics_casewise_diagnostics_show_influential_only      = jaspNg::opt_bool(default = FALSE),
    diagnostics_casewise_diagnostics_include_predictors         = jaspNg::opt_bool(default = FALSE),
    diagnostics_casewise_diagnostics_difference_in_coefficients = jaspNg::opt_bool(default = FALSE),
    diagnostics_casewise_diagnostics_rerun_without_influential_cases = jaspNg::opt_bool(default = FALSE),
    diagnostics_plots_profile_likelihood                        = jaspNg::opt_bool(default = FALSE),
    diagnostics_plots_baujat                                    = jaspNg::opt_bool(default = FALSE),
    diagnostics_residual_funnel                                 = jaspNg::opt_bool(default = FALSE)
  )
}

ma_opts_export_section <- function() {
  list(
    export_column_prefix                       = jaspNg::opt_bool(default = FALSE),
    export_column_prefix_value                 = jaspNg::opt_string(default = ""),
    export_diagnostics_influential_cases       = jaspNg::opt_bool(default = FALSE),
    export_diagnostics_case_diagnostics        = jaspNg::opt_bool(default = FALSE),
    export_diagnostics_model_impact            = jaspNg::opt_bool(default = FALSE),
    export_diagnostics_coefficient_influence   = jaspNg::opt_bool(default = FALSE),
    export_residuals_raw                       = jaspNg::opt_bool(default = FALSE),
    export_residuals_pearson                   = jaspNg::opt_bool(default = FALSE),
    export_residuals_standardized              = jaspNg::opt_bool(default = FALSE),
    export_residuals_studentized               = jaspNg::opt_bool(default = FALSE),
    export_residuals_conditional               = jaspNg::opt_bool(default = FALSE),
    export_predicted_values                    = jaspNg::opt_bool(default = FALSE),
    export_true_effect_estimates               = jaspNg::opt_bool(default = FALSE),
    export_random_effects                      = jaspNg::opt_bool(default = FALSE),
    export_weights                             = jaspNg::opt_bool(default = FALSE),
    export_waap_wls_estimated_power            = jaspNg::opt_bool(default = FALSE),
    export_waap_wls_included_in_waap           = jaspNg::opt_bool(default = FALSE)
  )
}

ma_opts_advanced_section <- function() {
  list(
    show_metafor_r_code                                           = jaspNg::opt_bool(default = FALSE, alias = "showMetaforRCode"),
    weighted_estimation                                           = jaspNg::opt_bool(default = TRUE),
    include_full_dataset_in_subgroup_analysis                     = jaspNg::opt_bool(default = FALSE),
    pet_peese_threshold                                           = jaspNg::opt_number(default = 0.10, min = 0, max = 1),
    clustering_use_club_sandwich                                  = jaspNg::opt_bool(default = TRUE),
    clustering_small_sample_correction                            = jaspNg::opt_bool(default = TRUE),
    use_sparse_matrices                                           = jaspNg::opt_bool(default = FALSE),
    compute_covariance_matrix                                     = jaspNg::opt_bool(default = TRUE),
    fix_parameters_tau2                                           = jaspNg::opt_bool(default = FALSE),
    fix_parameters_tau2_value                                     = jaspNg::opt_formula(default = 1.0, min = 0),
    fix_parameters_weights                                        = jaspNg::opt_bool(default = FALSE),
    fix_parameters_weights_variable                               = jaspNg::opt_var(default = NULL),
    add_omnibus_moderator_test_effect_size_coefficients           = jaspNg::opt_bool(default = FALSE),
    add_omnibus_moderator_test_effect_size_coefficients_values    = jaspNg::opt_string(default = "(1, 2)"),
    add_omnibus_moderator_test_heterogeneity_coefficients         = jaspNg::opt_bool(default = FALSE),
    add_omnibus_moderator_test_heterogeneity_coefficients_values  = jaspNg::opt_string(default = "(1, 2)"),
    optimizer_method                                              = jaspNg::opt_enum(
      c("default", "nlminb", "BFGS", "Nelder-Mead", "uobyqa", "newuoa", "bobyqa", "nloptr", "nlm", "constrOptim", "hjk", "nmk", "mads"),
      default = "nlminb"
    ),
    optimizer_initial_tau2                                        = jaspNg::opt_bool(default = FALSE),
    optimizer_initial_tau2_value                                  = jaspNg::opt_number(default = 1.0, min = 0),
    optimizer_minimum_tau2                                        = jaspNg::opt_bool(default = FALSE),
    optimizer_minimum_tau2_value                                  = jaspNg::opt_number(default = 1e-6, min = 0),
    optimizer_maximum_tau2                                        = jaspNg::opt_bool(default = FALSE),
    optimizer_maximum_tau2_value                                  = jaspNg::opt_number(default = 100.0, min = 0),
    optimizer_maximum_evaluations                                 = jaspNg::opt_bool(default = FALSE),
    optimizer_maximum_evaluations_value                           = jaspNg::opt_int(default = 250L, min = 1L),
    optimizer_maximum_iterations                                  = jaspNg::opt_bool(default = FALSE),
    optimizer_maximum_iterations_value                            = jaspNg::opt_int(default = 150L, min = 1L),
    optimizer_convergence_tolerance                               = jaspNg::opt_bool(default = FALSE),
    optimizer_convergence_tolerance_value                         = jaspNg::opt_number(default = 1e-5, min = 0),
    optimizer_convergence_relative_tolerance                      = jaspNg::opt_bool(default = FALSE),
    optimizer_convergence_relative_tolerance_value                = jaspNg::opt_number(default = 1e-8, min = 0),
    optimizer_step_adjustment                                     = jaspNg::opt_bool(default = FALSE),
    optimizer_step_adjustment_value                               = jaspNg::opt_number(default = 1.0, min = 0),
    optimizer_initial_trust_region_radius                         = jaspNg::opt_bool(default = FALSE),
    optimizer_initial_trust_region_radius_value                   = jaspNg::opt_number(default = 1.0, min = 0),
    optimizer_final_trust_region_radius                           = jaspNg::opt_bool(default = FALSE),
    optimizer_final_trust_region_radius_value                     = jaspNg::opt_number(default = 1.0, min = 0),
    optimizer_maximum_restarts                                    = jaspNg::opt_bool(default = FALSE),
    optimizer_maximum_restarts_value                              = jaspNg::opt_int(default = 3L, min = 1L),
    permutation_test                                              = jaspNg::opt_bool(default = FALSE),
    permutation_test_type                                         = jaspNg::opt_enum(c("approximate", "exact"), default = "approximate"),
    permutation_test_iteration                                    = jaspNg::opt_int(default = 1000L, min = 10L),
    set_seed                                                      = jaspNg::opt_bool(default = FALSE),
    seed                                                          = jaspNg::opt_int(default = 1L),
    advanced_extend_metafor_call                                  = jaspNg::opt_bool(default = FALSE),
    advanced_extend_metafor_call_code                             = jaspNg::opt_string(default = "")
  )
}

ma_opts_multivariate_section <- function(default_type = "correlationMatrix") {
  list(
    variance_covariance_matrix_type                                            = jaspNg::opt_enum(c("simple", "correlationMatrix", "constructsGroupsTimes", "precomputed"), default = default_type),
    variance_covariance_matrix_simple_structure                                = jaspNg::opt_enum(c("ID", "CS", "CAR", "CS+CAR", "CS*CAR"), default = "ID"),
    variance_covariance_matrix_simple_compound_symmetry_construct              = jaspNg::opt_var(default = NULL),
    variance_covariance_matrix_simple_compound_symmetry_within_cluster_correlation = jaspNg::opt_number(default = 0.0, min = -1, max = 1),
    variance_covariance_matrix_simple_autoregressive_time                      = jaspNg::opt_var(default = NULL),
    variance_covariance_matrix_simple_autoregressive_lag1_correlation          = jaspNg::opt_number(default = 0.0, min = -1, max = 1),
    variance_covariance_matrix_columns                                         = jaspNg::opt_vars(default = character(0), dataset_slot = "varianceCovarianceMatrix"),
    variance_covariance_matrix_correlation_matrix                              = jaspNg::opt_vars(default = character(0)),
    variance_covariance_matrix_construct                                       = jaspNg::opt_var(default = NULL),
    variance_covariance_matrix_construct_type                                  = jaspNg::opt_var(default = NULL),
    variance_covariance_matrix_time1                                           = jaspNg::opt_var(default = NULL),
    variance_covariance_matrix_time2                                           = jaspNg::opt_var(default = NULL),
    variance_covariance_matrix_group1                                          = jaspNg::opt_var(default = NULL),
    variance_covariance_matrix_group2                                          = jaspNg::opt_var(default = NULL),
    variance_covariance_matrix_group_size1                                     = jaspNg::opt_var(default = NULL),
    variance_covariance_matrix_group_size2                                     = jaspNg::opt_var(default = NULL),
    variance_covariance_matrix_subcluster                                      = jaspNg::opt_var(default = NULL),
    variance_covariance_matrix_cluster                                         = jaspNg::opt_var(default = NULL),
    variance_covariance_matrix_construct_correlation_matrix                    = jaspNg::opt_enum(c("commonCorrelation", "correlationMatrix"), default = "commonCorrelation"),
    variance_covariance_matrix_construct_correlation_matrix_value              = jaspNg::opt_number(default = 0.0, min = -1, max = 1),
    construct_correlation_matrix_columns                                       = jaspNg::opt_vars(default = character(0), dataset_slot = "constructCorrelationMatrix"),
    variance_covariance_matrix_construct_type_correlation_matrix               = jaspNg::opt_enum(c("commonCorrelation", "correlationMatrix"), default = "commonCorrelation"),
    variance_covariance_matrix_construct_type_correlation_matrix_value         = jaspNg::opt_number(default = 0.0, min = -1, max = 1),
    construct_type_correlation_matrix_columns                                  = jaspNg::opt_vars(default = character(0), dataset_slot = "constructTypeCorrelationMatrix"),
    variance_covariance_matrix_time_lag1_correlation                           = jaspNg::opt_number(default = 0.0, min = -1, max = 1),
    variance_covariance_matrix_check_positive_definiteness                     = jaspNg::opt_bool(default = TRUE),
    variance_covariance_matrix_force_positive_definiteness                     = jaspNg::opt_bool(default = FALSE),
    variance_covariance_matrix_save_computed_variance_covariance_matrix        = jaspNg::opt_bool(default = FALSE),
    variance_covariance_matrix_output_title                                    = jaspNg::opt_string(default = "Computed Variance-Covariance Matrix")
  )
}

ma_opts_random_effects_section <- function() {
  list(
    random_effects               = jaspNg::opt_list(default = list(), item_schema = MA_RANDOM_EFFECT_ROW_SCHEMA),
    random_effects_specification = jaspNg::opt_list(default = list(), item_schema = MA_RANDOM_EFFECT_SPEC_SCHEMA)
  )
}

ma_opts_glmm_advanced_section <- function() {
  list(
    show_metafor_r_code                          = jaspNg::opt_bool(default = FALSE, alias = "showMetaforRCode"),
    include_full_dataset_in_subgroup_analysis    = jaspNg::opt_bool(default = TRUE),
    glmm_coding                                  = jaspNg::opt_enum(c("0.5", "1", "0"), default = "0.5"),
    glmm_correlated_effects                      = jaspNg::opt_bool(default = FALSE),
    glmm_quadrature_points                       = jaspNg::opt_int(default = 7L, min = 1L, max = 100L),
    advanced_add                                 = jaspNg::opt_number(default = 0.5, min = 0),
    advanced_to                                  = jaspNg::opt_enum(c("all", "onlyZero", "ifAnyZero", "none"), default = "onlyZero"),
    advanced_drop_studies_with_no_cases_or_events = jaspNg::opt_enum(c("yes", "no"), default = "yes"),
    advanced_extend_metafor_call                 = jaspNg::opt_bool(default = FALSE),
    advanced_extend_metafor_call_code            = jaspNg::opt_string(default = "")
  )
}

ma_opts_mhp_advanced_section <- function() {
  list(
    show_metafor_r_code                           = jaspNg::opt_bool(default = FALSE, alias = "showMetaforRCode"),
    include_full_dataset_in_subgroup_analysis     = jaspNg::opt_bool(default = FALSE),
    advanced_add                                  = jaspNg::opt_number(default = 0.5, min = 0),
    advanced_to                                   = jaspNg::opt_enum(c("all", "onlyZero", "ifAnyZero", "none"), default = "onlyZero"),
    advanced_drop_studies_with_no_cases_or_events = jaspNg::opt_enum(c("yes", "no"), default = "no"),
    advanced_continuity_correction                = jaspNg::opt_bool(default = TRUE)
  )
}
