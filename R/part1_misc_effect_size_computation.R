# Effect Size Computation (`EffectSizeComputation` -> `meta_analysis_effect_size_computation`)
# Ported from jaspMetaAnalysis PR #506 (`effectsizecomputation.R` + `effectsizecomputation-mapping.R`).

ESC_ALL_MEASURES <- c(
  "",
  # Independent groups - quantitative
  "MD", "SMD", "SMDH", "SMD1", "SMD1H", "ROM", "CVR", "VR",
  # Independent groups - binary
  "RR", "OR", "RD", "AS", "PETO",
  # Independent groups - counts per time
  "IRR", "IRD", "IRSD",
  # Independent groups - mixed
  "D2ORN", "D2ORL", "PBIT", "OR2DN", "OR2DL",
  # Variable association - quantitative
  "COR", "UCOR", "ZCOR",
  # Variable association - binary
  "PHI", "YUQ", "YUY", "RTET", "ZPHI", "ZTET",
  # Variable association - mixed
  "RPB", "RBIS", "ZPB", "ZBIS",
  # Single group - quantitative
  "MN", "SMN", "MNLN", "CVLN", "SDLN",
  # Single group - binary
  "PR", "PLN", "PLO", "PAS", "PFT",
  # Single group - counts per time
  "IR", "IRLN", "IRS", "IRFT",
  # Repeated measures - quantitative
  "MC", "SMCC", "SMCR", "SMCRH", "SMCRP", "SMCRPH", "ROMC", "CVRC", "VRC",
  # Repeated measures - binary & binaryMarginal
  "MPRR", "MPOR", "MPRD", "MPORC", "MPPETO", "MPORM",
  # Other
  "ARAW", "AHW", "ABT",
  "PCOR", "ZPCOR", "SPCOR", "ZSPCOR",
  "R2", "ZR2",
  "REH"
)

ESC_TYPE_ROW_SCHEMA <- jaspNg::jasp_options(
  design = jaspNg::opt_enum(
    c("independentGroups", "variableAssociation", "singleGroup", "repeatedMeasures", "other", "reportedEffectSizes"),
    default = "independentGroups"
  ),
  measurement = jaspNg::opt_enum(
    c("", "quantitative", "binary", "countsPerTime", "mixed", "binaryMarginal",
      "reliability", "partialCorrelation", "modelFit", "heterozygosity"),
    default = "quantitative"
  ),
  effect_size = jaspNg::opt_enum(ESC_ALL_MEASURES, default = "SMD")
)

ESC_VAR_ROW_SCHEMA <- jaspNg::jasp_options(
  group1_outcome_plus               = jaspNg::opt_var(default = NULL),
  time1_outcome_plus                = jaspNg::opt_var(default = NULL),
  outcome_plus_plus                 = jaspNg::opt_var(default = NULL),
  coefficient_alpha                 = jaspNg::opt_var(default = NULL),
  homozygous_dominant_alleles       = jaspNg::opt_var(default = NULL),
  group1_outcome_minus              = jaspNg::opt_var(default = NULL),
  time1_outcome_minus               = jaspNg::opt_var(default = NULL),
  outcome_plus_minus                = jaspNg::opt_var(default = NULL),
  heterozygous_alleles              = jaspNg::opt_var(default = NULL),
  group2_outcome_plus               = jaspNg::opt_var(default = NULL),
  time2_outcome_plus                = jaspNg::opt_var(default = NULL),
  outcome_minus_plus                = jaspNg::opt_var(default = NULL),
  homozygous_recessive_alleles      = jaspNg::opt_var(default = NULL),
  group2_outcome_minus              = jaspNg::opt_var(default = NULL),
  time2_outcome_minus               = jaspNg::opt_var(default = NULL),
  outcome_minus_minus               = jaspNg::opt_var(default = NULL),
  outcome_plus_plus_and_plus_minus  = jaspNg::opt_var(default = NULL),
  outcome_minus_plus_and_minus_minus = jaspNg::opt_var(default = NULL),
  events_group1                     = jaspNg::opt_var(default = NULL),
  events                            = jaspNg::opt_var(default = NULL),
  non_events                        = jaspNg::opt_var(default = NULL),
  items                             = jaspNg::opt_var(default = NULL),
  predictors                        = jaspNg::opt_var(default = NULL),
  events_group2                     = jaspNg::opt_var(default = NULL),
  person_time_group1                = jaspNg::opt_var(default = NULL),
  person_time                       = jaspNg::opt_var(default = NULL),
  person_time_group2                = jaspNg::opt_var(default = NULL),
  mean_group1                       = jaspNg::opt_var(default = NULL),
  mean_time1                        = jaspNg::opt_var(default = NULL),
  mean_group2                       = jaspNg::opt_var(default = NULL),
  mean_time2                        = jaspNg::opt_var(default = NULL),
  mean                              = jaspNg::opt_var(default = NULL),
  sd_group1                         = jaspNg::opt_var(default = NULL),
  sd_time1                          = jaspNg::opt_var(default = NULL),
  sd_group2                         = jaspNg::opt_var(default = NULL),
  sd_time2                          = jaspNg::opt_var(default = NULL),
  sd                                = jaspNg::opt_var(default = NULL),
  sample_size_group1                = jaspNg::opt_var(default = NULL),
  sample_size_group2                = jaspNg::opt_var(default = NULL),
  correlation                       = jaspNg::opt_var(default = NULL),
  proportion_plus_plus              = jaspNg::opt_var(default = NULL),
  sample_size                       = jaspNg::opt_var(default = NULL),
  cohens_d                          = jaspNg::opt_var(default = NULL),
  r_squared                         = jaspNg::opt_var(default = NULL),
  t_statistic                       = jaspNg::opt_var(default = NULL),
  f_statistic                       = jaspNg::opt_var(default = NULL),
  semipartial_correlation           = jaspNg::opt_var(default = NULL),
  p_value                           = jaspNg::opt_var(default = NULL),
  effect_size                       = jaspNg::opt_var(default = NULL),
  standard_error                    = jaspNg::opt_var(default = NULL),
  sampling_variance                 = jaspNg::opt_var(default = NULL),
  confidence_interval               = jaspNg::opt_pairs(default = list()),
  sampling_variance_type_mixed      = jaspNg::opt_var(default = NULL),
  subset                            = jaspNg::opt_var(default = NULL),
  subset_level                      = jaspNg::opt_string(default = ""),
  add                               = jaspNg::opt_number(default = 0.5, min = 0),
  to                                = jaspNg::opt_enum(c("all", "onlyZero", "ifAnyZero", "none"), default = "onlyZero"),
  drop_studies_with_no_cases_or_events = jaspNg::opt_enum(c("yes", "no"), default = "no"),
  sampling_variance_type            = jaspNg::opt_enum(c("", "LS", "HO", "LS2", "UB", "AV", "AVHO", "ST", "CS", "mixed", "AV2"), default = "LS"),
  small_sample_correction           = jaspNg::opt_bool(default = TRUE)
)

EffectSizeComputationOptions <- jaspNg::jasp_options(
  effect_size_type                       = jaspNg::opt_list(default = list(), item_schema = ESC_TYPE_ROW_SCHEMA),
  variables                              = jaspNg::opt_list(default = list(), item_schema = ESC_VAR_ROW_SCHEMA),
  show_metafor_r_code                    = jaspNg::opt_bool(default = FALSE, alias = "showMetaforRCode"),
  compute_sampling_variance              = jaspNg::opt_bool(default = FALSE),
  computed_columns_names_effect_size     = jaspNg::opt_string(default = "computed effect size"),
  computed_columns_names_standard_error  = jaspNg::opt_string(
    default = "computed standard error",
    alias   = "computedcolumnsNamesStandardError"
  ),
  computed_columns_names_sampling_variance = jaspNg::opt_string(
    default = "computed sampling variance",
    alias   = "computedcolumnsNamesSamplingVariance"
  ),
  computed_columns_names_effect_size_type = jaspNg::opt_string(default = "computed effect size type")
)

.esc_get_col <- function(df, var_name) {
  if (!ma_nonempty_str(var_name) || !(var_name %in% names(df))) return(NULL)
  ma_to_numeric(df[[var_name]])
}

.esc_extract_ci_pair <- function(ci_opt) {
  if (is.null(ci_opt) || length(ci_opt) == 0L) return(character(0))
  p1 <- ci_opt[[1L]]
  cols <- as.character(unlist(p1, use.names = FALSE))
  cols <- cols[!is.na(cols) & nzchar(cols)]
  if (length(cols) >= 2L) cols[1:2] else character(0)
}

.esc_collect_step_cols <- function(vrow) {
  cand <- c(
    vrow$group1_outcome_plus, vrow$time1_outcome_plus, vrow$outcome_plus_plus,
    vrow$coefficient_alpha, vrow$homozygous_dominant_alleles,
    vrow$group1_outcome_minus, vrow$time1_outcome_minus, vrow$outcome_plus_minus,
    vrow$heterozygous_alleles, vrow$group2_outcome_plus, vrow$time2_outcome_plus,
    vrow$outcome_minus_plus, vrow$homozygous_recessive_alleles,
    vrow$group2_outcome_minus, vrow$time2_outcome_minus, vrow$outcome_minus_minus,
    vrow$outcome_plus_plus_and_plus_minus, vrow$outcome_minus_plus_and_minus_minus,
    vrow$events_group1, vrow$events, vrow$non_events, vrow$items, vrow$predictors,
    vrow$events_group2, vrow$person_time_group1, vrow$person_time, vrow$person_time_group2,
    vrow$mean_group1, vrow$mean_time1, vrow$mean_group2, vrow$mean_time2, vrow$mean,
    vrow$sd_group1, vrow$sd_time1, vrow$sd_group2, vrow$sd_time2, vrow$sd,
    vrow$sample_size_group1, vrow$sample_size_group2, vrow$correlation,
    vrow$proportion_plus_plus, vrow$sample_size, vrow$cohens_d, vrow$r_squared,
    vrow$t_statistic, vrow$f_statistic, vrow$semipartial_correlation, vrow$p_value,
    vrow$effect_size, vrow$standard_error, vrow$sampling_variance,
    vrow$sampling_variance_type_mixed, vrow$subset,
    .esc_extract_ci_pair(vrow$confidence_interval)
  )
  cand <- as.character(unlist(cand, use.names = FALSE))
  unique(cand[!is.na(cand) & nzchar(cand)])
}

.esc_build_inputs <- function(df, design, measurement, measure, vrow) {
  g <- function(nm) .esc_get_col(df, vrow[[nm]])
  inputs <- list()

  if (design == "independentGroups") {
    if (measurement == "quantitative") {
      if (measure == "SMD") {
        inputs <- list(m1i = g("mean_group1"), m2i = g("mean_group2"), sd1i = g("sd_group1"), sd2i = g("sd_group2"),
                       n1i = g("sample_size_group1"), n2i = g("sample_size_group2"),
                       ti = g("t_statistic"), pi = g("p_value"), di = g("cohens_d"))
      } else if (measure %in% c("SMD1", "SMD1H")) {
        inputs <- list(m1i = g("mean_group1"), m2i = g("mean_group2"), sd2i = g("sd_group2"),
                       n1i = g("sample_size_group1"), n2i = g("sample_size_group2"))
      } else if (measure %in% c("CVR", "VR")) {
        inputs <- list(sd1i = g("sd_group1"), sd2i = g("sd_group2"),
                       n1i = g("sample_size_group1"), n2i = g("sample_size_group2"))
      } else {
        inputs <- list(m1i = g("mean_group1"), m2i = g("mean_group2"), sd1i = g("sd_group1"), sd2i = g("sd_group2"),
                       n1i = g("sample_size_group1"), n2i = g("sample_size_group2"))
      }
    } else if (measurement == "binary") {
      inputs <- list(ai = g("group1_outcome_plus"), bi = g("group1_outcome_minus"),
                     ci = g("group2_outcome_plus"), di = g("group2_outcome_minus"),
                     n1i = g("sample_size_group1"), n2i = g("sample_size_group2"))
    } else if (measurement == "countsPerTime") {
      inputs <- list(t1i = g("person_time_group1"), t2i = g("person_time_group2"),
                     x1i = g("events_group1"), x2i = g("events_group2"))
    } else if (measurement == "mixed") {
      if (measure %in% c("D2ORN", "D2ORL")) {
        inputs <- list(m1i = g("mean_group1"), m2i = g("mean_group2"), sd1i = g("sd_group1"), sd2i = g("sd_group2"),
                       n1i = g("sample_size_group1"), n2i = g("sample_size_group2"),
                       ti = g("t_statistic"), pi = g("p_value"), di = g("cohens_d"))
      } else {
        inputs <- list(ai = g("group1_outcome_plus"), bi = g("group1_outcome_minus"),
                       ci = g("group2_outcome_plus"), di = g("group2_outcome_minus"),
                       n1i = g("sample_size_group1"), n2i = g("sample_size_group2"))
      }
    }
  } else if (design == "variableAssociation") {
    if (measurement == "quantitative") {
      inputs <- list(ri = g("correlation"), ni = g("sample_size"), ti = g("t_statistic"), pi = g("p_value"))
    } else if (measurement == "binary") {
      inputs <- list(ai = g("outcome_plus_plus"), bi = g("outcome_plus_minus"),
                     ci = g("outcome_minus_plus"), di = g("outcome_minus_minus"),
                     n1i = g("outcome_plus_plus_and_plus_minus"), n2i = g("outcome_minus_plus_and_minus_minus"))
      if (measure %in% c("PHI", "ZPHI") && ma_nonempty_str(vrow$sampling_variance_type_mixed) &&
          vrow$sampling_variance_type_mixed %in% names(df)) {
        inputs$vtype <- as.character(df[[vrow$sampling_variance_type_mixed]])
      }
    } else if (measurement == "mixed") {
      inputs <- list(m1i = g("mean_group1"), m2i = g("mean_group2"), sd1i = g("sd_group1"), sd2i = g("sd_group2"),
                     n1i = g("sample_size_group1"), n2i = g("sample_size_group2"),
                     ti = g("t_statistic"), pi = g("p_value"), di = g("cohens_d"))
      if (measure %in% c("RPB", "ZPB") && ma_nonempty_str(vrow$sampling_variance_type_mixed) &&
          vrow$sampling_variance_type_mixed %in% names(df)) {
        inputs$vtype <- as.character(df[[vrow$sampling_variance_type_mixed]])
      }
    }
  } else if (design == "singleGroup") {
    if (measurement == "quantitative") {
      if (measure == "SDLN") {
        inputs <- list(sdi = g("sd"), ni = g("sample_size"))
      } else {
        inputs <- list(mi = g("mean"), sdi = g("sd"), ni = g("sample_size"))
      }
    } else if (measurement == "binary") {
      inputs <- list(xi = g("events"), mi = g("non_events"), ni = g("sample_size"))
    } else if (measurement == "countsPerTime") {
      inputs <- list(xi = g("events"), ti = g("person_time"), ni = g("sample_size"))
    }
  } else if (design == "repeatedMeasures") {
    if (measurement == "quantitative") {
      if (measure == "SMCC") {
        inputs <- list(m1i = g("mean_time1"), m2i = g("mean_time2"), sd1i = g("sd_time1"), sd2i = g("sd_time2"),
                       ni = g("sample_size"), ri = g("correlation"),
                       ti = g("t_statistic"), pi = g("p_value"), di = g("cohens_d"))
      } else if (measure %in% c("CVRC", "VRC")) {
        inputs <- list(sd1i = g("sd_time1"), sd2i = g("sd_time2"), ni = g("sample_size"), ri = g("correlation"))
      } else {
        inputs <- list(m1i = g("mean_time1"), m2i = g("mean_time2"), sd1i = g("sd_time1"), sd2i = g("sd_time2"),
                       ni = g("sample_size"), ri = g("correlation"))
      }
    } else if (measurement == "binary") {
      inputs <- list(ai = g("outcome_plus_plus"), bi = g("outcome_plus_minus"),
                     ci = g("outcome_minus_plus"), di = g("outcome_minus_minus"))
    } else if (measurement == "binaryMarginal") {
      inputs <- list(ai = g("time1_outcome_plus"), bi = g("time1_outcome_minus"),
                     ci = g("time2_outcome_plus"), di = g("time2_outcome_minus"),
                     ri = g("correlation"), pi = g("proportion_plus_plus"))
    }
  } else if (design == "other") {
    if (measurement == "reliability") {
      inputs <- list(ai = g("coefficient_alpha"), mi = g("items"), ni = g("sample_size"))
    } else if (measurement == "partialCorrelation") {
      inputs <- list(ti = g("t_statistic"), mi = g("predictors"), ni = g("sample_size"),
                     ri = g("semipartial_correlation"), pi = g("p_value"))
      if (measure %in% c("SPCOR", "ZSPCOR")) inputs$r2i <- g("r_squared")
    } else if (measurement == "modelFit") {
      inputs <- list(mi = g("predictors"), ni = g("sample_size"), r2i = g("r_squared"),
                     fi = g("f_statistic"), pi = g("p_value"))
    } else if (measurement == "heterozygosity") {
      inputs <- list(ai = g("homozygous_dominant_alleles"), bi = g("heterozygous_alleles"),
                     ci = g("homozygous_recessive_alleles"))
    }
  } else if (design == "reportedEffectSizes") {
    ci_pair <- .esc_extract_ci_pair(vrow$confidence_interval)
    yi  <- g("effect_size")
    sei <- g("standard_error")
    vi  <- g("sampling_variance")
    lci <- if (length(ci_pair) == 2L) .esc_get_col(df, ci_pair[1L]) else NULL
    uci <- if (length(ci_pair) == 2L) .esc_get_col(df, ci_pair[2L]) else NULL
    if (!is.null(yi)) {
      n <- length(yi)
      if (is.null(sei)) sei <- rep(NA_real_, n)
      if (is.null(vi))  vi  <- rep(NA_real_, n)
      if (!is.null(lci) && !is.null(uci)) {
        fill_se <- is.na(sei) & is.finite(lci) & is.finite(uci)
        sei[fill_se] <- (uci[fill_se] - lci[fill_se]) / (2 * stats::qnorm(0.975))
      }
      fill_v <- is.na(vi) & is.finite(sei)
      vi[fill_v] <- sei[fill_v]^2
      inputs <- list(yi = yi, vi = vi)
    }
  }

  inputs <- Filter(Negate(is.null), inputs)
  if (length(inputs) > 0L && ma_nonempty_str(vrow$subset) && vrow$subset %in% names(df)) {
    sub_vec <- as.character(df[[vrow$subset]])
    keep_mask <- !is.na(sub_vec) & sub_vec == as.character(vrow$subset_level)
    for (nm in names(inputs)) {
      inputs[[nm]][!keep_mask] <- NA
    }
  }
  inputs
}

esc_compute_single_step <- jaspNg::jasp_step(cache = "auto", max_rows = 500000L) %jasp%
  function(view, design, measurement, measure, vrow_plain) {
    df <- view$to_data_frame(include_row_id = TRUE)
    rids <- as.integer(df[["__row_id"]])
    n <- nrow(df)

    if (identical(design, "reportedEffectSizes")) {
      has_es <- ma_nonempty_str(vrow_plain$effect_size)
      has_var <- ma_nonempty_str(vrow_plain$standard_error) ||
        ma_nonempty_str(vrow_plain$sampling_variance) ||
        length(.esc_extract_ci_pair(vrow_plain$confidence_interval)) == 2L
      if (!has_es && !has_var) {
        return(list(yi = rep(NA_real_, n), vi = rep(NA_real_, n), measure = rep(NA_character_, n),
                    row_ids = rids, error = NULL, ran = FALSE))
      }
      if (!(has_es && has_var)) {
        return(list(yi = rep(NA_real_, n), vi = rep(NA_real_, n), measure = rep(NA_character_, n),
                    row_ids = rids,
                    error = "Cannot compute reported effect sizes: provide Effect Size and Standard Error, Sampling Variance, or 95% Confidence Interval.",
                    ran = TRUE))
      }
    }

    inputs <- .esc_build_inputs(df, design, measurement, measure, vrow_plain)
    if (length(inputs) == 0L) {
      return(list(yi = rep(NA_real_, n), vi = rep(NA_real_, n), measure = rep(NA_character_, n),
                  row_ids = rids, error = NULL, ran = FALSE))
    }

    escalc_args <- inputs
    escalc_args$measure <- if (identical(design, "reportedEffectSizes")) "GEN" else measure
    escalc_args$add.measure <- TRUE

    # Frequency / event cell adjustments
    needs_freq_adj <- (design == "independentGroups" && measurement %in% c("binary", "countsPerTime")) ||
      (design == "independentGroups" && measurement == "mixed" && measure %in% c("PBIT", "OR2DN", "OR2DL")) ||
      (design == "variableAssociation" && measurement == "binary") ||
      (design == "singleGroup" && measurement %in% c("binary", "countsPerTime"))
    if (needs_freq_adj) {
      escalc_args$add    <- as.numeric(vrow_plain$add %||% 0.5)
      escalc_args$to     <- ma_to_metafor_zero_rule(vrow_plain$to %||% "onlyZero")
      escalc_args$drop00 <- identical(vrow_plain$drop_studies_with_no_cases_or_events, "yes")
    }

    # Sampling variance type
    needs_vtype <- (design == "independentGroups" && measurement == "quantitative" && measure %in% c("MD", "SMD", "SMD1", "ROM")) ||
      (design == "variableAssociation" && measurement == "quantitative") ||
      (design == "variableAssociation" && measurement == "binary" && measure %in% c("PHI", "ZPHI")) ||
      (design == "variableAssociation" && measurement == "mixed" && measure %in% c("RPB", "ZPB")) ||
      (design == "other" && measurement == "modelFit")
    vt <- as.character(vrow_plain$sampling_variance_type %||% "")[1L]
    if (needs_vtype && nzchar(vt) && !identical(vt, "mixed") && is.null(escalc_args$vtype)) {
      escalc_args$vtype <- vt
    }

    # Small sample correction
    has_ssc <- (design == "independentGroups" && measurement == "quantitative" && measure %in% c("SMD", "SMDH", "SMD1", "SMD1H")) ||
      (design == "repeatedMeasures" && measurement == "quantitative" && measure %in% c("SMCC", "SMCR", "SMCRH", "SMCRP", "SMCRPH"))
    if (has_ssc) {
      escalc_args$correct <- isTRUE(vrow_plain$small_sample_correction)
    }

    res <- tryCatch(
      do.call(metafor::escalc, escalc_args),
      error = function(e) e
    )
    if (inherits(res, "error")) {
      return(list(yi = rep(NA_real_, n), vi = rep(NA_real_, n), measure = rep(NA_character_, n),
                  row_ids = rids, error = conditionMessage(res), ran = TRUE))
    }

    list(
      yi      = as.numeric(res$yi),
      vi      = as.numeric(res$vi),
      measure = as.character(res$measure),
      row_ids = rids,
      error   = NULL,
      ran     = TRUE
    )
  }

#' Effect Size Computation analysis (`EffectSizeComputation`).
#' @export
meta_analysis_effect_size_computation <- jaspNg::jasp_analysis(
  "EffectSizeComputation",
  options    = EffectSizeComputationOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  n_steps <- min(length(opts$effect_size_type), length(opts$variables))
  n_rows  <- data$num_rows

  if (n_steps == 0L || n_rows == 0L) {
    report$table(
      id      = "compute_summary",
      title   = "Summary",
      columns = list(
        jaspNg::jasp_col("step",           "Step",           "int"),
        jaspNg::jasp_col("effect_size",    "Effect Size",    "string"),
        jaspNg::jasp_col("computed",       "Computed",       "int"),
        jaspNg::jasp_col("total_computed", "Total Computed", "int")
      ),
      rows      = list(),
      footnotes = c("Effect size calculation was not run yet.")
    )
    return(report)
  }

  # Loop OUTSIDE jasp_step so editing step k never invalidates steps 1..(k-1)
  yi_out   <- rep(NA_real_, n_rows)
  vi_out   <- rep(NA_real_, n_rows)
  meas_out <- rep(NA_character_, n_rows)
  step_tag <- rep(NA_integer_, n_rows)
  row_ids  <- NULL
  step_rows <- list()
  footnotes <- character(0)
  r_code_lines <- character(0)

  for (i in seq_len(n_steps)) {
    trow <- opts$effect_size_type[[i]]
    vrow <- opts$variables[[i]]
    vrow_plain <- as.list(vrow)

    design      <- as.character(trow$design %||% "independentGroups")[1L]
    measurement <- as.character(trow$measurement %||% "quantitative")[1L]
    measure     <- as.character(trow$effect_size %||% "SMD")[1L]
    if (identical(design, "reportedEffectSizes")) measure <- "GEN"

    step_cols <- intersect(.esc_collect_step_cols(vrow_plain), data$columns)
    view_i <- if (length(step_cols) > 0L) data$select(step_cols) else data$select(data$columns[1L])

    step_res <- esc_compute_single_step(view_i, design, measurement, measure, vrow_plain)
    if (is.null(row_ids)) row_ids <- step_res$row_ids

    if (!is.null(step_res$error)) {
      footnotes <- c(footnotes, sprintf("Error in Step %d: %s", i, step_res$error))
    }

    newly_valid <- is.na(yi_out) & is.finite(step_res$yi)
    if (any(newly_valid)) {
      yi_out[newly_valid]   <- step_res$yi[newly_valid]
      vi_out[newly_valid]   <- step_res$vi[newly_valid]
      meas_out[newly_valid] <- step_res$measure[newly_valid]
      step_tag[newly_valid] <- i
    }

    n_comp <- as.integer(sum(step_tag == i, na.rm = TRUE))
    n_tot  <- as.integer(sum(!is.na(step_tag)))
    step_rows[[i]] <- list(
      step           = i,
      effect_size    = measure,
      computed       = n_comp,
      total_computed = n_tot
    )

    if (isTRUE(opts$show_metafor_r_code) && isTRUE(step_res$ran)) {
      disp_cols <- vapply(step_cols, function(c) ma_display_name(data, c), character(1L))
      r_code_lines <- c(r_code_lines, sprintf(
        "# Step %d (%s)\ndat <- metafor::escalc(measure = '%s', data = dataset, replace = %s, add.measure = TRUE) # inputs: %s",
        i, design, measure, if (i == 1L) "TRUE" else "FALSE", paste(disp_cols, collapse = ", ")
      ))
    }
  }

  total_computed <- sum(!is.na(step_tag))
  if (total_computed == 0L) {
    footnotes <- c("Effect size calculation was not run yet.", footnotes)
  } else if (total_computed == n_rows) {
    footnotes <- c("Effect sizes were successfully computed and added to the dataset for each data entry.", footnotes)
  } else {
    footnotes <- c(
      sprintf("Effect sizes were successfully computed and added to the dataset for %d out of %d data entries.", total_computed, n_rows),
      footnotes
    )
  }

  report$table(
    id      = "compute_summary",
    title   = "Summary",
    columns = list(
      jaspNg::jasp_col("step",           "Step",           "int"),
      jaspNg::jasp_col("effect_size",    "Effect Size",    "string"),
      jaspNg::jasp_col("computed",       "Computed",       "int"),
      jaspNg::jasp_col("total_computed", "Total Computed", "int")
    ),
    rows      = step_rows,
    footnotes = footnotes
  )

  # Emit computed columns to active dataset when any effect sizes were computed
  if (total_computed > 0L) {
    es_name <- if (ma_nonempty_str(opts$computed_columns_names_effect_size)) opts$computed_columns_names_effect_size else "computed effect size"
    report$output_column(
      key         = "computed_effect_size",
      name        = es_name,
      values      = as.numeric(yi_out),
      target      = data,
      column_type = "scale",
      row_ids     = row_ids,
      description = "Effect sizes computed via metafor::escalc()"
    )

    if (isTRUE(opts$compute_sampling_variance)) {
      v_name <- if (ma_nonempty_str(opts$computed_columns_names_sampling_variance)) opts$computed_columns_names_sampling_variance else "computed sampling variance"
      report$output_column(
        key         = "computed_sampling_variance",
        name        = v_name,
        values      = as.numeric(vi_out),
        target      = data,
        column_type = "scale",
        row_ids     = row_ids,
        description = "Sampling variances computed via metafor::escalc()"
      )
    } else {
      se_name <- if (ma_nonempty_str(opts$computed_columns_names_standard_error)) opts$computed_columns_names_standard_error else "computed standard error"
      report$output_column(
        key         = "computed_standard_error",
        name        = se_name,
        values      = sqrt(as.numeric(vi_out)),
        target      = data,
        column_type = "scale",
        row_ids     = row_ids,
        description = "Standard errors computed via metafor::escalc()"
      )
    }

    type_name <- if (ma_nonempty_str(opts$computed_columns_names_effect_size_type)) opts$computed_columns_names_effect_size_type else "computed effect size type"
    lvls_m <- unique(meas_out[!is.na(meas_out)])
    report$output_column(
      key         = "computed_effect_size_type",
      name        = type_name,
      values      = factor(meas_out, levels = lvls_m),
      target      = data,
      column_type = "nominal",
      row_ids     = row_ids,
      description = "Effect size measure type used per row"
    )
  }

  if (isTRUE(opts$show_metafor_r_code) && length(r_code_lines) > 0L) {
    report$text(
      id      = "metafor_r_code",
      title   = "Metafor R Code",
      content = paste0("```r\n", paste(r_code_lines, collapse = "\n\n"), "\n```")
    )
  }

  report
}
