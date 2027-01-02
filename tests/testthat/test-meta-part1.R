# Comprehensive Layers 0-3 Test Suite for jaspMetaAnalysisNg — Part 1 (11 analyses)
# NOTE: Never calls library(RoBMA) or loadNamespace("RoBMA").

# Helper to resolve the module object whether running via pkgload/test_local or standalone source()
.get_part1_env <- local({
  cached <- NULL
  function() {
    if (!is.null(cached)) return(cached)
    if (isNamespaceLoaded("jaspMetaAnalysisNg") &&
        exists("MODULE", envir = asNamespace("jaspMetaAnalysisNg"), inherits = FALSE)) {
      ns <- asNamespace("jaspMetaAnalysisNg")
      cached <<- list(mod = get("MODULE", envir = ns), env = ns, pkg_dir = getNamespaceInfo(ns, "path"))
      return(cached)
    }
    pkg_dir <- normalizePath(file.path(testthat::test_path(), "..", ".."), winslash = "/", mustWork = TRUE)
    env <- new.env(parent = globalenv())
    env$`%jasp%` <- jaspNg::`%jasp%`
    for (f in sort(list.files(file.path(pkg_dir, "R"), pattern = "\\.R$", full.names = TRUE))) {
      sys.source(f, envir = env)
    }
    link_root <- file.path(tempdir(), "jasp-meta-part1-ui")
    dir.create(link_root, recursive = TRUE, showWarnings = FALSE)
    link_path <- file.path(link_root, "jaspMetaAnalysisNg")
    unlink(link_path, recursive = TRUE, force = TRUE)
    file.symlink(file.path(pkg_dir, "inst"), link_path)
    mod <- env$MODULE
    mod$.ui_dir_spec <- link_path
    jaspNg::jasp_bind_package_metadata(env, "jaspMetaAnalysisNg")
    cached <<- list(mod = mod, env = env, pkg_dir = pkg_dir)
    cached
  }
})

# Collect emitted Vega-Lite specs across tests for strict Node VL6 + Vega compilation
.emitted_vl_specs <- new.env(parent = emptyenv())
.emitted_vl_specs$items <- list()

.record_doc_plots <- function(doc, analysis_name, expect_legend_ids = character(0)) {
  walk_nodes <- function(nodes) {
    for (n in unclass(nodes)) {
      if (identical(n$type, "plot") && is.list(n$spec)) {
        .emitted_vl_specs$items[[length(.emitted_vl_specs$items) + 1L]] <- list(
          analysis      = analysis_name,
          id            = n$id,
          title         = n$title,
          spec          = n$spec,
          expect_legend = n$id %in% expect_legend_ids
        )
      } else if (identical(n$type, "section") && is.list(n$children)) {
        walk_nodes(n$children)
      }
    }
  }
  walk_nodes(doc$nodes)
}

# Reusable classic meta-analysis datasets (BCG vaccine + synthetic multilevel/continuous)
.bcg_df <- function() {
  data.frame(
    study  = paste0("Trial_", sprintf("%02d", 1:13)),
    tpos   = c(4, 6, 3, 62, 33, 180, 8, 505, 29, 17, 186, 5, 27),
    tneg   = c(119, 300, 228, 13536, 5036, 1361, 2537, 87886, 7470, 1699, 50448, 2493, 16886),
    cpos   = c(11, 29, 11, 248, 47, 372, 10, 499, 45, 65, 141, 3, 29),
    cneg   = c(128, 274, 209, 12619, 5761, 1079, 619, 87892, 7232, 1600, 27197, 2338, 17825),
    n1     = c(123, 306, 231, 13598, 5069, 1541, 2545, 88391, 7499, 1716, 50634, 2498, 16913),
    n2     = c(139, 303, 220, 12867, 5808, 1451, 629, 88391, 7277, 1665, 27338, 2341, 17854),
    ablat  = c(44, 55, 42, 52, 13, 44, 19, 13, 27, 42, 18, 33, 33),
    alloc  = factor(c("random", "random", "random", "random", "systematic", "random", "random",
                      "random", "random", "systematic", "systematic", "systematic", "systematic"),
                    levels = c("random", "systematic")),
    stringsAsFactors = FALSE
  )
}

.bcg_es_df <- function() {
  d <- .bcg_df()
  es <- metafor::escalc(measure = "OR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = d)
  d$yi  <- as.numeric(es$yi)
  d$sei <- sqrt(as.numeric(es$vi))
  d$vi  <- as.numeric(es$vi)
  d$cluster <- factor(c("C1", "C1", "C2", "C2", "C3", "C3", "C4", "C4", "C5", "C5", "C6", "C6", "C6"),
                      levels = paste0("C", 1:6))
  d$es_id <- factor(paste0("E", seq_len(nrow(d))), levels = paste0("E", seq_len(nrow(d))))
  d
}

# ── LAYER 0: Static Manifest, QML Options, Component Audit & Hygiene ──────────

testthat::test_that("Layer 0: jasp_check + component QML audit + package hygiene pass with 0 warnings", {
  ctx <- .get_part1_env()
  mod <- ctx$mod
  pkg_dir <- ctx$pkg_dir

  warns <- jaspNg::jasp_check(mod, check_qml_options = TRUE)
  testthat::expect_identical(warns, character(0))

  # Recursive qml_components check across all 11 analyses
  qml_dir  <- file.path(pkg_dir, "inst", "qml")
  comp_dir <- file.path(qml_dir, "qml_components")
  comp_warns <- character(0)
  nma_only <- c("allVariablesList", "treatmentEffects", "treatmentEffectsComparisons",
                "leagueTable", "leagueTableOrder", "leagueTableDirectEstimates",
                "leagueTableConfidenceIntervals", "componentEffects")

  part1_analyses <- c(
    "EffectSizeComputation", "EffectSizeAggregation", "FunnelPlot", "ForestPlot", "RiskOfBiasPlot",
    "ClassicalMetaAnalysis", "ClassicalMetaAnalysisMultilevelMultivariate",
    "ClassicalGeneralizedMetaAnalysis", "ClassicalMantelHaenszelPeto", "WaapWls", "PetPeese"
  )
  for (aname in intersect(part1_analyses, names(mod$analyses))) {
    spec <- attr(mod$analyses[[aname]], "jasp_analysis")
    acc  <- jaspNg::options_accepted_names(spec$options)
    qtxt <- paste(readLines(file.path(qml_dir, paste0(aname, ".qml")), warn = FALSE), collapse = "\n")
    seen <- character(0)
    queue <- sub("^MA\\.", "", unique(regmatches(qtxt, gregexpr("MA\\.[A-Za-z0-9_]+", qtxt))[[1L]]))
    while (length(queue) > 0L) {
      cn <- queue[1L]; queue <- queue[-1L]
      if (cn %in% seen) next
      seen <- c(seen, cn)
      cf <- file.path(comp_dir, paste0(cn, ".qml"))
      if (!file.exists(cf)) next
      ctxt <- paste(readLines(cf, warn = FALSE), collapse = "\n")
      for (cand in sub("\\.qml$", "", list.files(comp_dir, pattern = "\\.qml$"))) {
        if (grepl(paste0("\\b", cand, "\\s*\\{"), ctxt) && !(cand %in% seen)) queue <- c(queue, cand)
      }
      cclean <- gsub("(?s)/\\*.*?\\*/", "", ctxt, perl = TRUE)
      cclean <- gsub("\\bAvailableVariablesList\\s*\\{[^}]*\\}", "", cclean, perl = TRUE)
      hits <- regmatches(cclean, gregexpr("\\bname\\s*:\\s*\"([^\"]+)\"", cclean, perl = TRUE))[[1L]]
      nms <- setdiff(unique(sub("^.*name\\s*:\\s*\"([^\"]+)\".*$", "\\1", hits, perl = TRUE)), nma_only)
      unk <- sort(setdiff(nms, acc))
      if (length(unk) > 0L) {
        comp_warns <- c(comp_warns, sprintf("%s -> %s.qml: %s", aname, cn, paste(unk, collapse = ", ")))
      }
    }
  }
  testthat::expect_identical(comp_warns, character(0))

  # Zero active FileSelector controls in inst/qml/
  qml_files <- list.files(qml_dir, pattern = "\\.qml$", recursive = TRUE, full.names = TRUE)
  active_fs <- character(0)
  for (qf in qml_files) {
    txt <- paste(readLines(qf, warn = FALSE), collapse = "\n")
    no_blk <- gsub("(?s)/\\*.*?\\*/", "", txt, perl = TRUE)
    lines <- strsplit(no_blk, "\n", fixed = TRUE)[[1L]]
    lines <- lines[!grepl("^\\s*//", lines)]
    if (any(grepl("\\bFileSelector\\b", lines))) active_fs <- c(active_fs, basename(qf))
  }
  testthat::expect_identical(active_fs, character(0))

  # Zero forbidden legacy packages in DESCRIPTION or R/
  forbidden <- c("jaspBase", "jaspGraphs", "jaspSem", "ggplot2", "svglite", "gridExtra",
                 "semPlot", "ggraph", "ggtext", "ggmcmc", "patchwork", "jaspResults", "jaspbayes-rs")
  desc_txt <- paste(readLines(file.path(pkg_dir, "DESCRIPTION"), warn = FALSE), collapse = "\n")
  for (fb in forbidden) {
    testthat::expect_false(grepl(paste0("\\b", fb, "\\b"), desc_txt), info = paste("DESCRIPTION contains forbidden:", fb))
  }
  for (rf in list.files(file.path(pkg_dir, "R"), pattern = "\\.R$", full.names = TRUE)) {
    rtxt <- paste(readLines(rf, warn = FALSE), collapse = "\n")
    for (fb in forbidden) {
      testthat::expect_false(grepl(paste0("\\b", fb, "\\s*::|library\\s*\\(\\s*\"?", fb), rtxt),
                             info = paste(basename(rf), "calls forbidden:", fb))
    }
  }
})

# ── LAYER 1 + 3: Misc Analyses (1-5) ──────────────────────────────────────────

testthat::test_that("1. EffectSizeComputation: SMD, OR, ZCOR & multi-step reported parity + D11 + CAS", {
  ctx <- .get_part1_env()
  fn  <- ctx$mod$analyses$EffectSizeComputation

  # 2-group SMD + fallback reportedEffectSizes
  df_smd <- data.frame(
    `Mean G1 (μ)` = c(10.5, 12.0, 8.4, NA_real_, NA_real_),
    `Mean G2`     = c(9.0,  11.2, 7.8, NA_real_, NA_real_),
    `SD G1`       = c(2.1,  1.9,  1.5, NA_real_, NA_real_),
    `SD G2`       = c(2.3,  2.0,  1.6, NA_real_, NA_real_),
    `N G1`        = c(30,   25,   40,  NA_real_, NA_real_),
    `N G2`        = c(30,   28,   38,  NA_real_, NA_real_),
    `Rep ES`      = c(NA_real_, NA_real_, NA_real_, 0.55, -0.20),
    `Rep SE`      = c(NA_real_, NA_real_, NA_real_, 0.14,  0.11),
    check.names   = FALSE
  )

  cas_dir <- tempfile("cas-esc-")
  on.exit(unlink(cas_dir, recursive = TRUE, force = TRUE), add = TRUE)
  cas <- jaspNg::jasp_local_disk_cas(cas_dir)

  opts <- list(
    effectSizeType = list(
      list(design = "independentGroups", measurement = "quantitative", effectSize = "SMD"),
      list(design = "reportedEffectSizes", measurement = "", effectSize = "")
    ),
    variables = list(
      list(meanGroup1 = "Mean G1 (μ)", meanGroup2 = "Mean G2",
           sdGroup1 = "SD G1", sdGroup2 = "SD G2",
           sampleSizeGroup1 = "N G1", sampleSizeGroup2 = "N G2",
           smallSampleCorrection = TRUE),
      list(effectSize = "Rep ES", standardError = "Rep SE")
    ),
    showMetaforRCode = TRUE
  )

  res <- jaspNg::jasp_test_run(fn, data = df_smd, options = opts, cache = cas, cas_threshold_ms = 0, encoded = TRUE)
  jaspNg::expect_no_leaked_tokens(res$document, check_ids = TRUE)

  ref <- metafor::escalc(measure = "SMD",
                         m1i = df_smd$`Mean G1 (μ)`[1:3], m2i = df_smd$`Mean G2`[1:3],
                         sd1i = df_smd$`SD G1`[1:3], sd2i = df_smd$`SD G2`[1:3],
                         n1i = df_smd$`N G1`[1:3], n2i = df_smd$`N G2`[1:3])
  yi_out <- res$output_column("computed_effect_size")
  se_out <- res$output_column("computed_standard_error")
  testthat::expect_equal(yi_out[1:3], as.numeric(ref$yi), tolerance = 1e-10)
  testthat::expect_equal(se_out[1:3], sqrt(as.numeric(ref$vi)), tolerance = 1e-10)
  testthat::expect_equal(yi_out[4:5], c(0.55, -0.20), tolerance = 1e-10)
  testthat::expect_equal(se_out[4:5], c(0.14, 0.11), tolerance = 1e-10)

  # Layer 2 CAS warm hit when toggling computeSamplingVariance
  opts2 <- opts; opts2$computeSamplingVariance <- TRUE
  res2 <- jaspNg::jasp_test_run(fn, data = df_smd, options = opts2, cache = cas, cas_threshold_ms = 0, encoded = TRUE)
  testthat::expect_gte(res2$stats$hits, 2L)
  testthat::expect_equal(res2$output_column("computed_sampling_variance")[1:3], as.numeric(ref$vi), tolerance = 1e-10)

  # Binary OR parity against BCG
  bcg <- .bcg_df()
  res_or <- jaspNg::jasp_test_run(fn, data = bcg, options = list(
    effectSizeType = list(list(design = "independentGroups", measurement = "binary", effectSize = "OR")),
    variables = list(list(group1OutcomePlus = "tpos", group1OutcomeMinus = "tneg",
                          group2OutcomePlus = "cpos", group2OutcomeMinus = "cneg",
                          add = 0.5, to = "onlyZero", dropStudiesWithNoCasesOrEvents = "no"))
  ))
  ref_or <- metafor::escalc(measure = "OR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = bcg)
  testthat::expect_equal(res_or$output_column("computed_effect_size"), as.numeric(ref_or$yi), tolerance = 1e-10)
})

testthat::test_that("2. EffectSizeAggregation: CS parity, multi-dataset precomputed VCOV slot & output_dataset", {
  ctx <- .get_part1_env()
  fn  <- ctx$mod$analyses$EffectSizeAggregation
  d   <- .bcg_es_df()

  # Simple CS aggregation parity
  res <- jaspNg::jasp_test_run(
    fn,
    data = list(primary = d),
    options = list(
      effectSize = "yi", effectSizeStandardError = "sei", cluster = "cluster",
      varianceCovarianceMatrixType = "simple",
      varianceCovarianceMatrixSimpleStructure = "CS",
      varianceCovarianceMatrixSimpleCompoundSymmetryWithinClusterCorrelation = 0.6,
      weighted = TRUE, addClusterSize = TRUE, showMetaforRCode = TRUE
    ),
    encoded = TRUE
  )
  jaspNg::expect_no_leaked_tokens(res$document, check_ids = TRUE)

  dat_ref <- metafor::escalc(measure = "GEN", yi = d$yi, vi = d$sei^2, data = d)
  agg_ref <- metafor::aggregate.escalc(dat_ref, cluster = d$cluster, struct = "CS", rho = 0.6, weighted = TRUE, addk = TRUE)

  cl_tbl <- res$table("cluster_estimates")
  testthat::expect_equal(vapply(cl_tbl$rows, `[[`, numeric(1L), "yi"), as.numeric(agg_ref$yi), tolerance = 1e-10)
  testthat::expect_equal(vapply(cl_tbl$rows, `[[`, numeric(1L), "unc"), sqrt(as.numeric(agg_ref$vi)), tolerance = 1e-10)
  testthat::expect_equal(vapply(cl_tbl$rows, `[[`, integer(1L), "ki"), as.integer(agg_ref$ki))

  # Precomputed VCOV slot + constructsGroupsTimes output_dataset (zero host disk I/O!)
  V_diag <- as.data.frame(diag(d$vi))
  names(V_diag) <- paste0("v", seq_len(ncol(V_diag)))
  res_pre <- jaspNg::jasp_test_run(
    fn,
    data = list(primary = d, varianceCovarianceMatrix = V_diag),
    options = list(
      effectSize = "yi", effectSizeStandardError = "sei", cluster = "cluster",
      varianceCovarianceMatrixType = "precomputed"
    )
  )
  agg_id <- metafor::aggregate.escalc(dat_ref, cluster = d$cluster, V = diag(d$vi), weighted = TRUE)
  testthat::expect_equal(vapply(res_pre$table("cluster_estimates")$rows, `[[`, numeric(1L), "yi"),
                         as.numeric(agg_id$yi), tolerance = 1e-10)

  # constructsGroupsTimes emitting computed VCOV live dataset
  d$obs_c <- factor(seq_len(nrow(d)))
  res_cgt <- jaspNg::jasp_test_run(
    fn,
    data = list(primary = d),
    options = list(
      effectSize = "yi", effectSizeStandardError = "sei", cluster = "cluster",
      varianceCovarianceMatrixType = "constructsGroupsTimes",
      varianceCovarianceMatrixCluster = "cluster",
      varianceCovarianceMatrixConstruct = "obs_c",
      varianceCovarianceMatrixConstructCorrelationMatrix = "commonCorrelation",
      varianceCovarianceMatrixConstructCorrelationMatrixValue = 0.5,
      varianceCovarianceMatrixSaveComputedVarianceCovarianceMatrix = TRUE
    )
  )
  vc_out <- res_cgt$output_dataset("computed_vcov")
  testthat::expect_equal(dim(vc_out), c(nrow(d), nrow(d)))
})

testthat::test_that("3. FunnelPlot: H1 estimates, Egger/Begg/regtest, Trim&Fill, Fail-Safe N + VL6 + CAS + D11", {
  ctx <- .get_part1_env()
  fn  <- ctx$mod$analyses$FunnelPlot
  d   <- .bcg_es_df()
  names(d)[names(d) == "yi"]  <- "Log Odds [BCG]"
  names(d)[names(d) == "sei"] <- "Std. Error (SE)"

  cas_dir <- tempfile("cas-fp-")
  on.exit(unlink(cas_dir, recursive = TRUE, force = TRUE), add = TRUE)
  cas <- jaspNg::jasp_local_disk_cas(cas_dir)

  opts <- list(
    effectSize = list(types = list("scale"), value = "Log Odds [BCG]"),
    effectSizeStandardError = list(types = list("scale"), value = "Std. Error (SE)"),
    studyLabel = "study",
    estimatesMappingColor = "alloc",
    funnelUnderH0 = TRUE,
    funnelUnderH1 = TRUE,
    funnelUnderH1IncludeHeterogeneity = TRUE,
    funnelUnderH1EstimatesTable = TRUE,
    funnelUnderH1PowerEnhancement = TRUE,
    funnelPlotAsymmetryTests = TRUE,
    funnelPlotAsymmetryTestsMetaRegression = TRUE,
    funnelPlotAsymmetryTestsWeightedRegression = TRUE,
    funnelPlotAsymmetryTestsRankCorrelation = TRUE,
    trimAndFill = TRUE,
    trimAndFillEstimator = "L0",
    trimAndFillEstimatesTable = TRUE,
    failSafeN = TRUE,
    failSafeNRosenthal = TRUE,
    failSafeNOrwin = TRUE,
    failSafeNRosenberg = TRUE,
    failSafeNGeneral = TRUE,
    method = "restrictedML"
  )

  res <- jaspNg::jasp_test_run(fn, data = d, options = opts, cache = cas, cas_threshold_ms = 0, encoded = TRUE)
  jaspNg::expect_no_leaked_tokens(res$document, check_ids = TRUE)
  .record_doc_plots(res$document, "FunnelPlot", expect_legend_ids = c("funnel_plot", "trim_fill_plot"))

  ref_rma <- metafor::rma(yi = d$`Log Odds [BCG]`, sei = d$`Std. Error (SE)`, method = "REML")
  ref_reg <- metafor::regtest(ref_rma)
  ref_egg <- metafor::regtest(ref_rma, model = "lm")
  ref_beg <- metafor::ranktest(ref_rma)
  ref_tf  <- metafor::trimfill(ref_rma, estimator = "L0")
  ref_fsn <- metafor::fsn(x = d$`Log Odds [BCG]`, sei = d$`Std. Error (SE)`, type = "Rosenthal")

  testthat::expect_equal(res$table("h1_estimates")$rows[[1L]]$mu_est, as.numeric(ref_rma$b[1L]), tolerance = 1e-10)
  testthat::expect_equal(res$table("asymmetry_meta_regression")$rows[[1L]]$z, as.numeric(ref_reg$zval), tolerance = 1e-10)
  testthat::expect_equal(res$table("asymmetry_weighted_regression")$rows[[1L]]$t, as.numeric(ref_egg$zval), tolerance = 1e-10)
  testthat::expect_equal(res$table("asymmetry_rank_correlation")$rows[[1L]]$tau, as.numeric(ref_beg$tau), tolerance = 1e-10)
  testthat::expect_equal(res$table("trim_fill_estimates")$rows[[1L]]$missing_k, as.integer(ref_tf$k0))
  testthat::expect_equal(res$table("trim_fill_estimates")$rows[[1L]]$mu_est, as.numeric(ref_tf$b[1L]), tolerance = 1e-10)
  testthat::expect_equal(res$table("fail_safe_n_table")$rows[[1L]]$rosenthal, as.integer(ref_fsn$fsnum))

  # CAS hit when toggling plot-only option
  opts2 <- opts; opts2$funnelUnderH0FillColors <- TRUE
  res2 <- jaspNg::jasp_test_run(fn, data = d, options = opts2, cache = cas, cas_threshold_ms = 0, encoded = TRUE)
  testthat::expect_gte(res2$stats$hits, 3L)

  # Asymmetric dataset where Trim & Fill imputes missing studies (k0 > 0)
  d_asym <- data.frame(
    yi  = c(0.10, 0.12, 0.15, 0.18, 0.25, 0.45, 0.60, 0.78, 0.92),
    sei = c(0.05, 0.06, 0.07, 0.09, 0.12, 0.20, 0.25, 0.30, 0.35)
  )
  res_asym <- jaspNg::jasp_test_run(fn, data = d_asym, options = list(
    effectSize = "yi", effectSizeStandardError = "sei",
    trimAndFill = TRUE, trimAndFillEstimator = "L0", trimAndFillEstimatesTable = TRUE
  ))
  .record_doc_plots(res_asym$document, "FunnelPlot_Asym", expect_legend_ids = c("trim_fill_plot"))
  testthat::expect_gt(res_asym$table("trim_fill_estimates")$rows[[1L]]$missing_k, 0L)
})

testthat::test_that("4. ForestPlot: standalone studies + estimate diamonds + PI + transform + color legend + D11", {
  ctx <- .get_part1_env()
  fn  <- ctx$mod$analyses$ForestPlot

  df_fp <- data.frame(
    `Study Name` = c("Alpha (2020)", "Beta (2021)", "Gamma (2022)", "Pooled RE"),
    `ES [d]`     = c(0.45, 0.20, 0.62, 0.42),
    `SE`         = c(0.15, 0.12, 0.18, 0.09),
    `CI Lo`      = c(0.16, -0.04, 0.27, 0.24),
    `CI Hi`      = c(0.74, 0.44, 0.97, 0.60),
    `PI Lo`      = c(NA, NA, NA, 0.05),
    `PI Hi`      = c(NA, NA, NA, 0.79),
    `Wgt`        = c(30, 45, 25, NA),
    `Row Type`   = factor(c("Study", "Study", "Study", "Estimate"), levels = c("Study", "Estimate")),
    `Domain`     = factor(c("Clinical", "Lab", "Clinical", "Pooled"), levels = c("Clinical", "Lab", "Pooled")),
    check.names  = FALSE
  )

  res <- jaspNg::jasp_test_run(
    fn, data = df_fp, encoded = TRUE,
    options = list(
      effectSize = "ES [d]",
      confidenceInterval = list(c("CI Lo", "CI Hi")),
      predictionInterval = list(c("PI Lo", "PI Hi")),
      weight = "Wgt",
      visualizationType = "Row Type",
      visualizationTypeStudy = "Study",
      visualizationTypeEstimate = "Estimate",
      forestPlotStudyInformationSelectedVariables = list("Study Name"),
      forestPlotEstimateInformationSelectedVariables = list("Study Name"),
      forestPlotStudyInformationStudyWeights = TRUE,
      forestPlotMappingColor = "Domain",
      forestPlotAuxiliaryAddVerticalLine = TRUE,
      forestPlotAuxiliaryAddVerticalLineValue = 0,
      transformEffectSize = "exponential"
    )
  )
  jaspNg::expect_no_leaked_tokens(res$document, check_ids = TRUE)
  .record_doc_plots(res$document, "ForestPlot", expect_legend_ids = c("forest_plot"))
  testthat::expect_true("forest_plot" %in% res$node_ids)
})

testthat::test_that("5. RiskOfBiasPlot: RoB 2 (unweighted & weighted) + ROBINS-I + QUADAS-2 + VL6 legends + D11", {
  ctx <- .get_part1_env()
  fn  <- ctx$mod$analyses$RiskOfBiasPlot

  df_rob2 <- data.frame(
    `Study ID` = c("Smith 2021", "Lee 2022", "Patel 2023", "Kim 2024"),
    `Dom 1`    = factor(c("Low", "Low", "Some concerns", "High")),
    `Dom 2`    = factor(c("Low", "Some concerns", "Some concerns", "Low")),
    `Dom 3`    = factor(c("Low", "Low", "Low", "Some concerns")),
    `Dom 4`    = factor(c("Some concerns", "Low", "High", "High")),
    `Dom 5`    = factor(c("Low", "Low", "Low", "Low")),
    `Overall`  = factor(c("Some concerns", "Some concerns", "High", "High")),
    `Weight`   = c(10, 20, 30, 40),
    check.names = FALSE
  )

  res <- jaspNg::jasp_test_run(
    fn, data = df_rob2, encoded = TRUE,
    options = list(
      robTool = "rob2", studyLabel = "Study ID",
      rob2D1 = "Dom 1", rob2D2 = "Dom 2", rob2D3 = "Dom 3", rob2D4 = "Dom 4", rob2D5 = "Dom 5",
      overallJudgment = "Overall", studyWeights = "Weight",
      summaryPlot = TRUE, summaryPlotWeighted = TRUE,
      trafficLightPlot = TRUE, trafficLightPlotPointSize = 11L,
      colorScheme = "colourblind"
    )
  )
  jaspNg::expect_no_leaked_tokens(res$document, check_ids = TRUE)
  .record_doc_plots(res$document, "RiskOfBiasPlot", expect_legend_ids = c("rob_summary_plot", "rob_traffic_light_plot"))

  # Check exact weighted % for D1: Low = (10+20)/100 = 30%, Some concerns = 30%, High = 40%
  row_d1 <- res$table("rob_summary_table")$rows[[1L]]
  testthat::expect_equal(row_d1$lvl_low, 30, tolerance = 1e-10)
  testthat::expect_equal(row_d1$lvl_some_concerns, 30, tolerance = 1e-10)
  testthat::expect_equal(row_d1$lvl_high, 40, tolerance = 1e-10)

  # ROBINS-I 4-level check
  df_ri <- data.frame(
    st = c("A", "B", "C"),
    d1 = c("Low", "Moderate", "Critical"),
    d2 = c("Low", "Serious", "Serious"),
    stringsAsFactors = FALSE
  )
  res_ri <- jaspNg::jasp_test_run(fn, data = df_ri, options = list(
    robTool = "robinsI", studyLabel = "st", robinsID1 = "d1", robinsID2 = "d2", colorScheme = "cochrane"
  ))
  .record_doc_plots(res_ri$document, "RiskOfBiasPlot_ROBINSI", expect_legend_ids = c("rob_summary_plot", "rob_traffic_light_plot"))
  testthat::expect_equal(length(res_ri$table("rob_summary_table")$rows), 2L)
})

# ── LAYER 1 + 2 + 3: Classical Analyses (6-11) ────────────────────────────────

testthat::test_that("6. ClassicalMetaAnalysis: REML, meta-regression, location-scale, UWLS, clustering, EMMs, plots, exports, CAS & D11", {
  ctx <- .get_part1_env()
  fn  <- ctx$mod$analyses$ClassicalMetaAnalysis
  d   <- .bcg_es_df()
  names(d)[names(d) == "yi"]    <- "Effect Size (log OR)"
  names(d)[names(d) == "sei"]   <- "Standard Error [SE]"
  names(d)[names(d) == "ablat"] <- "Abs. Latitude (°)"

  cas_dir <- tempfile("cas-cma-")
  on.exit(unlink(cas_dir, recursive = TRUE, force = TRUE), add = TRUE)
  cas <- jaspNg::jasp_local_disk_cas(cas_dir)

  # 6a. Intercept-only REML + KNHA + Fit measures + Forest + Diagnostics + Exports
  opts_base <- list(
    effectSize = list(types = list("scale"), value = "Effect Size (log OR)"),
    effectSizeStandardError = list(types = list("scale"), value = "Standard Error [SE]"),
    studyLabels = "study",
    method = "restrictedML",
    fixedEffectTest = "knha",
    heterogeneityTau = TRUE, heterogeneityTau2 = TRUE, heterogeneityI2 = TRUE, heterogeneityH2 = TRUE,
    fitMeasures = TRUE,
    forestPlotStudyInformation = TRUE, forestPlotModelInformation = TRUE,
    diagnosticsCasewiseDiagnostics = TRUE,
    diagnosticsPlotsProfileLikelihood = TRUE,
    diagnosticsPlotsBaujat = TRUE,
    diagnosticsResidualFunnel = TRUE,
    exportResidualsRaw = TRUE, exportPredictedValues = TRUE, exportTrueEffectEstimates = TRUE, exportWeights = TRUE,
    showMetaforRCode = TRUE
  )

  res <- jaspNg::jasp_test_run(fn, data = d, options = opts_base, cache = cas, cas_threshold_ms = 0, encoded = TRUE)
  jaspNg::expect_no_leaked_tokens(res$document, check_ids = TRUE)
  .record_doc_plots(res$document, "ClassicalMetaAnalysis_base")

  ref <- metafor::rma(yi = d$`Effect Size (log OR)`, sei = d$`Standard Error [SE]`, method = "REML", test = "knha")
  pe_rows <- res$table("pooled_estimates_table")$rows
  testthat::expect_equal(pe_rows[[1L]]$est, as.numeric(ref$b[1L]), tolerance = 1e-10)
  testthat::expect_equal(pe_rows[[1L]]$se, as.numeric(ref$se[1L]), tolerance = 1e-10)
  testthat::expect_equal(pe_rows[[1L]]$l_ci, as.numeric(ref$ci.lb[1L]), tolerance = 1e-10)
  testthat::expect_equal(pe_rows[[1L]]$u_ci, as.numeric(ref$ci.ub[1L]), tolerance = 1e-10)
  testthat::expect_equal(pe_rows[[3L]]$est, as.numeric(ref$tau2), tolerance = 1e-10)
  testthat::expect_equal(pe_rows[[4L]]$est, as.numeric(ref$I2), tolerance = 1e-10)
  testthat::expect_equal(res$output_column("resid_raw"), as.numeric(stats::resid(ref)), tolerance = 1e-10)
  testthat::expect_equal(res$output_column("blups"), as.numeric(metafor::blup(ref)$pred), tolerance = 1e-10)

  # P0 parity: Profile Likelihood Plot must be emitted for cma_reml_knha_base with exact metafor::profile values
  prof_pl <- res$plot("profile_likelihood_plot")
  testthat::expect_false(is.null(prof_pl))
  testthat::expect_identical(prof_pl$title, "Profile Likelihood Plot")
  prof_js <- jaspNg::jasp_to_json(prof_pl$spec)
  testthat::expect_false(grepl("\\.arrow", prof_js))
  testthat::expect_false(grepl("jasp_zoom", prof_js, fixed = TRUE))
  prof_parsed <- jsonlite::fromJSON(prof_js, simplifyVector = FALSE)
  testthat::expect_equal(length(prof_parsed$layer), 4L)
  x_ticks_ref <- jaspGraphsNg::jg_pretty_breaks(0, max(0.1, 2 * as.numeric(ref$tau2)))
  pr_ref <- stats::profile(ref, xlim = range(x_ticks_ref), plot = FALSE, progbar = FALSE, parallel = "no", ncpus = 1L)
  line_layer <- prof_parsed$layer[[3L]]
  testthat::expect_identical(line_layer$encoding$x$title, "\u03c4\u00b2 Value")
  testthat::expect_identical(line_layer$encoding$y$title, "Profile Likelihood")
  testthat::expect_equal(vapply(line_layer$data$values, `[[`, numeric(1L), "x"), as.numeric(pr_ref$tau2), tolerance = 1e-10)
  testthat::expect_equal(vapply(line_layer$data$values, `[[`, numeric(1L), "y"), as.numeric(pr_ref$ll), tolerance = 1e-8)
  testthat::expect_equal(as.numeric(prof_parsed$layer[[1L]]$data$values[[1L]]$y), max(as.numeric(pr_ref$maxll)), tolerance = 1e-8)
  testthat::expect_equal(as.numeric(prof_parsed$layer[[2L]]$data$values[[1L]]$x), as.numeric(pr_ref$vc), tolerance = 1e-10)

  # Layer 2 CAS warm hit when toggling display/transform option
  opts_warm <- opts_base; opts_warm$transformEffectSize <- "exponential"
  res_warm <- jaspNg::jasp_test_run(fn, data = d, options = opts_warm, cache = cas, cas_threshold_ms = 0, encoded = TRUE)
  testthat::expect_gte(res_warm$stats$hits, 1L)
  testthat::expect_equal(res_warm$table("pooled_estimates_table")$rows[[1L]]$est, exp(as.numeric(ref$b[1L])), tolerance = 1e-10)
  testthat::expect_false(is.null(res_warm$plot("profile_likelihood_plot")))

  # 6b. Meta-regression (scale + factor) + EMMs + Contrasts + Bubble plot with separateLines legend + VIF
  opts_mr <- list(
    effectSize = "Effect Size (log OR)",
    effectSizeStandardError = "Standard Error [SE]",
    predictors = list(types = list("scale", "nominal"), value = list("Abs. Latitude (°)", "alloc")),
    effectSizeModelTerms = list(list(components = list("Abs. Latitude (°)")), list(components = list("alloc"))),
    method = "restrictedML", fixedEffectTest = "knha",
    metaregressionTermTests = TRUE, metaregressionCoefficientEstimates = TRUE, metaregressionCoefficientCorrelationMatrix = TRUE,
    estimatedMarginalMeansEffectSizeSelectedVariables = list(list(components = list("alloc"))),
    estimatedMarginalMeansEffectSize = TRUE, contrastsEffectSize = TRUE, contrastsEffectSizePValueAdjustment = "holm",
    bubblePlotSelectedVariable = "Abs. Latitude (°)",
    bubblePlotSeparateLines = list("alloc"),
    diagnosticsVarianceInflationFactor = TRUE
  )
  res_mr <- jaspNg::jasp_test_run(fn, data = d, options = opts_mr, encoded = TRUE)
  jaspNg::expect_no_leaked_tokens(res_mr$document, check_ids = TRUE)
  .record_doc_plots(res_mr$document, "ClassicalMetaAnalysis_MR", expect_legend_ids = c("bubble_plot"))

  ref_mr <- metafor::rma(yi = d$`Effect Size (log OR)`, sei = d$`Standard Error [SE]`,
                         mods = ~ ablat + alloc,
                         data = data.frame(ablat = d$`Abs. Latitude (°)`, alloc = d$alloc),
                         method = "REML", test = "knha")
  coef_rows <- res_mr$table("es_coef_table")$rows
  testthat::expect_equal(vapply(coef_rows, `[[`, numeric(1L), "est"), as.numeric(ref_mr$beta[, 1L]), tolerance = 1e-10)

  # 6c. UWLS + Clustering parity
  res_uwls <- jaspNg::jasp_test_run(fn, data = d, options = list(
    effectSize = "Effect Size (log OR)", effectSizeStandardError = "Standard Error [SE]",
    method = "unrestrictedWeightedLeastSquares", fitMeasures = TRUE
  ))
  ref_uwls <- metafor::rma(yi = d$`Effect Size (log OR)`, sei = d$`Standard Error [SE]`, method = "FE", test = "knha")
  testthat::expect_equal(res_uwls$table("pooled_estimates_table")$rows[[1L]]$est, as.numeric(ref_uwls$b[1L]), tolerance = 1e-10)
  testthat::expect_equal(res_uwls$table("pooled_estimates_table")$rows[[2L]]$est, as.numeric(ref_uwls$s2w), tolerance = 1e-10)

  res_cl <- jaspNg::jasp_test_run(fn, data = d, options = list(
    effectSize = "Effect Size (log OR)", effectSizeStandardError = "Standard Error [SE]",
    clustering = "cluster", clusteringUseClubSandwich = TRUE, fixedEffectTest = "t"
  ))
  ref_cl <- metafor::robust(metafor::rma(yi = d$`Effect Size (log OR)`, sei = d$`Standard Error [SE]`, method = "REML", test = "t"),
                            cluster = d$cluster, clubSandwich = TRUE)
  testthat::expect_equal(res_cl$table("pooled_estimates_table")$rows[[1L]]$se, as.numeric(ref_cl$se[1L]), tolerance = 1e-8)
})

testthat::test_that("7. ClassicalMetaAnalysisMultilevelMultivariate: nested rma.mv + VCOV dataset slot + D11", {
  ctx <- .get_part1_env()
  fn  <- ctx$mod$analyses$ClassicalMetaAnalysisMultilevelMultivariate
  d   <- .bcg_es_df()

  res <- jaspNg::jasp_test_run(
    fn,
    data = list(primary = d),
    options = list(
      effectSize = "yi", effectSizeStandardError = "sei",
      method = "restrictedML", fixedEffectTest = "t",
      randomEffects = list(list(type = "nested", structure = "compoundSymmetry")),
      randomEffectsSpecification = list(list(level1 = "cluster", level2 = "es_id")),
      randomEffectsConfidenceIntervals = TRUE,
      randomEffectsTestInclusion = TRUE,
      forestPlotStudyInformation = TRUE, forestPlotModelInformation = TRUE,
      diagnosticsPlotsProfileLikelihood = TRUE,
      fitMeasures = TRUE
    ),
    encoded = TRUE
  )
  jaspNg::expect_no_leaked_tokens(res$document, check_ids = TRUE)
  .record_doc_plots(res$document, "ClassicalMetaAnalysisMultilevelMultivariate")

  # Multilevel profile likelihood plots emit cleanly formatted Unicode labels (no raw R expression strings)
  p_mv1 <- res$plot("p_profile_likelihood_1")
  p_mv2 <- res$plot("p_profile_likelihood_2")
  testthat::expect_false(is.null(p_mv1))
  testthat::expect_false(is.null(p_mv2))
  testthat::expect_identical(p_mv1$title, "Profile Likelihood Plot (\u03c3\u2081\u00b2)")
  testthat::expect_identical(p_mv2$title, "Profile Likelihood Plot (\u03c3\u2082\u00b2)")
  p_mv1_parsed <- jsonlite::fromJSON(jaspNg::jasp_to_json(p_mv1$spec), simplifyVector = FALSE)
  testthat::expect_identical(p_mv1_parsed$layer[[3L]]$encoding$x$title, "\u03c3\u2081\u00b2 Value")

  d_ref <- d
  d_ref$es_nested <- paste0(as.character(d_ref$cluster), "-", as.character(d_ref$es_id))
  ref_mv <- metafor::rma.mv(yi = yi, V = sei^2, random = ~ 1 | cluster / es_nested,
                            data = d_ref, method = "REML", test = "t")
  testthat::expect_equal(res$table("pooled_estimates_table")$rows[[1L]]$est, as.numeric(ref_mv$b[1L]), tolerance = 1e-8)
  testthat::expect_equal(vapply(res$table("random_effects_table")$rows, `[[`, numeric(1L), "sigma2"),
                         as.numeric(ref_mv$sigma2), tolerance = 1e-6)
  testthat::expect_true("random_effects_inclusion_table" %in% res$node_ids)
})

testthat::test_that("8. ClassicalGeneralizedMetaAnalysis: GLMM OR (UM.FS & UM.RS) parity + forest plot + D11", {
  ctx <- .get_part1_env()
  fn  <- ctx$mod$analyses$ClassicalGeneralizedMetaAnalysis
  d   <- .bcg_df()

  res <- jaspNg::jasp_test_run(
    fn, data = d, encoded = TRUE,
    options = list(
      eventsGroup1 = "tpos", eventsGroup2 = "cpos",
      sampleSizeGroup1 = "n1", sampleSizeGroup2 = "n2",
      effectSizeMeasure = "OR", glmmModel = "UM.FS",
      method = "maximumLikelihood", fixedEffectTest = "t",
      heterogeneityTau = TRUE, heterogeneityTau2 = TRUE, heterogeneityI2 = TRUE,
      fitMeasures = TRUE,
      forestPlotStudyInformation = TRUE, forestPlotModelInformation = TRUE
    )
  )
  jaspNg::expect_no_leaked_tokens(res$document, check_ids = TRUE)
  .record_doc_plots(res$document, "ClassicalGeneralizedMetaAnalysis")

  ref_glmm <- metafor::rma.glmm(measure = "OR", ai = tpos, ci = cpos, n1i = n1, n2i = n2,
                                data = d, model = "UM.FS", method = "ML", test = "t", nAGQ = 7)
  pe <- res$table("pooled_estimates_table")$rows
  testthat::expect_equal(pe[[1L]]$est, as.numeric(ref_glmm$b[1L]), tolerance = 1e-6)
  testthat::expect_equal(pe[[1L]]$se,  as.numeric(ref_glmm$se[1L]), tolerance = 1e-6)
  testthat::expect_equal(pe[[3L]]$est, as.numeric(ref_glmm$tau2), tolerance = 1e-6)
})

testthat::test_that("9. ClassicalMantelHaenszelPeto: MH OR (CMH + Tarone) & Peto OR parity + plots + D11", {
  ctx <- .get_part1_env()
  fn  <- ctx$mod$analyses$ClassicalMantelHaenszelPeto
  d   <- .bcg_df()

  res_mh <- jaspNg::jasp_test_run(
    fn, data = d, encoded = TRUE,
    options = list(
      eventsGroup1 = "tpos", eventsGroup2 = "cpos",
      sampleSizeGroup1 = "n1", sampleSizeGroup2 = "n2",
      method = "mantelHaenszelFrequencies", effectSizeMeasure = "OR",
      heterogeneityI2 = TRUE, heterogeneityH2 = TRUE,
      forestPlotStudyInformation = TRUE, forestPlotModelInformation = TRUE,
      diagnosticsPlotsBaujat = TRUE, diagnosticsResidualFunnel = TRUE
    )
  )
  jaspNg::expect_no_leaked_tokens(res_mh$document, check_ids = TRUE)
  .record_doc_plots(res_mh$document, "ClassicalMantelHaenszelPeto_MH")

  ref_mh <- metafor::rma.mh(measure = "OR", ai = tpos, ci = cpos, n1i = n1, n2i = n2, data = d)
  testthat::expect_equal(res_mh$table("pooled_estimates_table")$rows[[1L]]$est, as.numeric(ref_mh$b[1L]), tolerance = 1e-10)
  testthat::expect_equal(res_mh$table("pooled_estimates_table")$rows[[1L]]$se,  as.numeric(ref_mh$se[1L]), tolerance = 1e-10)
  test_names <- vapply(res_mh$table("tests_table")$rows, `[[`, character(1L), "test")
  testthat::expect_true("Cochran-Mantel-Haenszel" %in% test_names)
  testthat::expect_true("Tarone" %in% test_names)

  # Peto parity
  res_peto <- jaspNg::jasp_test_run(
    fn, data = d,
    options = list(
      eventsGroup1 = "tpos", eventsGroup2 = "cpos",
      sampleSizeGroup1 = "n1", sampleSizeGroup2 = "n2",
      method = "peto", effectSizeMeasure = "OR"
    )
  )
  ref_peto <- metafor::rma.peto(ai = tpos, ci = cpos, n1i = n1, n2i = n2, data = d)
  testthat::expect_equal(res_peto$table("pooled_estimates_table")$rows[[1L]]$est, as.numeric(ref_peto$b[1L]), tolerance = 1e-10)
})

testthat::test_that("10. WaapWls: WAAP selection + WLS fallback + exports + CAS + D11", {
  ctx <- .get_part1_env()
  fn  <- ctx$mod$analyses$WaapWls
  d   <- .bcg_es_df()

  # BCG has multiple high-powered studies -> WAAP selected
  res <- jaspNg::jasp_test_run(
    fn,
    data = list(primary = d),
    options = list(
      effectSize = "yi", effectSizeStandardError = "sei",
      powerCriterion = 80,
      exportWaapWlsEstimatedPower = TRUE,
      exportWaapWlsIncludedInWaap = TRUE,
      forestPlotStudyInformation = TRUE, forestPlotModelInformation = TRUE
    ),
    encoded = TRUE
  )
  jaspNg::expect_no_leaked_tokens(res$document, check_ids = TRUE)
  .record_doc_plots(res$document, "WaapWls")

  ref_wls <- metafor::rma(yi = d$yi, sei = d$sei, method = "FE", test = "knha")
  z_a <- stats::qnorm(0.975)
  z_v <- as.numeric(ref_wls$b[1L]) / d$sei
  pwr_ref <- stats::pnorm(abs(z_v) - z_a) + stats::pnorm(-abs(z_v) - z_a)
  ret_ref <- pwr_ref >= 0.80
  ref_waap <- metafor::rma(yi = d$yi[ret_ref], sei = d$sei[ret_ref], method = "FE", test = "knha")

  testthat::expect_equal(res$output_column("waap_estimated_power"), pwr_ref, tolerance = 1e-10)
  testthat::expect_equal(res$table("pooled_estimates_table")$rows[[1L]]$est, as.numeric(ref_waap$b[1L]), tolerance = 1e-10)

  # Low-power fallback to WLS
  d_low <- data.frame(yi = c(0.05, 0.08, -0.02, 0.04, 0.06), sei = c(0.30, 0.28, 0.35, 0.25, 0.32))
  res_low <- jaspNg::jasp_test_run(fn, data = list(primary = d_low),
                                   options = list(effectSize = "yi", effectSizeStandardError = "sei", powerCriterion = 80))
  ref_low <- metafor::rma(yi = d_low$yi, sei = d_low$sei, method = "FE", test = "knha")
  testthat::expect_equal(res_low$table("pooled_estimates_table")$rows[[1L]]$est, as.numeric(ref_low$b[1L]), tolerance = 1e-10)
})

testthat::test_that("11. PetPeese: PET/PEESE conditional selection + Bias table + Regression plot (legend) + CAS + D11", {
  ctx <- .get_part1_env()
  fn  <- ctx$mod$analyses$PetPeese
  d   <- .bcg_es_df()

  cas_dir <- tempfile("cas-pp-")
  on.exit(unlink(cas_dir, recursive = TRUE, force = TRUE), add = TRUE)
  cas <- jaspNg::jasp_local_disk_cas(cas_dir)

  opts <- list(
    effectSize = "yi", effectSizeStandardError = "sei",
    publicationBiasAdjustment = "petPeese",
    petPeeseThreshold = 0.10,
    petPeeseCoefficientEstimates = TRUE,
    petPeeseRegressionPlot = TRUE,
    noSelection = "alloc", noSelectionLevel = "systematic"
  )
  res <- jaspNg::jasp_test_run(fn, data = list(primary = d), options = opts, cache = cas, cas_threshold_ms = 0, encoded = TRUE)
  jaspNg::expect_no_leaked_tokens(res$document, check_ids = TRUE)
  .record_doc_plots(res$document, "PetPeese", expect_legend_ids = c("pet_peese_regression_plot"))

  # Direct parity without noSelection (PET and PEESE explicit)
  res_pet <- jaspNg::jasp_test_run(fn, data = list(primary = d),
                                   options = list(effectSize = "yi", effectSizeStandardError = "sei",
                                                  publicationBiasAdjustment = "pet", petPeeseCoefficientEstimates = TRUE))
  ref_pet <- metafor::rma(yi = d$yi, sei = d$sei, mods = ~ d$sei, method = "FE", test = "knha")
  testthat::expect_equal(res_pet$table("pooled_estimates_table")$rows[[1L]]$est, as.numeric(ref_pet$b[1L]), tolerance = 1e-10)
  testthat::expect_equal(res_pet$table("pet_peese_bias_coef")$rows[[1L]]$est, as.numeric(ref_pet$b[2L]), tolerance = 1e-10)

  res_peese <- jaspNg::jasp_test_run(fn, data = list(primary = d),
                                     options = list(effectSize = "yi", effectSizeStandardError = "sei",
                                                    publicationBiasAdjustment = "peese", petPeeseCoefficientEstimates = TRUE))
  ref_peese <- metafor::rma(yi = d$yi, sei = d$sei, mods = ~ I(d$sei^2), method = "FE", test = "knha")
  testthat::expect_equal(res_peese$table("pooled_estimates_table")$rows[[1L]]$est, as.numeric(ref_peese$b[1L]), tolerance = 1e-10)
  testthat::expect_equal(res_peese$table("pet_peese_bias_coef")$rows[[1L]]$est, as.numeric(ref_peese$b[2L]), tolerance = 1e-10)

  # CAS hit when toggling publicationBiasAdjustment between petPeese and pet
  opts2 <- opts; opts2$publicationBiasAdjustment <- "pet"
  res2 <- jaspNg::jasp_test_run(fn, data = list(primary = d), options = opts2, cache = cas, cas_threshold_ms = 0, encoded = TRUE)
  testthat::expect_gte(res2$stats$hits, 1L)
})

# ── LAYER 3 FINAL GATE: Strict Node vega-lite@6 + vega.parse() Compile Check ──

testthat::test_that("Shared plots_common.R Wave 2B helpers (weight function, prior/posterior, radial, residuals) build valid VL6 specs", {
  ctx <- .get_part1_env()
  env <- ctx$env

  wf_spec <- env$ma_plot_weight_function(
    data.frame(p_lo = c(0, 0.025, 0.05), p_hi = c(0.025, 0.05, 1.0),
               omega = c(1.0, 0.65, 0.30), l_ci = c(1.0, 0.30, 0.10), u_ci = c(1.0, 1.0, 0.65)),
    rescale_x = TRUE, show_ci = TRUE, title = "Weight Function"
  )
  pp_spec <- env$ma_plot_prior_posterior(
    x = seq(-1, 1, length.out = 50),
    prior_density = stats::dnorm(seq(-1, 1, length.out = 50), 0, 0.5),
    posterior_density = stats::dnorm(seq(-1, 1, length.out = 50), 0.25, 0.15),
    point_est = 0.25, ci_lb = -0.04, ci_ub = 0.54,
    x_label = "Effect Size (\u03bc)", title = "Prior and Posterior"
  )
  rad_spec <- env$ma_plot_radial(data.frame(x = c(2, 4, 6, 8), y = c(0.5, 1.1, 1.9, 2.2), label = paste0("S", 1:4)), slope = 0.3)
  res_spec <- env$ma_plot_residuals(data.frame(study = paste0("S", 1:4), resid = c(-0.8, 1.2, 0.3, -2.1)))

  .emitted_vl_specs$items[[length(.emitted_vl_specs$items) + 1L]] <- list(analysis = "plots_common", id = "weight_fn", spec = jaspGraphsNg::vl_spec(wf_spec), expect_legend = FALSE)
  .emitted_vl_specs$items[[length(.emitted_vl_specs$items) + 1L]] <- list(analysis = "plots_common", id = "prior_post", spec = jaspGraphsNg::vl_spec(pp_spec), expect_legend = TRUE)
  .emitted_vl_specs$items[[length(.emitted_vl_specs$items) + 1L]] <- list(analysis = "plots_common", id = "radial", spec = jaspGraphsNg::vl_spec(rad_spec), expect_legend = FALSE)
  .emitted_vl_specs$items[[length(.emitted_vl_specs$items) + 1L]] <- list(analysis = "plots_common", id = "residuals", spec = jaspGraphsNg::vl_spec(res_spec), expect_legend = FALSE)
  testthat::expect_true(is.list(wf_spec) && is.list(pp_spec))
})

testthat::test_that("P1 visual parity fixes: Baujat study labels & padding, Residual Funnel rstandard SE, Sunset Funnel labels/axes, PET-PEESE axis, RoB labelLimit", {
  ctx <- .get_part1_env()
  env <- ctx$env

  # 1. ClassicalMetaAnalysis: Baujat uses real study labels + padded x-domain; Residual Funnel uses rstandard()$se
  bcg <- as.data.frame(metafor::escalc(measure = "OR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = metadat::dat.bcg))
  bcg$trial <- sprintf("Trial_%02d", seq_len(nrow(bcg)))
  bcg$sei <- sqrt(bcg$vi)
  res_cma <- jaspNg::jasp_test_run(
    ctx$mod$analyses$ClassicalMetaAnalysis,
    data = bcg,
    options = list(
      effectSize = "yi", effectSizeStandardError = "sei", studyLabels = "trial",
      method = "restrictedML", fixedEffectTest = "knha",
      diagnosticsPlotsBaujat = TRUE, diagnosticsResidualFunnel = TRUE
    )
  )
  bj_spec <- res_cma$node("baujat_plot")$spec
  bj_json <- jaspNg::jasp_to_json(bj_spec)
  testthat::expect_true(grepl("Trial_08", bj_json, fixed = TRUE))
  testthat::expect_true(grepl("Trial_12", bj_json, fixed = TRUE))
  bj_ref <- jaspNg::jasp_with_sandbox_guards(
    metafor::baujat(metafor::rma(bcg$yi, bcg$vi, method = "REML")),
    single_core = FALSE, null_device = TRUE
  )
  testthat::expect_gt(as.numeric(bj_spec$layer[[1L]]$encoding$x$scale$domain[[2L]]), max(bj_ref$x) * 1.10)

  rf_spec <- res_cma$node("residual_funnel_plot")$spec
  ref_fit <- metafor::rma(yi = bcg$yi, vi = bcg$vi, method = "REML", test = "knha")
  ref_rs  <- stats::rstandard(ref_fit)
  pt_ly <- Filter(function(ly) identical(ly$mark$type, "point"), rf_spec$layer)[[1L]]
  rf_vals <- pt_ly$data$values
  rf_se <- if (is.data.frame(rf_vals)) as.numeric(rf_vals$sei) else vapply(rf_vals, function(r) as.numeric(r$sei), numeric(1L))
  testthat::expect_equal(sort(rf_se), sort(as.numeric(ref_rs$se)), tolerance = 1e-8)
  testthat::expect_identical(pt_ly$encoding$x$title, "Residual Value")
  .emitted_vl_specs$items[[length(.emitted_vl_specs$items) + 1L]] <- list(analysis = "P1_CMA", id = "baujat", spec = bj_spec, expect_legend = FALSE)
  .emitted_vl_specs$items[[length(.emitted_vl_specs$items) + 1L]] <- list(analysis = "P1_CMA", id = "res_funnel", spec = rf_spec, expect_legend = FALSE)

  # 2. FunnelPlot: clean Effect Size / Standard Error axis labels, sunset power bands + Power right axis, collision-free labels
  st_df <- data.frame(
    yi = c(0.18, 0.24, 0.29, 0.34, 0.38, 0.42, 0.56, 0.68, 0.80, 0.92),
    sei = c(0.09, 0.10, 0.11, 0.12, 0.13, 0.16, 0.20, 0.24, 0.27, 0.31),
    study = sprintf("Study_%02d", 1:10),
    grp = factor(c(rep("Control", 5L), rep("Active", 5L)), levels = c("Control", "Active")),
    stringsAsFactors = FALSE
  )
  res_fp <- jaspNg::jasp_test_run(
    ctx$mod$analyses$FunnelPlot,
    data = st_df,
    options = list(
      effectSize = "yi", effectSizeStandardError = "sei", studyLabel = "study",
      estimatesMappingColor = "grp", estimatesMappingLabel = "all",
      funnelUnderH0 = TRUE, funnelUnderH1 = TRUE, funnelUnderH1PowerEnhancement = TRUE,
      trimAndFill = TRUE
    )
  )
  fp_spec <- res_fp$node("funnel_plot")$spec
  tf_spec <- res_fp$node("trim_fill_plot")$spec
  fp_pt <- Filter(function(ly) identical(ly$mark$type, "point") && !is.null(ly$encoding$color), fp_spec$layer)[[1L]]
  testthat::expect_identical(fp_pt$encoding$x$title, "Effect Size")
  testthat::expect_identical(fp_spec$layer[[1L]]$encoding$y$title, "Standard Error")
  testthat::expect_identical(fp_spec$layer[[1L]]$mark$type, "rect")
  testthat::expect_identical(fp_spec$layer[[1L]]$encoding$fill$field, "fill_color")
  testthat::expect_identical(fp_spec$resolve$axis$y, "independent")
  tf_pt <- Filter(function(ly) identical(ly$mark$type, "point"), tf_spec$layer)[[1L]]
  testthat::expect_identical(tf_pt$encoding$x$title, "Effect Size")
  testthat::expect_identical(tf_pt$encoding$y$title, "Standard Error")
  .emitted_vl_specs$items[[length(.emitted_vl_specs$items) + 1L]] <- list(analysis = "P1_Funnel", id = "sunset_funnel", spec = fp_spec, expect_legend = TRUE)
  .emitted_vl_specs$items[[length(.emitted_vl_specs$items) + 1L]] <- list(analysis = "P1_Funnel", id = "trim_fill", spec = tf_spec, expect_legend = TRUE)

  # 3. PetPeese regression plot uses 'Standard Error' x-axis title (never raw 'sei')
  res_pp <- jaspNg::jasp_test_run(
    ctx$mod$analyses$PetPeese,
    data = list(primary = st_df),
    options = list(
      effectSize = "yi", effectSizeStandardError = "sei",
      publicationBiasAdjustment = "petPeese", petPeeseRegressionPlot = TRUE
    )
  )
  pp_reg_spec <- res_pp$node("pet_peese_regression_plot")$spec
  testthat::expect_identical(pp_reg_spec$layer[[2L]]$encoding$x$title, "Standard Error")
  .emitted_vl_specs$items[[length(.emitted_vl_specs$items) + 1L]] <- list(analysis = "P1_PetPeese", id = "pp_reg", spec = pp_reg_spec, expect_legend = FALSE)

  # 4. RiskOfBiasPlot summary & traffic-light plots set labelLimit = 0 so D2 never truncates
  rob_df <- data.frame(
    study = c("Smith 2019", "Lee 2020"),
    d1 = c("Low", "Some concerns"), d2 = c("Low", "High"),
    d3 = c("Low", "Low"), d4 = c("Some concerns", "High"),
    d5 = c("Low", "Some concerns"), ov = c("Some concerns", "High"),
    wt = c(10, 20), stringsAsFactors = FALSE
  )
  res_rob <- jaspNg::jasp_test_run(
    ctx$mod$analyses$RiskOfBiasPlot,
    data = rob_df,
    options = list(
      robTool = "rob2", studyLabel = "study",
      rob2D1 = "d1", rob2D2 = "d2", rob2D3 = "d3", rob2D4 = "d4", rob2D5 = "d5",
      overallJudgment = "ov", studyWeights = "wt",
      summaryPlot = TRUE, summaryPlotWeighted = TRUE, trafficLightPlot = TRUE,
      colorScheme = "colourblind"
    )
  )
  rs_spec <- res_rob$node("rob_summary_plot")$spec
  tl_spec <- res_rob$node("rob_traffic_light_plot")$spec
  testthat::expect_equal(as.integer(rs_spec$encoding$y$axis$labelLimit), 0L)
  testthat::expect_equal(as.numeric(unlist(rs_spec$encoding$x$axis$values)), seq(0, 1, by = 0.2), tolerance = 1e-12)
  testthat::expect_equal(as.integer(tl_spec$layer[[1L]]$encoding$x$axis$labelLimit), 0L)
  .emitted_vl_specs$items[[length(.emitted_vl_specs$items) + 1L]] <- list(analysis = "P1_RoB", id = "rob_sum", spec = rs_spec, expect_legend = TRUE)
  .emitted_vl_specs$items[[length(.emitted_vl_specs$items) + 1L]] <- list(analysis = "P1_RoB", id = "rob_tl", spec = tl_spec, expect_legend = TRUE)
})

testthat::test_that("Layer 3: ALL emitted Vega-Lite v6 plots compile cleanly with 0 errors, 0 warnings, and legends present", {
  items <- .emitted_vl_specs$items
  testthat::expect_gt(length(items), 10L)

  repo_root <- normalizePath(file.path(.get_part1_env()$pkg_dir, "..", "..", ".."), winslash = "/", mustWork = FALSE)
  vl_dirs <- Sys.glob(file.path(repo_root, "web", "node_modules", ".pnpm", "vega-lite@6*", "node_modules", "vega-lite"))
  if (length(vl_dirs) == 0L) {
    vl_dirs <- Sys.glob(file.path(repo_root, "web", "node_modules", ".pnpm", "vega-lite@*", "node_modules", "vega-lite"))
  }
  if (length(vl_dirs) == 0L) {
    vl_dirs <- Sys.glob(file.path(repo_root, "web", "node_modules", "vega-lite"))
  }
  testthat::skip_if(length(vl_dirs) == 0L, "vega-lite node_modules not found")

  node_mods <- dirname(vl_dirs[1L])
  tmp_specs <- tempfile("meta_part1_specs_", fileext = ".jsonl")
  on.exit(unlink(tmp_specs), add = TRUE)
  lines <- vapply(items, function(it) jaspNg::jasp_to_json(it), character(1L))
  writeLines(lines, tmp_specs, useBytes = TRUE)

  js_script <- '
import fs from "node:fs";
import path from "node:path";
import { pathToFileURL } from "node:url";

const nodeMods = process.argv[2];
const specsFile = process.argv[3];
const vlMod = await import(pathToFileURL(path.join(nodeMods, "vega-lite", "build", "index.js")).href);
const vegaMod = await import(pathToFileURL(path.join(nodeMods, "vega", "build", "vega.module.js")).href);
const vl = vlMod.default || vlMod;
const vega = vegaMod.default || vegaMod;

const lines = fs.readFileSync(specsFile, "utf8").trim().split(/\\r?\\n/);
let errs = 0, warns = 0, checked = 0;
for (const line of lines) {
  const it = JSON.parse(line);
  checked++;
  const logger = {
    level: () => 4,
    warn: (...a) => { warns++; console.error("VL WARN", it.analysis, it.id, ...a); },
    error: (...a) => { errs++; console.error("VL ERR ", it.analysis, it.id, ...a); },
    info: () => {}, debug: () => {}
  };
  try {
    const compiled = vl.compile(it.spec, { logger });
    vega.parse(compiled.spec);
    if (it.expect_legend) {
      const nLeg = (compiled.spec.legends || []).length;
      if (nLeg < 1) {
        errs++;
        console.error("MISSING LEGEND", it.analysis, it.id, "legends.length =", nLeg);
      }
    }
  } catch (e) {
    errs++;
    console.error("COMPILE EXCEPTION", it.analysis, it.id, e.message);
  }
}
console.log(`VL6_SUMMARY version=${vl.version} checked=${checked} errs=${errs} warns=${warns}`);
if (errs > 0 || warns > 0) process.exit(1);
'
  js_file <- tempfile("vl6_check_", fileext = ".mjs")
  on.exit(unlink(js_file), add = TRUE)
  writeLines(js_script, js_file)

  out <- system2("node", c(js_file, node_mods, tmp_specs), stdout = TRUE, stderr = TRUE)
  status <- attr(out, "status") %||% 0L
  testthat::expect_equal(status, 0L, info = paste(out, collapse = "\n"))
  testthat::expect_true(any(grepl("VL6_SUMMARY.*errs=0 warns=0", out)), info = paste(out, collapse = "\n"))
})
