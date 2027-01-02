# Comprehensive Layers 0-3 Test Suite for jaspMetaAnalysisNg — Part 3
# (6 Bayesian / RoBMA 5.0.0 Analyses: BayesianMetaAnalysis, BayesianMetaAnalysisDeprecated,
#  BayesianBinomialMetaAnalysis, PenalizedMetaAnalysis, BayesianPredictionPerformance,
#  RobustBayesianMetaAnalysis)
#
# Isolated loader: sources ONLY `R/common.R`, `R/plots_common.R`, and `R/part3_*.R`
# (never touches `R/part2_*.R`).

.get_part3_env <- local({
  cached <- NULL
  function() {
    if (!is.null(cached)) return(cached)
    pkg_dir <- normalizePath(file.path(testthat::test_path(), "..", ".."), winslash = "/", mustWork = TRUE)
    env <- new.env(parent = globalenv())
    env$`%jasp%` <- jaspNg::`%jasp%`
    sys.source(file.path(pkg_dir, "R", "common.R"), envir = env)
    sys.source(file.path(pkg_dir, "R", "plots_common.R"), envir = env)
    for (f in sort(list.files(file.path(pkg_dir, "R"), pattern = "^part3_.*\\.R$", full.names = TRUE))) {
      sys.source(f, envir = env)
    }

    mod <- jaspNg::jasp_module(
      name    = "jaspMetaAnalysisNg",
      version = "0.1.0",
      analyses = list(
        BayesianMetaAnalysis           = env$meta_analysis_bayesian_meta_analysis,
        BayesianMetaAnalysisDeprecated = env$meta_analysis_bayesian_meta_analysis_deprecated,
        BayesianBinomialMetaAnalysis   = env$meta_analysis_bayesian_binomial_meta_analysis,
        PenalizedMetaAnalysis          = env$meta_analysis_penalized_meta_analysis,
        BayesianPredictionPerformance  = env$meta_analysis_bayesian_prediction_performance,
        RobustBayesianMetaAnalysis     = env$meta_analysis_robust_bayesian_meta_analysis
      )
    )

    # Temp UI mirror with Part 3 manifest & Description.qml so `jasp_check` validates real `inst/qml/`
    tmp_ui <- file.path(tempdir(), "jasp-meta-part3-ui", "jaspMetaAnalysisNg")
    unlink(tmp_ui, recursive = TRUE, force = TRUE)
    dir.create(tmp_ui, recursive = TRUE, showWarnings = FALSE)
    for (item in list.files(file.path(pkg_dir, "inst"), full.names = TRUE)) {
      bn <- basename(item)
      if (!(bn %in% c("jasp-module.json", "Description.qml"))) {
        file.symlink(item, file.path(tmp_ui, bn))
      }
    }
    writeLines(jaspNg::jasp_to_json(list(
      protocol_version = 2L,
      runtime          = "r-ng",
      runner           = "r-ng",
      name             = "jaspMetaAnalysisNg",
      package          = "jaspMetaAnalysisNg",
      version          = "0.1.0",
      minJaspVersion   = "1.0.0",
      analyses         = names(mod$analyses)
    )), file.path(tmp_ui, "jasp-module.json"))
    desc_lines <- c(
      "import QtQuick",
      "import JASP.Module",
      "Description {",
      '  name: "jaspMetaAnalysisNg"',
      '  title: qsTr("Meta-Analysis")',
      vapply(names(mod$analyses), function(a) {
        sprintf('  Analysis { title: qsTr("%s"); qml: "%s.qml"; func: "%s" }', a, a, a)
      }, character(1L)),
      "}"
    )
    writeLines(desc_lines, file.path(tmp_ui, "Description.qml"))
    mod$.ui_dir_spec <- tmp_ui

    cached <<- list(mod = mod, env = env, pkg_dir = pkg_dir)
    cached
  }
})

# Collect emitted Vega-Lite v6 plot specs for strict Node VL6 + Vega compilation
.p3_vl_specs <- new.env(parent = emptyenv())
.p3_vl_specs$items <- list()

.p3_record_plots <- function(doc, analysis_name, expect_legend_ids = character(0)) {
  walk_nodes <- function(nodes, prefix = "") {
    for (n in unclass(nodes)) {
      full_id <- if (nzchar(prefix)) paste0(prefix, "/", n$id) else n$id
      if (identical(n$type, "plot") && is.list(n$spec)) {
        .p3_vl_specs$items[[length(.p3_vl_specs$items) + 1L]] <- list(
          analysis      = analysis_name,
          id            = full_id,
          title         = n$title,
          spec          = n$spec,
          expect_legend = (full_id %in% expect_legend_ids) || (n$id %in% expect_legend_ids)
        )
      } else if (identical(n$type, "section") && is.list(n$children)) {
        walk_nodes(n$children, prefix = full_id)
      }
    }
  }
  walk_nodes(doc$nodes)
}

.p3_find_table <- function(doc, id_suffix) {
  found <- NULL
  walk_nodes <- function(nodes) {
    for (n in unclass(nodes)) {
      if (identical(n$type, "table") && (identical(n$id, id_suffix) || endsWith(n$id, paste0("/", id_suffix)))) {
        found <<- n
        return()
      } else if (identical(n$type, "section") && is.list(n$children)) {
        walk_nodes(n$children)
        if (!is.null(found)) return()
      }
    }
  }
  walk_nodes(doc$nodes)
  found
}

# Synthetic meta-analysis datasets
.p3_cont_df <- function() {
  data.frame(
    study = paste0("Study_", sprintf("%02d", 1:8)),
    yi    = c(0.25, 0.45, 0.10, 0.60, 0.30, 0.50, 0.20, 0.55),
    sei   = c(0.12, 0.15, 0.10, 0.18, 0.14, 0.16, 0.11, 0.17),
    x     = c(-1.0, 0.0, 1.0, -0.5, 0.5, 1.2, -0.2, 0.8),
    grp   = factor(c("Ctrl", "Ctrl", "Ctrl", "Ctrl", "Trt", "Trt", "Trt", "Trt"), levels = c("Ctrl", "Trt")),
    clust = factor(c("C1", "C1", "C2", "C2", "C3", "C3", "C4", "C4"), levels = c("C1", "C2", "C3", "C4")),
    stringsAsFactors = FALSE
  )
}

.p3_bin_df <- function() {
  data.frame(
    study = paste0("Trial_", sprintf("%02d", 1:6)),
    ai    = c(4, 6, 3, 20, 12, 18),
    n1i   = c(50, 60, 40, 100, 80, 90),
    ci    = c(10, 14, 8, 30, 18, 25),
    n2i   = c(50, 60, 40, 100, 80, 90),
    x     = c(-0.8, -0.3, 0.1, 0.4, 0.7, 1.0),
    stringsAsFactors = FALSE
  )
}

.p3_pred_df <- function() {
  data.frame(
    study = paste0("Val_", sprintf("%02d", 1:6)),
    cstat = c(0.72, 0.78, 0.69, 0.81, 0.75, 0.74),
    se    = c(0.03, 0.04, 0.05, 0.03, 0.04, 0.035),
    N     = c(400, 320, 210, 500, 380, 410),
    O     = c(60, 55, 35, 90, 62, 70),
    E     = c(58, 50, 40, 82, 60, 68),
    stringsAsFactors = FALSE
  )
}

# ── LAYER 0: Static Manifest, QML Options, Recursive Components & Hygiene ────

testthat::test_that("Layer 0: jasp_check + recursive qml_components + hygiene pass with 0 warnings", {
  ctx <- .get_part3_env()
  mod <- ctx$mod
  pkg_dir <- ctx$pkg_dir

  warns <- jaspNg::jasp_check(mod, check_qml_options = TRUE)
  testthat::expect_identical(warns, character(0))

  # Recursive qml_components check across all 6 analyses
  qml_dir  <- file.path(pkg_dir, "inst", "qml")
  comp_dir <- file.path(qml_dir, "qml_components")
  row_internal <- c(
    "type", "mu", "x0", "sigma", "k", "theta", "nu", "alpha", "beta", "a", "b",
    "truncationLower", "truncationUpper", "priorWeight", "contrast", "pValues", "omega",
    "title", "width", "alignment"
  )
  radio_vals <- c(
    "observed", "estimated", "both", "ascending", "descending", "rowOrder",
    "cauchy", "normal", "t", "inverseGamma", "halfT",
    "integration", "bridgeSampling",
    "uniformPrior", "tPrior"
  )
  comp_warns <- character(0)
  for (aname in names(mod$analyses)) {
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
      nms <- setdiff(unique(sub("^.*name\\s*:\\s*\"([^\"]+)\".*$", "\\1", hits, perl = TRUE)), c(row_internal, radio_vals))
      unk <- sort(setdiff(nms, acc))
      if (length(unk) > 0L) {
        comp_warns <- c(comp_warns, sprintf("%s -> %s.qml: %s", aname, cn, paste(unk, collapse = ", ")))
      }
    }
  }
  testthat::expect_identical(comp_warns, character(0))

  # Zero forbidden legacy package calls or JMP references in R/part3_*.R
  forbidden <- c("jaspBase", "jaspGraphs", "jaspSem", "ggplot2", "svglite", "gridExtra",
                 "semPlot", "ggraph", "ggtext", "ggmcmc", "patchwork", "jaspResults", "jaspbayes-rs")
  p3_files <- list.files(file.path(pkg_dir, "R"), pattern = "^part3_.*\\.R$", full.names = TRUE)
  testthat::expect_equal(length(p3_files), 7L)
  for (rf in p3_files) {
    rtxt <- paste(readLines(rf, warn = FALSE), collapse = "\n")
    for (fb in forbidden) {
      testthat::expect_false(
        grepl(paste0("\\b", fb, "\\s*::|library\\s*\\(\\s*\"?", fb), rtxt),
        info = paste(basename(rf), "calls forbidden:", fb)
      )
    }
    testthat::expect_false(grepl("\\bJMP\\b", rtxt), info = paste(basename(rf), "references JMP"))
  }
})

# ── LAYER 1: Real-Engine Statistical Parity (All 6 Analyses) ───────────────

testthat::test_that("Layer 1.1: BayesianMetaAnalysis (RoBMA 5.0.0 BMA) parity + plots + meta-regression", {
  ctx <- .get_part3_env()
  df <- .p3_cont_df()

  res <- jaspNg::jasp_test_run(
    ctx$env$meta_analysis_bayesian_meta_analysis,
    data = df,
    options = list(
      effectSize = "yi",
      effectSizeStandardError = "sei",
      effectSizeMeasure = "SMD",
      showModelSpecification = TRUE,
      conditionalEstimates = TRUE,
      heterogeneityI2 = TRUE,
      heterogeneityH2 = TRUE,
      priorAndPosteriorPlotEffectSize = TRUE,
      priorAndPosteriorPlotHeterogeneity = TRUE,
      forestPlotStudyInformation = TRUE,
      forestPlotModelInformation = TRUE,
      mcmcDiagnosticsOverviewTable = TRUE,
      mcmcDiagnosticsPlotEffectSize = TRUE,
      mcmcDiagnosticsPlotHeterogeneity = TRUE,
      mcmcDiagnosticsPlotTypeTrace = TRUE,
      mcmcDiagnosticsPlotTypeAutocorrelation = TRUE,
      mcmcDiagnosticsPlotTypePosteriorSamplesDensity = TRUE,
      showRoBMARCode = TRUE,
      advancedMcmcChains = 2L,
      advancedMcmcAdaptation = 50L,
      advancedMcmcBurnin = 50L,
      advancedMcmcSamples = 100L,
      setSeed = TRUE,
      seed = 42L
    )
  )
  doc <- res$document
  jaspNg::expect_valid_document(doc)
  .p3_record_plots(
    doc, "BayesianMetaAnalysis",
    expect_legend_ids = c(
      "prior_posterior_plots/p_pp_effect_full",
      "prior_posterior_plots/p_pp_tau_full",
      "diagnostics/p_diag_trace_mu_full",
      "diagnostics/p_diag_acf_mu_full",
      "diagnostics/p_diag_dens_mu_full",
      "diagnostics/p_diag_trace_tau_full"
    )
  )

  # Direct oracle parity against RoBMA::BMA with identical seed & MCMC settings
  RoBMA::RoBMA.options(max_cores = 1L, native_threads = 1L, silent = TRUE)
  ref_fit <- suppressWarnings(RoBMA::BMA(
    yi = yi, sei = sei, data = df, measure = "SMD",
    chains = 2L, adapt = 50L, burnin = 50L, sample = 100L,
    autofit = FALSE, parallel = FALSE, silent = TRUE, seed = 42L
  ))
  sum_fn <- utils::getS3method("summary", "brma", envir = asNamespace("RoBMA"))
  ref_inc <- sum_fn(ref_fit)$inclusion_components
  ref_pe  <- summary(RoBMA::pooled_effect(ref_fit))

  tbl_tests <- .p3_find_table(doc, "meta_analytic_tests")
  tbl_est   <- .p3_find_table(doc, "pooled_estimates")
  testthat::expect_false(is.null(tbl_tests))
  testthat::expect_false(is.null(tbl_est))
  testthat::expect_equal(tbl_tests$rows[[1L]]$post_prob, as.numeric(ref_inc["Effect", "post_prob"]), tolerance = 1e-6)
  testthat::expect_equal(tbl_tests$rows[[2L]]$post_prob, as.numeric(ref_inc["Heterogeneity", "post_prob"]), tolerance = 1e-6)
  testthat::expect_equal(tbl_est$rows[[1L]]$mean, as.numeric(ref_pe[1L, "Mean"]), tolerance = 1e-6)

  # Meta-regression + EMM + Bubble Plot + Moderation Plot
  res_reg <- jaspNg::jasp_test_run(
    ctx$env$meta_analysis_bayesian_meta_analysis,
    data = df,
    options = list(
      effectSize = "yi",
      effectSizeStandardError = "sei",
      effectSizeMeasure = "SMD",
      predictors = list(types = list("scale", "nominal"), value = list("x", "grp")),
      effectSizeModelTerms = list(list(components = list("x")), list(components = list("grp"))),
      metaregressionStandardizedCoefficientEstimates = TRUE,
      conditionalEstimates = TRUE,
      estimatedMarginalMeansEffectSize = TRUE,
      estimatedMarginalMeansEffectSizeSelectedVariables = list(list(variable = list("grp"))),
      estimatedMarginalMeansEffectSizeAddAdjustedEstimate = TRUE,
      estimatedMarginalMeansEffectSizeTestAgainst0 = TRUE,
      priorAndPosteriorPlotModeration = TRUE,
      priorAndPosteriorPlotModerationEstimatedMarginalMeans = TRUE,
      bubblePlotSelectedVariable = "x",
      advancedMcmcChains = 2L,
      advancedMcmcAdaptation = 50L,
      advancedMcmcBurnin = 50L,
      advancedMcmcSamples = 100L,
      setSeed = TRUE,
      seed = 42L
    )
  )
  jaspNg::expect_valid_document(res_reg$document)
  .p3_record_plots(res_reg$document, "BayesianMetaAnalysis_MetaReg")
  testthat::expect_false(is.null(.p3_find_table(res_reg$document, "metaregression_term_tests")))
  testthat::expect_false(is.null(.p3_find_table(res_reg$document, "metareg_coefs")))

  # Custom priors + multilevel + subgroup stratification
  res_sub <- jaspNg::jasp_test_run(
    ctx$env$meta_analysis_bayesian_meta_analysis,
    data = df,
    options = list(
      effectSize = "yi",
      effectSizeStandardError = "sei",
      effectSizeMeasure = "SMD",
      studyLevelMultilevel = "clust",
      subgroup = "grp",
      includeFullDatasetInSubgroupAnalysis = TRUE,
      priorDistributionsEffectSizeAndHeterogeneity = "custom",
      showModelSpecification = TRUE,
      advancedMcmcChains = 2L, advancedMcmcAdaptation = 50L,
      advancedMcmcBurnin = 50L, advancedMcmcSamples = 100L,
      setSeed = TRUE, seed = 42L
    )
  )
  jaspNg::expect_valid_document(res_sub$document)
  tbl_sub <- .p3_find_table(res_sub$document, "meta_analytic_tests")
  testthat::expect_false(is.null(tbl_sub))
  testthat::expect_gte(length(tbl_sub$rows), 4L)
})

testthat::test_that("Layer 1.2: BayesianBinomialMetaAnalysis (RoBMA 5.0.0 BMA.glmm) parity + plots", {
  ctx <- .get_part3_env()
  df <- .p3_bin_df()

  res <- jaspNg::jasp_test_run(
    ctx$env$meta_analysis_bayesian_binomial_meta_analysis,
    data = df,
    options = list(
      successesGroup1 = "ai",
      successesGroup2 = "ci",
      sampleSizeGroup1 = "n1i",
      sampleSizeGroup2 = "n2i",
      showModelSpecification = TRUE,
      conditionalEstimates = TRUE,
      transformEffectSize = "exponential",
      priorAndPosteriorPlotEffectSize = TRUE,
      forestPlotStudyInformation = TRUE,
      forestPlotModelInformation = TRUE,
      mcmcDiagnosticsOverviewTable = TRUE,
      showRoBMARCode = TRUE,
      advancedMcmcChains = 2L,
      advancedMcmcAdaptation = 50L,
      advancedMcmcBurnin = 50L,
      advancedMcmcSamples = 100L,
      setSeed = TRUE,
      seed = 42L
    )
  )
  doc <- res$document
  jaspNg::expect_valid_document(doc)
  .p3_record_plots(doc, "BayesianBinomialMetaAnalysis")

  RoBMA::RoBMA.options(max_cores = 1L, native_threads = 1L, silent = TRUE)
  ref_fit <- suppressWarnings(RoBMA::BMA.glmm(
    ai = ai, n1i = n1i, ci = ci, n2i = n2i, data = df, measure = "OR",
    chains = 2L, adapt = 50L, burnin = 50L, sample = 100L,
    autofit = FALSE, parallel = FALSE, silent = TRUE, seed = 42L
  ))
  sum_fn <- utils::getS3method("summary", "brma", envir = asNamespace("RoBMA"))
  ref_inc <- sum_fn(ref_fit)$inclusion_components

  tbl_tests <- .p3_find_table(doc, "meta_analytic_tests")
  testthat::expect_false(is.null(tbl_tests))
  testthat::expect_equal(tbl_tests$rows[[1L]]$post_prob, as.numeric(ref_inc["Effect", "post_prob"]), tolerance = 1e-6)
  testthat::expect_equal(tbl_tests$rows[[2L]]$post_prob, as.numeric(ref_inc["Heterogeneity", "post_prob"]), tolerance = 1e-6)
})

testthat::test_that("Layer 1.3: RobustBayesianMetaAnalysis (RoBMA 5.0.0 PSMA + PP) parity + plots", {
  ctx <- .get_part3_env()
  df <- .p3_cont_df()

  res <- jaspNg::jasp_test_run(
    ctx$env$meta_analysis_robust_bayesian_meta_analysis,
    data = df,
    options = list(
      effectSize = "yi",
      effectSizeStandardError = "sei",
      effectSizeMeasure = "SMD",
      publicationBiasAdjustment = "PSMA",
      modelExpectedDirectionOfTheEffect = "detect",
      showModelSpecification = TRUE,
      conditionalEstimates = TRUE,
      publicationBiasAdjustmentWeightfunctionEstimates = TRUE,
      publicationBiasAdjustmentPetPeeseEstimates = TRUE,
      priorAndPosteriorPlotEffectSize = TRUE,
      priorAndPosteriorPlotWeightFunction = TRUE,
      priorAndPosteriorPlotPetPeese = TRUE,
      mcmcDiagnosticsOverviewTable = TRUE,
      mcmcDiagnosticsPlotEffectSize = TRUE,
      mcmcDiagnosticsPlotWeights = TRUE,
      mcmcDiagnosticsPlotPet = TRUE,
      mcmcDiagnosticsPlotTypeTrace = TRUE,
      showRoBMARCode = TRUE,
      advancedMcmcChains = 2L,
      advancedMcmcAdaptation = 50L,
      advancedMcmcBurnin = 50L,
      advancedMcmcSamples = 100L,
      setSeed = TRUE,
      seed = 42L
    )
  )
  doc <- res$document
  jaspNg::expect_valid_document(doc)
  .p3_record_plots(
    doc, "RobustBayesianMetaAnalysis",
    expect_legend_ids = c(
      "prior_posterior_plots/p_pp_effect_full",
      "prior_posterior_plots/p_pp_petpeese_full"
    )
  )

  RoBMA::RoBMA.options(max_cores = 1L, native_threads = 1L, silent = TRUE)
  ref_fit <- suppressWarnings(RoBMA::RoBMA(
    yi = yi, sei = sei, data = df, measure = "SMD",
    model_type = "PSMA", effect_direction = "detect",
    chains = 2L, adapt = 50L, burnin = 50L, sample = 100L,
    autofit = FALSE, parallel = FALSE, silent = TRUE, seed = 42L
  ))
  sum_fn <- utils::getS3method("summary", "brma", envir = asNamespace("RoBMA"))
  ref_inc <- sum_fn(ref_fit)$inclusion_components

  tbl_tests <- .p3_find_table(doc, "meta_analytic_tests")
  testthat::expect_false(is.null(tbl_tests))
  testthat::expect_equal(length(tbl_tests$rows), 3L)
  testthat::expect_equal(tbl_tests$rows[[1L]]$post_prob, as.numeric(ref_inc["Effect", "post_prob"]), tolerance = 1e-6)
  testthat::expect_equal(tbl_tests$rows[[3L]]$post_prob, as.numeric(ref_inc["Publication Bias", "post_prob"]), tolerance = 1e-6)
  testthat::expect_false(is.null(.p3_find_table(doc, "weight_function")))
  testthat::expect_false(is.null(.p3_find_table(doc, "pet_peese")))

  # P1 Wave 8: RoBMA PET-PEESE plot uses tickCount = 6 and flush-aligned title
  pp_pp_node <- Filter(function(it) identical(it$id, "prior_posterior_plots/p_pp_petpeese_full"), .p3_vl_specs$items)[[1L]]
  testthat::expect_equal(as.integer(pp_pp_node$spec$layer[[2L]]$encoding$x$axis$tickCount), 6L)
  testthat::expect_identical(pp_pp_node$spec$title$anchor, "start")
  testthat::expect_identical(pp_pp_node$spec$title$frame, "group")

  # Custom publication bias priors
  res_cust <- jaspNg::jasp_test_run(
    ctx$env$meta_analysis_robust_bayesian_meta_analysis,
    data = df,
    options = list(
      effectSize = "yi", effectSizeStandardError = "sei", effectSizeMeasure = "SMD",
      publicationBiasAdjustment = "custom",
      priorsBiasSelectionModels = list(list(type = "oneSided", pValues = "(.05)", alpha = "(1,1)", priorWeight = "1/2")),
      priorsBiasSelectionModelsNull = list(list(type = "none", priorWeight = "1")),
      priorsBiasPet = list(list(type = "cauchy", x0 = "0", theta = "1", truncationLower = "0", truncationUpper = "Inf", priorWeight = "1/2")),
      priorsBiasPeese = list(),
      showModelSpecification = TRUE,
      advancedMcmcChains = 2L, advancedMcmcAdaptation = 50L,
      advancedMcmcBurnin = 50L, advancedMcmcSamples = 100L,
      setSeed = TRUE, seed = 42L
    )
  )
  jaspNg::expect_valid_document(res_cust$document)
  testthat::expect_false(is.null(.p3_find_table(res_cust$document, "meta_analytic_tests")))
})

testthat::test_that("Layer 1.4: BayesianMetaAnalysisDeprecated (metaBMA) parity + plots + sequential", {
  ctx <- .get_part3_env()
  df <- .p3_cont_df()[1:5, , drop = FALSE]

  res <- jaspNg::jasp_test_run(
    ctx$env$meta_analysis_bayesian_meta_analysis_deprecated,
    data = df,
    options = list(
      effectSize = "yi",
      effectSizeSe = "sei",
      studyLabel = "study",
      model = "averaging",
      modelProbability = TRUE,
      effectSizePerStudy = TRUE,
      priorPlot = TRUE,
      priorPosterior = TRUE,
      priorPosteriorFixedAndRandom = TRUE,
      forestPlot = TRUE,
      forestPlotEffect = "both",
      cumulativeForestPlot = TRUE,
      cumulativeForestPlotPrior = TRUE,
      bfSequentialPlot = TRUE,
      modelProbabilitySequentialPlot = TRUE,
      samples = 200L,
      chains = 2L,
      setSeed = TRUE,
      seed = 42L
    )
  )
  doc <- res$document
  jaspNg::expect_valid_document(doc)
  .p3_record_plots(
    doc, "BayesianMetaAnalysisDeprecated",
    expect_legend_ids = c(
      "prior_posterior_plots/pp_effect_size",
      "prior_posterior_plots/pp_heterogeneity",
      "forest_plot",
      "sequential_analysis/seq_pm"
    )
  )

  # Oracle parity against metaBMA::meta_bma
  set.seed(42L)
  ref_mb <- suppressWarnings(metaBMA::meta_bma(
    y = df$yi, SE = df$sei,
    d = metaBMA::prior("t", c(0, 0.707, 1)),
    tau = metaBMA::prior("invgamma", c(1, 0.15), 0),
    iter = 200L, chains = 2L, cores = 1L, refresh = 0L
  ))
  tbl_main <- .p3_find_table(doc, "posterior_estimates")
  testthat::expect_false(is.null(tbl_main))
  testthat::expect_equal(tbl_main$rows[[1L]]$mean, as.numeric(ref_mb$estimates["fixed", "mean"]), tolerance = 0.05)
  testthat::expect_equal(tbl_main$rows[[4L]]$mean, as.numeric(ref_mb$estimates["averaged", "mean"]), tolerance = 0.05)
  testthat::expect_false(is.null(.p3_find_table(doc, "model_probabilities")))
  testthat::expect_false(is.null(.p3_find_table(doc, "effect_size_per_study")))

  # CI pair input + fixed model
  df_ci <- df
  df_ci$lb <- df_ci$yi - 1.96 * df_ci$sei
  df_ci$ub <- df_ci$yi + 1.96 * df_ci$sei
  res_fx <- jaspNg::jasp_test_run(
    ctx$env$meta_analysis_bayesian_meta_analysis_deprecated,
    data = df_ci,
    options = list(
      effectSize = "yi",
      effectSizeCi = list(list("lb", "ub")),
      model = "fixed",
      forestPlot = FALSE,
      samples = 200L, chains = 2L, setSeed = TRUE, seed = 42L
    )
  )
  jaspNg::expect_valid_document(res_fx$document)
  testthat::expect_equal(length(.p3_find_table(res_fx$document, "posterior_estimates")$rows), 1L)
})

testthat::test_that("Layer 1.5: PenalizedMetaAnalysis (pema + rstan) parity + all 5 diagnostic plot types", {
  ctx <- .get_part3_env()
  df <- .p3_cont_df()

  res <- jaspNg::jasp_test_run(
    ctx$env$meta_analysis_penalized_meta_analysis,
    data = df,
    options = list(
      effectSize = "yi",
      effectSizeSe = "sei",
      method = "horseshoe",
      covariates = list("x"),
      factors = list("grp"),
      modelTerms = list(list(components = list("x")), list(components = list("grp"))),
      inferenceEstimatesTable = TRUE,
      inferenceHeterogeneityTable = TRUE,
      inferenceHeterogeneityI2 = TRUE,
      posteriorPlotsSelectedTerms = list(list(variable = list("Intercept")), list(variable = list("x"))),
      scatterVariableX = "x",
      diagnosticsType = "trace",
      mcmcBurnin = 100L,
      mcmcSamples = 100L,
      mcmcChains = 2L,
      setSeed = TRUE,
      seed = 42L
    )
  )
  doc <- res$document
  jaspNg::expect_valid_document(doc)
  .p3_record_plots(doc, "PenalizedMetaAnalysis")

  tbl_coef <- .p3_find_table(doc, "coefficients")
  tbl_het  <- .p3_find_table(doc, "heterogeneity")
  tbl_i2   <- .p3_find_table(doc, "i2_table")
  testthat::expect_false(is.null(tbl_coef))
  testthat::expect_false(is.null(tbl_het))
  testthat::expect_false(is.null(tbl_i2))
  testthat::expect_gte(length(tbl_coef$rows), 3L)

  # Direct oracle parity against pema::brma
  df_ref <- df
  df_ref$vi_ref <- df_ref$sei^2
  ref_pema <- suppressMessages(suppressWarnings(pema::brma(
    formula = yi ~ x + grp, data = df_ref, vi = "vi_ref",
    method = "hs", prior = c(df = 1, scale = 1),
    standardize = TRUE, mute_stan = TRUE,
    chains = 2L, warmup = 100L, iter = 200L, cores = 1L, refresh = 0L, seed = 42L
  )))
  testthat::expect_equal(tbl_coef$rows[[1L]]$estimate, as.numeric(ref_pema$coefficients["Intercept", "mean"]), tolerance = 1e-4)

  # Exercise remaining diagnostic plot types (density, histogram, autocorrelation, scatter)
  for (dt in c("density", "histogram", "autocorrelation", "scatter")) {
    r_dt <- jaspNg::jasp_test_run(
      ctx$env$meta_analysis_penalized_meta_analysis,
      data = df,
      options = list(
        effectSize = "yi", effectSizeSe = "sei", method = "horseshoe",
        covariates = list("x"), modelTerms = list(list(components = list("x"))),
        scatterVariableX = "x",
        scatterVariableY = if (identical(dt, "scatter")) "Intercept" else NULL,
        diagnosticsType = dt,
        mcmcBurnin = 100L, mcmcSamples = 100L, mcmcChains = 2L, setSeed = TRUE, seed = 42L
      )
    )
    jaspNg::expect_valid_document(r_dt$document)
    .p3_record_plots(r_dt$document, paste0("PenalizedMetaAnalysis_", dt))
  }

  # Lasso + clustering (multilevel tau2_w / tau2_b)
  r_lasso <- jaspNg::jasp_test_run(
    ctx$env$meta_analysis_penalized_meta_analysis,
    data = df,
    options = list(
      effectSize = "yi", effectSizeSe = "sei", method = "lasso",
      covariates = list("x"), clustering = "clust",
      modelTerms = list(list(components = list("x"))),
      inferenceHeterogeneityTable = TRUE, inferenceHeterogeneityI2 = TRUE,
      mcmcBurnin = 100L, mcmcSamples = 100L, mcmcChains = 2L, setSeed = TRUE, seed = 42L
    )
  )
  jaspNg::expect_valid_document(r_lasso$document)
  tbl_lh <- .p3_find_table(r_lasso$document, "heterogeneity")
  testthat::expect_false(is.null(tbl_lh))
  testthat::expect_equal(length(tbl_lh$rows), 4L)
})

testthat::test_that("Layer 1.6: BayesianPredictionPerformance (metamisc + in-process rjags) cstat & OE parity", {
  ctx <- .get_part3_env()
  df <- .p3_pred_df()

  # Verify 100% in-process rjags execution (cStatistic)
  res_cs <- jaspNg::jasp_test_run(
    ctx$env$meta_analysis_bayesian_prediction_performance,
    data = df,
    options = list(
      measure = "cStatistic",
      effectSize = "cstat",
      effectSizeSe = "se",
      studyLabel = "study",
      withinStudyVariation = "normal/logit",
      forestPlot = TRUE,
      priorAndPosteriorPlot = TRUE,
      exportComputedEffectSize = TRUE,
      exportComputedEffectSizeCStatisticColumnName = "c_est",
      funnelPlotAsymmetryTest = TRUE,
      funnelPlotAsymmetryTestEggerUnweighted = TRUE,
      funnelPlotAsymmetryTestPlot = TRUE,
      diagnosticsRmPlot = TRUE,
      diagnosticsAcPlot = TRUE,
      diagnosticsGelmanRubinPlot = TRUE,
      adapt = 100L,
      burnin = 100L,
      sample = 200L,
      chains = 2L
    )
  )
  doc_cs <- res_cs$document
  jaspNg::expect_valid_document(doc_cs)
  .p3_record_plots(
    doc_cs, "BayesianPredictionPerformance_cstat",
    expect_legend_ids = c(
      "prior_posterior/pp_mu",
      "prior_posterior/pp_tau",
      "mcmc_diagnostics/p_rm_mu_tobs",
      "mcmc_diagnostics/p_ac_mu_tobs",
      "mcmc_diagnostics/p_gr_mu_tobs"
    )
  )
  tbl_cs <- .p3_find_table(doc_cs, "summary_table")
  testthat::expect_false(is.null(tbl_cs))
  testthat::expect_true(tbl_cs$rows[[1L]]$estimate > 0.65 && tbl_cs$rows[[1L]]$estimate < 0.85)
  testthat::expect_true(any(grepl("rjags", unlist(tbl_cs$footnotes))))
  testthat::expect_false(is.null(.p3_find_table(doc_cs, "funnel_asymmetry_tests")))
  testthat::expect_equal(length(res_cs$output_column("est")), nrow(df))

  # O/E Ratio mode
  res_oe <- jaspNg::jasp_test_run(
    ctx$env$meta_analysis_bayesian_prediction_performance,
    data = df,
    options = list(
      measure = "oeRatio",
      numberOfObservedEvents = "O",
      numberOfExpectedEvents = "E",
      numberOfParticipants = "N",
      studyLabel = "study",
      withinStudyVariation = "normal/log",
      forestPlot = TRUE,
      priorAndPosteriorPlot = TRUE,
      adapt = 100L,
      burnin = 100L,
      sample = 200L,
      chains = 2L
    )
  )
  jaspNg::expect_valid_document(res_oe$document)
  .p3_record_plots(res_oe$document, "BayesianPredictionPerformance_oe")
  tbl_oe <- .p3_find_table(res_oe$document, "summary_table")
  testthat::expect_false(is.null(tbl_oe))
  testthat::expect_true(tbl_oe$rows[[1L]]$estimate > 0.7 && tbl_oe$rows[[1L]]$estimate < 1.4)
})

# ── LAYER 2: CAS Warm-Hit Verification Across Display / BF / Plot Toggles ──

testthat::test_that("Layer 2: jasp_local_disk_cas warm hits on BF10 <-> BF01 and display/plot toggles", {
  ctx <- .get_part3_env()
  df <- .p3_cont_df()
  cas_dir <- tempfile("part3_cas_")
  dir.create(cas_dir, recursive = TRUE)
  on.exit(unlink(cas_dir, recursive = TRUE, force = TRUE), add = TRUE)
  cas <- jaspNg::jasp_local_disk_cas(cas_dir)

  # 1. BayesianMetaAnalysis warm hit on BF10 -> BF01 + conditionalEstimates
  base_bma <- list(
    effectSize = "yi", effectSizeStandardError = "sei", effectSizeMeasure = "SMD",
    bayesFactorType = "BF10", conditionalEstimates = FALSE,
    advancedMcmcChains = 2L, advancedMcmcAdaptation = 50L,
    advancedMcmcBurnin = 50L, advancedMcmcSamples = 100L,
    setSeed = TRUE, seed = 7L
  )
  r1 <- jaspNg::jasp_test_run(ctx$env$meta_analysis_bayesian_meta_analysis, data = df, options = base_bma, cache = cas, cas_threshold_ms = 0)
  testthat::expect_gte(r1$stats$misses_persisted, 1L)

  opts_bf01 <- base_bma; opts_bf01$bayesFactorType <- "BF01"; opts_bf01$conditionalEstimates <- TRUE
  r2 <- jaspNg::jasp_test_run(ctx$env$meta_analysis_bayesian_meta_analysis, data = df, options = opts_bf01, cache = cas, cas_threshold_ms = 0)
  testthat::expect_equal(r2$stats$misses_persisted, 0L)
  testthat::expect_gte(r2$stats$hits, 1L)
  bf10 <- .p3_find_table(r1$document, "meta_analytic_tests")$rows[[1L]]$bf
  bf01 <- .p3_find_table(r2$document, "meta_analytic_tests")$rows[[1L]]$bf
  testthat::expect_equal(bf10 * bf01, 1.0, tolerance = 1e-5)

  # 2. RobustBayesianMetaAnalysis warm hit on BF10 -> BF01 + PET-PEESE toggle
  base_rb <- list(
    effectSize = "yi", effectSizeStandardError = "sei", effectSizeMeasure = "SMD",
    publicationBiasAdjustment = "PP", bayesFactorType = "BF10",
    advancedMcmcChains = 2L, advancedMcmcAdaptation = 50L,
    advancedMcmcBurnin = 50L, advancedMcmcSamples = 100L,
    setSeed = TRUE, seed = 7L
  )
  jaspNg::jasp_test_run(ctx$env$meta_analysis_robust_bayesian_meta_analysis, data = df, options = base_rb, cache = cas, cas_threshold_ms = 0)
  rb_bf01 <- base_rb; rb_bf01$bayesFactorType <- "BF01"; rb_bf01$publicationBiasAdjustmentPetPeeseEstimates <- TRUE
  rr2 <- jaspNg::jasp_test_run(ctx$env$meta_analysis_robust_bayesian_meta_analysis, data = df, options = rb_bf01, cache = cas, cas_threshold_ms = 0)
  testthat::expect_equal(rr2$stats$misses_persisted, 0L)
  testthat::expect_gte(rr2$stats$hits, 1L)

  # 3. BayesianMetaAnalysisDeprecated warm hit on BF10 -> BF01
  df5 <- df[1:5, , drop = FALSE]
  base_mb <- list(
    effectSize = "yi", effectSizeSe = "sei", model = "averaging",
    bayesFactorType = "BF10", forestPlot = FALSE,
    samples = 200L, chains = 2L, setSeed = TRUE, seed = 7L
  )
  jaspNg::jasp_test_run(ctx$env$meta_analysis_bayesian_meta_analysis_deprecated, data = df5, options = base_mb, cache = cas, cas_threshold_ms = 0)
  mb_bf01 <- base_mb; mb_bf01$bayesFactorType <- "BF01"; mb_bf01$modelProbability <- TRUE
  rm2 <- jaspNg::jasp_test_run(ctx$env$meta_analysis_bayesian_meta_analysis_deprecated, data = df5, options = mb_bf01, cache = cas, cas_threshold_ms = 0)
  testthat::expect_equal(rm2$stats$misses_persisted, 0L)
  testthat::expect_gte(rm2$stats$hits, 1L)

  # 4. PenalizedMetaAnalysis warm hit on toggling heterogeneity table & diagnostics plot
  base_pm <- list(
    effectSize = "yi", effectSizeSe = "sei", method = "horseshoe",
    covariates = list("x"), modelTerms = list(list(components = list("x"))),
    inferenceHeterogeneityTable = FALSE,
    mcmcBurnin = 100L, mcmcSamples = 100L, mcmcChains = 2L, setSeed = TRUE, seed = 7L
  )
  jaspNg::jasp_test_run(ctx$env$meta_analysis_penalized_meta_analysis, data = df, options = base_pm, cache = cas, cas_threshold_ms = 0)
  pm2 <- base_pm; pm2$inferenceHeterogeneityTable <- TRUE; pm2$scatterVariableX <- "x"; pm2$diagnosticsType <- "density"
  rp2 <- jaspNg::jasp_test_run(ctx$env$meta_analysis_penalized_meta_analysis, data = df, options = pm2, cache = cas, cas_threshold_ms = 0)
  testthat::expect_equal(rp2$stats$misses_persisted, 0L)
  testthat::expect_gte(rp2$stats$hits, 1L)

  # 5. BayesianPredictionPerformance warm hit on toggling forest & diagnostics plots
  dfp <- .p3_pred_df()
  base_pp <- list(
    measure = "cStatistic", effectSize = "cstat", effectSizeSe = "se",
    withinStudyVariation = "normal/logit", forestPlot = FALSE,
    adapt = 100L, burnin = 100L, sample = 200L, chains = 2L
  )
  jaspNg::jasp_test_run(ctx$env$meta_analysis_bayesian_prediction_performance, data = dfp, options = base_pp, cache = cas, cas_threshold_ms = 0)
  pp2 <- base_pp; pp2$forestPlot <- TRUE; pp2$diagnosticsRmPlot <- TRUE
  rpp2 <- jaspNg::jasp_test_run(ctx$env$meta_analysis_bayesian_prediction_performance, data = dfp, options = pp2, cache = cas, cas_threshold_ms = 0)
  testthat::expect_equal(rpp2$stats$misses_persisted, 0L)
  testthat::expect_gte(rpp2$stats$hits, 1L)
})

# ── LAYER 3: D11 `_end` Encoded Dataset + QML Envelopes + Strict Node VL6 ──

testthat::test_that("Layer 3: D11 _end tokens + QML envelopes leak 0 tokens across all 6 analyses", {
  ctx <- .get_part3_env()

  # Continuous dataset with spaces, symbols & Unicode in display names (encoded = TRUE -> D11 _end tokens)
  df_c <- .p3_cont_df()
  names(df_c) <- c("Study Name", "Cohen's d (obs)", "Std Error [SE]", "Age (centered)", "Treatment Arm", "Lab Cluster")

  # 1. BayesianMetaAnalysis with D11 + meta-regression + R code + plots
  r1 <- jaspNg::jasp_test_run(
    ctx$env$meta_analysis_bayesian_meta_analysis,
    data = df_c,
    encoded = TRUE,
    options = list(
      effectSize = list(types = list("scale"), value = "Cohen's d (obs)"),
      effectSizeStandardError = list(types = list("scale"), value = "Std Error [SE]"),
      predictors = list(types = list("scale", "nominal"), value = list("Age (centered)", "Treatment Arm")),
      effectSizeModelTerms = list(list(components = list("Age (centered)")), list(components = list("Treatment Arm"))),
      showModelSpecification = TRUE,
      estimatedMarginalMeansEffectSize = TRUE,
      estimatedMarginalMeansEffectSizeSelectedVariables = list(list(variable = list("Treatment Arm"))),
      priorAndPosteriorPlotEffectSize = TRUE,
      priorAndPosteriorPlotModeration = TRUE,
      bubblePlotSelectedVariable = list(types = list("scale"), value = "Age (centered)"),
      mcmcDiagnosticsOverviewTable = TRUE,
      showRoBMARCode = TRUE,
      advancedMcmcChains = 2L, advancedMcmcAdaptation = 50L,
      advancedMcmcBurnin = 50L, advancedMcmcSamples = 100L,
      setSeed = TRUE, seed = 11L
    )
  )
  jaspNg::expect_valid_document(r1$document)
  jaspNg::expect_no_leaked_tokens(r1$document, check_ids = TRUE)
  .p3_record_plots(r1$document, "D11_BayesianMetaAnalysis")

  # 2. RobustBayesianMetaAnalysis with D11
  r2 <- jaspNg::jasp_test_run(
    ctx$env$meta_analysis_robust_bayesian_meta_analysis,
    data = df_c,
    encoded = TRUE,
    options = list(
      effectSize = list(types = list("scale"), value = "Cohen's d (obs)"),
      effectSizeStandardError = list(types = list("scale"), value = "Std Error [SE]"),
      publicationBiasAdjustment = "PP",
      publicationBiasAdjustmentPetPeeseEstimates = TRUE,
      priorAndPosteriorPlotPetPeese = TRUE,
      showRoBMARCode = TRUE,
      advancedMcmcChains = 2L, advancedMcmcAdaptation = 50L,
      advancedMcmcBurnin = 50L, advancedMcmcSamples = 100L,
      setSeed = TRUE, seed = 11L
    )
  )
  jaspNg::expect_valid_document(r2$document)
  jaspNg::expect_no_leaked_tokens(r2$document, check_ids = TRUE)
  .p3_record_plots(r2$document, "D11_RobustBayesianMetaAnalysis")

  # 3. BayesianBinomialMetaAnalysis with D11
  df_b <- .p3_bin_df()
  names(df_b) <- c("Trial ID", "Events Grp 1", "Total Grp 1", "Events Grp 2", "Total Grp 2", "Dose (mg)")
  r3 <- jaspNg::jasp_test_run(
    ctx$env$meta_analysis_bayesian_binomial_meta_analysis,
    data = df_b,
    encoded = TRUE,
    options = list(
      successesGroup1 = list(types = list("scale"), value = "Events Grp 1"),
      successesGroup2 = list(types = list("scale"), value = "Events Grp 2"),
      sampleSizeGroup1 = list(types = list("scale"), value = "Total Grp 1"),
      sampleSizeGroup2 = list(types = list("scale"), value = "Total Grp 2"),
      showModelSpecification = TRUE,
      showRoBMARCode = TRUE,
      advancedMcmcChains = 2L, advancedMcmcAdaptation = 50L,
      advancedMcmcBurnin = 50L, advancedMcmcSamples = 100L,
      setSeed = TRUE, seed = 11L
    )
  )
  jaspNg::expect_valid_document(r3$document)
  jaspNg::expect_no_leaked_tokens(r3$document, check_ids = TRUE)
  .p3_record_plots(r3$document, "D11_BayesianBinomialMetaAnalysis")

  # 4. BayesianMetaAnalysisDeprecated with D11
  r4 <- jaspNg::jasp_test_run(
    ctx$env$meta_analysis_bayesian_meta_analysis_deprecated,
    data = df_c,
    encoded = TRUE,
    options = list(
      effectSize = list(types = list("scale"), value = "Cohen's d (obs)"),
      effectSizeSe = list(types = list("scale"), value = "Std Error [SE]"),
      studyLabel = list(types = list("nominal"), value = "Study Name"),
      model = "averaging",
      modelProbability = TRUE,
      effectSizePerStudy = TRUE,
      forestPlot = TRUE,
      samples = 200L, chains = 2L, setSeed = TRUE, seed = 11L
    )
  )
  jaspNg::expect_valid_document(r4$document)
  jaspNg::expect_no_leaked_tokens(r4$document, check_ids = TRUE)
  .p3_record_plots(r4$document, "D11_BayesianMetaAnalysisDeprecated")

  # 5. PenalizedMetaAnalysis with D11
  r5 <- jaspNg::jasp_test_run(
    ctx$env$meta_analysis_penalized_meta_analysis,
    data = df_c,
    encoded = TRUE,
    options = list(
      effectSize = list(types = list("scale"), value = "Cohen's d (obs)"),
      effectSizeSe = list(types = list("scale"), value = "Std Error [SE]"),
      covariates = list(types = list("scale"), value = list("Age (centered)")),
      factors = list(types = list("nominal"), value = list("Treatment Arm")),
      modelTerms = list(list(components = list("Age (centered)")), list(components = list("Treatment Arm"))),
      posteriorPlotsSelectedTerms = list(list(variable = list("Age (centered)"))),
      scatterVariableX = list(types = list("scale"), value = "Age (centered)"),
      diagnosticsType = "trace",
      mcmcBurnin = 100L, mcmcSamples = 100L, mcmcChains = 2L, setSeed = TRUE, seed = 11L
    )
  )
  jaspNg::expect_valid_document(r5$document)
  jaspNg::expect_no_leaked_tokens(r5$document, check_ids = TRUE)
  .p3_record_plots(r5$document, "D11_PenalizedMetaAnalysis")

  # 6. BayesianPredictionPerformance with D11
  df_p <- .p3_pred_df()
  names(df_p) <- c("Cohort Name", "C-Stat (AUC)", "AUC SE", "Sample Size", "Obs Events", "Exp Events")
  r6 <- jaspNg::jasp_test_run(
    ctx$env$meta_analysis_bayesian_prediction_performance,
    data = df_p,
    encoded = TRUE,
    options = list(
      measure = "cStatistic",
      effectSize = list(types = list("scale"), value = "C-Stat (AUC)"),
      effectSizeSe = list(types = list("scale"), value = "AUC SE"),
      studyLabel = list(types = list("nominal"), value = "Cohort Name"),
      withinStudyVariation = "normal/logit",
      forestPlot = TRUE,
      priorAndPosteriorPlot = TRUE,
      adapt = 100L, burnin = 100L, sample = 200L, chains = 2L
    )
  )
  jaspNg::expect_valid_document(r6$document)
  jaspNg::expect_no_leaked_tokens(r6$document, check_ids = TRUE)
  .p3_record_plots(r6$document, "D11_BayesianPredictionPerformance")

  # Explicit testthat assertions verifying 0 leaked tokens and clean decoded labels across all 6 docs
  all_docs <- list(r1$document, r2$document, r3$document, r4$document, r5$document, r6$document)
  for (i in seq_along(all_docs)) {
    js <- jaspNg::jasp_to_json(all_docs[[i]])
    testthat::expect_false(grepl("jasp_enc_hex_", js, fixed = TRUE), info = paste("Leaked token in doc", i))
  }
  testthat::expect_true(grepl("Age \\(centered\\)", jaspNg::jasp_to_json(r1$document)))
  testthat::expect_true(grepl("Treatment Arm", jaspNg::jasp_to_json(r5$document)))
})

testthat::test_that("Layer 3: ALL emitted Part 3 Vega-Lite v6 plots compile with 0 errors, 0 warnings, and legends present", {
  # Also assert P1 BiBMA prior_spike x-domain padding, tickCount = 6, flush title/subtitle, & PEMA round x-ticks
  ctx3 <- .get_part3_env()
  x_sp <- seq(-1.4, 0.18, length.out = 100L)
  sp_bibma <- jaspGraphsNg::vl_spec(ctx3$env$ma_plot_prior_posterior(
    x = x_sp, prior_density = 0.5 * stats::dnorm(x_sp, 0, 1.0),
    posterior_density = stats::dnorm(x_sp, -0.672, 0.19),
    point_est = -0.672, ci_lb = -1.041, ci_ub = -0.297,
    x_label = "Pooled Effect", title = "Pooled Effect",
    prior_spike = list(x = 0, y = 0.5)
  ))
  testthat::expect_null(sp_bibma$vconcat)
  testthat::expect_identical(sp_bibma$title$text, "Pooled Effect")
  testthat::expect_true(grepl("mean = -0.672", sp_bibma$title$subtitle, fixed = TRUE))
  testthat::expect_identical(sp_bibma$title$anchor, "start")
  testthat::expect_identical(sp_bibma$title$frame, "group")
  main_ly <- sp_bibma$layer
  x_dom <- as.numeric(unlist(main_ly[[1L]]$encoding$x$scale$domain))
  testthat::expect_gt(x_dom[2L], 0.05)
  testthat::expect_equal(as.integer(main_ly[[1L]]$encoding$x$axis$tickCount), 6L)
  # Spike rule/point layers must NOT encode color on the shared curve legend
  spike_pts <- Filter(function(ly) identical(ly$mark$type, "point") && identical(ly$mark$color, "#56B4E9"), main_ly)
  testthat::expect_equal(length(spike_pts), 1L)
  testthat::expect_null(spike_pts[[1L]]$encoding$color)
  testthat::expect_false(isTRUE(spike_pts[[1L]]$mark$clip))
  .p3_vl_specs$items[[length(.p3_vl_specs$items) + 1L]] <- list(
    analysis = "P1_BiBMA", id = "p_pp_spike", spec = sp_bibma, expect_legend = TRUE
  )

  # P1 Wave 8: PEMA marginal posterior uses clean round 0.1-multiple x-ticks (never 0.05, 0.15, ...)
  x_pema <- seq(0.0838, 0.7246, length.out = 180L)
  sp_pema <- jaspGraphsNg::vl_spec(ctx3$env$ma_plot_prior_posterior(
    x = x_pema, prior_density = NULL, posterior_density = stats::dnorm(x_pema, 0.40, 0.08),
    point_est = 0.40, ci_lb = 0.23, ci_ub = 0.56,
    x_label = "Intercept", title = "Posterior: Intercept"
  ))
  pema_ticks <- as.numeric(unlist(sp_pema$layer[[1L]]$encoding$x$axis$values))
  testthat::expect_true(all(abs(pema_ticks * 10 - round(pema_ticks * 10)) < 1e-9))
  .p3_vl_specs$items[[length(.p3_vl_specs$items) + 1L]] <- list(
    analysis = "P1_PEMA", id = "p_post_intercept", spec = sp_pema, expect_legend = FALSE
  )

  items <- .p3_vl_specs$items
  testthat::expect_gt(length(items), 20L)

  repo_root <- normalizePath(file.path(.get_part3_env()$pkg_dir, "..", "..", ".."), winslash = "/", mustWork = FALSE)
  vl_dirs <- Sys.glob(file.path(repo_root, "web", "node_modules", ".pnpm", "vega-lite@6*", "node_modules", "vega-lite"))
  if (length(vl_dirs) == 0L) {
    vl_dirs <- Sys.glob(file.path(repo_root, "web", "node_modules", ".pnpm", "vega-lite@*", "node_modules", "vega-lite"))
  }
  if (length(vl_dirs) == 0L) {
    vl_dirs <- Sys.glob(file.path(repo_root, "web", "node_modules", "vega-lite"))
  }
  testthat::skip_if(length(vl_dirs) == 0L, "vega-lite node_modules not found")

  node_mods <- dirname(vl_dirs[1L])
  tmp_specs <- tempfile("meta_part3_specs_", fileext = ".jsonl")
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
  js_file <- tempfile("vl6_part3_check_", fileext = ".mjs")
  on.exit(unlink(js_file), add = TRUE)
  writeLines(js_script, js_file)

  out <- system2("node", c(js_file, node_mods, tmp_specs), stdout = TRUE, stderr = TRUE)
  status <- attr(out, "status") %||% 0L
  message(paste(out, collapse = "\n"))
  testthat::expect_equal(status, 0L, info = paste(out, collapse = "\n"))
  testthat::expect_true(any(grepl("VL6_SUMMARY.*errs=0 warns=0", out)), info = paste(out, collapse = "\n"))
})
