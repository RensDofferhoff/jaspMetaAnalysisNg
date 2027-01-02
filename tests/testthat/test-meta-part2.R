# Comprehensive Layers 0-3 Test Suite for jaspMetaAnalysisNg — Part 2 (5 Classical analyses)
# Analyses tested:
#   1. SelectionModels                -> meta_analysis_selection_models
#   2. ClassicalPredictionPerformance -> meta_analysis_classical_prediction_performance
#   3. MetaAnalyticSem                -> meta_analysis_meta_analytic_sem
#   4. SemBasedMetaAnalysis           -> meta_analysis_sem_based_meta_analysis
#   5. ClassicalNetworkMetaAnalysis   -> meta_analysis_classical_network_meta_analysis
#
# NOTE: Loads ONLY R/common.R, R/plots_common.R, R/part1_classical_shared.R, and R/part2_*.R
# in an isolated environment (never loads R/part3_*.R or RoBMA).

.get_part2_env <- local({
  cached <- NULL
  function() {
    if (!is.null(cached)) return(cached)
    pkg_dir <- normalizePath(file.path(testthat::test_path(), "..", ".."), winslash = "/", mustWork = TRUE)
    env <- new.env(parent = globalenv())
    env$`%jasp%` <- jaspNg::`%jasp%`

    r_dir <- file.path(pkg_dir, "R")
    part2_files <- sort(list.files(r_dir, pattern = "^part2_.*\\.R$", full.names = TRUE))
    load_files <- c(
      file.path(r_dir, "common.R"),
      file.path(r_dir, "plots_common.R"),
      file.path(r_dir, "part1_classical_shared.R"),
      part2_files
    )
    for (f in load_files) {
      sys.source(f, envir = env)
    }
    jaspNg::jasp_bind_package_metadata(env, "jaspMetaAnalysisNg")

    mod <- jaspNg::jasp_module(
      name     = "jaspMetaAnalysisNg",
      version  = "0.1.0",
      analyses = list(
        SelectionModels                = env$meta_analysis_selection_models,
        ClassicalPredictionPerformance = env$meta_analysis_classical_prediction_performance,
        MetaAnalyticSem                = env$meta_analysis_meta_analytic_sem,
        SemBasedMetaAnalysis           = env$meta_analysis_sem_based_meta_analysis,
        ClassicalNetworkMetaAnalysis   = env$meta_analysis_classical_network_meta_analysis
      )
    )
    # Build temporary UI staging dir with real inst/qml symlink + Part 2 manifest & Description.qml for jasp_check()
    link_root <- file.path(tempdir(), "jasp-meta-part2-ui")
    link_path <- file.path(link_root, "jaspMetaAnalysisNg")
    unlink(link_path, recursive = TRUE, force = TRUE)
    dir.create(link_path, recursive = TRUE, showWarnings = FALSE)
    file.symlink(file.path(pkg_dir, "inst", "qml"), file.path(link_path, "qml"))
    file.symlink(file.path(pkg_dir, "inst", "icons"), file.path(link_path, "icons"))
    if (dir.exists(file.path(pkg_dir, "inst", "help"))) {
      file.symlink(file.path(pkg_dir, "inst", "help"), file.path(link_path, "help"))
    }
    writeLines(
      jsonlite::toJSON(
        list(
          protocol_version = 2L,
          runtime          = "r-ng",
          runner           = "r-ng",
          name             = "jaspMetaAnalysisNg",
          package          = "jaspMetaAnalysisNg",
          version          = "0.1.0",
          minJaspVersion   = "1.0.0",
          analyses         = names(mod$analyses)
        ),
        auto_unbox = TRUE, pretty = TRUE
      ),
      file.path(link_path, "jasp-module.json")
    )
    desc_lines <- c(
      "import QtQuick",
      "import JASP.Module",
      "Description {",
      "  title: qsTr(\"Meta-Analysis Part 2\")",
      unlist(lapply(names(mod$analyses), function(nm) {
        c("  Analysis {", sprintf("    title: qsTr(\"%s\")", nm), sprintf("    func: \"%s\"", nm), "  }")
      })),
      "}"
    )
    writeLines(desc_lines, file.path(link_path, "Description.qml"))
    mod$.ui_dir_spec <- link_path

    cached <<- list(mod = mod, env = env, pkg_dir = pkg_dir, part2_files = part2_files)
    cached
  }
})

# Collect all emitted Vega-Lite specs for final Node VL6 + Vega compile check
.p2_vl_specs <- new.env(parent = emptyenv())
.p2_vl_specs$items <- list()

# Isolated working directory for graphics-leak verification (immune to sibling test workers)
.p2_iso_wd <- tempfile("jasp_meta_part2_wd_")
dir.create(.p2_iso_wd, recursive = TRUE, showWarnings = FALSE)

.p2_record_plots <- function(doc, analysis_name, expect_legend_ids = character(0)) {
  walk_nodes <- function(nodes) {
    for (n in unclass(nodes)) {
      if (identical(n$type, "plot") && is.list(n$spec)) {
        .p2_vl_specs$items[[length(.p2_vl_specs$items) + 1L]] <- list(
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

.p2_bcg_es_df <- function() {
  d <- data.frame(
    study = paste0("Trial_", sprintf("%02d", 1:13)),
    tpos  = c(4, 6, 3, 62, 33, 180, 8, 505, 29, 17, 186, 5, 27),
    tneg  = c(119, 300, 228, 13536, 5036, 1361, 2537, 87886, 7470, 1699, 50448, 2493, 16886),
    cpos  = c(11, 29, 11, 248, 47, 372, 10, 499, 45, 65, 141, 3, 29),
    cneg  = c(128, 274, 209, 12619, 5761, 1079, 619, 87892, 7232, 1600, 27197, 2338, 17825),
    ablat = c(44, 55, 42, 52, 13, 44, 19, 13, 27, 42, 18, 33, 33),
    alloc = factor(c("random", "random", "random", "random", "systematic", "random", "random",
                     "random", "random", "systematic", "systematic", "systematic", "systematic"),
                   levels = c("random", "systematic")),
    stringsAsFactors = FALSE
  )
  es <- metafor::escalc(measure = "OR", ai = tpos, bi = tneg, ci = cpos, di = cneg, data = d)
  d$yi  <- as.numeric(es$yi)
  d$vi  <- as.numeric(es$vi)
  d$sei <- sqrt(d$vi)
  d
}

# ── LAYER 0: Static Manifest, QML Options, Component Audit & Hygiene ──────────

testthat::test_that("Layer 0: jasp_check(check_qml_options = TRUE) + component audit + hygiene pass with 0 warnings", {
  ctx <- .get_part2_env()
  mod <- ctx$mod
  pkg_dir <- ctx$pkg_dir

  warns <- jaspNg::jasp_check(mod, check_qml_options = TRUE)
  testthat::expect_identical(warns, character(0), info = paste(warns, collapse = "\n"))

  # Recursive qml_components check across all 5 Part 2 analyses
  qml_dir  <- file.path(pkg_dir, "inst", "qml")
  comp_dir <- file.path(qml_dir, "qml_components")
  comp_warns <- character(0)
  skip_shared <- c(
    "allVariablesList", "funnelPlotTreatments",
    # Row-component child fields inside ComponentsList (validated via item_schema)
    "type", "sidedness", "steps", "delta", "prec", "sampleSize", "scaleprec", "decreasing", "include", "model1",
    # NMA-only controls in shared ClassicalMetaAnalysisStatistics.qml (for SelectionModels)
    "treatmentEffects", "treatmentEffectsComparisons", "leagueTable", "leagueTableOrder",
    "leagueTableDirectEstimates", "leagueTableConfidenceIntervals", "componentEffects"
  )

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
      nms <- unique(sub("^.*name\\s*:\\s*\"([^\"]+)\".*$", "\\1", hits, perl = TRUE))
      if (identical(aname, "ClassicalNetworkMetaAnalysis")) {
        nms <- setdiff(nms, c("allVariablesList", "funnelPlotTreatments", "include"))
      } else {
        nms <- setdiff(nms, skip_shared)
      }
      unk <- sort(setdiff(nms, acc))
      if (length(unk) > 0L) {
        comp_warns <- c(comp_warns, sprintf("%s -> %s.qml: %s", aname, cn, paste(unk, collapse = ", ")))
      }
    }
  }
  testthat::expect_identical(comp_warns, character(0), info = paste(comp_warns, collapse = "\n"))

  # Zero forbidden legacy packages & zero JMP references across R/part2_*.R
  forbidden <- c("jaspBase", "jaspGraphs", "jaspSem", "ggplot2", "svglite", "gridExtra",
                 "semPlot", "ggraph", "ggtext", "ggmcmc", "patchwork", "jaspResults", "jaspbayes-rs")
  for (rf in ctx$part2_files) {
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

# ── 1. SelectionModels ────────────────────────────────────────────────────────

testthat::test_that("1. SelectionModels: 3PSM/4PSM metafor::selmodel & weightr parity + custom comparison + CAS + D11 + VL6", {
  ctx <- .get_part2_env()
  old_wd <- setwd(.p2_iso_wd); on.exit(setwd(old_wd), add = TRUE)
  fn  <- ctx$mod$analyses$SelectionModels
  d   <- .p2_bcg_es_df()
  names(d)[names(d) == "yi"]  <- "Log Odds [BCG]"
  names(d)[names(d) == "sei"] <- "Std. Error (SE)"

  cas_dir <- tempfile("cas-sm-")
  on.exit(unlink(cas_dir, recursive = TRUE, force = TRUE), add = TRUE)
  cas <- jaspNg::jasp_local_disk_cas(cas_dir)

  # 3PSM parity against metafor::selmodel and weightr::weightfunct
  opts_3psm <- list(
    effectSize                = list(types = list("scale"), value = "Log Odds [BCG]"),
    effectSizeStandardError   = list(types = list("scale"), value = "Std. Error (SE)"),
    studyLabels               = list(types = list("nominal"), value = "study"),
    method                    = "maximumLikelihood",
    publicationBiasAdjustment = "3PSM",
    modelExpectedDirectionOfTheEffect = "negative",
    fitMeasures               = TRUE,
    weightFunctionCoefficientEstimates  = TRUE,
    weightFunctionPValueFrequencyTable  = TRUE,
    weightFunctionPlot                  = TRUE,
    forestPlotStudyInformation          = TRUE,
    forestPlotModelInformation          = TRUE,
    diagnosticsPlotsProfileLikelihood   = TRUE,
    exportResidualsRaw                  = TRUE,
    exportPredictedValues               = TRUE,
    showMetaforRCode                    = TRUE
  )

  res <- jaspNg::jasp_test_run(fn, data = d, options = opts_3psm, cache = cas, cas_threshold_ms = 0, encoded = TRUE)
  jaspNg::expect_valid_document(res$document)
  jaspNg::expect_no_leaked_tokens(res$document, check_ids = TRUE)
  .p2_record_plots(res$document, "SelectionModels_3PSM")

  # Reference metafor::selmodel
  ref_rma <- metafor::rma.uni(yi = d$`Log Odds [BCG]`, sei = d$`Std. Error (SE)`, method = "ML", test = "z")
  ref_sel <- metafor::selmodel(ref_rma, type = "stepfun", steps = c(0.025, 1), alternative = "less")

  est_tbl <- res$table("pooled_estimates_table")
  pooled_row <- Filter(function(r) identical(r$par, "Pooled effect"), est_tbl$rows)[[1L]]
  tau2_row   <- Filter(function(r) identical(r$par, "\u03c4\u00b2"), est_tbl$rows)[[1L]]
  testthat::expect_equal(pooled_row$est, as.numeric(ref_sel$beta[1L]), tolerance = 1e-6)
  testthat::expect_equal(pooled_row$se,  as.numeric(ref_sel$se[1L]),   tolerance = 1e-6)
  testthat::expect_equal(tau2_row$est,   as.numeric(ref_sel$tau2),     tolerance = 1e-6)

  wf_tbl <- res$table("weight_function_table")
  testthat::expect_equal(vapply(wf_tbl$rows, `[[`, numeric(1L), "est"), as.numeric(ref_sel$delta), tolerance = 1e-6)

  # Cross-check pooled effect sign & magnitude against weightr::weightfunct (negated for right-tail weightr)
  wr <- suppressWarnings(weightr::weightfunct(effect = -d$`Log Odds [BCG]`, v = d$vi, steps = c(0.025, 1)))
  testthat::expect_equal(pooled_row$est, -as.numeric(wr$adj_est[2L]), tolerance = 1e-2)

  # P1 Wave 8: Profile likelihood vertical MLE rule clamped within y-domain + enclosing x-domain covering all points
  prof_d2 <- res$node("p_prof_full_dataset_delta2")$spec
  testthat::expect_false(is.null(prof_d2))
  vl_rule <- prof_d2$layer[[1L]]
  testthat::expect_identical(vl_rule$mark$type, "rule")
  testthat::expect_true(isTRUE(vl_rule$mark$clip))
  testthat::expect_identical(vl_rule$encoding$y$field, "y0")
  testthat::expect_identical(vl_rule$encoding$y2$field, "y1")
  x_dom_p <- as.numeric(unlist(prof_d2$layer[[2L]]$encoding$x$scale$domain))
  y_dom_p <- as.numeric(unlist(prof_d2$layer[[2L]]$encoding$y$scale$domain))
  prof_pts <- prof_d2$layer[[2L]]$data$values
  px_vals <- if (is.data.frame(prof_pts)) as.numeric(prof_pts$x) else vapply(prof_pts, function(r) as.numeric(r$x), numeric(1L))
  py_vals <- if (is.data.frame(prof_pts)) as.numeric(prof_pts$y) else vapply(prof_pts, function(r) as.numeric(r$y), numeric(1L))
  testthat::expect_lte(x_dom_p[1L], min(px_vals))
  testthat::expect_gte(x_dom_p[2L], max(px_vals))
  testthat::expect_lte(y_dom_p[1L], min(py_vals))
  testthat::expect_gte(y_dom_p[2L], max(py_vals))
  vl_vals <- vl_rule$data$values
  vl_y0 <- if (is.data.frame(vl_vals)) as.numeric(vl_vals$y0[1L]) else as.numeric(vl_vals[[1L]]$y0)
  vl_y1 <- if (is.data.frame(vl_vals)) as.numeric(vl_vals$y1[1L]) else as.numeric(vl_vals[[1L]]$y1)
  testthat::expect_gte(vl_y0, y_dom_p[1L] - 1e-9)
  testthat::expect_lte(vl_y1, y_dom_p[2L] + 1e-9)

  # Layer 2 CAS warm hit: toggle rescale x-axis (should reuse selmodel + profile + tau CI steps!)
  opts_3psm2 <- opts_3psm
  opts_3psm2$weightFunctionPlotRescaleXAxis <- FALSE
  res2 <- jaspNg::jasp_test_run(fn, data = d, options = opts_3psm2, cache = cas, cas_threshold_ms = 0, encoded = TRUE)
  testthat::expect_gte(res2$stats$hits, 3L)

  # Custom multi-model comparison (stepfun + halfnorm + none) + bestAIC filter
  opts_cust <- list(
    effectSize                = "Log Odds [BCG]",
    effectSizeStandardError   = "Std. Error (SE)",
    method                    = "maximumLikelihood",
    publicationBiasAdjustment = "custom",
    modelExpectedDirectionOfTheEffect = "detect",
    modelComparison           = TRUE,
    showSelectionModels       = "all",
    weightFunctionPlot        = TRUE,
    selectionModels           = list(
      list(name = "model1", type = "stepfun",  steps = "(.025, .50)", delta = "", sidedness = "oneSided", prec = "none", sampleSize = "", scaleprec = TRUE, decreasing = FALSE),
      list(name = "model2", type = "halfnorm", steps = "",            delta = "", sidedness = "oneSided", prec = "sei",  sampleSize = "", scaleprec = TRUE, decreasing = FALSE),
      list(name = "model3", type = "none",     steps = "",            delta = "", sidedness = "oneSided", prec = "none", sampleSize = "", scaleprec = TRUE, decreasing = FALSE)
    )
  )
  res_c <- jaspNg::jasp_test_run(fn, data = d, options = opts_cust, cache = cas, cas_threshold_ms = 0, encoded = TRUE)
  jaspNg::expect_valid_document(res_c$document)
  jaspNg::expect_no_leaked_tokens(res_c$document, check_ids = TRUE)
  .p2_record_plots(res_c$document, "SelectionModels_Custom", expect_legend_ids = c("m2_wf_plot"))

  comp_tbl <- res_c$table("selection_comparison")
  testthat::expect_equal(length(comp_tbl$rows), 3L)
  w_aic <- sum(vapply(comp_tbl$rows, `[[`, numeric(1L), "weightAIC"), na.rm = TRUE)
  testthat::expect_equal(w_aic, 1.0, tolerance = 1e-6)

  # Toggling showSelectionModels -> "bestBIC" hits CAS for all 3 models!
  opts_cust2 <- opts_cust; opts_cust2$showSelectionModels <- "bestBIC"
  res_c2 <- jaspNg::jasp_test_run(fn, data = d, options = opts_cust2, cache = cas, cas_threshold_ms = 0, encoded = TRUE)
  testthat::expect_gte(res_c2$stats$hits, 3L)
})

# ── 2. ClassicalPredictionPerformance ─────────────────────────────────────────

testthat::test_that("2. ClassicalPredictionPerformance: metamisc::valmeta & fat parity (O/E & C-stat) + CAS + D11 + VL6", {
  ctx <- .get_part2_env()
  old_wd <- setwd(.p2_iso_wd); on.exit(setwd(old_wd), add = TRUE)
  fn  <- ctx$mod$analyses$ClassicalPredictionPerformance

  env_e <- new.env(parent = emptyenv())
  utils::data("EuroSCORE", package = "metamisc", envir = env_e)
  euro <- env_e$EuroSCORE
  names(euro)[names(euro) == "n.events"] <- "Obs Events (O)"
  names(euro)[names(euro) == "e.events"] <- "Exp Events [E]"

  cas_dir <- tempfile("cas-cpp-")
  on.exit(unlink(cas_dir, recursive = TRUE, force = TRUE), add = TRUE)
  cas <- jaspNg::jasp_local_disk_cas(cas_dir)

  # O/E ratio (REML, normal/log) + Forest + Exports + all 6 FAT tests + FAT plots
  opts_oe <- list(
    measure                                            = "oeRatio",
    numberOfObservedEvents                             = list(types = list("scale"), value = "Obs Events (O)"),
    numberOfExpectedEvents                             = list(types = list("scale"), value = "Exp Events [E]"),
    numberOfParticipants                               = list(types = list("scale"), value = "n"),
    studyLabel                                         = list(types = list("nominal"), value = "Study"),
    method                                             = "restrictedML",
    withinStudyVariation                               = "normal/log",
    forestPlot                                         = TRUE,
    forestPlotLabels                                   = TRUE,
    forestPlotEstimates                                = TRUE,
    exportComputedEffectSize                           = TRUE,
    exportComputedEffectSizeOeRatioColumnName          = "OE_est",
    exportComputedEffectSizeOeRatioLCiColumnName       = "OE_lci",
    exportComputedEffectSizeOeRatioUCiColumnName       = "OE_uci",
    funnelPlotAsymmetryTest                            = TRUE,
    funnelPlotAsymmetryTestEggerUnweighted             = TRUE,
    funnelPlotAsymmetryTestEggerMultiplicativeOverdispersion = TRUE,
    funnelPlotAsymmetryTestMacaskill                   = TRUE,
    funnelPlotAsymmetryTestMacaskillPooled             = TRUE,
    funnelPlotAsymmetryTestPeters                      = TRUE,
    funnelPlotAsymmetryTestDebray                      = TRUE,
    funnelPlotAsymmetryTestPlot                        = TRUE
  )

  res_oe <- jaspNg::jasp_test_run(fn, data = euro, options = opts_oe, cache = cas, cas_threshold_ms = 0, encoded = TRUE)
  jaspNg::expect_valid_document(res_oe$document)
  jaspNg::expect_no_leaked_tokens(res_oe$document, check_ids = TRUE)
  .p2_record_plots(res_oe$document, "ClassicalPredictionPerformance_OE")

  # Direct metamisc::valmeta parity
  ref_oe <- metamisc::valmeta(measure = "OE", O = euro$`Obs Events (O)`, E = euro$`Exp Events [E]`,
                              N = euro$n, method = "REML", pars = list(model.oe = "normal/log"))
  st <- res_oe$table("summary_table")$rows[[1L]]
  testthat::expect_equal(st$estimate, as.numeric(ref_oe$est),   tolerance = 1e-10)
  testthat::expect_equal(st$lowerCI,  as.numeric(ref_oe$ci.lb), tolerance = 1e-10)
  testthat::expect_equal(st$upperCI,  as.numeric(ref_oe$ci.ub), tolerance = 1e-10)
  testthat::expect_equal(st$lowerPI,  as.numeric(ref_oe$pi.lb), tolerance = 1e-10)
  testthat::expect_equal(st$upperPI,  as.numeric(ref_oe$pi.ub), tolerance = 1e-10)

  # Direct metamisc::fat parity (E-UW & D-FIV)
  ref_fat_euw <- metamisc::fat(b = ref_oe$data[, "theta"], b.se = ref_oe$data[, "theta.se"], method = "E-UW")
  ref_fat_dfiv <- metamisc::fat(b = ref_oe$data[, "theta"], b.se = ref_oe$data[, "theta.se"],
                                method = "D-FIV", d.total = euro$`Obs Events (O)`)
  ft <- res_oe$table("funnel_test_table")$rows
  row_euw  <- Filter(function(r) identical(r$method, "Egger (unweighted)"), ft)[[1L]]
  row_dfiv <- Filter(function(r) identical(r$method, "Debray"), ft)[[1L]]
  testthat::expect_equal(row_euw$t,  as.numeric(ref_fat_euw$tval),  tolerance = 1e-10)
  testthat::expect_equal(row_euw$p,  as.numeric(ref_fat_euw$pval),  tolerance = 1e-10)
  testthat::expect_equal(row_dfiv$t, as.numeric(ref_fat_dfiv$tval), tolerance = 1e-10)
  testthat::expect_equal(row_dfiv$p, as.numeric(ref_fat_dfiv$pval), tolerance = 1e-10)

  # Verify exported computed columns
  testthat::expect_equal(res_oe$output_column("computed_est"), exp(as.numeric(ref_oe$data[, "theta"])), tolerance = 1e-10)

  # P1 Forest plot parity: sorted ascending by effect size + Summary Estimate + Prediction Interval row + valid pt_size field
  fp_oe <- res_oe$node("forest_plot")$spec
  y_dom_fp <- as.character(unlist(fp_oe$hconcat[[1L]]$layer[[2L]]$encoding$y$scale$domain))
  testthat::expect_true("Summary Estimate" %in% y_dom_fp)
  testthat::expect_true("Prediction Interval" %in% y_dom_fp)
  study_pt_ly <- Filter(function(ly) identical(ly$mark$type, "point") && identical(ly$mark$shape, "square"), fp_oe$hconcat[[1L]]$layer)[[1L]]
  testthat::expect_identical(study_pt_ly$encoding$size$field, "pt_size")
  st_vals <- study_pt_ly$data$values
  study_ests <- if (is.data.frame(st_vals)) as.numeric(st_vals$est) else vapply(st_vals, function(r) as.numeric(r$est), numeric(1L))
  testthat::expect_equal(study_ests, sort(study_ests), tolerance = 1e-12)

  # Layer 2 CAS warm hit when toggling forestPlotEstimates
  opts_oe2 <- opts_oe; opts_oe2$forestPlotEstimates <- FALSE
  res_oe2 <- jaspNg::jasp_test_run(fn, data = euro, options = opts_oe2, cache = cas, cas_threshold_ms = 0, encoded = TRUE)
  testthat::expect_gte(res_oe2$stats$hits, 7L) # 1 valmeta + 6 FAT steps!

  # C-statistic parity with CI pair input (normal/logit, fixedEffects)
  opts_c <- list(
    measure              = "cStatistic",
    effectSize           = "c.index",
    effectSizeCi         = list(c("c.index.95CIl", "c.index.95CIu")),
    method               = "fixedEffects",
    withinStudyVariation = "normal/logit",
    forestPlot           = TRUE
  )
  res_c <- jaspNg::jasp_test_run(fn, data = euro, options = opts_c, cache = cas, cas_threshold_ms = 0, encoded = TRUE)
  jaspNg::expect_valid_document(res_c$document)
  jaspNg::expect_no_leaked_tokens(res_c$document, check_ids = TRUE)
  .p2_record_plots(res_c$document, "ClassicalPredictionPerformance_Cstat")

  ref_c <- suppressWarnings(metamisc::valmeta(measure = "cstat", cstat = euro$c.index,
                                              cstat.cilb = euro$c.index.95CIl, cstat.ciub = euro$c.index.95CIu,
                                              method = "FE", pars = list(model.cstat = "normal/logit")))
  stc <- res_c$table("summary_table")$rows[[1L]]
  testthat::expect_equal(stc$estimate, as.numeric(ref_c$est),   tolerance = 1e-10)
  testthat::expect_equal(stc$lowerCI,  as.numeric(ref_c$ci.lb), tolerance = 1e-10)
  testthat::expect_equal(stc$upperCI,  as.numeric(ref_c$ci.ub), tolerance = 1e-10)
})

# ── 3. MetaAnalyticSem ────────────────────────────────────────────────────────

testthat::test_that("3. MetaAnalyticSem: tssem1 & osmasem2 parity + pairwise comparison + VL6 path diagram + CAS + D11", {
  ctx <- .get_part2_env()
  old_wd <- setwd(.p2_iso_wd); on.exit(setwd(old_wd), add = TRUE)
  fn  <- ctx$mod$analyses$MetaAnalyticSem

  # Synthetic 6-study wide-format 3-variable correlation dataset
  df_cor <- data.frame(
    x1_x2 = c(0.32, 0.28, 0.35, 0.31, 0.29, 0.34),
    x1_y  = c(0.22, 0.25, 0.19, 0.24, 0.21, 0.26),
    x2_y  = c(0.41, 0.38, 0.44, 0.39, 0.42, 0.37),
    N     = c(100, 120, 85, 150, 95, 110)
  )

  cas_dir <- tempfile("cas-masem-")
  on.exit(unlink(cas_dir, recursive = TRUE, force = TRUE), add = TRUE)
  cas <- jaspNg::jasp_local_disk_cas(cas_dir)

  syn_full <- "y ~ b1*x1 + b2*x2\nx1 ~~ 1*x1\nx2 ~~ 1*x2\nx1 ~~ x2"
  syn_red  <- "y ~ 0*x1 + b2*x2\nx1 ~~ 1*x1\nx2 ~~ 1*x2\nx1 ~~ x2"

  opts_m <- list(
    correlationCovarianceMatrix                      = list(types = list("scale", "scale", "scale"), value = list("x1_x2", "x1_y", "x2_y")),
    sampleSize                                       = list(types = list("scale"), value = "N"),
    dataInputType                                    = "correlation",
    variableNameSeparator                            = "_",
    availableVariableNames                           = TRUE,
    numberOfEstimates                                = TRUE,
    numberOfObservations                             = TRUE,
    pooledCorrelationCovarianceMatrix                = TRUE,
    pooledCorrelationCovarianceMatrixRandomEffects   = "diagonal",
    models = list(
      list(value = "Full Model", syntax = list(model = syn_full, modelOriginal = syn_full),
           fixLatentVarianceTo1 = TRUE, randomEffectsSigma = "diagonal", randomEffectsMu = "symmetric", randomEffectsSigmaMu = "zero"),
      list(value = "Restricted", syntax = syn_red,
           fixLatentVarianceTo1 = TRUE, randomEffectsSigma = "diagonal", randomEffectsMu = "symmetric", randomEffectsSigmaMu = "zero")
    ),
    semFitMeasures                = TRUE,
    modelFitMeasures              = TRUE,
    modelConvergence              = TRUE,
    pairwiseModelComparison       = TRUE,
    modelSummary                  = TRUE,
    modelSummaryRegression        = TRUE,
    modelSummaryCovariances       = TRUE,
    modelSummaryRandomEffects     = TRUE,
    modelSummaryShowMatrixIndices = TRUE,
    pathDiagram                   = TRUE,
    pathDiagramLayout             = "tree"
  )

  res <- jaspNg::jasp_test_run(fn, data = df_cor, options = opts_m, cache = cas, cas_threshold_ms = 0, encoded = TRUE)
  jaspNg::expect_valid_document(res$document)
  jaspNg::expect_no_leaked_tokens(res$document, check_ids = TRUE)
  .p2_record_plots(res$document, "MetaAnalyticSem", expect_legend_ids = c("m1_path_diagram", "m2_path_diagram"))

  # Direct parity against metaSEM::tssem1 & metaSEM::osmasem2
  ctx$env$masem_init_openmx()
  mats <- lapply(seq_len(nrow(df_cor)), function(i) {
    m <- matrix(c(1, df_cor$x1_x2[i], df_cor$x1_y[i],
                  df_cor$x1_x2[i], 1, df_cor$x2_y[i],
                  df_cor$x1_y[i], df_cor$x2_y[i], 1), 3, 3,
                dimnames = list(c("x1", "x2", "y"), c("x1", "x2", "y")))
    m
  })
  ref_ts1 <- suppressWarnings(metaSEM::tssem1(Cov = mats, n = df_cor$N, method = "REM", cor.analysis = TRUE, RE.type = "Diag"))
  ref_cf1 <- summary(ref_ts1)$coefficients
  pp_rows <- res$table("pooled_parameters_table")$rows
  testthat::expect_equal(pp_rows[[1L]]$estimate, as.numeric(ref_cf1["Intercept1", "Estimate"]), tolerance = 1e-6)

  ram_ref <- metaSEM::lavaan2RAM(syn_full, obs.variables = c("x1", "x2", "y"), std.lv = TRUE)
  cdf_ref <- metaSEM::Cor2DataFrame(x = mats, n = df_cor$N, cor.analysis = TRUE)
  ref_o2  <- suppressWarnings(metaSEM::osmasem2(RAM = ram_ref, data = cdf_ref, cor.analysis = TRUE,
                                                mean.analysis = FALSE, RE.type.Sigma = "Diag", replace.constraints = TRUE))
  ref_p2  <- suppressWarnings(summary(ref_o2))$parameters
  reg_rows <- res$table("m1_regression")$rows
  b1_row <- Filter(function(r) identical(r$name, "b1"), reg_rows)[[1L]]
  b2_row <- Filter(function(r) identical(r$name, "b2"), reg_rows)[[1L]]
  testthat::expect_equal(b1_row$estimate, as.numeric(ref_p2[ref_p2$name == "b1", "Estimate"]), tolerance = 1e-5)
  testthat::expect_equal(b2_row$estimate, as.numeric(ref_p2[ref_p2$name == "b2", "Estimate"]), tolerance = 1e-5)

  # Pairwise model comparison has 1 row with df = 1
  pc_tbl <- res$table("pairwise_comparison")
  testthat::expect_equal(length(pc_tbl$rows), 1L)
  testthat::expect_equal(pc_tbl$rows[[1L]]$difDf, 1L)

  # P1 Wave 8: MASEM path diagram has enlarged triangle-up arrowheads, perpendicular edge-label offsets,
  # and high-contrast Manifest legend swatch (fill + stroke + symbolOpacity = 1)
  pd_m1 <- res$node("m1_path_diagram")$spec
  arr_ly <- Filter(function(ly) identical(ly$mark$type, "point") && identical(ly$mark$shape, "triangle-up"), pd_m1$layer)
  testthat::expect_equal(length(arr_ly), 1L)
  testthat::expect_gte(as.numeric(arr_ly[[1L]]$mark$size), 140)
  testthat::expect_identical(arr_ly[[1L]]$encoding$angle$field, "angle")
  node_ly <- Filter(function(ly) identical(ly$mark$type, "point") && !is.null(ly$encoding$fill) && !is.null(ly$encoding$stroke), pd_m1$layer)
  testthat::expect_equal(length(node_ly), 1L)
  testthat::expect_equal(as.numeric(node_ly[[1L]]$encoding$fill$legend$symbolOpacity), 1.0)
  testthat::expect_gte(as.numeric(node_ly[[1L]]$encoding$fill$legend$symbolStrokeWidth), 2.0)
  rule_ly <- Filter(function(ly) identical(ly$mark$type, "rule"), pd_m1$layer)[[1L]]
  rv_df <- if (is.data.frame(rule_ly$data$values)) rule_ly$data$values else do.call(rbind, lapply(rule_ly$data$values, as.data.frame))
  # Diagonal edge labels must be offset perpendicularly away from the line segment midpoint
  mid_dist <- sqrt((rv_df$mx - 0.5 * (rv_df$x + rv_df$x2))^2 + (rv_df$my - 0.5 * (rv_df$y + rv_df$y2))^2)
  testthat::expect_true(all(mid_dist > 0.08))

  # Layer 2 CAS warm hit: toggle layout to "circle" & turn off covariances -> all tssem1/osmasem2/fitIndices cached!
  opts_m2 <- opts_m
  opts_m2$pathDiagramLayout <- "circle"
  opts_m2$modelSummaryCovariances <- FALSE
  res2 <- jaspNg::jasp_test_run(fn, data = df_cor, options = opts_m2, cache = cas, cas_threshold_ms = 0, encoded = TRUE)
  testthat::expect_gte(res2$stats$hits, 5L) # tssem1 + 2 osmasem2 + 2 sem_fit_indices
  .p2_record_plots(res2$document, "MetaAnalyticSem_Circle", expect_legend_ids = c("m1_path_diagram", "m2_path_diagram"))
})

# ── 4. SemBasedMetaAnalysis ───────────────────────────────────────────────────

testthat::test_that("4. SemBasedMetaAnalysis: metaSEM::sem parity + mxalgebras + VL6 path diagram + CAS + D11", {
  ctx <- .get_part2_env()
  old_wd <- setwd(.p2_iso_wd); on.exit(setwd(old_wd), add = TRUE)
  fn  <- ctx$mod$analyses$SemBasedMetaAnalysis
  d   <- .p2_bcg_es_df()[, c("yi", "vi")]
  names(d) <- c("EffectSize", "SampVar")

  cas_dir <- tempfile("cas-semmeta-")
  on.exit(unlink(cas_dir, recursive = TRUE, force = TRUE), add = TRUE)
  cas <- jaspNg::jasp_local_disk_cas(cas_dir)

  syn_re <- "f =~ 1*EffectSize\nf ~ mu*1\nf ~~ tau2*f\nEffectSize ~ 0*1\nEffectSize ~~ data.SampVar*EffectSize\ntau := sqrt(tau2)"
  syn_fe <- "f =~ 1*EffectSize\nf ~ mu*1\nf ~~ 0*f\nEffectSize ~ 0*1\nEffectSize ~~ data.SampVar*EffectSize"

  opts_s <- list(
    models = list(
      list(value = "Random Effects", syntax = syn_re),
      list(value = "Fixed Effect",   syntax = syn_fe)
    ),
    modelFitMeasures                   = TRUE,
    pairwiseModelComparison            = TRUE,
    modelSummary                       = TRUE,
    modelSummaryConfidenceIntervalType = "standardErrors",
    pathDiagram                        = TRUE,
    pathDiagramLayout                  = "spring"
  )

  res <- jaspNg::jasp_test_run(fn, data = d, options = opts_s, cache = cas, cas_threshold_ms = 0, encoded = TRUE)
  jaspNg::expect_valid_document(res$document)
  jaspNg::expect_no_leaked_tokens(res$document, check_ids = TRUE)
  .p2_record_plots(res$document, "SemBasedMetaAnalysis", expect_legend_ids = c("m1_path_diagram", "m2_path_diagram"))

  # Direct parity against metaSEM::lavaan2RAM + metaSEM::sem
  ctx$env$masem_init_openmx()
  ram_r <- metaSEM::lavaan2RAM(syn_re, obs.variables = "EffectSize", std.lv = FALSE)
  ref_s <- suppressWarnings(metaSEM::sem(RAM = ram_r, data = d, intervals.type = "z", replace.constraints = TRUE))
  ref_cf <- summary(ref_s)$coefficients

  c_rows <- res$table("m1_coef_summary")$rows
  mu_r   <- Filter(function(r) identical(r$parameter, "mu"), c_rows)[[1L]]
  tau2_r <- Filter(function(r) identical(r$parameter, "tau2"), c_rows)[[1L]]
  testthat::expect_equal(mu_r$estimate,   as.numeric(ref_cf["mu", "Estimate"]),   tolerance = 1e-6)
  testthat::expect_equal(mu_r$se,         as.numeric(ref_cf["mu", "Std.Error"]),  tolerance = 1e-6)
  testthat::expect_equal(tau2_r$estimate, as.numeric(ref_cf["tau2", "Estimate"]), tolerance = 1e-6)

  # Computed mxalgebra (tau := sqrt(tau2))
  alg_rows <- res$table("m1_computed_estimates")$rows
  testthat::expect_equal(alg_rows[[1L]]$parameter, "tau")
  testthat::expect_equal(alg_rows[[1L]]$estimate, sqrt(tau2_r$estimate), tolerance = 1e-5)

  # Pairwise model comparison (RE vs FE, df = 1)
  pc <- res$table("pairwise_comparison")$rows
  testthat::expect_equal(length(pc), 1L)
  testthat::expect_equal(pc[[1L]]$difDf, 1L)

  # Layer 2 CAS warm hit: toggle pathDiagramLayout -> "tree2"
  opts_s2 <- opts_s; opts_s2$pathDiagramLayout <- "tree2"
  res2 <- jaspNg::jasp_test_run(fn, data = d, options = opts_s2, cache = cas, cas_threshold_ms = 0, encoded = TRUE)
  testthat::expect_gte(res2$stats$hits, 2L)
})

# ── 5. ClassicalNetworkMetaAnalysis ───────────────────────────────────────────

testthat::test_that("5. ClassicalNetworkMetaAnalysis: contrast-based Senn2013 + arm-based binary + component + metareg + VL6 + CAS + D11", {
  ctx <- .get_part2_env()
  old_wd <- setwd(.p2_iso_wd); on.exit(setwd(old_wd), add = TRUE)
  fn  <- ctx$mod$analyses$ClassicalNetworkMetaAnalysis

  env_n <- new.env(parent = emptyenv())
  utils::data("Senn2013", package = "netmeta", envir = env_n)
  senn <- env_n$Senn2013
  names(senn)[names(senn) == "TE"]   <- "Mean Diff [HbA1c]"
  names(senn)[names(senn) == "seTE"] <- "Std. Error (SE)"
  # Add synthetic study-level continuous predictor for netmetareg check
  u_st <- unique(senn$studlab)
  yr_map <- stats::setNames(seq_along(u_st) - mean(seq_along(u_st)), u_st)
  senn$YearCentered <- as.numeric(yr_map[as.character(senn$studlab)])

  cas_dir <- tempfile("cas-nma-")
  on.exit(unlink(cas_dir, recursive = TRUE, force = TRUE), add = TRUE)
  cas <- jaspNg::jasp_local_disk_cas(cas_dir)

  opts_nma <- list(
    dataFormat                   = "contrastBased",
    effectSizeMeasure            = "MD",
    effectSize                   = list(types = list("scale"), value = "Mean Diff [HbA1c]"),
    effectSizeStandardError      = list(types = list("scale"), value = "Std. Error (SE)"),
    treatment1                   = list(types = list("nominal"), value = "treat1"),
    treatment2                   = list(types = list("nominal"), value = "treat2"),
    studyId                      = list(types = list("nominal"), value = "studlab"),
    method                       = "derSimonianLaird",
    fixedEffectTest              = "z",
    referenceTreatment           = "plac",
    beneficialEffect             = "negative",
    inputSummary                 = TRUE,
    treatmentEffects             = TRUE,
    treatmentEffectsComparisons  = "versusReference",
    leagueTable                  = TRUE,
    leagueTableOrder             = "ranking",
    rankingTable                 = TRUE,
    rankingPScore                = TRUE,
    rankingSucra                 = TRUE,
    rankingProbabilityOfBeingBest = TRUE,
    rankingMeanRank              = TRUE,
    rankingMedianRank            = TRUE,
    rankingNumberOfSimulations   = 200L,
    setSeed                      = TRUE,
    seed                         = 42L,
    rankogram                    = TRUE,
    rankogramCumulative          = FALSE,
    networkPlot                  = TRUE,
    networkPlotLayout            = "circle",
    networkPlotNumberOfStudies   = TRUE,
    networkPlotMultiArmStudies   = TRUE,
    forestPlot                   = TRUE,
    forestPlotOrder              = "ranking",
    designDecomposition          = TRUE,
    netHeatPlot                  = TRUE,
    directIndirectEvidence       = TRUE,
    directIndirectEvidenceShow   = "both",
    directIndirectEvidenceForestPlot = TRUE,
    funnelPlot                   = TRUE,
    funnelPlotPseudoConfidenceIntervals = TRUE,
    funnelPlotAsymmetryTestsWeightedRegression = TRUE,
    funnelPlotAsymmetryTestsRankCorrelation    = TRUE,
    funnelPlotAsymmetryTestsThompsonSharp      = TRUE,
    directEvidenceProportion     = TRUE,
    contributionMatrix           = TRUE,
    contributionMatrixMethod     = "randomWalk",
    pairwiseMetaAnalyses         = TRUE,
    showNetmetaRCode             = TRUE
  )

  res <- jaspNg::jasp_test_run(fn, data = senn, options = opts_nma, cache = cas, cas_threshold_ms = 0, encoded = TRUE)
  jaspNg::expect_valid_document(res$document)
  jaspNg::expect_no_leaked_tokens(res$document, check_ids = TRUE)
  .p2_record_plots(
    res$document, "NMA_Senn2013",
    expect_legend_ids = c("network_plot", "rankogram_plot", "node_splitting_forest_plot", "net_heat_plot", "nma_funnel_plot")
  )

  # Direct numerical parity against netmeta::netmeta, netrank, netsplit
  ref_nm <- netmeta::netmeta(
    TE = senn$`Mean Diff [HbA1c]`, seTE = senn$`Std. Error (SE)`,
    treat1 = senn$treat1, treat2 = senn$treat2, studlab = senn$studlab,
    sm = "MD", common = FALSE, random = TRUE, method.tau = "DL",
    reference.group = "plac", backtransf = FALSE
  )
  ref_nr <- netmeta::netrank(ref_nm, method = "P-score", small.values = "desirable")
  ref_ns <- netmeta::netsplit(ref_nm, method = "Back-calculation")

  # Verify input summary
  in_r <- res$table("input_summary_table")$rows[[1L]]
  testthat::expect_equal(in_r$k, as.integer(ref_nm$k))
  testthat::expect_equal(in_r$n, as.integer(ref_nm$n))
  testthat::expect_equal(in_r$d, as.integer(ref_nm$d))

  # Verify heterogeneity tau / tau2 / I2
  het_rows <- res$table("heterogeneity_table")$rows
  tau_r <- Filter(function(r) identical(r$par, "\u03c4"), het_rows)[[1L]]
  i2_r  <- Filter(function(r) identical(r$par, "I\u00b2 (%)"), het_rows)[[1L]]
  testthat::expect_equal(tau_r$est, as.numeric(ref_nm$tau), tolerance = 1e-10)
  testthat::expect_equal(i2_r$est,  100 * as.numeric(ref_nm$I2), tolerance = 1e-10)

  # Verify treatment effects vs plac
  te_rows <- res$table("treatment_effects_table")$rows
  metf_r <- Filter(function(r) identical(r$comparison, "metf"), te_rows)[[1L]]
  testthat::expect_equal(metf_r$est, as.numeric(ref_nm$TE.random["metf", "plac"]), tolerance = 1e-10)
  testthat::expect_equal(metf_r$se,  as.numeric(ref_nm$seTE.random["metf", "plac"]), tolerance = 1e-10)

  # Verify P-scores match netmeta::netrank
  rk_rows <- res$table("ranking_table")$rows
  rk_metf <- Filter(function(r) identical(r$treatment, "metf"), rk_rows)[[1L]]
  testthat::expect_equal(rk_metf$pScore, as.numeric(ref_nr$ranking.random["metf"]), tolerance = 1e-10)

  # Verify node-splitting matches netmeta::netsplit
  ns_rows <- res$table("node_splitting_table")$rows
  testthat::expect_gt(length(ns_rows), 0L)
  ok_ref_ns <- which(!is.na(ref_ns$direct.random$TE) & !is.na(ref_ns$indirect.random$TE))
  testthat::expect_equal(length(ns_rows), length(ok_ref_ns))
  testthat::expect_equal(ns_rows[[1L]]$estDirect, as.numeric(ref_ns$direct.random$TE[ok_ref_ns[1L]]), tolerance = 1e-10)

  # P1 Wave 8: NMA rankogram (concat with 0 orphaned empty-cell axes + >=10 distinct colors),
  # net heat (high-contrast inner square fill/stroke), and network plot (radial labels + count pills)
  rk_spec <- res$node("rankogram_plot")$spec
  testthat::expect_true(!is.null(rk_spec$concat) && is.null(rk_spec$facet))
  testthat::expect_equal(length(rk_spec$concat), 10L)
  rk_pal <- as.character(unlist(rk_spec$concat[[1L]]$encoding$color$scale$range))
  testthat::expect_equal(length(unique(rk_pal)), 10L)

  nh_spec <- res$node("net_heat_plot")$spec
  nh_sq <- nh_spec$layer[[2L]]
  testthat::expect_identical(nh_sq$mark$type, "point")
  testthat::expect_false(is.null(nh_sq$mark$fill))
  testthat::expect_false(is.null(nh_sq$mark$stroke))
  testthat::expect_gte(as.numeric(nh_sq$mark$fillOpacity), 0.6)

  net_spec <- res$node("network_plot")$spec
  pill_sub <- Filter(function(ly) !is.null(ly$layer) && length(ly$layer) == 2L, net_spec$layer)
  testthat::expect_equal(length(pill_sub), 1L)
  testthat::expect_identical(pill_sub[[1L]]$layer[[1L]]$mark$type, "point")
  testthat::expect_identical(pill_sub[[1L]]$layer[[2L]]$mark$type, "text")
  txt_lys <- Filter(function(ly) identical(ly$mark$type, "text"), net_spec$layer)
  testthat::expect_gte(length(txt_lys), 3L) # radial quadrant layers (left/right/top/bottom)

  # Layer 2 CAS warm hit: switch rankogram to cumulative + change leagueTableDecimals
  opts_nma2 <- opts_nma
  opts_nma2$rankogramCumulative <- TRUE
  opts_nma2$leagueTableDecimals <- 3L
  res2 <- jaspNg::jasp_test_run(fn, data = senn, options = opts_nma2, cache = cas, cas_threshold_ms = 0, encoded = TRUE)
  testthat::expect_gte(res2$stats$hits, 8L)
  .p2_record_plots(res2$document, "NMA_Senn2013_CumRank", expect_legend_ids = c("rankogram_plot"))

  # Arm-based binary NMA (Dogliotti2014) + Mantel-Haenszel + Component NMA + Network Meta-Regression
  utils::data("Dogliotti2014", package = "netmeta", envir = env_n)
  dog <- env_n$Dogliotti2014
  opts_arm <- list(
    dataFormat         = "armBased",
    outcomeType        = "binary",
    effectSizeMeasure  = "OR",
    treatment          = "treatment",
    eventsArm          = "stroke",
    sampleSizeArm      = "total",
    studyId            = "study",
    poolingMethod      = "inverseVariance",
    method             = "derSimonianLaird",
    referenceTreatment = "Placebo/Control",
    transformEffectSize = "exponential",
    networkPlot        = TRUE,
    networkPlotNodeSize = "sampleSize",
    forestPlot         = TRUE
  )
  res_arm <- jaspNg::jasp_test_run(fn, data = dog, options = opts_arm, cache = cas, cas_threshold_ms = 0, encoded = TRUE)
  jaspNg::expect_valid_document(res_arm$document)
  jaspNg::expect_no_leaked_tokens(res_arm$document, check_ids = TRUE)
  .p2_record_plots(res_arm$document, "NMA_Dogliotti_Arm")

  pw_ref <- suppressWarnings(meta::pairwise(treat = treatment, event = stroke, n = total, studlab = study, data = dog, sm = "OR"))
  nm_arm_ref <- suppressWarnings(netmeta::netmeta(pw_ref, common = FALSE, random = TRUE, method.tau = "DL",
                                                  reference.group = "Placebo/Control", backtransf = FALSE))
  te_arm <- res_arm$table("treatment_effects_table")$rows
  vka_r <- Filter(function(r) identical(r$comparison, "VKAs"), te_arm)[[1L]]
  testthat::expect_equal(vka_r$est, exp(as.numeric(nm_arm_ref$TE.random["VKAs", "Placebo/Control"])), tolerance = 1e-8)

  # Component NMA (splitNames with "+")
  comp_df <- data.frame(
    studlab = paste0("S", 1:6),
    treat1  = c("A", "B", "A+B", "A+B", "A", "B"),
    treat2  = c("Plac", "Plac", "Plac", "A", "B", "Plac"),
    TE      = c(-0.4, -0.3, -0.75, -0.32, -0.08, -0.28),
    seTE    = c(0.12, 0.14, 0.15, 0.13, 0.11, 0.13),
    stringsAsFactors = FALSE
  )
  opts_comp <- list(
    dataFormat                 = "contrastBased",
    effectSize                 = "TE",
    effectSizeStandardError    = "seTE",
    treatment1                 = "treat1",
    treatment2                 = "treat2",
    studyId                    = "studlab",
    networkModel               = "component",
    componentSpecification     = "splitNames",
    componentSeparator         = "+",
    componentInactiveTreatment = "Plac",
    referenceTreatment         = "Plac",
    componentEffects           = TRUE,
    componentForestPlot        = TRUE,
    networkPlot                = TRUE
  )
  res_comp <- jaspNg::jasp_test_run(fn, data = comp_df, options = opts_comp, cache = cas, cas_threshold_ms = 0, encoded = TRUE)
  jaspNg::expect_valid_document(res_comp$document)
  jaspNg::expect_no_leaked_tokens(res_comp$document, check_ids = TRUE)
  .p2_record_plots(res_comp$document, "NMA_Component")
  testthat::expect_equal(length(res_comp$table("component_effects_table")$rows), 2L)

  # Network Meta-Regression (common slope on YearCentered)
  opts_mr <- list(
    dataFormat              = "contrastBased",
    effectSizeMeasure       = "MD",
    effectSize              = "Mean Diff [HbA1c]",
    effectSizeStandardError = "Std. Error (SE)",
    treatment1              = "treat1",
    treatment2              = "treat2",
    studyId                 = "studlab",
    predictors              = "YearCentered",
    metaregressionAssumption = "common",
    referenceTreatment      = "plac",
    method                  = "restrictedML",
    networkPlot             = FALSE
  )
  res_mr <- jaspNg::jasp_test_run(fn, data = senn, options = opts_mr, cache = cas, cas_threshold_ms = 0, encoded = TRUE)
  jaspNg::expect_valid_document(res_mr$document)
  jaspNg::expect_no_leaked_tokens(res_mr$document, check_ids = TRUE)
  testthat::expect_gt(length(res_mr$table("metaregression_coef_table")$rows), 1L)
})

# ── LAYER 3 FINAL GATE: No Graphics Leaks & Strict Node VL6 Compile Check ────

testthat::test_that("Layer 3: Zero Rplots.pdf leaks and ALL emitted VL6 plots compile with 0 errors, 0 warnings, and legends present", {
  on.exit(unlink(.p2_iso_wd, recursive = TRUE, force = TRUE), add = TRUE)
  testthat::expect_false(file.exists(file.path(.p2_iso_wd, "Rplots.pdf")))
  testthat::expect_length(grDevices::dev.list(), 0L)
  items <- .p2_vl_specs$items
  testthat::expect_gte(length(items), 18L)

  repo_root <- normalizePath(file.path(.get_part2_env()$pkg_dir, "..", "..", ".."), winslash = "/", mustWork = FALSE)
  vl_dirs <- Sys.glob(file.path(repo_root, "web", "node_modules", ".pnpm", "vega-lite@6*", "node_modules", "vega-lite"))
  if (length(vl_dirs) == 0L) {
    vl_dirs <- Sys.glob(file.path(repo_root, "web", "node_modules", ".pnpm", "vega-lite@*", "node_modules", "vega-lite"))
  }
  if (length(vl_dirs) == 0L) {
    vl_dirs <- Sys.glob(file.path(repo_root, "web", "node_modules", "vega-lite"))
  }
  testthat::skip_if(length(vl_dirs) == 0L, "vega-lite node_modules not found")

  node_mods <- dirname(vl_dirs[1L])
  tmp_specs <- tempfile("meta_part2_specs_", fileext = ".jsonl")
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
  js_file <- tempfile("vl6_check_p2_", fileext = ".mjs")
  on.exit(unlink(js_file), add = TRUE)
  writeLines(js_script, js_file)

  out <- system2("node", c(js_file, node_mods, tmp_specs), stdout = TRUE, stderr = TRUE)
  status <- attr(out, "status") %||% 0L
  cat(paste(out, collapse = "\n"), "\n")
  testthat::expect_equal(status, 0L, info = paste(out, collapse = "\n"))
  testthat::expect_true(any(grepl("VL6_SUMMARY.*errs=0 warns=0", out)), info = paste(out, collapse = "\n"))
})
