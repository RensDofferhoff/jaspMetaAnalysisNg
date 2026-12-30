# Bayesian Meta-Analysis (`BayesianMetaAnalysis` -> `meta_analysis_bayesian_meta_analysis`)
# Ported from jaspMetaAnalysis PR #506 (`bayesianmetaanalysis.R`) using RoBMA 5.0.0 (`RoBMA::BMA`).

BayesianMetaAnalysisOptions <- do.call(
  jaspNg::jasp_options,
  c(
    list(
      effect_size                = jaspNg::opt_var(default = NULL),
      effect_size_standard_error = jaspNg::opt_var(default = NULL),
      effect_size_measure        = jaspNg::opt_enum(
        c("SMD", "fishersZ", "logOR", "logRR", "logHR", "RD", "general"),
        default = "SMD"
      )
    ),
    p3_robma_shared_options("NoBMA")
  )
)

#' Bayesian Meta-Analysis (`BayesianMetaAnalysis`, RoBMA 5.0.0 `BMA`).
#' @export
meta_analysis_bayesian_meta_analysis <- jaspNg::jasp_analysis(
  "BayesianMetaAnalysis",
  options    = BayesianMetaAnalysisOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  p3_run_robma_analysis(data, opts, analysis_type = "NoBMA")
}
