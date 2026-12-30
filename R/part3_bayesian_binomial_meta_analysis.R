# Bayesian Binomial Meta-Analysis (`BayesianBinomialMetaAnalysis` -> `meta_analysis_bayesian_binomial_meta_analysis`)
# Ported from jaspMetaAnalysis PR #506 (`bayesianbinomialmetaanalysis.R`) using RoBMA 5.0.0 (`RoBMA::BMA.glmm`).

BayesianBinomialMetaAnalysisOptions <- do.call(
  jaspNg::jasp_options,
  c(
    list(
      successes_group1   = jaspNg::opt_var(default = NULL),
      successes_group2   = jaspNg::opt_var(default = NULL),
      sample_size_group1 = jaspNg::opt_var(default = NULL),
      sample_size_group2 = jaspNg::opt_var(default = NULL),
      priors_baseline    = jaspNg::opt_list(default = P3_DEFAULT_PRIORS_BASELINE)
    ),
    p3_robma_shared_options("BiBMA")
  )
)

#' Bayesian Binomial Meta-Analysis (`BayesianBinomialMetaAnalysis`, RoBMA 5.0.0 `BMA.glmm`).
#' @export
meta_analysis_bayesian_binomial_meta_analysis <- jaspNg::jasp_analysis(
  "BayesianBinomialMetaAnalysis",
  options    = BayesianBinomialMetaAnalysisOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  p3_run_robma_analysis(data, opts, analysis_type = "BiBMA")
}
