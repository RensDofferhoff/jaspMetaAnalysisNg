# Robust Bayesian Meta-Analysis (`RobustBayesianMetaAnalysis` -> `meta_analysis_robust_bayesian_meta_analysis`)
# Ported from jaspMetaAnalysis PR #506 (`robustbayesianmetaanalysis.R`) using RoBMA 5.0.0 (`RoBMA::RoBMA`).

RobustBayesianMetaAnalysisOptions <- do.call(
  jaspNg::jasp_options,
  c(
    list(
      effect_size                               = jaspNg::opt_var(default = NULL),
      effect_size_standard_error                = jaspNg::opt_var(default = NULL),
      effect_size_measure                       = jaspNg::opt_enum(
        c("SMD", "fishersZ", "logOR", "logRR", "logHR"),
        default = "SMD"
      ),
      bayesian_model_averaging_publication_bias = jaspNg::opt_bool(default = TRUE),
      publication_bias_adjustment               = jaspNg::opt_enum(
        c("PSMA", "PP", "original", "custom", "none"),
        default = "PSMA"
      ),
      model_expected_direction_of_the_effect    = jaspNg::opt_enum(
        c("detect", "positive", "negative"),
        default = "detect"
      ),
      priors_bias_selection_models              = jaspNg::opt_list(default = P3_DEFAULT_PRIORS_SELMODELS),
      priors_bias_selection_models_null         = jaspNg::opt_list(default = P3_DEFAULT_PRIORS_SELMODELS_NULL),
      priors_bias_pet                           = jaspNg::opt_list(default = P3_DEFAULT_PRIORS_PET),
      priors_bias_pet_null                      = jaspNg::opt_list(default = list()),
      priors_bias_peese                         = jaspNg::opt_list(default = P3_DEFAULT_PRIORS_PEESE),
      priors_bias_peese_null                    = jaspNg::opt_list(default = list())
    ),
    p3_robma_shared_options("RoBMA")
  )
)

#' Robust Bayesian Meta-Analysis (`RobustBayesianMetaAnalysis`, RoBMA 5.0.0 `RoBMA`).
#' @export
meta_analysis_robust_bayesian_meta_analysis <- jaspNg::jasp_analysis(
  "RobustBayesianMetaAnalysis",
  options    = RobustBayesianMetaAnalysisOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  p3_run_robma_analysis(data, opts, analysis_type = "RoBMA")
}
