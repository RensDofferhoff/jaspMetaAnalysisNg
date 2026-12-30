# Module descriptor for `jaspMetaAnalysisNg` (discovered by `jaspNg`).
#
# Object naming convention for ALL 22 analyses: `meta_analysis_<snake_name>`
#
# Part 1 — Active (11 analyses: 5 Misc + 6 Classical):
#   - EffectSizeComputation                       = meta_analysis_effect_size_computation
#   - EffectSizeAggregation                       = meta_analysis_effect_size_aggregation
#   - FunnelPlot                                  = meta_analysis_funnel_plot
#   - ForestPlot                                  = meta_analysis_forest_plot
#   - RiskOfBiasPlot                              = meta_analysis_risk_of_bias_plot
#   - ClassicalMetaAnalysis                       = meta_analysis_classical_meta_analysis
#   - ClassicalMetaAnalysisMultilevelMultivariate = meta_analysis_classical_meta_analysis_multilevel_multivariate
#   - ClassicalGeneralizedMetaAnalysis            = meta_analysis_classical_generalized_meta_analysis
#   - ClassicalMantelHaenszelPeto                 = meta_analysis_classical_mantel_haenszel_peto
#   - WaapWls                                     = meta_analysis_waap_wls
#   - PetPeese                                    = meta_analysis_pet_peese
#
# Wave 2B Part 2 — Classical Part 2 (5 analyses, implement in `R/part2_*.R`):
#   - SelectionModels                             = meta_analysis_selection_models
#   - ClassicalPredictionPerformance              = meta_analysis_classical_prediction_performance
#   - MetaAnalyticSem                             = meta_analysis_meta_analytic_sem
#   - SemBasedMetaAnalysis                        = meta_analysis_sem_based_meta_analysis
#   - ClassicalNetworkMetaAnalysis                = meta_analysis_classical_network_meta_analysis
#
# Wave 2B Part 3 — Bayesian / RoBMA 5.0.0 (6 analyses, implement in `R/part3_*.R`):
#   - BayesianMetaAnalysis                        = meta_analysis_bayesian_meta_analysis
#   - BayesianMetaAnalysisDeprecated              = meta_analysis_bayesian_meta_analysis_deprecated
#   - BayesianBinomialMetaAnalysis                = meta_analysis_bayesian_binomial_meta_analysis
#   - PenalizedMetaAnalysis                       = meta_analysis_penalized_meta_analysis
#   - BayesianPredictionPerformance               = meta_analysis_bayesian_prediction_performance
#   - RobustBayesianMetaAnalysis                  = meta_analysis_robust_bayesian_meta_analysis

#' Module descriptor for `jaspMetaAnalysisNg`.
#' @export
MODULE <- jaspNg::jasp_module(
  name     = "jaspMetaAnalysisNg",
  version  = "0.1.0",
  analyses = list(
    # Part 1 — Misc (5)
    EffectSizeComputation                       = meta_analysis_effect_size_computation,
    EffectSizeAggregation                       = meta_analysis_effect_size_aggregation,
    FunnelPlot                                  = meta_analysis_funnel_plot,
    ForestPlot                                  = meta_analysis_forest_plot,
    RiskOfBiasPlot                              = meta_analysis_risk_of_bias_plot,
    # Part 1 — Classical (6)
    ClassicalMetaAnalysis                       = meta_analysis_classical_meta_analysis,
    ClassicalMetaAnalysisMultilevelMultivariate = meta_analysis_classical_meta_analysis_multilevel_multivariate,
    ClassicalGeneralizedMetaAnalysis            = meta_analysis_classical_generalized_meta_analysis,
    ClassicalMantelHaenszelPeto                 = meta_analysis_classical_mantel_haenszel_peto,
    WaapWls                                     = meta_analysis_waap_wls,
    PetPeese                                    = meta_analysis_pet_peese,
    # Part 2 — Classical Part 2 (5)
    SelectionModels                             = meta_analysis_selection_models,
    ClassicalPredictionPerformance              = meta_analysis_classical_prediction_performance,
    MetaAnalyticSem                             = meta_analysis_meta_analytic_sem,
    SemBasedMetaAnalysis                        = meta_analysis_sem_based_meta_analysis,
    ClassicalNetworkMetaAnalysis                = meta_analysis_classical_network_meta_analysis,
    # Part 3 — Bayesian / RoBMA 5.0.0 (6)
    BayesianMetaAnalysis                        = meta_analysis_bayesian_meta_analysis,
    BayesianMetaAnalysisDeprecated              = meta_analysis_bayesian_meta_analysis_deprecated,
    BayesianBinomialMetaAnalysis                = meta_analysis_bayesian_binomial_meta_analysis,
    PenalizedMetaAnalysis                       = meta_analysis_penalized_meta_analysis,
    BayesianPredictionPerformance               = meta_analysis_bayesian_prediction_performance,
    RobustBayesianMetaAnalysis                  = meta_analysis_robust_bayesian_meta_analysis
  )
)

.onLoad <- function(libname, pkgname) {
  jaspNg::jasp_bind_package_metadata(asNamespace(pkgname), pkgname)
}
