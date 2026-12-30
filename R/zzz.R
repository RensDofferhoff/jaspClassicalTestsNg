#' Module descriptor for `jaspClassicalTestsNg` (auto-discovered by `RNgRunner/runner_ng.R`).
#' @export
MODULE <- jaspNg::jasp_module(
  name    = "jaspClassicalTestsNg",
  version = "0.1.0",
  analyses = list(
    oneSampleTests          = oneSampleTests,
    independentSamplesTests = independentSamplesTests,
    pairedSamplesTests      = pairedSamplesTests,
    singleProportion        = singleProportion,
    twoProportions          = twoProportions,
    multipleProportions     = multipleProportions,
    oneSamplePoissonRate    = oneSamplePoissonRate,
    twoSamplePoissonRate    = twoSamplePoissonRate,
    singleVariance          = singleVariance,
    multipleVariances       = multipleVariances,
    oneCorrelation          = oneCorrelation,
    twoCorrelations         = twoCorrelations,
    multipleCorrelations    = multipleCorrelations
  )
)

.onLoad <- function(libname, pkgname) {
  jaspNg::jasp_bind_package_metadata(asNamespace(pkgname), pkgname)
}
