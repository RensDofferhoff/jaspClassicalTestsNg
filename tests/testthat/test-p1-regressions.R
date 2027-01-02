# Focused P1 regression tests for `jaspClassicalTestsNg`:
#   1. `multipleCorrelations`: 4-row Multivariate Shapiro-Wilk under partial correlations
#      (`All`, `Conditioned`, `Conditioning` [including 1-D univariate fallback], `Residuals`).
#   2. `multipleCorrelations`: `naAction = "listwise"` propagated to Descriptives,
#      Cross-Products, and Normality tables (instead of raw/pairwise N).
#   3. `multipleVariances`: 2-group Bonett (2006) / Banga & Fox (2013) ELTR CI-inversion
#      p-value when `min(n1, n2) <= 20` (avoiding pole crossing at `z = min(n1, n2)`).

.p1_find_3way_arrow <- function(filename) {
  cur <- normalizePath(testthat::test_path("."), winslash = "/", mustWork = FALSE)
  for (i in seq_len(8L)) {
    cand <- file.path(cur, "Tests", "3way", "classical_tests", "data", filename)
    if (file.exists(cand)) return(cand)
    parent <- dirname(cur)
    if (identical(parent, cur)) break
    cur <- parent
  }
  NULL
}

# =============================================================================
# 1. Partial-correlation Multivariate Shapiro-Wilk (All/Conditioned/Conditioning/Residuals)
# =============================================================================

testthat::test_that("P1-1: multipleCorrelations partial multivariate Shapiro emits all 4 rows (1-D & 2-D conditioning)", {
  set.seed(1301L)
  n <- 64L
  z1 <- stats::rnorm(n)
  z2 <- stats::rnorm(n)
  x1 <- 0.45 * z1 + stats::rnorm(n)
  x2 <- 0.60 * x1 + 0.30 * z1 + stats::rnorm(n, sd = 0.7)
  x3 <- -0.40 * x1 + 0.35 * z1 + stats::rnorm(n, sd = 0.85)
  df <- data.frame(x1 = x1, x2 = x2, x3 = x3, z1 = z1, z2 = z2)

  # Case A: single conditioning variable (`z1`) -> Conditioning row uses 1-D Shapiro-Wilk
  r1 <- jaspNg::jasp_test_run(
    multipleCorrelations, data = df,
    options = list(
      variables = c("x1", "x2", "x3"),
      partialOutVariables = c("z1"),
      pearson = TRUE, pairwiseDisplay = FALSE,
      assumptionCheckMultivariateShapiro = TRUE,
      assumptionCheckPairwiseShapiro = TRUE
    )
  )
  jaspNg::expect_valid_document(r1$document)
  mv1 <- r1$table("multivariateAssumptionsTable")
  col_keys <- vapply(mv1$columns, `[[`, character(1L), "key")
  testthat::expect_identical(col_keys, c("vars", "test", "statistic", "p"))
  testthat::expect_length(mv1$rows, 4L)
  testthat::expect_identical(
    vapply(mv1$rows, `[[`, character(1L), "vars"),
    c("All", "Conditioned", "Conditioning", "Residuals")
  )

  ref_all   <- jaspStatsNg::js_multivariate_shapiro(cbind(x1, x2, x3, z1))
  ref_cond  <- jaspStatsNg::js_multivariate_shapiro(cbind(x1, x2, x3))
  ref_z1    <- stats::shapiro.test(z1)
  resids_z1 <- stats::lm.fit(cbind(1, z1), cbind(x1, x2, x3))$residuals
  ref_res   <- jaspStatsNg::js_multivariate_shapiro(resids_z1)

  testthat::expect_equal(mv1$rows[[1L]]$statistic, ref_all$statistic, tolerance = 1e-12)
  testthat::expect_equal(mv1$rows[[1L]]$p, ref_all$p.value, tolerance = 1e-12)
  testthat::expect_equal(mv1$rows[[2L]]$statistic, ref_cond$statistic, tolerance = 1e-12)
  testthat::expect_equal(mv1$rows[[2L]]$p, ref_cond$p.value, tolerance = 1e-12)
  testthat::expect_equal(mv1$rows[[3L]]$statistic, unname(ref_z1$statistic), tolerance = 1e-12)
  testthat::expect_equal(mv1$rows[[3L]]$p, ref_z1$p.value, tolerance = 1e-12)
  testthat::expect_equal(mv1$rows[[4L]]$statistic, ref_res$statistic, tolerance = 1e-12)
  testthat::expect_equal(mv1$rows[[4L]]$p, ref_res$p.value, tolerance = 1e-12)

  # Case B: two conditioning variables (`z1`, `z2`) + extra Royston/Mardia tests
  r2 <- jaspNg::jasp_test_run(
    multipleCorrelations, data = df,
    options = list(
      variables = c("x1", "x2", "x3"),
      partialOutVariables = c("z1", "z2"),
      pearson = TRUE, pairwiseDisplay = TRUE,
      assumptionCheckMultivariateShapiro = TRUE,
      assumptionCheckMultivariateRoyston = TRUE,
      assumptionCheckMultivariateMardia = TRUE
    )
  )
  jaspNg::expect_valid_document(r2$document)
  mv2 <- r2$table("multivariateAssumptionsTable")
  testthat::expect_length(mv2$rows, 7L)
  ref_z12 <- jaspStatsNg::js_multivariate_shapiro(cbind(z1, z2))
  testthat::expect_identical(mv2$rows[[3L]]$vars, "Conditioning")
  testthat::expect_equal(mv2$rows[[3L]]$statistic, ref_z12$statistic, tolerance = 1e-12)
  testthat::expect_equal(mv2$rows[[3L]]$p, ref_z12$p.value, tolerance = 1e-12)
  testthat::expect_identical(mv2$rows[[5L]]$vars, "Conditioned")
  testthat::expect_identical(mv2$rows[[5L]]$test, "Royston")

  # Case C: non-partial correlations keep 3-column 1-row layout
  r_np <- jaspNg::jasp_test_run(
    multipleCorrelations, data = df,
    options = list(
      variables = c("x1", "x2", "x3"),
      pearson = TRUE,
      assumptionCheckMultivariateShapiro = TRUE
    )
  )
  jaspNg::expect_valid_document(r_np$document)
  mv_np <- r_np$table("multivariateAssumptionsTable")
  testthat::expect_identical(
    vapply(mv_np$columns, `[[`, character(1L), "key"),
    c("test", "statistic", "p")
  )
  testthat::expect_length(mv_np$rows, 1L)

  # Exact 3-way scenario parity on classical_clean.arrow when available
  arrow_path <- .p1_find_3way_arrow("classical_clean.arrow")
  if (!is.null(arrow_path) && requireNamespace("arrow", quietly = TRUE)) {
    df_clean <- as.data.frame(arrow::read_feather(arrow_path))
    rc <- jaspNg::jasp_test_run(
      multipleCorrelations, data = df_clean,
      options = list(
        variables = c("x1", "x2", "x3"),
        partialOutVariables = c("z_ctrl"),
        pearson = TRUE, spearman = TRUE, kendallsTauB = TRUE,
        pairwiseDisplay = FALSE,
        assumptionCheckMultivariateShapiro = TRUE,
        assumptionCheckPairwiseShapiro = TRUE
      )
    )
    mvc <- rc$table("multivariateAssumptionsTable")
    testthat::expect_length(mvc$rows, 4L)
    testthat::expect_equal(mvc$rows[[1L]]$statistic, 0.980113061870684, tolerance = 1e-10)
    testthat::expect_equal(mvc$rows[[1L]]$p,         0.414691676842413, tolerance = 1e-10)
    testthat::expect_equal(mvc$rows[[2L]]$statistic, 0.981370742338138, tolerance = 1e-10)
    testthat::expect_equal(mvc$rows[[2L]]$p,         0.506097274908345, tolerance = 1e-10)
    testthat::expect_equal(mvc$rows[[3L]]$statistic, 0.982995529053089, tolerance = 1e-10)
    testthat::expect_equal(mvc$rows[[3L]]$p,         0.523170452839697, tolerance = 1e-10)
    testthat::expect_equal(mvc$rows[[4L]]$statistic, 0.977094984105143, tolerance = 1e-10)
    testthat::expect_equal(mvc$rows[[4L]]$p,         0.232005961661815, tolerance = 1e-10)
  }
})

# =============================================================================
# 2. Listwise NA handling in Descriptives & Cross-Products (`multipleCorrelations`)
# =============================================================================

testthat::test_that("P1-2: multipleCorrelations listwise naAction applies to Descriptives, Cross-Products & Normality", {
  set.seed(1302L)
  n <- 48L
  base <- stats::rnorm(n)
  df_m <- data.frame(
    m_a = 1.2 + base + stats::rnorm(n, sd = 0.7),
    m_b = 0.4 + 0.65 * base + stats::rnorm(n, sd = 0.75),
    m_c = -0.5 * base + stats::rnorm(n, sd = 0.85),
    z_p = stats::rnorm(n)
  )
  df_m$m_a[c(2L, 15L, 30L, 42L)] <- NA_real_
  df_m$m_b[c(4L, 20L, 34L)]      <- NA_real_
  df_m$m_c[c(6L, 23L, 39L, 46L)] <- NA_real_

  cc <- df_m[stats::complete.cases(df_m[, c("m_a", "m_b", "m_c")]), c("m_a", "m_b", "m_c")]
  testthat::expect_identical(nrow(cc), 37L)

  r_lw <- jaspNg::jasp_test_run(
    multipleCorrelations, data = df_m,
    options = list(
      variables = c("m_a", "m_b", "m_c"),
      pearson = TRUE, spearman = TRUE,
      pairwiseDisplay = TRUE, naAction = "listwise",
      sampleSize = TRUE, meansAndSd = TRUE, crossProducts = TRUE,
      assumptionCheckPairwiseShapiro = TRUE
    )
  )
  jaspNg::expect_valid_document(r_lw$document)

  # Descriptives must use N = 37 listwise complete cases
  desc_lw <- r_lw$table("descriptivesTable")$rows
  testthat::expect_length(desc_lw, 3L)
  for (k in seq_len(3L)) {
    v <- cc[[k]]
    testthat::expect_identical(desc_lw[[k]]$N, 37L)
    testthat::expect_equal(desc_lw[[k]]$mean, mean(v), tolerance = 1e-10)
    testthat::expect_equal(desc_lw[[k]]$SD, stats::sd(v), tolerance = 1e-10)
    testthat::expect_equal(desc_lw[[k]]$SE, stats::sd(v) / sqrt(37), tolerance = 1e-10)
  }

  # Also verify partial correlation + listwise propagates to Descriptives (including conditioning var)
  df_m_z <- df_m
  df_m_z$z_p[c(1L, 10L)] <- NA_real_
  cc_z <- df_m_z[stats::complete.cases(df_m_z), ]
  r_lw_z <- jaspNg::jasp_test_run(
    multipleCorrelations, data = df_m_z,
    options = list(
      variables = c("m_a", "m_b", "m_c"),
      partialOutVariables = c("z_p"),
      pearson = TRUE, pairwiseDisplay = TRUE, naAction = "listwise",
      meansAndSd = TRUE, crossProducts = TRUE
    )
  )
  jaspNg::expect_valid_document(r_lw_z$document)
  testthat::expect_identical(
    vapply(r_lw_z$table("descriptivesTable")$rows, `[[`, integer(1L), "N"),
    rep(nrow(cc_z), 4L)
  )
  testthat::expect_identical(
    vapply(r_lw_z$table("crossProductsTable")$rows, `[[`, integer(1L), "n"),
    rep(nrow(cc_z), 6L)
  )

  # Cross-Products must use n = 37 listwise complete cases on all 6 pairs
  cp_lw <- r_lw$table("crossProductsTable")$rows
  testthat::expect_length(cp_lw, 6L)
  cov_ref <- stats::cov(cc)
  idx <- 0L
  for (i in seq_len(3L)) {
    for (j in i:3L) {
      idx <- idx + 1L
      testthat::expect_identical(cp_lw[[idx]]$n, 37L)
      testthat::expect_equal(cp_lw[[idx]]$cov, cov_ref[i, j], tolerance = 1e-12)
      testthat::expect_equal(cp_lw[[idx]]$ss_cp, cov_ref[i, j] * 36.0, tolerance = 1e-12)
    }
  }

  # Pairwise normality under listwise also uses the 37 complete rows
  pw_lw <- r_lw$table("pairwiseAssumptionsTable")$rows
  ref_pw_ab <- jaspStatsNg::js_multivariate_shapiro(cbind(cc$m_a, cc$m_b))
  testthat::expect_equal(pw_lw[[1L]]$statistic, ref_pw_ab$statistic, tolerance = 1e-12)
  testthat::expect_equal(pw_lw[[1L]]$p, ref_pw_ab$p.value, tolerance = 1e-12)

  # Contrast: pairwise naAction retains per-variable N (44/45/44) and pairwise n (44/41/40/45/41/44)
  r_pw <- jaspNg::jasp_test_run(
    multipleCorrelations, data = df_m,
    options = list(
      variables = c("m_a", "m_b", "m_c"),
      pearson = TRUE, pairwiseDisplay = TRUE, naAction = "pairwise",
      meansAndSd = TRUE, crossProducts = TRUE
    )
  )
  testthat::expect_identical(
    vapply(r_pw$table("descriptivesTable")$rows, `[[`, integer(1L), "N"),
    c(44L, 45L, 44L)
  )
  testthat::expect_identical(
    vapply(r_pw$table("crossProductsTable")$rows, `[[`, integer(1L), "n"),
    c(44L, 41L, 40L, 45L, 41L, 44L)
  )

  # Exact 3-way scenario parity on classical_missing.arrow when available
  arrow_path <- .p1_find_3way_arrow("classical_missing.arrow")
  if (!is.null(arrow_path) && requireNamespace("arrow", quietly = TRUE)) {
    df_miss <- as.data.frame(arrow::read_feather(arrow_path))
    rm <- jaspNg::jasp_test_run(
      multipleCorrelations, data = df_miss,
      options = list(
        variables = c("m_a", "m_b", "m_c"),
        pearson = TRUE, spearman = TRUE, kendallsTauB = FALSE,
        pairwiseDisplay = TRUE, naAction = "listwise",
        alternative = "greater", sampleSize = TRUE,
        meansAndSd = TRUE, crossProducts = TRUE
      )
    )
    dm <- rm$table("descriptivesTable")$rows
    testthat::expect_identical(vapply(dm, `[[`, integer(1L), "N"), c(37L, 37L, 37L))
    testthat::expect_equal(dm[[1L]]$mean, 1.3213897888147377, tolerance = 1e-10)
    testthat::expect_equal(dm[[2L]]$SD,   1.1866680872435031, tolerance = 1e-10)
    testthat::expect_equal(dm[[3L]]$SE,   0.1581155635947803, tolerance = 1e-10)

    cpm <- rm$table("crossProductsTable")$rows
    testthat::expect_identical(vapply(cpm, `[[`, integer(1L), "n"), rep(37L, 6L))
    testthat::expect_equal(cpm[[1L]]$ss_cp, 61.55383270522644, tolerance = 1e-10)
    testthat::expect_equal(cpm[[2L]]$cov,   1.0330330908575005, tolerance = 1e-10)
    testthat::expect_equal(cpm[[6L]]$ss_cp, 33.30070789259215, tolerance = 1e-10)
  }
})

# =============================================================================
# 3. Bonett 2-group ELTR p-value for small/unequal sample sizes (min(n1,n2) <= 20)
# =============================================================================

testthat::test_that("P1-3: multipleVariances 2-group Bonett p-value handles min(n1, n2) <= 20 and preserves CI duality", {
  # Helper to check exact duality between Bonett ELTR p-value and Bonett ratio CI
  expect_bonett_ci_duality <- function(df_in, p_val) {
    testthat::expect_true(is.finite(p_val) && p_val > 0.0 && p_val <= 1.0)
    if (p_val < 0.9999 && p_val > 1e-6) {
      r_ci <- jaspNg::jasp_test_run(
        multipleVariances, data = list(ds = df_in),
        options = list(
          inputType = "rawData", dependent = c("y"), factor = "g",
          leveneTest = FALSE, bonettTest = TRUE,
          varianceRatioCi = TRUE, ratioCiMethod = "bonett",
          confLevel = 1.0 - p_val
        )
      )
      rat <- r_ci$table("varianceRatioTable")$rows[[1L]]
      # At confLevel = 1 - p, either lower or upper CI endpoint must equal 1.0
      testthat::expect_equal(min(abs(rat$lower - 1.0), abs(rat$upper - 1.0)), 0.0, tolerance = 1e-8)
    }
  }

  # Case A: n1 = 16 (< 20), n2 = 30 (> 20) — previously crossed z = 16 pole and returned p = 0.0!
  set.seed(1001L)
  y1 <- 18.0 + stats::rnorm(16L, sd = 1.5)
  y2 <- 21.5 + stats::rexp(30L, rate = 1 / 4.0)
  df_a <- data.frame(y = c(y1, y2), g = factor(c(rep("Tight", 16L), rep("Wide", 30L)), levels = c("Tight", "Wide")))
  df_a_rev <- data.frame(y = c(y1, y2), g = factor(c(rep("Tight", 16L), rep("Wide", 30L)), levels = c("Wide", "Tight")))

  ra <- jaspNg::jasp_test_run(
    multipleVariances, data = list(ds = df_a),
    options = list(inputType = "rawData", dependent = c("y"), factor = "g", leveneTest = FALSE, bonettTest = TRUE)
  )
  ra_rev <- jaspNg::jasp_test_run(
    multipleVariances, data = list(ds = df_a_rev),
    options = list(inputType = "rawData", dependent = c("y"), factor = "g", leveneTest = FALSE, bonettTest = TRUE)
  )
  row_a <- ra$table("outputTable")$rows[[1L]]
  row_a_rev <- ra_rev$table("outputTable")$rows[[1L]]
  testthat::expect_gt(row_a$p, 0.01)
  testthat::expect_equal(row_a$stat, row_a_rev$stat, tolerance = 1e-12)
  testthat::expect_equal(row_a$p, row_a_rev$p, tolerance = 1e-12)
  expect_bonett_ci_duality(df_a, row_a$p)

  # Case B: BOTH groups < 20 (n1 = 8, n2 = 14) — old c(-20, 20) crossed BOTH poles!
  df_b <- data.frame(
    y = c(stats::rnorm(8L, sd = 1.2), stats::rnorm(14L, sd = 2.1)),
    g = factor(c(rep("A", 8L), rep("B", 14L)), levels = c("A", "B"))
  )
  rb <- jaspNg::jasp_test_run(
    multipleVariances, data = list(ds = df_b),
    options = list(inputType = "rawData", dependent = c("y"), factor = "g", leveneTest = FALSE, bonettTest = TRUE)
  )
  row_b <- rb$table("outputTable")$rows[[1L]]
  expect_bonett_ci_duality(df_b, row_b$p)

  # Case C: Equal small group sizes (n1 = 12, n2 = 12) -> exact chi-square(1) tail
  df_eq_n <- data.frame(
    y = c(stats::rnorm(12L, sd = 1.0), stats::rnorm(12L, sd = 1.8)),
    g = factor(c(rep("A", 12L), rep("B", 12L)), levels = c("A", "B"))
  )
  r_eqn <- jaspNg::jasp_test_run(
    multipleVariances, data = list(ds = df_eq_n),
    options = list(inputType = "rawData", dependent = c("y"), factor = "g", leveneTest = FALSE, bonettTest = TRUE)
  )
  row_eqn <- r_eqn$table("outputTable")$rows[[1L]]
  testthat::expect_equal(row_eqn$p, stats::pchisq(row_eqn$stat, df = 1, lower.tail = FALSE), tolerance = 1e-12)

  # Case D: Identical variances with unequal small group sizes (n1 = 10, n2 = 25) -> stat = 0, p = 1
  x10 <- stats::rnorm(10L); x10 <- (x10 - mean(x10)) / stats::sd(x10) * 2.0
  x25 <- stats::rnorm(25L); x25 <- (x25 - mean(x25)) / stats::sd(x25) * 2.0
  df_eq_v <- data.frame(y = c(x10, x25), g = factor(c(rep("A", 10L), rep("B", 25L))))
  r_eqv <- jaspNg::jasp_test_run(
    multipleVariances, data = list(ds = df_eq_v),
    options = list(inputType = "rawData", dependent = c("y"), factor = "g", leveneTest = FALSE, bonettTest = TRUE)
  )
  row_eqv <- r_eqv$table("outputTable")$rows[[1L]]
  testthat::expect_equal(row_eqv$stat, 0.0, tolerance = 1e-12)
  testthat::expect_equal(row_eqv$p, 1.0, tolerance = 1e-10)

  # Case E: Extreme variance ratio with n1 = 6, n2 = 18 -> clean positive Wald fallback (no error/NaN)
  df_ext <- data.frame(
    y = c(stats::rnorm(6L, sd = 100.0), stats::rnorm(18L, sd = 1.0)),
    g = factor(c(rep("Big", 6L), rep("Small", 18L)), levels = c("Big", "Small"))
  )
  r_ext <- jaspNg::jasp_test_run(
    multipleVariances, data = list(ds = df_ext),
    options = list(inputType = "rawData", dependent = c("y"), factor = "g", leveneTest = FALSE, bonettTest = TRUE)
  )
  row_ext <- r_ext$table("outputTable")$rows[[1L]]
  testthat::expect_true(is.finite(row_ext$stat) && row_ext$stat > 10.0)
  testthat::expect_true(is.finite(row_ext$p) && row_ext$p > 0.0 && row_ext$p < 1e-3)

  # Exact 3-way scenario parity on classical_unequal_skew.arrow when available
  arrow_path <- .p1_find_3way_arrow("classical_unequal_skew.arrow")
  if (!is.null(arrow_path) && requireNamespace("arrow", quietly = TRUE)) {
    df_un <- as.data.frame(arrow::read_feather(arrow_path))
    r3 <- jaspNg::jasp_test_run(
      multipleVariances, data = list(ds = df_un),
      options = list(
        inputType = "rawData", dependent = c("skew_y"), factor = "arm",
        fTest = TRUE, leveneTest = TRUE, bonettTest = TRUE, bartlettTest = TRUE,
        varianceRatioCi = TRUE, ratioCiMethod = "bonett", confLevel = 0.95
      )
    )
    bon_row <- NULL
    for (rw in r3$table("outputTable")$rows) {
      if (identical(rw$test, "Bonett's")) { bon_row <- rw; break }
    }
    testthat::expect_false(is.null(bon_row))
    testthat::expect_equal(bon_row$stat, 1.6369053394939563, tolerance = 1e-10)
    testthat::expect_identical(bon_row$df1, 1L)
    testthat::expect_equal(bon_row$p, 0.215132099023822, tolerance = 1e-9)

    # Verify exact CI duality on skew_y
    r3_dual <- jaspNg::jasp_test_run(
      multipleVariances, data = list(ds = df_un),
      options = list(
        inputType = "rawData", dependent = c("skew_y"), factor = "arm",
        leveneTest = FALSE, bonettTest = TRUE,
        varianceRatioCi = TRUE, ratioCiMethod = "bonett",
        confLevel = 1.0 - bon_row$p
      )
    )
    testthat::expect_equal(r3_dual$table("varianceRatioTable")$rows[[1L]]$upper, 1.0, tolerance = 1e-9)
  }
})

testthat::test_that("Wave 6: multipleVariances boxPlot pads y-domain so top outlier is not clipped", {
  df_box <- data.frame(
    skew_y = c(16.5, 17.0, 17.5, 18.0, 18.5, 19.0, 26.5,
               21.5, 22.5, 24.0, 26.0, 28.0, 32.0, 42.0),
    arm = factor(c(rep("Tight", 7L), rep("Wide", 7L)), levels = c("Tight", "Wide"))
  )
  rb <- jaspNg::jasp_test_run(
    multipleVariances, data = list(ds = df_box),
    options = list(
      inputType = "rawData", dependent = c("skew_y"), factor = "arm",
      leveneTest = TRUE, boxPlot = TRUE
    )
  )
  jaspNg::expect_valid_document(rb$document)
  spec <- rb$plot("summaryPlots/boxPlot_1_skew_y")$spec
  y_sc <- spec$layer[[1L]]$encoding$y$scale
  testthat::expect_true(!is.null(y_sc$domain) && length(y_sc$domain) == 2L)
  testthat::expect_lt(y_sc$domain[1L], 16.5)
  testthat::expect_gt(y_sc$domain[2L], 42.0)
  testthat::expect_true(isTRUE(y_sc$nice))
})

testthat::test_that("Wave 7: multipleCorrelations pairwise scatter includes r/rho stat annotation header", {
  set.seed(708L)
  df_c <- data.frame(m_a = stats::rnorm(36L), m_b = stats::rnorm(36L), m_c = stats::rnorm(36L))
  df_c$m_b <- 0.7 * df_c$m_a + stats::rnorm(36L, 0, 0.7)
  rc <- jaspNg::jasp_test_run(
    multipleCorrelations, data = df_c,
    options = list(
      variables = c("m_a", "m_b", "m_c"),
      pearson = TRUE, spearman = TRUE,
      pairwiseDisplay = TRUE, ci = TRUE, ciLevel = 0.90,
      scatterPlot = TRUE, scatterPlotStatistic = TRUE,
      scatterPlotCi = TRUE, scatterPlotPredictionInterval = TRUE
    )
  )
  jaspNg::expect_valid_document(rc$document)
  jaspNg::expect_no_leaked_tokens(rc$document, check_ids = TRUE)
  sp <- rc$plot("scatterPlot_1_2")$spec
  testthat::expect_true(!is.null(sp$vconcat) && length(sp$vconcat) == 2L)
  hdr_txt <- sp$vconcat[[1L]]$data$values$txt[[1L]]
  testthat::expect_true(grepl("r = ", hdr_txt, fixed = TRUE))
  testthat::expect_true(grepl("rho = ", hdr_txt, fixed = TRUE))
  testthat::expect_true(grepl("90% CI", hdr_txt, fixed = TRUE))
})
