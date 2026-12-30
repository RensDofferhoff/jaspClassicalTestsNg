# Classical Correlation Tests: `oneCorrelation`, `twoCorrelations`, `multipleCorrelations`.
# Pure `stats` + `boot` (`parallel = "no"`, `ncpus = 1L`) + `jaspStatsNg` + `jaspGraphsNg`.

# =============================================================================
# Shared correlation math helpers
# =============================================================================

.cor_effect_size_se <- function(r, n, method) {
  if (!is.finite(r) || abs(r) >= 1.0) return(NA_real_)
  if (identical(method, "pearson")) {
    return(if (n > 3L) sqrt(1.0 / (n - 3.0)) else NA_real_)
  }
  if (identical(method, "spearman")) {
    return(if (n > 2L) sqrt((1.0 / (n - 2.0)) + (abs(atanh(r)) / ((6.0 * n) + sqrt(4.0 * n)))) else NA_real_)
  }
  s1 <- asin(sin((pi / 2.0) * r))
  s2 <- asin(sin((pi / 2.0) * r) / 2.0)
  val <- (2.0 / (n * (n - 1.0))) * (1.0 - (4.0 * (s1^2 / pi^2)) + (2.0 * (n - 2.0) * ((1.0 / 9.0) - (4.0 * (s2^2 / pi^2)))))
  if (is.finite(val) && val >= 0.0) sqrt(val) else NA_real_
}

.cor_percentile_ci <- function(estimates, alt_r, conf_level) {
  est <- estimates[is.finite(estimates)]
  if (length(est) == 0L) return(c(NA_real_, NA_real_))
  alpha <- 1.0 - conf_level
  q_at <- function(p) unname(as.numeric(stats::quantile(est, probs = p, na.rm = TRUE)))
  if (identical(alt_r, "two.sided")) return(c(q_at(alpha / 2.0), q_at(1.0 - alpha / 2.0)))
  if (identical(alt_r, "less")) return(c(-1.0, q_at(conf_level)))
  c(q_at(alpha), 1.0)
}

# =============================================================================
# 11. One Correlation (`oneCorrelation`)
# =============================================================================

OneCorrelationOptions <- jaspNg::jasp_options(
  first_variable                       = jaspNg::opt_var(default = ""),
  second_variable                      = jaspNg::opt_var(default = ""),
  pearson                              = jaspNg::opt_bool(default = TRUE),
  spearman                             = jaspNg::opt_bool(default = FALSE),
  kendall                              = jaspNg::opt_bool(default = FALSE),
  test_value                           = jaspNg::opt_number(default = 0.0, min = -1.0, max = 1.0),
  alternative                          = jaspNg::opt_enum(c("two.sided", "twoSided", "greater", "less"), default = "two.sided"),
  ci                                   = jaspNg::opt_bool(default = FALSE),
  ci_level                             = jaspNg::opt_ci(default = 0.95),
  ci_bootstrap                         = jaspNg::opt_bool(default = FALSE),
  ci_bootstrap_samples                 = jaspNg::opt_int(default = 1000L, min = 100L),
  set_seed                             = jaspNg::opt_bool(default = FALSE),
  seed                                 = jaspNg::opt_int(default = 1L),
  effect_size                          = jaspNg::opt_bool(default = FALSE),
  vovk_sellke                          = jaspNg::opt_bool(default = FALSE),
  scatter_plot                         = jaspNg::opt_bool(default = TRUE),
  scatter_plot_density                 = jaspNg::opt_bool(default = TRUE),
  scatter_plot_regression_line         = jaspNg::opt_bool(default = TRUE),
  scatter_plot_regression_line_ci      = jaspNg::opt_bool(default = FALSE),
  scatter_plot_regression_line_ci_level = jaspNg::opt_ci(default = 0.95)
)

.oc_extract_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, v1, v2) {
  df <- view$to_data_frame(include_row_id = TRUE)
  rids <- df[["__row_id"]]
  x <- as.numeric(df[[v1]])
  y <- as.numeric(df[[v2]])
  if (any(is.infinite(x)) || any(is.infinite(y))) {
    jaspNg::jasp_validation_error("Selected variables must not contain infinite values.")
  }
  ok <- !is.na(x) & !is.na(y)
  xv <- x[ok]; yv <- y[ok]; rv <- as.integer(rids[ok])
  if (length(xv) < 3L) {
    jaspNg::jasp_validation_error("At least 3 complete observations are required.")
  }
  if (stats::sd(xv) == 0.0 || stats::sd(yv) == 0.0) {
    jaspNg::jasp_validation_error("Selected variables must have non-zero variance.")
  }
  list(x = xv, y = yv, row_ids = rv, n = as.integer(length(xv)))
}

.oc_compute_method_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(x, y, method, test_value, alternative) {
    alt_r <- .r_alt(alternative)
    n <- length(x)
    ct <- tryCatch(
      suppressWarnings(stats::cor.test(x, y, method = method, alternative = alt_r)),
      error = function(e) list(error = .clean_err_msg(e))
    )
    if (!is.null(ct$error)) return(list(error = ct$error, n = as.integer(n)))
    r <- unname(as.numeric(ct$estimate))
    if (test_value == 0.0) {
      p <- as.numeric(ct$p.value)
    } else if (!is.finite(r)) {
      p <- NA_real_
    } else if (abs(r) >= 1.0 || abs(test_value) >= 1.0) {
      p <- if (r == test_value) 1.0 else 0.0
    } else {
      z <- (atanh(r) - atanh(test_value)) * sqrt(n - 3.0)
      p <- switch(alt_r,
        two.sided = 2.0 * stats::pnorm(-abs(z)),
        greater   = stats::pnorm(z, lower.tail = FALSE),
        less      = stats::pnorm(z)
      )
    }
    list(
      n            = as.integer(n),
      r            = r,
      p            = as.numeric(p),
      effectSize   = if (is.finite(r) && abs(r) < 1.0) atanh(r) else NA_real_,
      seEffectSize = .cor_effect_size_se(r, n, method),
      vsmpr        = .vovk_sellke_mpr(p),
      error        = NULL
    )
  }

.oc_bootstrap_draws_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(x, y, methods, samples, set_seed, seed) {
    n <- length(x)
    seed_arg <- if (isTRUE(set_seed)) as.integer(seed) else NULL
    jaspNg::jasp_with_optional_seed(isTRUE(set_seed), seed_arg, {
      est <- matrix(NA_real_, nrow = as.integer(samples), ncol = length(methods),
                    dimnames = list(NULL, methods))
      for (i in seq_len(samples)) {
        if ((i %% 100L) == 0L) jaspNg::jasp_check_cancelled()
        idx <- sample.int(n, replace = TRUE)
        xb <- x[idx]; yb <- y[idx]
        for (m in methods) {
          est[i, m] <- suppressWarnings(tryCatch(stats::cor(xb, yb, method = m), error = function(e) NA_real_))
        }
      }
      est
    })
  }

#' One Correlation Test (`oneCorrelation`).
#' @export
oneCorrelation <- jaspNg::jasp_analysis(
  "oneCorrelation",
  options    = OneCorrelationOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  v1 <- .norm_var_opt(opts$first_variable)
  v2 <- .norm_var_opt(opts$second_variable)
  methods <- character(0)
  if (isTRUE(opts$pearson))  methods <- c(methods, "pearson")
  if (isTRUE(opts$spearman)) methods <- c(methods, "spearman")
  if (isTRUE(opts$kendall))  methods <- c(methods, "kendall")

  plot_ready  <- nzchar(v1) && nzchar(v2) && .has_cols(data, c(v1, v2))
  table_ready <- plot_ready && length(methods) > 0L
  alt_r <- .r_alt(opts$alternative)

  cols <- list(
    jaspNg::jasp_col("test", "Test", "string"),
    jaspNg::jasp_col("n", "n", "int"),
    jaspNg::jasp_col("r", "Estimate", "number"),
    jaspNg::jasp_col("p", "p", "pvalue")
  )
  if (isTRUE(opts$ci)) {
    ov <- sprintf("%s%% Confidence Interval", .fmt_ci_pct(opts$ci_level))
    cols <- c(cols, list(
      jaspNg::jasp_col("lowerCi", "Lower", "number", overtitle = ov),
      jaspNg::jasp_col("upperCi", "Upper", "number", overtitle = ov)
    ))
  }
  if (isTRUE(opts$effect_size)) {
    cols <- c(cols, list(
      jaspNg::jasp_col("effectSize", "Fisher's z", "number"),
      jaspNg::jasp_col("seEffectSize", "SE", "number")
    ))
  }
  if (isTRUE(opts$vovk_sellke)) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("vsmpr", "VS-MPR", "number")
  }

  fns <- c(switch(alt_r,
    two.sided = sprintf("The alternative hypothesis is that the population correlation is not equal to %s.", format(opts$test_value)),
    greater   = sprintf("The alternative hypothesis is that the population correlation is greater than %s.", format(opts$test_value)),
    less      = sprintf("The alternative hypothesis is that the population correlation is less than %s.", format(opts$test_value))
  ))
  if (isTRUE(opts$ci)) {
    if (isTRUE(opts$ci_bootstrap)) {
      fns <- c(fns, sprintf("Confidence intervals are percentile bootstrap intervals based on %d replicates.", as.integer(opts$ci_bootstrap_samples)))
    } else if (isTRUE(opts$spearman) || isTRUE(opts$kendall)) {
      fns <- c(fns, "Confidence intervals are only available for Pearson's r.")
    }
  }
  if (isTRUE(opts$vovk_sellke)) {
    fns <- c(fns, "* Vovk-Sellke maximum p-ratio: Based on a two-sided p-value, the maximum possible odds in favor of H\u2081 over H\u2080 equals 1/(-e p log(p)) for p \u2264 .37 (Sellke, Bayarri, & Berger, 2001).")
  }

  if (!plot_ready) {
    report$table("outputTable", "One Correlation Test", columns = cols, rows = list(), footnotes = fns)
    return(report)
  }

  ext <- .oc_extract_step(data$select(unique(c(v1, v2))), v1 = v1, v2 = v2)
  method_lbls <- c(pearson = "Pearson's r", spearman = "Spearman's rho", kendall = "Kendall's tau B")

  rows <- list()
  if (table_ready) {
    boot_mat <- if (isTRUE(opts$ci) && isTRUE(opts$ci_bootstrap)) {
      .oc_bootstrap_draws_step(
        x        = ext$x,
        y        = ext$y,
        methods  = methods,
        samples  = opts$ci_bootstrap_samples,
        set_seed = opts$set_seed,
        seed     = if (isTRUE(opts$set_seed)) opts$seed else NULL
      )
    } else NULL

    for (m in methods) {
      jaspNg::jasp_check_cancelled()
      mr <- .oc_compute_method_step(ext$x, ext$y, method = m, test_value = opts$test_value, alternative = opts$alternative)
      if (!is.null(mr$error)) {
        fns <- c(fns, sprintf("Warning: %s could not be computed: %s", method_lbls[[m]], mr$error))
        r_obj <- list(test = method_lbls[[m]], n = ext$n, r = NA_real_, p = NA_real_)
        if (isTRUE(opts$ci)) { r_obj$lowerCi <- NA_real_; r_obj$upperCi <- NA_real_ }
        if (isTRUE(opts$effect_size)) { r_obj$effectSize <- NA_real_; r_obj$seEffectSize <- NA_real_ }
        if (isTRUE(opts$vovk_sellke)) r_obj$vsmpr <- NA_real_
        rows[[length(rows) + 1L]] <- r_obj
        next
      }
      r_obj <- list(test = method_lbls[[m]], n = mr$n, r = mr$r, p = mr$p)
      if (isTRUE(opts$ci)) {
        ci_rng <- if (!is.null(boot_mat)) {
          .cor_percentile_ci(boot_mat[, m], alt_r, opts$ci_level)
        } else if (identical(m, "pearson")) {
          unname(jaspStatsNg::js_correlation_ci(mr$r, mr$n, method = "pearson", ci_level = opts$ci_level, alternative = alt_r))
        } else {
          c(NA_real_, NA_real_)
        }
        r_obj$lowerCi <- ci_rng[1L]
        r_obj$upperCi <- ci_rng[2L]
      }
      if (isTRUE(opts$effect_size)) {
        r_obj$effectSize   <- mr$effectSize
        r_obj$seEffectSize <- mr$seEffectSize
      }
      if (isTRUE(opts$vovk_sellke)) r_obj$vsmpr <- mr$vsmpr
      rows[[length(rows) + 1L]] <- r_obj
    }
  }

  report$table("outputTable", "One Correlation Test", columns = cols, rows = rows, footnotes = fns)

  if (isTRUE(opts$scatter_plot)) {
    spec <- jaspGraphsNg::jg_scatter(
      x               = ext$x,
      y               = ext$y,
      row_ids         = ext$row_ids,
      x_label         = .disp(data, v1),
      y_label         = .disp(data, v2),
      regression      = isTRUE(opts$scatter_plot_regression_line),
      regression_type = "linear",
      regression_ci   = isTRUE(opts$scatter_plot_regression_line_ci),
      ci_level        = opts$scatter_plot_regression_line_ci_level,
      marginal        = isTRUE(opts$scatter_plot_density),
      selectable      = TRUE,
      width           = 480L,
      height          = 360L
    )
    report$plot("scatterPlot", "Scatter Plot", spec, width = 480L, height = 360L)
  }

  report
}

# =============================================================================
# 12. Two Correlations (`twoCorrelations`)
# =============================================================================

TwoCorrelationsOptions <- jaspNg::jasp_options(
  samples                               = jaspNg::opt_enum(c("independent", "dependent"), default = "independent"),
  dependent_type                        = jaspNg::opt_enum(c("overlapping", "nonoverlapping"), default = "overlapping"),
  independent_variable_1                = jaspNg::opt_var(default = "", alias = "independentVariable1"),
  independent_variable_2                = jaspNg::opt_var(default = "", alias = "independentVariable2"),
  grouping_variable                     = jaspNg::opt_var(default = ""),
  common_variable                       = jaspNg::opt_var(default = ""),
  overlap_variable_1                    = jaspNg::opt_var(default = "", alias = "overlapVariable1"),
  overlap_variable_2                    = jaspNg::opt_var(default = "", alias = "overlapVariable2"),
  nonoverlap_variable_1                 = jaspNg::opt_var(default = "", alias = "nonoverlapVariable1"),
  nonoverlap_variable_2                 = jaspNg::opt_var(default = "", alias = "nonoverlapVariable2"),
  nonoverlap_variable_3                 = jaspNg::opt_var(default = "", alias = "nonoverlapVariable3"),
  nonoverlap_variable_4                 = jaspNg::opt_var(default = "", alias = "nonoverlapVariable4"),
  alternative                           = jaspNg::opt_enum(c("two.sided", "twoSided", "greater", "less"), default = "two.sided"),
  ci                                    = jaspNg::opt_bool(default = FALSE),
  ci_level                              = jaspNg::opt_ci(default = 0.95),
  scatter_plot                          = jaspNg::opt_bool(default = TRUE),
  scatter_plot_density                  = jaspNg::opt_bool(default = TRUE),
  scatter_plot_regression_line          = jaspNg::opt_bool(default = TRUE),
  scatter_plot_regression_line_ci       = jaspNg::opt_bool(default = FALSE),
  scatter_plot_regression_line_ci_level = jaspNg::opt_ci(default = 0.95)
)

.tc_pvalue <- function(z, alt_r) {
  switch(alt_r,
    two.sided = 2.0 * stats::pnorm(-abs(z)),
    greater   = stats::pnorm(z, lower.tail = FALSE),
    less      = stats::pnorm(z)
  )
}

.tc_zou_indep <- function(r1, n1, r2, n2, conf_level) {
  za <- stats::qnorm((1.0 - conf_level) / 2.0, lower.tail = FALSE)
  l1 <- tanh(atanh(r1) - za / sqrt(n1 - 3.0)); u1 <- tanh(atanh(r1) + za / sqrt(n1 - 3.0))
  l2 <- tanh(atanh(r2) - za / sqrt(n2 - 3.0)); u2 <- tanh(atanh(r2) + za / sqrt(n2 - 3.0))
  c(r1 - r2 - sqrt((r1 - l1)^2 + (u2 - r2)^2),
    r1 - r2 + sqrt((u1 - r1)^2 + (r2 - l2)^2))
}

.tc_steiger_overlap <- function(r_jk, r_jh, r_kh, n, alt_r) {
  r_p <- (r_jk + r_jh) / 2.0
  cov_val <- (r_kh * (1.0 - 2.0 * r_p^2) - 0.5 * r_p^2 * (1.0 - 2.0 * r_p^2 - r_kh^2)) / (1.0 - r_p^2)^2
  z <- sqrt(n - 3.0) * (atanh(r_jk) - atanh(r_jh)) / sqrt(2.0 - 2.0 * cov_val)
  list(z = as.numeric(z), p = as.numeric(.tc_pvalue(z, alt_r)))
}

.tc_zou_overlap <- function(r_jk, r_jh, r_kh, n, conf_level) {
  x <- stats::qnorm((1.0 - conf_level) / 2.0, lower.tail = FALSE) / sqrt(n - 3.0)
  cc <- ((r_kh - 0.5 * r_jk * r_jh) * (1.0 - r_jk^2 - r_jh^2 - r_kh^2) + r_kh^3) / ((1.0 - r_jk^2) * (1.0 - r_jh^2))
  l1 <- tanh(atanh(r_jk) - x); u1 <- tanh(atanh(r_jk) + x)
  l2 <- tanh(atanh(r_jh) - x); u2 <- tanh(atanh(r_jh) + x)
  rad_lo <- (r_jk - l1)^2 + (u2 - r_jh)^2 - 2.0 * cc * (r_jk - l1) * (u2 - r_jh)
  rad_hi <- (u1 - r_jk)^2 + (r_jh - l2)^2 - 2.0 * cc * (u1 - r_jk) * (r_jh - l2)
  c(r_jk - r_jh - sqrt(max(rad_lo, 0.0)),
    r_jk - r_jh + sqrt(max(rad_hi, 0.0)))
}

.tc_steiger_nonoverlap <- function(r_jk, r_hm, r_jh, r_jm, r_kh, r_km, n, alt_r) {
  r_p <- (r_jk + r_hm) / 2.0
  num <- (r_jh - r_p * r_kh) * (r_km - r_kh * r_p) +
         (r_jm - r_jh * r_p) * (r_kh - r_p * r_jh) +
         (r_jh - r_jm * r_p) * (r_km - r_p * r_jm) +
         (r_jm - r_p * r_km) * (r_kh - r_km * r_p)
  cov_val <- num / (2.0 * (1.0 - r_p^2)^2)
  z <- sqrt(n - 3.0) * (atanh(r_jk) - atanh(r_hm)) / sqrt(2.0 - 2.0 * cov_val)
  list(z = as.numeric(z), p = as.numeric(.tc_pvalue(z, alt_r)))
}

.tc_zou_nonoverlap <- function(r_jk, r_hm, r_jh, r_jm, r_kh, r_km, n, conf_level) {
  cc <- (0.5 * r_jk * r_hm * (r_jh^2 + r_jm^2 + r_kh^2 + r_km^2) + r_jh * r_km + r_jm * r_kh -
         (r_jk * r_jh * r_jm + r_jk * r_kh * r_km + r_jh * r_kh * r_hm + r_jm * r_km * r_hm)) /
        ((1.0 - r_jk^2) * (1.0 - r_hm^2))
  x <- stats::qnorm((1.0 - conf_level) / 2.0, lower.tail = FALSE) / sqrt(n - 3.0)
  l1 <- tanh(atanh(r_jk) - x); u1 <- tanh(atanh(r_jk) + x)
  l2 <- tanh(atanh(r_hm) - x); u2 <- tanh(atanh(r_hm) + x)
  rad_lo <- (r_jk - l1)^2 + (u2 - r_hm)^2 - 2.0 * cc * (r_jk - l1) * (u2 - r_hm)
  rad_hi <- (u1 - r_jk)^2 + (r_hm - l2)^2 - 2.0 * cc * (u1 - r_jk) * (r_hm - l2)
  c(r_jk - r_hm - sqrt(max(rad_lo, 0.0)),
    r_jk - r_hm + sqrt(max(rad_hi, 0.0)))
}

.tc_independent_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(view, v1, v2, grp_col, alternative, ci_level) {
    df <- view$to_data_frame(include_row_id = TRUE)
    rids <- df[["__row_id"]]
    x <- as.numeric(df[[v1]])
    y <- as.numeric(df[[v2]])
    g_raw <- df[[grp_col]]

    if (any(is.infinite(x)) || any(is.infinite(y))) {
      jaspNg::jasp_validation_error("Selected variables must not contain infinite values.")
    }
    lvls <- jaspNg::jasp_factor_levels(g_raw, observed_only = TRUE)
    if (length(lvls) != 2L) {
      jaspNg::jasp_validation_error("Grouping variable must have exactly 2 levels.", option = "groupingVariable")
    }
    g_chr <- as.character(g_raw)
    ok_all <- !is.na(x) & !is.na(y) & !is.na(g_chr)
    x_ok <- x[ok_all]; y_ok <- y[ok_all]; g_ok <- g_chr[ok_all]; r_ok <- as.integer(rids[ok_all])

    g1_m <- g_ok == lvls[1L]; g2_m <- g_ok == lvls[2L]
    n1 <- sum(g1_m); n2 <- sum(g2_m)
    if (n1 < 4L || n2 < 4L) {
      jaspNg::jasp_validation_error("Each group needs at least 4 complete observations.")
    }
    r1 <- stats::cor(x_ok[g1_m], y_ok[g1_m])
    r2 <- stats::cor(x_ok[g2_m], y_ok[g2_m])
    alt_r <- .r_alt(alternative)
    z <- (atanh(r1) - atanh(r2)) / sqrt(1.0 / (n1 - 3.0) + 1.0 / (n2 - 3.0))
    p <- .tc_pvalue(z, alt_r)
    ci1 <- unname(jaspStatsNg::js_correlation_ci(r1, n1, method = "pearson", ci_level = ci_level, alternative = alt_r))
    ci2 <- unname(jaspStatsNg::js_correlation_ci(r2, n2, method = "pearson", ci_level = ci_level, alternative = alt_r))
    cid <- .tc_zou_indep(r1, n1, r2, n2, ci_level)

    list(
      levels = lvls, n1 = as.integer(n1), n2 = as.integer(n2),
      r1 = as.numeric(r1), r2 = as.numeric(r2), diff = as.numeric(r1 - r2),
      z = as.numeric(z), p = as.numeric(p),
      ci1 = ci1, ci2 = ci2, ci_diff = as.numeric(cid),
      x = x_ok, y = y_ok, g = g_ok, row_ids = r_ok
    )
  }

.tc_dependent_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(view, vars, dependent_type, alternative, ci_level) {
    df <- view$to_data_frame(include_row_id = TRUE)
    rids <- df[["__row_id"]]
    mat <- do.call(cbind, lapply(vars, function(v) as.numeric(df[[v]])))
    if (any(is.infinite(mat))) {
      jaspNg::jasp_validation_error("Selected variables must not contain infinite values.")
    }
    ok <- stats::complete.cases(mat)
    mat <- mat[ok, , drop = FALSE]
    r_ok <- as.integer(rids[ok])
    n <- nrow(mat)
    if (n < 4L) {
      jaspNg::jasp_validation_error("At least 4 complete observations are required.")
    }
    if (any(apply(mat, 2L, stats::sd) == 0.0)) {
      jaspNg::jasp_validation_error("Selected variables must have non-zero variance.")
    }
    cm <- stats::cor(mat)
    alt_r <- .r_alt(alternative)

    if (identical(dependent_type, "overlapping")) {
      r1 <- cm[1L, 2L]; r2 <- cm[1L, 3L]; r_kh <- cm[2L, 3L]
      tst <- .tc_steiger_overlap(r1, r2, r_kh, n, alt_r)
      cid <- .tc_zou_overlap(r1, r2, r_kh, n, ci_level)
    } else {
      r1 <- cm[1L, 2L]; r2 <- cm[3L, 4L]
      tst <- .tc_steiger_nonoverlap(r1, r2, cm[1L, 3L], cm[1L, 4L], cm[2L, 3L], cm[2L, 4L], n, alt_r)
      cid <- .tc_zou_nonoverlap(r1, r2, cm[1L, 3L], cm[1L, 4L], cm[2L, 3L], cm[2L, 4L], n, ci_level)
    }
    ci1 <- unname(jaspStatsNg::js_correlation_ci(r1, n, method = "pearson", ci_level = ci_level, alternative = alt_r))
    ci2 <- unname(jaspStatsNg::js_correlation_ci(r2, n, method = "pearson", ci_level = ci_level, alternative = alt_r))
    list(
      n = as.integer(n), r1 = as.numeric(r1), r2 = as.numeric(r2), diff = as.numeric(r1 - r2),
      z = tst$z, p = tst$p, ci1 = ci1, ci2 = ci2, ci_diff = as.numeric(cid),
      mat = mat, row_ids = r_ok
    )
  }

#' Comparison of Two Correlations (`twoCorrelations`).
#' @export
twoCorrelations <- jaspNg::jasp_analysis(
  "twoCorrelations",
  options    = TwoCorrelationsOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  cols <- list(
    jaspNg::jasp_col("term", "", "string"),
    jaspNg::jasp_col("n", "n", "int"),
    jaspNg::jasp_col("est", "r", "number"),
    jaspNg::jasp_col("z", "z", "number"),
    jaspNg::jasp_col("p", "p", "pvalue")
  )
  if (isTRUE(opts$ci)) {
    ov <- sprintf("%s%% Confidence Interval", .fmt_ci_pct(opts$ci_level))
    cols <- c(cols, list(
      jaspNg::jasp_col("lowerCi", "Lower", "number", overtitle = ov),
      jaspNg::jasp_col("upperCi", "Upper", "number", overtitle = ov)
    ))
  }

  is_indep <- identical(opts$samples, "independent")
  if (is_indep) {
    v1 <- .norm_var_opt(opts$independent_variable_1)
    v2 <- .norm_var_opt(opts$independent_variable_2)
    gv <- .norm_var_opt(opts$grouping_variable)
    ready <- nzchar(v1) && nzchar(v2) && nzchar(gv) && .has_cols(data, c(v1, v2, gv))
  } else if (identical(opts$dependent_type, "overlapping")) {
    vc <- .norm_var_opt(opts$common_variable)
    v1 <- .norm_var_opt(opts$overlap_variable_1)
    v2 <- .norm_var_opt(opts$overlap_variable_2)
    vars_d <- c(vc, v1, v2)
    ready <- all(nzchar(vars_d)) && .has_cols(data, vars_d)
  } else {
    v1 <- .norm_var_opt(opts$nonoverlap_variable_1)
    v2 <- .norm_var_opt(opts$nonoverlap_variable_2)
    v3 <- .norm_var_opt(opts$nonoverlap_variable_3)
    v4 <- .norm_var_opt(opts$nonoverlap_variable_4)
    vars_d <- c(v1, v2, v3, v4)
    ready <- all(nzchar(vars_d)) && .has_cols(data, vars_d)
  }

  if (!ready) {
    report$table("outputTable", "Comparison of Two Correlations", columns = cols, rows = list())
    return(report)
  }

  mk_row <- function(term, n, est, z, p, ci_rng) {
    r <- list(term = term, n = n, est = est, z = z, p = p)
    if (isTRUE(opts$ci)) { r$lowerCi <- ci_rng[1L]; r$upperCi <- ci_rng[2L] }
    r
  }

  if (is_indep) {
    res <- .tc_independent_step(
      view        = data$select(unique(c(v1, v2, gv))),
      v1          = v1,
      v2          = v2,
      grp_col     = gv,
      alternative = opts$alternative,
      ci_level    = opts$ci_level
    )
    l1 <- .disp(data, v1); l2 <- .disp(data, v2); gl <- .disp(data, gv)
    cor_lbl <- sprintf("Correlation (%s, %s)", l1, l2)
    rows <- list(
      mk_row(sprintf("%s: Group %s", cor_lbl, res$levels[1L]), res$n1, res$r1, NA_real_, NA_real_, res$ci1),
      mk_row(sprintf("%s: Group %s", cor_lbl, res$levels[2L]), res$n2, res$r2, NA_real_, NA_real_, res$ci2),
      mk_row("Difference", NA_integer_, res$diff, res$z, res$p, res$ci_diff)
    )
    fn <- "Fisher's (1925) z-test and Zou's (2007) confidence interval for the difference between two independent correlations."
    report$table("outputTable", "Comparison of Two Correlations", columns = cols, rows = rows, footnotes = fn)

    if (isTRUE(opts$scatter_plot)) {
      spec <- jaspGraphsNg::jg_scatter(
        x               = res$x,
        y               = res$y,
        row_ids         = res$row_ids,
        groups          = res$g,
        group_order     = res$levels,
        x_label         = l1,
        y_label         = l2,
        group_label     = gl,
        show_legend     = TRUE,
        regression      = isTRUE(opts$scatter_plot_regression_line),
        regression_type = "linear",
        regression_ci   = isTRUE(opts$scatter_plot_regression_line_ci),
        ci_level        = opts$scatter_plot_regression_line_ci_level,
        marginal        = isTRUE(opts$scatter_plot_density),
        selectable      = TRUE,
        width           = 480L,
        height          = 360L
      )
      report$plot("scatterPlots/scatterPlot1", sprintf("%s and %s", l1, l2), spec, width = 480L, height = 360L)
    }
    return(report)
  }

  # Dependent correlations (overlapping or non-overlapping)
  res <- .tc_dependent_step(
    view           = data$select(unique(vars_d)),
    vars           = vars_d,
    dependent_type = opts$dependent_type,
    alternative    = opts$alternative,
    ci_level       = opts$ci_level
  )
  disp_d <- vapply(vars_d, function(v) .disp(data, v), character(1L), USE.NAMES = FALSE)
  if (identical(opts$dependent_type, "overlapping")) {
    lbl1 <- sprintf("Correlation (%s, %s)", disp_d[1L], disp_d[2L])
    lbl2 <- sprintf("Correlation (%s, %s)", disp_d[1L], disp_d[3L])
    fn <- "Steiger's (1980) z-test and Zou's (2007) confidence interval for the difference between two overlapping correlations."
    plot_pairs <- list(
      list(x = res$mat[, 1L], y = res$mat[, 2L], xl = disp_d[1L], yl = disp_d[2L]),
      list(x = res$mat[, 1L], y = res$mat[, 3L], xl = disp_d[1L], yl = disp_d[3L])
    )
  } else {
    lbl1 <- sprintf("Correlation (%s, %s)", disp_d[1L], disp_d[2L])
    lbl2 <- sprintf("Correlation (%s, %s)", disp_d[3L], disp_d[4L])
    fn <- "Steiger's (1980) z-test and Zou's (2007) confidence interval for the difference between two non-overlapping correlations."
    plot_pairs <- list(
      list(x = res$mat[, 1L], y = res$mat[, 2L], xl = disp_d[1L], yl = disp_d[2L]),
      list(x = res$mat[, 3L], y = res$mat[, 4L], xl = disp_d[3L], yl = disp_d[4L])
    )
  }

  rows <- list(
    mk_row(lbl1, res$n, res$r1, NA_real_, NA_real_, res$ci1),
    mk_row(lbl2, res$n, res$r2, NA_real_, NA_real_, res$ci2),
    mk_row("Difference", NA_integer_, res$diff, res$z, res$p, res$ci_diff)
  )
  report$table("outputTable", "Comparison of Two Correlations", columns = cols, rows = rows, footnotes = fn)

  if (isTRUE(opts$scatter_plot)) {
    for (pi in seq_along(plot_pairs)) {
      pp <- plot_pairs[[pi]]
      spec <- jaspGraphsNg::jg_scatter(
        x               = pp$x,
        y               = pp$y,
        row_ids         = res$row_ids,
        x_label         = pp$xl,
        y_label         = pp$yl,
        regression      = isTRUE(opts$scatter_plot_regression_line),
        regression_type = "linear",
        regression_ci   = isTRUE(opts$scatter_plot_regression_line_ci),
        ci_level        = opts$scatter_plot_regression_line_ci_level,
        marginal        = isTRUE(opts$scatter_plot_density),
        selectable      = TRUE,
        width           = 480L,
        height          = 360L
      )
      report$plot(sprintf("scatterPlots/scatterPlot%d", pi), sprintf("%s and %s", pp$xl, pp$yl), spec, width = 480L, height = 360L)
    }
  }

  report
}

# =============================================================================
# 13. > 2 Correlations (`multipleCorrelations`)
# =============================================================================

MultipleCorrelationsOptions <- jaspNg::jasp_options(
  variables                              = jaspNg::opt_vars(default = character(0), min_numeric_levels = 2L),
  partial_out_variables                  = jaspNg::opt_vars(default = character(0), min_numeric_levels = 2L),
  pearson                                = jaspNg::opt_bool(default = TRUE),
  spearman                               = jaspNg::opt_bool(default = FALSE),
  kendalls_tau_b                         = jaspNg::opt_bool(default = FALSE),
  pairwise_display                       = jaspNg::opt_bool(default = TRUE),
  significance_report                    = jaspNg::opt_bool(default = TRUE),
  significance_flagged                   = jaspNg::opt_bool(default = FALSE),
  ci                                     = jaspNg::opt_bool(default = FALSE),
  ci_level                               = jaspNg::opt_ci(default = 0.95),
  ci_bootstrap                           = jaspNg::opt_bool(default = FALSE),
  ci_bootstrap_samples                   = jaspNg::opt_int(default = 1000L, min = 100L),
  vovk_sellke                            = jaspNg::opt_bool(default = FALSE),
  effect_size                            = jaspNg::opt_bool(default = FALSE),
  sample_size                            = jaspNg::opt_bool(default = FALSE),
  covariance                             = jaspNg::opt_bool(default = FALSE),
  alternative                            = jaspNg::opt_enum(c("twoSided", "two.sided", "greater", "less"), default = "twoSided"),
  scatter_plot                           = jaspNg::opt_bool(default = FALSE),
  scatter_plot_density                   = jaspNg::opt_bool(default = FALSE),
  scatter_plot_statistic                 = jaspNg::opt_bool(default = FALSE),
  scatter_plot_ci                        = jaspNg::opt_bool(default = FALSE),
  scatter_plot_ci_level                  = jaspNg::opt_ci(default = 0.95),
  scatter_plot_prediction_interval       = jaspNg::opt_bool(default = FALSE),
  scatter_plot_prediction_interval_level = jaspNg::opt_ci(default = 0.95),
  heatmap_plot                           = jaspNg::opt_bool(default = FALSE),
  assumption_check_multivariate_shapiro  = jaspNg::opt_bool(default = FALSE),
  assumption_check_multivariate_royston  = jaspNg::opt_bool(default = FALSE),
  assumption_check_multivariate_mardia   = jaspNg::opt_bool(default = FALSE),
  assumption_check_multivariate_energy   = jaspNg::opt_bool(default = FALSE),
  assumption_check_pairwise_shapiro      = jaspNg::opt_bool(default = FALSE),
  assumption_check_pairwise_royston      = jaspNg::opt_bool(default = FALSE),
  assumption_check_pairwise_mardia       = jaspNg::opt_bool(default = FALSE),
  assumption_check_pairwise_energy       = jaspNg::opt_bool(default = FALSE),
  means_and_sd                           = jaspNg::opt_bool(default = FALSE),
  cross_products                         = jaspNg::opt_bool(default = FALSE),
  na_action                              = jaspNg::opt_enum(c("pairwise", "listwise"), default = "pairwise")
)

.mc_pair_core_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(xv, yv, Zv, method) {
  n <- length(xv)
  r_val <- NA_real_; cov_val <- NA_real_; fish_z <- NA_real_
  p_map <- list(two.sided = NA_real_, greater = NA_real_, less = NA_real_)
  if (n >= 3L && stats::sd(xv) > 0.0 && stats::sd(yv) > 0.0) {
    if (is.null(Zv)) {
      ct_two <- tryCatch(suppressWarnings(stats::cor.test(xv, yv, alternative = "two.sided", method = method)), error = function(e) NULL)
      if (!is.null(ct_two)) {
        r_val <- unname(as.numeric(ct_two$estimate))
        p_map$two.sided <- as.numeric(ct_two$p.value)
        ct_gt <- tryCatch(suppressWarnings(stats::cor.test(xv, yv, alternative = "greater", method = method)), error = function(e) NULL)
        ct_lt <- tryCatch(suppressWarnings(stats::cor.test(xv, yv, alternative = "less", method = method)), error = function(e) NULL)
        if (!is.null(ct_gt)) p_map$greater <- as.numeric(ct_gt$p.value)
        if (!is.null(ct_lt)) p_map$less <- as.numeric(ct_lt$p.value)
      }
      if (identical(method, "pearson")) {
        cov_val <- jaspStatsNg::js_safe_cov_pair(xv, yv)
        fish_z <- if (is.finite(r_val) && abs(r_val) < 1.0) atanh(r_val) else NA_real_
      }
    } else {
      pc <- .pcor_test_pure(xv, yv, Zv, method = method)
      r_val <- pc$estimate
      p_map$two.sided <- pc$p_two
      p_map$greater   <- pc$p_gt
      p_map$less      <- pc$p_lt
      if (identical(method, "pearson")) {
        cov_val <- jaspStatsNg::js_safe_cov_pair(xv, yv)
        fish_z <- if (is.finite(r_val) && abs(r_val) < 1.0) atanh(r_val) else NA_real_
      }
    }
  }
  list(n = as.integer(n), r = r_val, p = p_map, cov = cov_val, effect_size = fish_z)
}

.boot_cor_stat_pearson <- function(d, idx) {
  jaspNg::jasp_check_cancelled()
  suppressWarnings(stats::cor(d[idx, 1L], d[idx, 2L], method = "pearson"))
}
.boot_cor_stat_spearman <- function(d, idx) {
  jaspNg::jasp_check_cancelled()
  suppressWarnings(stats::cor(d[idx, 1L], d[idx, 2L], method = "spearman"))
}
.boot_cor_stat_kendall <- function(d, idx) {
  jaspNg::jasp_check_cancelled()
  suppressWarnings(stats::cor(d[idx, 1L], d[idx, 2L], method = "kendall"))
}

.mc_boot_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(xv, yv, method, boot_samples) {
  if (length(xv) < 4L) return(NULL)
  stat_fn <- switch(method,
    pearson  = .boot_cor_stat_pearson,
    spearman = .boot_cor_stat_spearman,
    kendall  = .boot_cor_stat_kendall
  )
  dat_b <- cbind(xv, yv)
  jaspNg::jasp_with_seed(1L, {
    .with_null_device(tryCatch(
      boot::boot(data = dat_b, statistic = stat_fn, R = as.integer(boot_samples), parallel = "no", ncpus = 1L),
      error = function(e) NULL
    ))
  })
}

.mc_boot_ci <- function(b_res, ci_level) {
  if (is.null(b_res)) return(c(lower = NA_real_, upper = NA_real_))
  ci_b <- tryCatch(
    .with_null_device(suppressWarnings(boot::boot.ci(b_res, conf = ci_level, type = c("bca", "perc")))),
    error = function(e) NULL
  )
  if (!is.null(ci_b$bca) && length(ci_b$bca) >= 5L) {
    c(lower = as.numeric(ci_b$bca[4L]), upper = as.numeric(ci_b$bca[5L]))
  } else if (!is.null(ci_b$percent) && length(ci_b$percent) >= 5L) {
    c(lower = as.numeric(ci_b$percent[4L]), upper = as.numeric(ci_b$percent[5L]))
  } else {
    c(lower = NA_real_, upper = NA_real_)
  }
}

.mc_ci_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(r, n, x, y, method, ci_level, alt_r) {
    jaspStatsNg::js_correlation_ci(
      r = r, n = n, x = x, y = y, method = method, ci_level = ci_level, alternative = alt_r
    )
  }

.mc_energy_test_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(mat, B = 150L) {
  mat <- as.matrix(mat)
  mat <- mat[stats::complete.cases(mat), , drop = FALSE]
  ok_fin <- apply(mat, 1L, function(r) all(is.finite(r)))
  mat <- mat[ok_fin, , drop = FALSE]
  n <- nrow(mat); d <- ncol(mat)
  if (n < 5L || d < 1L) return(list(statistic = NA_real_, p.value = NA_real_))
  sds <- apply(mat, 2L, stats::sd)
  if (any(!is.finite(sds)) || any(sds <= 0.0)) return(list(statistic = NA_real_, p.value = NA_real_))
  if (max(sds) > 1e3 || min(sds) < 1e-3) {
    mat <- sweep(sweep(mat, 2L, colMeans(mat), "-"), 2L, sds, "/")
  }
  S <- stats::cov(mat)
  eig <- eigen(0.5 * (S + t(S)), symmetric = TRUE)
  if (any(!is.finite(eig$values)) || any(eig$values <= 1e-10)) return(list(statistic = NA_real_, p.value = NA_real_))
  inv_sqrt <- eig$vectors %*% diag(1.0 / sqrt(eig$values), nrow = d) %*% t(eig$vectors)
  z <- sweep(mat, 2L, colMeans(mat), "-") %*% inv_sqrt
  stat_fn <- function(Z) {
    dm <- as.matrix(stats::dist(Z))
    t1 <- mean(dm)
    rz <- matrix(stats::rnorm(nrow(Z) * ncol(Z)), nrow = nrow(Z))
    t2 <- mean(as.matrix(stats::dist(rbind(Z, rz)))[seq_len(nrow(Z)), nrow(Z) + seq_len(nrow(Z))])
    n * (2.0 * t2 - t1)
  }
  jaspNg::jasp_with_seed(1L, {
    obs <- stat_fn(z)
    reps <- vapply(seq_len(B), function(b) {
      jaspNg::jasp_check_cancelled()
      stat_fn(matrix(stats::rnorm(n * d), nrow = n, ncol = d))
    }, numeric(1L))
    list(statistic = as.numeric(obs), p.value = as.numeric((1.0 + sum(reps >= obs)) / (B + 1.0)))
  })
}

#' Correlation Matrix & Pairwise Tests (`multipleCorrelations`).
#' @export
multipleCorrelations <- jaspNg::jasp_analysis(
  "multipleCorrelations",
  options    = MultipleCorrelationsOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  vars <- unique(opts$variables[nzchar(opts$variables)])
  p_vars <- setdiff(unique(opts$partial_out_variables[nzchar(opts$partial_out_variables)]), vars)
  all_cols <- c(vars, p_vars)

  if (length(vars) < 2L || !.has_cols(data, all_cols)) {
    return(report)
  }

  methods <- character(0)
  if (isTRUE(opts$pearson))        methods <- c(methods, "pearson")
  if (isTRUE(opts$spearman))       methods <- c(methods, "spearman")
  if (isTRUE(opts$kendalls_tau_b)) methods <- c(methods, "kendall")
  if (length(methods) == 0L) {
    report$callout("noMethod", "Please select at least one correlation coefficient (Pearson, Spearman, or Kendall).", level = "info")
    return(report)
  }

  df_all <- data$select(all_cols)$to_data_frame(include_row_id = TRUE)
  rids_all <- as.integer(df_all[["__row_id"]])
  df_mat <- as.data.frame(lapply(vars, function(v) as.numeric(df_all[[v]])), stringsAsFactors = FALSE)
  names(df_mat) <- paste0("v", seq_along(vars))

  has_partial <- length(p_vars) > 0L
  Z_mat <- if (has_partial) {
    zm <- as.data.frame(lapply(p_vars, function(v) as.numeric(df_all[[v]])), stringsAsFactors = FALSE)
    names(zm) <- paste0("z", seq_along(p_vars))
    zm
  } else NULL

  p <- length(vars)
  disp_vars <- vapply(vars, function(v) .disp(data, v), character(1L), USE.NAMES = FALSE)
  disp_pvars <- if (has_partial) vapply(p_vars, function(v) .disp(data, v), character(1L), USE.NAMES = FALSE) else character(0)
  alt_r <- .r_alt(opts$alternative)

  df_work <- df_mat
  Z_work  <- Z_mat
  if (identical(opts$na_action, "listwise")) {
    all_ok <- if (is.null(Z_work)) stats::complete.cases(df_work) else stats::complete.cases(df_work, Z_work)
    df_work <- df_work[all_ok, , drop = FALSE]
    if (!is.null(Z_work)) Z_work <- Z_work[all_ok, , drop = FALSE]
  }

  # Loop OUTSIDE per-(pair, method) step for clean CAS granularity
  core <- list()
  ci_res <- if (isTRUE(opts$ci)) list() else NULL
  for (i in seq_len(p - 1L)) {
    for (j in (i + 1L):p) {
      jaspNg::jasp_check_cancelled()
      key <- paste0(i, ":", j)
      if (is.null(Z_work)) {
        ok <- stats::complete.cases(df_work[[i]], df_work[[j]])
        xv <- as.numeric(df_work[[i]][ok])
        yv <- as.numeric(df_work[[j]][ok])
        Zv <- NULL
      } else {
        ok <- stats::complete.cases(df_work[[i]], df_work[[j]], Z_work)
        xv <- as.numeric(df_work[[i]][ok])
        yv <- as.numeric(df_work[[j]][ok])
        Zv <- as.matrix(Z_work[ok, , drop = FALSE])
      }
      n_ij <- length(xv)
      rec_methods <- list()
      ci_methods  <- list()
      for (m in methods) {
        jaspNg::jasp_check_cancelled()
        cm <- .mc_pair_core_step(xv = xv, yv = yv, Zv = Zv, method = m)
        p_sel <- cm$p[[alt_r]]
        rec_methods[[m]] <- list(
          r = cm$r, p = p_sel, vsmpr = .vovk_sellke_mpr(p_sel),
          cov = cm$cov, effect_size = cm$effect_size
        )
        if (isTRUE(opts$ci)) {
          if (isTRUE(opts$ci_bootstrap) && n_ij >= 4L) {
            b_res <- .mc_boot_step(xv = xv, yv = yv, method = m, boot_samples = as.integer(opts$ci_bootstrap_samples))
            ci_methods[[m]] <- .mc_boot_ci(b_res, opts$ci_level)
          } else if (!has_partial) {
            ci_methods[[m]] <- .mc_ci_step(
              r = cm$r, n = cm$n,
              x = if (identical(m, "kendall")) xv else NULL,
              y = if (identical(m, "kendall")) yv else NULL,
              method = m, ci_level = opts$ci_level, alt_r = alt_r
            )
          } else {
            ci_methods[[m]] <- c(lower = NA_real_, upper = NA_real_)
          }
        }
      }
      core[[key]] <- list(n = as.integer(n_ij), methods = rec_methods)
      if (isTRUE(opts$ci)) ci_res[[key]] <- ci_methods
    }
  }

  method_lbls <- c(pearson = "Pearson", spearman = "Spearman", kendall = "Kendall")
  r_sym       <- c(pearson = "r", spearman = "rho", kendall = "tau B")
  r_title     <- c(pearson = "Pearson's r", spearman = "Spearman's rho", kendall = "Kendall's tau B")
  ci_pct      <- .fmt_ci_pct(opts$ci_level)
  tbl_title   <- if (has_partial) {
    sprintf("Partial Correlations (conditioning on %s)", paste(disp_pvars, collapse = ", "))
  } else if (length(methods) == 1L) {
    paste0(method_lbls[[methods]], "'s Correlations")
  } else {
    "Correlation Table"
  }

  flag_fn <- if (isTRUE(opts$significance_flagged)) {
    "Significance levels (* p < .05, ** p < .01, *** p < .001) apply where p < alpha."
  } else NULL

  if (isTRUE(opts$pairwise_display)) {
    cols <- list(
      jaspNg::jasp_col("variable1", "Variable", "string"),
      jaspNg::jasp_col("separator", "", "string"),
      jaspNg::jasp_col("variable2", "Variable", "string")
    )
    if (isTRUE(opts$sample_size)) {
      cols[[length(cols) + 1L]] <- jaspNg::jasp_col("sample.size", "n", "int")
    }
    for (m in methods) {
      over_m <- if (length(methods) > 1L) method_lbls[[m]] else NULL
      cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(m, "_estimate"), r_title[[m]], "number", overtitle = over_m)
      if (isTRUE(opts$significance_report)) {
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(m, "_p.value"), "p", "pvalue", overtitle = over_m)
      }
      if (isTRUE(opts$vovk_sellke)) {
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(m, "_vsmpr"), "VS-MPR", "number", overtitle = over_m)
      }
      if (isTRUE(opts$ci)) {
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(m, "_lower.ci"), sprintf("Lower %s%% CI", ci_pct), "number", overtitle = over_m)
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(m, "_upper.ci"), sprintf("Upper %s%% CI", ci_pct), "number", overtitle = over_m)
      }
      if (isTRUE(opts$effect_size) && identical(m, "pearson")) {
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(m, "_effectSize"), "Fisher's z", "number", overtitle = over_m)
      }
      if (isTRUE(opts$covariance) && identical(m, "pearson")) {
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(m, "_cov"), "Covariance", "number", overtitle = over_m)
      }
    }

    rows <- list()
    for (i in seq_len(p - 1L)) {
      for (j in (i + 1L):p) {
        key <- paste0(i, ":", j)
        rec <- core[[key]]
        row <- list(variable1 = disp_vars[i], separator = "-", variable2 = disp_vars[j])
        if (isTRUE(opts$sample_size)) row$sample.size <- rec$n
        for (m in methods) {
          mr <- rec$methods[[m]]
          row[[paste0(m, "_estimate")]] <- mr$r
          if (isTRUE(opts$significance_report)) row[[paste0(m, "_p.value")]] <- mr$p
          if (isTRUE(opts$vovk_sellke)) row[[paste0(m, "_vsmpr")]] <- mr$vsmpr
          if (isTRUE(opts$ci)) {
            row[[paste0(m, "_lower.ci")]] <- ci_res[[key]][[m]][["lower"]]
            row[[paste0(m, "_upper.ci")]] <- ci_res[[key]][[m]][["upper"]]
          }
          if (isTRUE(opts$effect_size) && identical(m, "pearson")) row[[paste0(m, "_effectSize")]] <- mr$effect_size
          if (isTRUE(opts$covariance) && identical(m, "pearson"))  row[[paste0(m, "_cov")]] <- mr$cov
        }
        rows[[length(rows) + 1L]] <- row
      }
    }
    report$table("mainTable", tbl_title, columns = cols, rows = rows, footnotes = flag_fn)
  } else {
    cols <- list(jaspNg::jasp_col("var1", "Variable", "string"))
    for (j in seq_len(p)) {
      vj <- paste0("v", j); ov_j <- disp_vars[j]
      if (isTRUE(opts$sample_size)) {
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(vj, "_sample.size"), "n", "int", overtitle = ov_j)
      }
      for (m in methods) {
        cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(vj, "_", m, "_estimate"), r_title[[m]], "number", overtitle = ov_j)
        if (isTRUE(opts$significance_report)) {
          cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(vj, "_", m, "_p.value"), "p", "pvalue", overtitle = ov_j)
        }
        if (isTRUE(opts$vovk_sellke)) {
          cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(vj, "_", m, "_vsmpr"), "VS-MPR", "number", overtitle = ov_j)
        }
        if (isTRUE(opts$ci)) {
          cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(vj, "_", m, "_lower.ci"), "Lower CI", "number", overtitle = ov_j)
          cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(vj, "_", m, "_upper.ci"), "Upper CI", "number", overtitle = ov_j)
        }
        if (isTRUE(opts$effect_size) && identical(m, "pearson")) {
          cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(vj, "_", m, "_effectSize"), "Fisher's z", "number", overtitle = ov_j)
        }
        if (isTRUE(opts$covariance) && identical(m, "pearson")) {
          cols[[length(cols) + 1L]] <- jaspNg::jasp_col(paste0(vj, "_", m, "_cov"), "Covariance", "number", overtitle = ov_j)
        }
      }
    }

    rows <- list()
    for (i in seq_len(p)) {
      row <- list(var1 = disp_vars[i])
      for (j in seq_len(p)) {
        vj <- paste0("v", j)
        if (j <= i) {
          if (isTRUE(opts$sample_size)) row[[paste0(vj, "_sample.size")]] <- NA_integer_
          for (m in methods) {
            row[[paste0(vj, "_", m, "_estimate")]] <- NA_real_
            if (isTRUE(opts$significance_report)) row[[paste0(vj, "_", m, "_p.value")]] <- NA_real_
            if (isTRUE(opts$vovk_sellke)) row[[paste0(vj, "_", m, "_vsmpr")]] <- NA_real_
            if (isTRUE(opts$ci)) {
              row[[paste0(vj, "_", m, "_lower.ci")]] <- NA_real_
              row[[paste0(vj, "_", m, "_upper.ci")]] <- NA_real_
            }
            if (isTRUE(opts$effect_size) && identical(m, "pearson")) row[[paste0(vj, "_", m, "_effectSize")]] <- NA_real_
            if (isTRUE(opts$covariance) && identical(m, "pearson"))  row[[paste0(vj, "_", m, "_cov")]] <- NA_real_
          }
        } else {
          key <- paste0(i, ":", j)
          rec <- core[[key]]
          if (isTRUE(opts$sample_size)) row[[paste0(vj, "_sample.size")]] <- rec$n
          for (m in methods) {
            mr <- rec$methods[[m]]
            row[[paste0(vj, "_", m, "_estimate")]] <- mr$r
            if (isTRUE(opts$significance_report)) row[[paste0(vj, "_", m, "_p.value")]] <- mr$p
            if (isTRUE(opts$vovk_sellke)) row[[paste0(vj, "_", m, "_vsmpr")]] <- mr$vsmpr
            if (isTRUE(opts$ci)) {
              row[[paste0(vj, "_", m, "_lower.ci")]] <- ci_res[[key]][[m]][["lower"]]
              row[[paste0(vj, "_", m, "_upper.ci")]] <- ci_res[[key]][[m]][["upper"]]
            }
            if (isTRUE(opts$effect_size) && identical(m, "pearson")) row[[paste0(vj, "_", m, "_effectSize")]] <- mr$effect_size
            if (isTRUE(opts$covariance) && identical(m, "pearson"))  row[[paste0(vj, "_", m, "_cov")]] <- mr$cov
          }
        }
      }
      rows[[length(rows) + 1L]] <- row
    }
    report$table("mainTable", tbl_title, columns = cols, rows = rows, footnotes = flag_fn)
  }

  # Optional Means & SDs
  if (isTRUE(opts$means_and_sd)) {
    d_rows <- lapply(seq_along(all_cols), function(k) {
      vals <- as.numeric(df_all[[all_cols[k]]])
      dv <- .vec_descriptives(vals)
      list(var = .disp(data, all_cols[k]), N = dv$n, mean = dv$mean, SD = dv$sd, SE = dv$se)
    })
    report$table("descriptivesTable", "Descriptives", columns = list(
      jaspNg::jasp_col("var", "Variable", "string"),
      jaspNg::jasp_col("N", "N", "int"),
      jaspNg::jasp_col("mean", "Mean", "number"),
      jaspNg::jasp_col("SD", "SD", "number"),
      jaspNg::jasp_col("SE", "SE", "number")
    ), rows = d_rows)
  }

  # Optional Cross-Products
  if (isTRUE(opts$cross_products)) {
    cp_rows <- list()
    for (i in seq_len(p)) {
      for (j in i:p) {
        ok <- stats::complete.cases(df_mat[[i]], df_mat[[j]])
        xv <- df_mat[[i]][ok]; yv <- df_mat[[j]][ok]
        n_ij <- length(xv)
        cp_val <- if (n_ij > 0L) sum((xv - mean(xv)) * (yv - mean(yv))) else NA_real_
        cv_val <- if (n_ij > 1L) cp_val / (n_ij - 1.0) else NA_real_
        cp_rows[[length(cp_rows) + 1L]] <- list(
          variable1 = disp_vars[i], variable2 = disp_vars[j],
          n = as.integer(n_ij), ss_cp = cp_val, cov = cv_val
        )
      }
    }
    report$table("crossProductsTable", "Cross-Product Deviations and Covariances", columns = list(
      jaspNg::jasp_col("variable1", "Variable 1", "string"),
      jaspNg::jasp_col("variable2", "Variable 2", "string"),
      jaspNg::jasp_col("n", "n", "int"),
      jaspNg::jasp_col("ss_cp", "Cross-products", "number"),
      jaspNg::jasp_col("cov", "Covariance", "number")
    ), rows = cp_rows)
  }

  # Multivariate normality assumptions
  if (isTRUE(opts$assumption_check_multivariate_shapiro) ||
      isTRUE(opts$assumption_check_multivariate_royston) ||
      isTRUE(opts$assumption_check_multivariate_mardia) ||
      isTRUE(opts$assumption_check_multivariate_energy)) {
    mv_mat <- as.matrix(df_mat[stats::complete.cases(df_mat), , drop = FALSE])
    mv_rows <- list()
    if (isTRUE(opts$assumption_check_multivariate_shapiro)) {
      st <- jaspStatsNg::js_multivariate_shapiro(mv_mat)
      mv_rows[[length(mv_rows) + 1L]] <- list(test = "Shapiro-Wilk", statistic = st$statistic, p = st$p.value)
    }
    if (isTRUE(opts$assumption_check_multivariate_royston)) {
      rt <- jaspStatsNg::js_royston_test(mv_mat)
      mv_rows[[length(mv_rows) + 1L]] <- list(test = "Royston", statistic = rt$statistic, p = rt$p.value)
    }
    if (isTRUE(opts$assumption_check_multivariate_mardia)) {
      mt <- jaspStatsNg::js_mardia_test(mv_mat, ddof = 0L)
      mv_rows[[length(mv_rows) + 1L]] <- list(test = "Mardia Skewness", statistic = mt$skew_stat, p = mt$skew_p)
      mv_rows[[length(mv_rows) + 1L]] <- list(test = "Mardia Kurtosis", statistic = mt$kurt_stat, p = mt$kurt_p)
    }
    if (isTRUE(opts$assumption_check_multivariate_energy)) {
      et <- .mc_energy_test_step(mv_mat)
      mv_rows[[length(mv_rows) + 1L]] <- list(test = "Energy", statistic = et$statistic, p = et$p.value)
    }
    report$table("multivariateAssumptionsTable", "Multivariate Normality Tests", columns = list(
      jaspNg::jasp_col("test", "Test", "string"),
      jaspNg::jasp_col("statistic", "Statistic", "number"),
      jaspNg::jasp_col("p", "p", "pvalue")
    ), rows = mv_rows)
  }

  # Pairwise normality assumptions
  if (isTRUE(opts$assumption_check_pairwise_shapiro) ||
      isTRUE(opts$assumption_check_pairwise_royston) ||
      isTRUE(opts$assumption_check_pairwise_mardia) ||
      isTRUE(opts$assumption_check_pairwise_energy)) {
    pw_rows <- list()
    for (i in seq_len(p - 1L)) {
      for (j in (i + 1L):p) {
        pm <- cbind(df_mat[[i]], df_mat[[j]])
        pm <- pm[stats::complete.cases(pm), , drop = FALSE]
        pair_lbl <- sprintf("%s - %s", disp_vars[i], disp_vars[j])
        if (isTRUE(opts$assumption_check_pairwise_shapiro)) {
          st <- jaspStatsNg::js_multivariate_shapiro(pm)
          pw_rows[[length(pw_rows) + 1L]] <- list(pair = pair_lbl, test = "Shapiro-Wilk", statistic = st$statistic, p = st$p.value)
        }
        if (isTRUE(opts$assumption_check_pairwise_royston)) {
          rt <- jaspStatsNg::js_royston_test(pm)
          pw_rows[[length(pw_rows) + 1L]] <- list(pair = pair_lbl, test = "Royston", statistic = rt$statistic, p = rt$p.value)
        }
        if (isTRUE(opts$assumption_check_pairwise_mardia)) {
          mt <- jaspStatsNg::js_mardia_test(pm, ddof = 0L)
          pw_rows[[length(pw_rows) + 1L]] <- list(pair = pair_lbl, test = "Mardia Skewness", statistic = mt$skew_stat, p = mt$skew_p)
          pw_rows[[length(pw_rows) + 1L]] <- list(pair = pair_lbl, test = "Mardia Kurtosis", statistic = mt$kurt_stat, p = mt$kurt_p)
        }
        if (isTRUE(opts$assumption_check_pairwise_energy)) {
          et <- .mc_energy_test_step(pm)
          pw_rows[[length(pw_rows) + 1L]] <- list(pair = pair_lbl, test = "Energy", statistic = et$statistic, p = et$p.value)
        }
      }
    }
    report$table("pairwiseAssumptionsTable", "Pairwise Normality Tests", columns = list(
      jaspNg::jasp_col("pair", "Variable Pair", "string"),
      jaspNg::jasp_col("test", "Test", "string"),
      jaspNg::jasp_col("statistic", "Statistic", "number"),
      jaspNg::jasp_col("p", "p", "pvalue")
    ), rows = pw_rows)
  }

  # Scatter plots (pairwise or matrix grid)
  if (isTRUE(opts$scatter_plot)) {
    if (p == 2L || isTRUE(opts$pairwise_display)) {
      listwise_ok <- if (identical(opts$na_action, "listwise")) {
        if (has_partial) stats::complete.cases(df_mat, Z_mat) else stats::complete.cases(df_mat)
      } else NULL
      for (i in seq_len(p - 1L)) {
        for (j in (i + 1L):p) {
          ok <- if (!is.null(listwise_ok)) {
            listwise_ok
          } else if (has_partial) {
            stats::complete.cases(df_mat[[i]], df_mat[[j]], Z_mat)
          } else {
            stats::complete.cases(df_mat[[i]], df_mat[[j]])
          }
          if (sum(ok) < 2L) next
          xv <- as.numeric(df_mat[[i]][ok])
          yv <- as.numeric(df_mat[[j]][ok])
          if (has_partial) {
            X_z <- cbind(1.0, as.matrix(Z_mat[ok, , drop = FALSE]))
            xv <- as.numeric(stats::lm.fit(X_z, xv)$residuals)
            yv <- as.numeric(stats::lm.fit(X_z, yv)$residuals)
            xlbl <- paste0(disp_vars[i], " (Residuals)")
            ylbl <- paste0(disp_vars[j], " (Residuals)")
          } else {
            xlbl <- disp_vars[i]
            ylbl <- disp_vars[j]
          }
          sp <- .plot_scatter_with_pi(
            x          = xv,
            y          = yv,
            row_ids    = rids_all[ok],
            x_label    = xlbl,
            y_label    = ylbl,
            regression = TRUE,
            show_ci    = isTRUE(opts$scatter_plot_ci),
            ci_level   = opts$scatter_plot_ci_level,
            show_pi    = isTRUE(opts$scatter_plot_prediction_interval),
            pi_level   = opts$scatter_plot_prediction_interval_level,
            marginal   = isTRUE(opts$scatter_plot_density),
            width      = 460L,
            height     = 340L
          )
          pid <- if (p == 2L) "scatterPlot" else sprintf("scatterPlot_%d_%d", i, j)
          if (!is.null(sp)) {
            report$plot(pid, sprintf("%s vs %s", disp_vars[i], disp_vars[j]), sp, width = 460L, height = 340L)
          }
        }
      }
    } else {
      m_first <- methods[1L]
      smat <- diag(1.0, p)
      ci_lo_mat <- if (isTRUE(opts$ci) && isTRUE(opts$scatter_plot_statistic)) matrix(NA_real_, p, p) else NULL
      ci_hi_mat <- if (isTRUE(opts$ci) && isTRUE(opts$scatter_plot_statistic)) matrix(NA_real_, p, p) else NULL
      for (i in seq_len(p - 1L)) {
        for (j in (i + 1L):p) {
          key <- paste0(i, ":", j)
          r_ij <- core[[key]]$methods[[m_first]]$r
          smat[i, j] <- r_ij; smat[j, i] <- r_ij
          if (!is.null(ci_lo_mat)) {
            ci_lo_mat[i, j] <- ci_res[[key]][[m_first]][["lower"]]; ci_lo_mat[j, i] <- ci_lo_mat[i, j]
            ci_hi_mat[i, j] <- ci_res[[key]][[m_first]][["upper"]]; ci_hi_mat[j, i] <- ci_hi_mat[i, j]
          }
        }
      }
      grid_df <- df_mat
      grid_lbls <- disp_vars
      if (has_partial) {
        ok_all <- stats::complete.cases(df_mat, Z_mat)
        if (sum(ok_all) >= 3L) {
          X_z <- cbind(1.0, as.matrix(Z_mat[ok_all, , drop = FALSE]))
          grid_df <- as.data.frame(lapply(df_mat[ok_all, , drop = FALSE], function(col) {
            as.numeric(stats::lm.fit(X_z, as.numeric(col))$residuals)
          }))
          grid_lbls <- paste0(disp_vars, " (Residuals)")
        }
      }
      grid_sp <- jaspGraphsNg::jg_correlation_matrix_grid(
        columns      = grid_df,
        var_labels   = grid_lbls,
        show_density = isTRUE(opts$scatter_plot_density),
        stat_mat     = if (isTRUE(opts$scatter_plot_statistic)) smat else NULL,
        stat_prefix  = r_sym[[m_first]],
        ci_lower_mat = ci_lo_mat,
        ci_upper_mat = ci_hi_mat,
        cell_size    = 145L
      )
      if (!is.null(grid_sp)) {
        report$plot("scatterPlot", "Correlation Matrix Plot", grid_sp, width = 480L, height = 440L)
      }
    }
  }

  # Heatmap plot(s)
  if (isTRUE(opts$heatmap_plot)) {
    for (m in methods) {
      cmat <- diag(1.0, p)
      for (i in seq_len(p - 1L)) {
        for (j in (i + 1L):p) {
          r_ij <- core[[paste0(i, ":", j)]]$methods[[m]]$r
          cmat[i, j] <- r_ij; cmat[j, i] <- r_ij
        }
      }
      hm <- .plot_cor_heatmap(cmat, disp_vars, method_label = r_title[[m]], width = 440L, height = 360L)
      if (!is.null(hm)) {
        report$plot(paste0("heatmap_", m), sprintf("Heatmap: %s", r_title[[m]]), hm, width = 440L, height = 360L)
      }
    }
  }

  report
}
