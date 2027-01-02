# Classical Variance Tests: `singleVariance`, `multipleVariances`.
# Hybrid `requiresData: false` analyses using `input_mode = "multi"` so BOTH
# empty datasets (`list()`) AND open D11-encoded datasets work seamlessly.
# Uses `stats` (`var.test`, `bartlett.test`, `uniroot`, `pchisq`, `qchisq`),
# `boot::boot` (`parallel = "no"`, `ncpus = 1L`), `jaspNg`, `jaspStatsNg`, and `jaspGraphsNg`.

# =============================================================================
# Shared variance CI, Bonett, and bootstrap helpers
# =============================================================================

.synthetic_sample_sv <- function(n, variance) {
  z <- seq_len(n) - (n + 1.0) / 2.0
  z / stats::sd(z) * sqrt(variance)
}

.eff_var_ci_method <- function(input_type, ci_method) {
  if (identical(input_type, "rawData")) ci_method else "chiSquare"
}

.two_sided_pval_sv <- function(stat, df) {
  mode <- df - 2.0
  if (mode <= 0.0) return(as.numeric(stats::pchisq(stat, df, lower.tail = FALSE)))
  if (stat == mode) return(1.0)
  log_dens_diff <- function(u) (df / 2.0 - 1.0) * (u - log(stat)) - (exp(u) - stat) / 2.0
  if (stat > mode) {
    u <- stats::uniroot(log_dens_diff, c(log(mode) - 1.0, log(mode)), extendInt = "upX", tol = 1e-12)$root
    p <- stats::pchisq(stat, df, lower.tail = FALSE) + stats::pchisq(exp(u), df)
  } else {
    u <- stats::uniroot(log_dens_diff, c(log(mode), log(mode) + 1.0), extendInt = "downX", tol = 1e-12)$root
    p <- stats::pchisq(stat, df) + stats::pchisq(exp(u), df, lower.tail = FALSE)
  }
  min(1.0, as.numeric(p))
}

.chi_square_var_ci <- function(variance, df, conf_level, alt_r = "two.sided") {
  ci <- switch(alt_r,
    two.sided = df * variance / c(
      stats::qchisq((1.0 - conf_level) / 2.0, df, lower.tail = FALSE),
      stats::qchisq((1.0 - conf_level) / 2.0, df)
    ),
    greater = c(df * variance / stats::qchisq(1.0 - conf_level, df, lower.tail = FALSE), Inf),
    less    = c(0.0, df * variance / stats::qchisq(1.0 - conf_level, df))
  )
  list(lower = as.numeric(ci[1L]), upper = as.numeric(ci[2L]), error = NULL)
}

.bonett_var_ci <- function(x, conf_level, alt_r = "two.sided") {
  n <- length(x)
  if (n < 4L) {
    return(list(lower = NA_real_, upper = NA_real_,
                error = "Bonett confidence interval requires at least 4 observations."))
  }
  eff_conf <- if (identical(alt_r, "two.sided")) conf_level else 1.0 - 2.0 * (1.0 - conf_level)
  z <- stats::qnorm(1.0 - (1.0 - eff_conf) / 2.0)
  if (n <= z) {
    return(list(lower = NA_real_, upper = NA_real_,
                error = "Sample size is too small for Bonett confidence interval."))
  }
  correction <- n / (n - z)
  estimate <- jaspStatsNg::js_safe_var(x)
  if (!is.finite(estimate) || estimate <= 0.0) {
    return(list(lower = NA_real_, upper = NA_real_,
                error = "Bonett confidence interval requires positive sample variance."))
  }
  trimmed_mean <- if (n == 4L) stats::median(x) else mean(x, trim = 1.0 / (2.0 * sqrt(n - 4.0)))
  ss2 <- sum((x - jaspStatsNg::js_safe_mean(x))^2)
  kurtosis <- n * sum((x - trimmed_mean)^4) / (ss2^2)
  inner <- (kurtosis - (n - 3.0) / n) / (n - 1.0)
  if (!is.finite(inner) || inner < 0.0) {
    return(list(lower = NA_real_, upper = NA_real_,
                error = "Bonett confidence interval could not be computed."))
  }
  ci <- exp(jaspStatsNg::js_z_ci(log(correction * estimate), correction * sqrt(inner),
                                 ci_level = conf_level, alternative = alt_r))
  list(lower = as.numeric(ci[1L]), upper = as.numeric(ci[2L]), error = NULL)
}

# Top-level statistic function for boot::boot (no large closure env captured)
.boot_var_statistic <- function(data, indices) {
  jaspNg::jasp_check_cancelled()
  stats::var(data[indices])
}

.boot_var_resamples_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(x, R, set_seed, seed) {
    seed_arg <- if (isTRUE(set_seed)) as.integer(seed) else NULL
    jaspNg::jasp_with_optional_seed(isTRUE(set_seed), seed_arg, {
      jaspNg::jasp_with_sandbox_guards(
        boot::boot(
          data      = as.numeric(x),
          statistic = .boot_var_statistic,
          R         = as.integer(R),
          parallel  = "no",
          ncpus     = 1L
        ),
        single_core = TRUE,
        null_device = TRUE
      )
    })
  }

.boot_var_ci_from_resamples <- function(resamples, conf_level, alt_r = "two.sided") {
  eff_conf <- if (identical(alt_r, "two.sided")) conf_level else 1.0 - 2.0 * (1.0 - conf_level)
  ci_obj <- tryCatch(
    jaspNg::jasp_with_sandbox_guards(
      boot::boot.ci(resamples, conf = eff_conf, type = "bca"),
      single_core       = TRUE,
      null_device       = TRUE,
      suppress_warnings = TRUE
    ),
    error = function(e) list(error = .clean_err_msg(e))
  )
  if (!is.null(ci_obj$error)) return(list(lower = NA_real_, upper = NA_real_, error = ci_obj$error))
  if (is.null(ci_obj$bca) || length(ci_obj$bca) < 5L) {
    return(list(lower = NA_real_, upper = NA_real_, error = "BCa bootstrap confidence interval could not be computed."))
  }
  lo <- if (identical(alt_r, "less")) 0.0 else as.numeric(ci_obj$bca[4L])
  hi <- if (identical(alt_r, "greater")) Inf else as.numeric(ci_obj$bca[5L])
  list(lower = lo, upper = hi, error = NULL)
}

.compute_var_ci <- function(x, variance, n, eff_method, conf_level, alt_r, boot_samples, set_seed, seed) {
  if (identical(eff_method, "chiSquare") || is.null(x)) {
    return(.chi_square_var_ci(variance, n - 1L, conf_level, alt_r))
  }
  if (identical(eff_method, "bonett")) return(.bonett_var_ci(x, conf_level, alt_r))
  if (length(x) < 3L) {
    return(list(lower = NA_real_, upper = NA_real_,
                error = "Bootstrap confidence interval requires at least 3 observations."))
  }
  resamples <- .boot_var_resamples_step(x, R = as.integer(boot_samples), set_seed = isTRUE(set_seed),
                                        seed = if (isTRUE(set_seed)) as.integer(seed) else NULL)
  .boot_var_ci_from_resamples(resamples, conf_level, alt_r)
}

.sd_ci_from_var_ci <- function(ci) {
  conv <- function(v) if (is.finite(v)) sqrt(max(v, 0.0)) else if (is.infinite(v) && v > 0) Inf else NA_real_
  list(lower = conv(ci$lower), upper = conv(ci$upper), error = ci$error)
}

.var_ci_footnotes <- function(input_type, requested_method, boot_samples, min_n = Inf) {
  eff <- .eff_var_ci_method(input_type, requested_method)
  notes <- switch(eff,
    chiSquare = "Confidence intervals are \u03c7\u00b2 intervals.",
    bonett    = "Confidence intervals are based on Bonett's method.",
    bootstrap = sprintf("Confidence intervals are BCa bootstrap intervals based on %d replicates.", as.integer(boot_samples))
  )
  if (!identical(input_type, "rawData") && !identical(requested_method, "chiSquare")) {
    notes <- c(notes, "Bonett's method and the bootstrap require the raw observations, so the \u03c7\u00b2 interval is used for summarized data.")
  }
  if (identical(eff, "bootstrap") && is.finite(min_n) && min_n < 20) {
    notes <- c(notes, "Bootstrap intervals for a variance can under-cover in small samples; Bonett's interval is preferable here.")
  }
  notes
}

# ---- Bonett (2006) & Banga & Fox (2013) helpers for multipleVariances -------

.winsorized_components <- function(x) {
  n <- length(x)
  if (n < 4L) return(list(gamma = NaN, sum_d4 = NaN, var = NaN))
  g <- as.integer(floor(0.2 * n))
  xs <- sort(x)
  xw <- xs
  if (g > 0L) {
    xw[seq_len(g)] <- xs[g + 1L]
    xw[(n - g + 1L):n] <- xs[n - g]
  }
  m <- mean(xw)
  d2 <- sum((x - m)^2)
  d4 <- sum((x - m)^4)
  if (!is.finite(d2) || d2 == 0.0) return(list(gamma = NaN, sum_d4 = NaN, var = NaN))
  list(gamma = n * d4 / (d2^2) - 3.0, sum_d4 = d4, var = jaspStatsNg::js_safe_var(x))
}

.bonett_two_group_se <- function(n1, n2, k1, k2) {
  var1 <- k1$var; var2 <- k2$var
  if (!is.finite(var1) || !is.finite(var2) || var1 <= 0.0 || var2 <= 0.0) return(NA_real_)
  r1 <- (n1 - 3.0) / n1; r2 <- (n2 - 3.0) / n2
  pool_denom <- ((n1 - 1.0) * var1 + (n2 - 1.0) * var2)^2
  omega_p <- (n1 + n2) * (k1$sum_d4 + k2$sum_d4) / pool_denom
  se2 <- (omega_p - r1) / (n1 - 1.0) + (omega_p - r2) / (n2 - 1.0)
  if (!is.finite(se2) || se2 <= 0.0) NA_real_ else sqrt(se2)
}

.bonett_solve_alpha <- function(nn1, nn2, vv1, vv2, se) {
  if (nn1 == nn2) {
    return(as.numeric(stats::pnorm(log(vv1 / vv2) / se, lower.tail = FALSE)))
  }

  l_func <- function(z) {
    cz <- nn1 * (nn2 - z) / ((nn1 - z) * nn2)
    if (!is.finite(cz) || cz <= 0.0) return(NaN)
    log(cz * vv1 / vv2) - z * se
  }

  if (nn1 < nn2) {
    # Strictly convex on (-Inf, nn1); unique minimum at z_min = nn1 - u_min < nn1.
    d <- as.numeric(nn2 - nn1)
    u_min <- (2.0 * d / se) / (d + sqrt(d * d + 4.0 * d / se))
    hi <- as.numeric(nn1) - u_min
    f_hi <- l_func(hi)
    if (!is.finite(f_hi)) return(NA_real_)
    if (f_hi > 0.0) {
      # l_func(z) > 0 everywhere on (-Inf, nn1): extreme variance ratio -> asymptotic Wald tail
      return(as.numeric(stats::pnorm(log(vv1 / vv2) / se, lower.tail = FALSE)))
    }
    if (f_hi == 0.0) return(as.numeric(stats::pnorm(hi, lower.tail = FALSE)))
  } else {
    # nn1 > nn2: l_func(z) strictly decreases to -Inf as z -> nn2^-
    eps <- min(1e-6, 0.5 * as.numeric(nn2))
    min_eps <- max(1e-15, as.numeric(nn2) * 1e-12)
    hi <- as.numeric(nn2) - eps
    f_hi <- l_func(hi)
    while (is.finite(f_hi) && f_hi > 0.0 && eps > min_eps) {
      eps <- eps * 0.1
      hi <- as.numeric(nn2) - eps
      f_hi <- l_func(hi)
    }
    if (!is.finite(f_hi) || f_hi > 0.0) {
      return(as.numeric(stats::pnorm(log(vv1 / vv2) / se, lower.tail = FALSE)))
    }
    if (f_hi == 0.0) return(as.numeric(stats::pnorm(hi, lower.tail = FALSE)))
  }

  lo <- min(-20.0, hi - 1.0)
  found_lo <- FALSE
  for (iter in seq_len(30L)) {
    f_lo <- l_func(lo)
    if (is.finite(f_lo) && f_lo >= 0.0) {
      found_lo <- TRUE
      break
    }
    lo <- lo * 2.0
  }
  if (!found_lo) return(NA_real_)
  if (f_lo == 0.0) return(as.numeric(stats::pnorm(lo, lower.tail = FALSE)))

  z_root <- tryCatch(
    stats::uniroot(l_func, lower = lo, upper = hi, f.lower = f_lo, f.upper = f_hi, tol = 1e-12)$root,
    error = function(e) NA_real_
  )
  if (!is.finite(z_root)) return(NA_real_)
  as.numeric(stats::pnorm(z_root, lower.tail = FALSE))
}

.bonett_test_two_groups <- function(ns, sds, kurt_comps, var_label) {
  n1 <- ns[1L]; n2 <- ns[2L]
  v1 <- sds[1L]^2; v2 <- sds[2L]^2
  se <- .bonett_two_group_se(n1, n2, kurt_comps[[1L]], kurt_comps[[2L]])
  if (!is.finite(se)) {
    return(list(error = sprintf("Bonett's test could not be computed for variable %s.", var_label)))
  }
  statistic <- (log(v1 / v2) / se)^2

  alpha_l <- .bonett_solve_alpha(n1, n2, v1, v2, se)
  alpha_u <- .bonett_solve_alpha(n2, n1, v2, v1, se)
  if (!is.finite(alpha_l) || !is.finite(alpha_u)) {
    return(list(error = sprintf("Bonett's test could not be computed for variable %s.", var_label)))
  }
  p_val <- min(2.0 * min(alpha_l, alpha_u), 1.0)
  if (!is.finite(statistic) || !is.finite(p_val)) {
    return(list(error = sprintf("Bonett's test could not be computed for variable %s.", var_label)))
  }
  list(statistic = as.numeric(statistic), df = 1L, p.value = as.numeric(p_val), error = NULL)
}

.bonett_test_k_groups <- function(y, grp_chr, lvls, var_label) {
  groups <- lapply(lvls, function(lv) y[grp_chr == lv])
  k <- length(groups)
  ns <- vapply(groups, length, integer(1L))
  sds <- vapply(groups, jaspStatsNg::js_safe_std, numeric(1L))
  vars <- sds^2
  kurt_comps <- lapply(groups, .winsorized_components)
  gammas <- vapply(kurt_comps, `[[`, numeric(1L), "gamma")
  if (any(!is.finite(gammas)) || any(!is.finite(vars)) || any(vars <= 0.0)) {
    return(list(error = sprintf("Bonett's test could not be computed for variable %s.", var_label)))
  }
  if (k == 2L) return(.bonett_test_two_groups(ns, sds, kurt_comps, var_label))
  log_vars <- log(vars)
  asym_vars <- (gammas + 2.0) / (ns - 1.0)
  if (any(!is.finite(asym_vars)) || any(asym_vars <= 0.0)) {
    return(list(error = sprintf("Bonett's test could not be computed for variable %s.", var_label)))
  }
  ws <- 1.0 / asym_vars
  log_bar <- sum(ws * log_vars) / sum(ws)
  stat <- sum(ws * (log_vars - log_bar)^2)
  df <- as.integer(k - 1L)
  p_val <- stats::pchisq(stat, df = df, lower.tail = FALSE)
  if (!is.finite(stat) || !is.finite(p_val)) {
    return(list(error = sprintf("Bonett's test could not be computed for variable %s.", var_label)))
  }
  list(statistic = as.numeric(stat), df = df, p.value = as.numeric(p_val), error = NULL)
}

.bonett_ratio_ci <- function(y1, y2, conf_level) {
  n1 <- length(y1); n2 <- length(y2)
  if (n1 < 4L || n2 < 4L) {
    return(list(lower = NA_real_, upper = NA_real_,
                error = "Bonett CI requires at least 4 observations per group."))
  }
  k1 <- .winsorized_components(y1)
  k2 <- .winsorized_components(y2)
  se <- .bonett_two_group_se(n1, n2, k1, k2)
  z <- stats::qnorm(1.0 - (1.0 - conf_level) / 2.0)
  if (!is.finite(se) || n1 <= z || n2 <= z) {
    return(list(lower = NA_real_, upper = NA_real_, error = "Bonett CI could not be computed."))
  }
  c_low <- n1 * (n2 - z) / ((n1 - z) * n2)
  c_upp <- n2 * (n1 - z) / ((n2 - z) * n1)
  if (c_low <= 0.0 || c_upp <= 0.0) {
    return(list(lower = NA_real_, upper = NA_real_, error = "Bonett CI could not be computed."))
  }
  ratio <- k1$var / k2$var
  list(
    lower = as.numeric(c_low * ratio * exp(-z * se)),
    upper = as.numeric(ratio / c_upp * exp(z * se)),
    error = NULL
  )
}

# =============================================================================
# 9. Single Variance (`singleVariance`)
# =============================================================================

SingleVarianceOptions <- jaspNg::jasp_options(
  input_type        = jaspNg::opt_enum(c("rawData", "summarized"), default = "rawData"),
  dependent         = jaspNg::opt_vars(default = character(0)),
  sample_variance   = jaspNg::opt_number(default = 1.0, min = 0.0),
  sample_size       = jaspNg::opt_int(default = 2L, min = 2L),
  test_variance     = jaspNg::opt_number(default = 1.0, min = 0.0),
  alternative       = jaspNg::opt_enum(c("two.sided", "twoSided", "greater", "less"), default = "two.sided"),
  normality_test    = jaspNg::opt_bool(default = FALSE),
  qq_plot           = jaspNg::opt_bool(default = FALSE),
  var_estimate      = jaspNg::opt_bool(default = FALSE),
  variance_ci       = jaspNg::opt_bool(default = FALSE),
  sd_estimate       = jaspNg::opt_bool(default = FALSE),
  sd_ci             = jaspNg::opt_bool(default = FALSE),
  conf_level        = jaspNg::opt_ci(default = 0.95),
  ci_method         = jaspNg::opt_enum(c("chiSquare", "bonett", "bootstrap"), default = "chiSquare"),
  bootstrap_samples = jaspNg::opt_int(default = 1000L, min = 100L),
  set_seed          = jaspNg::opt_bool(default = FALSE),
  seed              = jaspNg::opt_int(default = 1L)
)

.sv_extract_col_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, col_name) {
  df <- view$to_data_frame(include_row_id = TRUE)
  rids <- df[["__row_id"]]
  x <- jaspNg::jasp_coerce_numeric(df[[col_name]], label = "Dependent variable",
                                   allow_na = TRUE, allow_inf = FALSE, option = "dependent")
  ok <- !is.na(x)
  xv <- x[ok]
  rv <- as.integer(rids[ok])
  var_x <- if (length(xv) > 1L) jaspStatsNg::js_safe_var(xv) else NA_real_
  if (length(xv) >= 2L && is.finite(var_x) && var_x == 0.0) {
    jaspNg::jasp_validation_error("Variable has zero variance.", option = "dependent")
  }
  list(x = xv, row_ids = rv, n = as.integer(length(xv)), variance = var_x)
}

.sv_test_core_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(n, variance, test_variance, alternative) {
    alt_r <- .r_alt(alternative)
    df_val <- as.integer(n - 1L)
    chi_sq <- as.numeric(df_val) * as.numeric(variance) / as.numeric(test_variance)
    p_val <- switch(alt_r,
      two.sided = .two_sided_pval_sv(chi_sq, df_val),
      greater   = as.numeric(stats::pchisq(chi_sq, df_val, lower.tail = FALSE)),
      less      = as.numeric(stats::pchisq(chi_sq, df_val))
    )
    list(varEst = as.numeric(variance), sdEst = sqrt(as.numeric(variance)),
         chiSquare = chi_sq, df = df_val, pValue = p_val)
  }

#' Single Variance Test (`singleVariance`).
#' @export
singleVariance <- jaspNg::jasp_analysis(
  "singleVariance",
  options    = SingleVarianceOptions,
  input_mode = "multi"
) %jasp% function(datasets, opts) {
  data <- jaspNg::jasp_resolve_dataset(datasets)
  report <- jaspNg::jasp_report()

  if (!is.finite(opts$test_variance) || opts$test_variance <= 0.0) {
    jaspNg::jasp_validation_error("Test value must be strictly positive.", option = "testVariance")
  }

  is_raw <- identical(opts$input_type, "rawData")
  deps <- opts$dependent[nzchar(opts$dependent)]
  show_var_ci <- isTRUE(opts$var_estimate) && isTRUE(opts$variance_ci)
  show_sd_ci  <- isTRUE(opts$sd_estimate) && isTRUE(opts$sd_ci)
  want_ci     <- show_var_ci || show_sd_ci
  alt_r       <- .r_alt(opts$alternative)
  pct         <- .fmt_ci_pct(opts$conf_level)

  cols <- list(jaspNg::jasp_col("varName", "Variable", "string"))
  if (isTRUE(opts$var_estimate)) cols[[length(cols) + 1L]] <- jaspNg::jasp_col("varEst", "Variance", "number")
  if (isTRUE(opts$sd_estimate))  cols[[length(cols) + 1L]] <- jaspNg::jasp_col("sdEst", "Std. deviation", "number")
  cols <- c(cols, list(
    jaspNg::jasp_col("chiSquare", "\u03c7\u00b2", "number"),
    jaspNg::jasp_col("df", "df", "int"),
    jaspNg::jasp_col("pValue", "p", "pvalue")
  ))
  if (show_var_ci) {
    ov_v <- sprintf("%s%% Confidence Interval (Variance)", pct)
    cols <- c(cols, list(
      jaspNg::jasp_col("ciLower", "Lower", "number", overtitle = ov_v),
      jaspNg::jasp_col("ciUpper", "Upper", "number", overtitle = ov_v)
    ))
  }
  if (show_sd_ci) {
    ov_s <- sprintf("%s%% Confidence Interval (Std. Deviation)", pct)
    cols <- c(cols, list(
      jaspNg::jasp_col("sdCiLower", "Lower", "number", overtitle = ov_s),
      jaspNg::jasp_col("sdCiUpper", "Upper", "number", overtitle = ov_s)
    ))
  }

  ready <- FALSE
  entries <- list()
  if (is_raw) {
    if (length(deps) > 0L && .has_cols(data, deps)) {
      for (i in seq_along(deps)) {
        jaspNg::jasp_check_cancelled()
        col <- deps[i]
        ext <- .sv_extract_col_step(data$select(col), col_name = col)
        entries[[i]] <- list(name = .disp(data, col), n = ext$n, variance = ext$variance, x = ext$x, row_ids = ext$row_ids)
      }
      ready <- TRUE
    }
  } else {
    if (!is.finite(opts$sample_variance) || opts$sample_variance <= 0.0) {
      jaspNg::jasp_validation_error("Sample variance must be strictly positive.", option = "sampleVariance")
    }
    entries[[1L]] <- list(name = "", n = as.integer(opts$sample_size),
                          variance = as.numeric(opts$sample_variance), x = NULL, row_ids = NULL)
    ready <- TRUE
  }

  rows <- list()
  fns <- character(0)
  eff_ci_method <- .eff_var_ci_method(opts$input_type, opts$ci_method)

  if (ready) {
    min_n <- Inf
    for (entry in entries) {
      jaspNg::jasp_check_cancelled()
      if (entry$n < 2L) {
        fns <- c(fns, sprintf("Warning: %s has too few observations after removing missing values.", entry$name))
        next
      }
      min_n <- min(min_n, entry$n)
      core <- .sv_test_core_step(entry$n, entry$variance, opts$test_variance, opts$alternative)
      r <- list(varName = entry$name, chiSquare = core$chiSquare, df = core$df, pValue = core$pValue)
      if (isTRUE(opts$var_estimate)) r$varEst <- core$varEst
      if (isTRUE(opts$sd_estimate))  r$sdEst  <- core$sdEst

      if (want_ci) {
        ci_v <- .compute_var_ci(
          x = entry$x, variance = entry$variance, n = entry$n, eff_method = eff_ci_method,
          conf_level = opts$conf_level, alt_r = alt_r, boot_samples = opts$bootstrap_samples,
          set_seed = opts$set_seed, seed = opts$seed
        )
        if (!is.null(ci_v$error)) fns <- c(fns, paste("Warning:", ci_v$error))
        ci_sd <- .sd_ci_from_var_ci(ci_v)
        if (show_var_ci) { r$ciLower <- ci_v$lower; r$ciUpper <- ci_v$upper }
        if (show_sd_ci)  { r$sdCiLower <- ci_sd$lower; r$sdCiUpper <- ci_sd$upper }
      }
      rows[[length(rows) + 1L]] <- r
    }

    if (length(rows) > 0L) {
      if (want_ci) {
        fns <- c(fns, .var_ci_footnotes(opts$input_type, opts$ci_method, opts$bootstrap_samples, min_n = min_n))
      }
      fns <- c(fns, switch(alt_r,
        two.sided = sprintf("For all tests, the alternative hypothesis is that the variance is not equal to %.10g.", opts$test_variance),
        greater   = sprintf("For all tests, the alternative hypothesis is that the variance is greater than %.10g.", opts$test_variance),
        less      = sprintf("For all tests, the alternative hypothesis is that the variance is less than %.10g.", opts$test_variance)
      ))
    }
  }

  report$table("outputTable", "Single Variance Test", columns = cols, rows = rows, footnotes = fns)

  # Assumption checks (raw data only)
  if (is_raw && (isTRUE(opts$normality_test) || isTRUE(opts$qq_plot))) {
    if (isTRUE(opts$normality_test)) {
      n_rows <- if (ready) {
        lapply(entries, function(entry) {
          sw <- jaspStatsNg::js_shapiro_safe(entry$x - jaspStatsNg::js_safe_mean(entry$x))
          list(varName = entry$name, W = sw$statistic, pValue = sw$p.value)
        })
      } else list()
      report$table(
        "assumptionChecks/normalityTest",
        "Test of Normality (Shapiro-Wilk)",
        columns = list(
          jaspNg::jasp_col("varName", "Residuals", "string"),
          jaspNg::jasp_col("W", "W", "number", symbol = "W"),
          jaspNg::jasp_col("pValue", "p", "pvalue", symbol = "p")
        ),
        rows      = n_rows,
        footnotes = "Significant results suggest a deviation from normality."
      )
    }

    if (isTRUE(opts$qq_plot) && ready) {
      for (idx in seq_along(entries)) {
        entry <- entries[[idx]]
        if (entry$n < 3L) next
        pid <- jaspNg::jasp_safe_slug_id("assumptionChecks/qqPlots", entry$name, idx = idx)
        spec <- jaspGraphsNg::jg_qq_plot(
          residuals = entry$x - jaspStatsNg::js_safe_mean(entry$x), row_ids = entry$row_ids,
          standardize = TRUE, y_label = "Standardized Residuals",
          ci_level = 0.95, selectable = TRUE, width = 460L, height = 340L
        )
        report$plot(pid, sprintf("Q-Q Plot \u2014 %s", entry$name), spec, width = 460L, height = 340L)
      }
    }
  }

  report
}

# =============================================================================
# 10. Multiple Variances (`multipleVariances`)
# =============================================================================

SummarizedGroupSchema <- jaspNg::jasp_options(
  group_name = jaspNg::opt_string(default = ""),
  variance   = jaspNg::opt_number(default = 1.0, min = 0.0),
  n          = jaspNg::opt_int(default = 2L, min = 2L)
)

MultipleVariancesOptions <- jaspNg::jasp_options(
  input_type        = jaspNg::opt_enum(c("rawData", "summarized"), default = "rawData"),
  dependent         = jaspNg::opt_vars(default = character(0)),
  factor            = jaspNg::opt_var(default = ""),
  summarized_groups = jaspNg::opt_list(
    default = list(
      list(groupName = "1", variance = 1.0, n = 2L),
      list(groupName = "2", variance = 1.0, n = 2L)
    ),
    item_schema = SummarizedGroupSchema
  ),
  f_test                     = jaspNg::opt_bool(default = FALSE),
  levene_test                = jaspNg::opt_bool(default = TRUE),
  bonett_test                = jaspNg::opt_bool(default = FALSE),
  bartlett_test              = jaspNg::opt_bool(default = FALSE),
  normality_test             = jaspNg::opt_bool(default = FALSE),
  qq_plot                    = jaspNg::opt_bool(default = FALSE),
  descriptives               = jaspNg::opt_bool(default = FALSE),
  variance_ci                = jaspNg::opt_bool(default = FALSE),
  sd_ci                      = jaspNg::opt_bool(default = FALSE),
  variance_ratio_ci          = jaspNg::opt_bool(default = FALSE),
  ratio_ci_method            = jaspNg::opt_enum(c("fTest", "bonett"), default = "fTest"),
  conf_level                 = jaspNg::opt_ci(default = 0.95),
  ci_method                  = jaspNg::opt_enum(c("chiSquare", "bonett", "bootstrap"), default = "chiSquare"),
  bootstrap_samples          = jaspNg::opt_int(default = 1000L, min = 100L),
  set_seed                   = jaspNg::opt_bool(default = FALSE),
  seed                       = jaspNg::opt_int(default = 1L),
  box_plot                   = jaspNg::opt_bool(default = FALSE),
  var_ratio_plot             = jaspNg::opt_bool(default = FALSE),
  var_estimate_plot          = jaspNg::opt_bool(default = FALSE),
  rain_cloud_plot            = jaspNg::opt_bool(default = FALSE),
  rain_cloud_plot_horizontal = jaspNg::opt_bool(default = FALSE)
)

.mv_extract_raw_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, dep_col, fac_col) {
  df <- view$to_data_frame(include_row_id = TRUE)
  rids <- df[["__row_id"]]
  y <- jaspNg::jasp_coerce_numeric(df[[dep_col]], label = "Dependent variable",
                                   allow_na = TRUE, allow_inf = FALSE, option = "dependent")
  g_raw <- df[[fac_col]]
  ok <- !is.na(y) & !is.na(g_raw)
  y_ok <- y[ok]; g_ok <- g_raw[ok]; r_ok <- as.integer(rids[ok])
  lvls <- jaspNg::jasp_factor_levels(g_ok, observed_only = TRUE)
  if (length(lvls) < 2L) {
    jaspNg::jasp_validation_error("Grouping variable must have at least 2 non-empty levels.", option = "factor")
  }
  if (length(y_ok) >= 2L && jaspStatsNg::js_safe_var(y_ok) == 0.0) {
    jaspNg::jasp_validation_error("Dependent variable has zero variance.", option = "dependent")
  }
  list(y = y_ok, g_chr = as.character(g_ok), levels = lvls, row_ids = r_ok)
}

.mv_run_tests_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(y, g_chr, lvls, var_label, is_raw, run_f, run_levene, run_bartlett, run_bonett) {
    g_fac <- jaspNg::jasp_to_factor(g_chr, levels = lvls)
    k <- length(lvls)
    rows <- list()
    notes <- character(0)

    if (isTRUE(run_f)) {
      if (k == 2L) {
        vt <- tryCatch(stats::var.test(y ~ g_fac), error = function(e) list(error = .clean_err_msg(e)))
        if (!is.null(vt$error)) {
          notes <- c(notes, paste("Warning:", vt$error))
        } else {
          rows[[length(rows) + 1L]] <- list(
            var = var_label, test = "F", stat = unname(as.numeric(vt$statistic)),
            df1 = as.integer(round(unname(vt$parameter[1L]))),
            df2 = as.integer(round(unname(vt$parameter[2L]))),
            p   = as.numeric(vt$p.value)
          )
        }
      } else {
        notes <- c(notes, "F-test is only available for 2 groups.")
      }
    }

    if (isTRUE(is_raw) && isTRUE(run_levene)) {
      lv <- jaspStatsNg::js_levene_test(y, g_fac, center = "median")
      rows[[length(rows) + 1L]] <- list(
        var = var_label, test = "Levene's", stat = as.numeric(lv$statistic),
        df1 = as.integer(round(lv$df1)), df2 = as.integer(round(lv$df2)), p = as.numeric(lv$p.value)
      )
    }

    if (isTRUE(run_bartlett)) {
      bt <- tryCatch(stats::bartlett.test(y ~ g_fac), error = function(e) list(error = .clean_err_msg(e)))
      if (!is.null(bt$error)) {
        notes <- c(notes, paste("Warning:", bt$error))
      } else {
        rows[[length(rows) + 1L]] <- list(
          var = var_label, test = "Bartlett's", stat = unname(as.numeric(bt$statistic)),
          df1 = as.integer(round(unname(bt$parameter[1L]))), df2 = NA_integer_, p = as.numeric(bt$p.value)
        )
      }
    }

    if (isTRUE(is_raw) && isTRUE(run_bonett)) {
      bn <- .bonett_test_k_groups(y, g_chr, lvls, var_label)
      if (!is.null(bn$error)) {
        notes <- c(notes, bn$error)
      } else {
        rows[[length(rows) + 1L]] <- list(
          var = var_label, test = "Bonett's", stat = bn$statistic,
          df1 = bn$df, df2 = NA_integer_, p = bn$p.value
        )
      }
    }

    list(rows = rows, notes = unique(notes))
  }

.mv_ratio_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(y, g_chr, lvls, conf_level, use_bonett) {
    y1 <- y[g_chr == lvls[1L]]
    y2 <- y[g_chr == lvls[2L]]
    v1 <- jaspStatsNg::js_safe_var(y1); v2 <- jaspStatsNg::js_safe_var(y2)
    if (length(y1) < 2L || length(y2) < 2L || !is.finite(v1) || !is.finite(v2) || v1 <= 0.0 || v2 <= 0.0) {
      return(list(error = "insufficient data to compute the variance ratio."))
    }
    if (isTRUE(use_bonett)) {
      ci <- .bonett_ratio_ci(y1, y2, conf_level)
      if (!is.null(ci$error)) return(list(error = ci$error))
      return(list(ratio = as.numeric(v1 / v2), lower = ci$lower, upper = ci$upper, error = NULL))
    }
    g_fac <- jaspNg::jasp_to_factor(g_chr, levels = lvls)
    vt <- tryCatch(stats::var.test(y ~ g_fac, conf.level = conf_level),
                   error = function(e) list(error = .clean_err_msg(e)))
    if (!is.null(vt$error)) return(list(error = vt$error))
    list(
      ratio = unname(as.numeric(vt$estimate)),
      lower = as.numeric(vt$conf.int[1L]),
      upper = as.numeric(vt$conf.int[2L]),
      error = NULL
    )
  }

#' Multiple Variances Test (`multipleVariances`).
#' @export
multipleVariances <- jaspNg::jasp_analysis(
  "multipleVariances",
  options    = MultipleVariancesOptions,
  input_mode = "multi"
) %jasp% function(datasets, opts) {
  data <- jaspNg::jasp_resolve_dataset(datasets)
  report <- jaspNg::jasp_report()

  is_raw  <- identical(opts$input_type, "rawData")
  deps    <- opts$dependent[nzchar(opts$dependent)]
  fac_var <- .norm_var_opt(opts$factor)
  fac_lbl <- if (is_raw && nzchar(fac_var)) .disp(data, fac_var) else "Group"
  pct     <- .fmt_ci_pct(opts$conf_level)

  eff_ci_method    <- .eff_var_ci_method(opts$input_type, opts$ci_method)
  use_bonett_ratio <- is_raw && identical(opts$ratio_ci_method, "bonett")

  ready <- FALSE
  dep_entries <- list()

  if (is_raw) {
    if (length(deps) > 0L && nzchar(fac_var) && .has_cols(data, c(deps, fac_var))) {
      for (i in seq_along(deps)) {
        jaspNg::jasp_check_cancelled()
        col <- deps[i]
        ext <- .mv_extract_raw_step(data$select(c(col, fac_var)), dep_col = col, fac_col = fac_var)
        dep_entries[[i]] <- list(
          label = .disp(data, col), y = ext$y, g_chr = ext$g_chr,
          levels = ext$levels, row_ids = ext$row_ids
        )
      }
      ready <- TRUE
    }
  } else {
    sg <- opts$summarized_groups
    if (length(sg) >= 2L && (isTRUE(opts$f_test) || isTRUE(opts$bartlett_test))) {
      ys <- vector("list", length(sg))
      labs <- character(0)
      lvls_s <- character(length(sg))
      for (i in seq_along(sg)) {
        g <- sg[[i]]
        v_i <- as.numeric(g$variance); n_i <- as.integer(g$n)
        if (!is.finite(v_i) || v_i <= 0.0) {
          jaspNg::jasp_validation_error("Every summarized group must have a strictly positive variance.", option = "summarizedGroups")
        }
        if (is.na(n_i) || n_i < 2L) {
          jaspNg::jasp_validation_error("Every summarized group must have N >= 2.", option = "summarizedGroups")
        }
        nm <- trimws(as.character(g$group_name %||% ""))
        lab <- if (nzchar(nm)) nm else as.character(i)
        lvls_s[i] <- lab
        ys[[i]] <- .synthetic_sample_sv(n_i, v_i)
        labs <- c(labs, rep(lab, n_i))
      }
      lvls_u <- unique(lvls_s)
      if (length(lvls_u) < 2L) {
        jaspNg::jasp_validation_error("Summarized groups must have distinct names.", option = "summarizedGroups")
      }
      dep_entries[[1L]] <- list(
        label = "", y = unlist(ys, use.names = FALSE), g_chr = labs, levels = lvls_u, row_ids = NULL
      )
      ready <- TRUE
    }
  }

  # Precompute per-(var, group) variance CIs once so descriptives table & variance estimate plot agree
  need_group_ci <- ready && ((isTRUE(opts$descriptives) && (isTRUE(opts$variance_ci) || isTRUE(opts$sd_ci))) ||
                              isTRUE(opts$var_estimate_plot))
  group_ci_cache <- list()
  if (need_group_ci) {
    for (ei in seq_along(dep_entries)) {
      ent <- dep_entries[[ei]]
      per_g <- list()
      for (lv in ent$levels) {
        sub_y <- ent$y[ent$g_chr == lv]
        per_g[[lv]] <- if (length(sub_y) < 2L) {
          list(lower = NA_real_, upper = NA_real_, error = NULL)
        } else {
          .compute_var_ci(
            x = if (is_raw) sub_y else NULL, variance = jaspStatsNg::js_safe_var(sub_y),
            n = length(sub_y), eff_method = eff_ci_method, conf_level = opts$conf_level,
            alt_r = "two.sided", boot_samples = opts$bootstrap_samples,
            set_seed = opts$set_seed, seed = opts$seed
          )
        }
      }
      group_ci_cache[[ei]] <- per_g
    }
  }

  # 1. Main Test table
  main_cols <- list(
    jaspNg::jasp_col("var", "Variable", "string"),
    jaspNg::jasp_col("test", "Test", "string"),
    jaspNg::jasp_col("stat", "Statistic", "number"),
    jaspNg::jasp_col("df1", "df1", "int"),
    jaspNg::jasp_col("df2", "df2", "int"),
    jaspNg::jasp_col("p", "p", "pvalue")
  )
  main_rows <- list()
  main_notes <- character(0)
  if (ready) {
    for (ent in dep_entries) {
      jaspNg::jasp_check_cancelled()
      tres <- .mv_run_tests_step(
        y = ent$y, g_chr = ent$g_chr, lvls = ent$levels, var_label = ent$label,
        is_raw = is_raw, run_f = opts$f_test, run_levene = opts$levene_test,
        run_bartlett = opts$bartlett_test, run_bonett = opts$bonett_test
      )
      main_rows <- c(main_rows, tres$rows)
      main_notes <- unique(c(main_notes, tres$notes))
    }
  }
  report$table("outputTable", "Test for Equality of Variances",
               columns = main_cols, rows = main_rows, footnotes = main_notes)

  # 2. Descriptives table
  if (isTRUE(opts$descriptives)) {
    desc_cols <- list(
      jaspNg::jasp_col("var", "Variable", "string"),
      jaspNg::jasp_col("group", "Group", "string"),
      jaspNg::jasp_col("n", "N", "int")
    )
    if (is_raw) desc_cols[[length(desc_cols) + 1L]] <- jaspNg::jasp_col("mean", "Mean", "number")
    desc_cols[[length(desc_cols) + 1L]] <- jaspNg::jasp_col("sd", "SD", "number")
    if (isTRUE(opts$sd_ci)) {
      ov_s <- sprintf("%s%% Confidence Interval (Std. Deviation)", pct)
      desc_cols <- c(desc_cols, list(
        jaspNg::jasp_col("sdLower", "Lower", "number", overtitle = ov_s),
        jaspNg::jasp_col("sdUpper", "Upper", "number", overtitle = ov_s)
      ))
    }
    desc_cols[[length(desc_cols) + 1L]] <- jaspNg::jasp_col("varEst", "Variance", "number")
    if (isTRUE(opts$variance_ci)) {
      ov_v <- sprintf("%s%% Confidence Interval (Variance)", pct)
      desc_cols <- c(desc_cols, list(
        jaspNg::jasp_col("lower", "Lower", "number", overtitle = ov_v),
        jaspNg::jasp_col("upper", "Upper", "number", overtitle = ov_v)
      ))
    }

    desc_rows <- list()
    desc_notes <- character(0)
    want_ci <- isTRUE(opts$variance_ci) || isTRUE(opts$sd_ci)
    if (ready) {
      min_n <- Inf
      for (ei in seq_along(dep_entries)) {
        ent <- dep_entries[[ei]]
        for (lv in ent$levels) {
          sub_y <- ent$y[ent$g_chr == lv]
          n_g <- length(sub_y)
          min_n <- min(min_n, n_g)
          var_g <- if (n_g >= 2L) jaspStatsNg::js_safe_var(sub_y) else NA_real_
          sd_g  <- if (is.finite(var_g)) sqrt(var_g) else NA_real_
          row <- list(var = ent$label, group = lv, n = as.integer(n_g), sd = sd_g, varEst = var_g)
          if (is_raw) row$mean <- if (n_g >= 2L) jaspStatsNg::js_safe_mean(sub_y) else NA_real_
          if (want_ci) {
            ci <- group_ci_cache[[ei]][[lv]]
            if (isTRUE(opts$variance_ci)) { row$lower <- ci$lower; row$upper <- ci$upper }
            if (isTRUE(opts$sd_ci)) {
              sd_ci <- .sd_ci_from_var_ci(ci)
              row$sdLower <- sd_ci$lower; row$sdUpper <- sd_ci$upper
            }
          }
          desc_rows[[length(desc_rows) + 1L]] <- row
        }
      }
      if (want_ci) {
        desc_notes <- .var_ci_footnotes(opts$input_type, opts$ci_method, opts$bootstrap_samples, min_n = min_n)
      }
    }
    report$table("descriptivesTable", "Descriptive Statistics",
                 columns = desc_cols, rows = desc_rows, footnotes = desc_notes)
  }

  # 3. Variance Ratio table (2 groups only)
  if (isTRUE(opts$variance_ratio_ci)) {
    ov_r <- sprintf("%s%% Confidence Interval", pct)
    r_cols <- list(
      jaspNg::jasp_col("var", "Variable", "string"),
      jaspNg::jasp_col("ratio", "Variance Ratio", "number"),
      jaspNg::jasp_col("lower", "Lower", "number", overtitle = ov_r),
      jaspNg::jasp_col("upper", "Upper", "number", overtitle = ov_r)
    )
    r_rows <- list()
    r_notes <- character(0)
    if (ready) {
      lvls_first <- dep_entries[[1L]]$levels
      if (length(lvls_first) != 2L) {
        r_notes <- c(r_notes, "Variance ratio confidence interval is only available for 2 groups.")
      } else {
        for (ent in dep_entries) {
          rr <- .mv_ratio_step(ent$y, ent$g_chr, ent$levels, opts$conf_level, use_bonett_ratio)
          if (!is.null(rr$error)) {
            r_notes <- c(r_notes, sprintf("Warning: %s: %s", ent$label, rr$error))
          } else {
            r_rows[[length(r_rows) + 1L]] <- list(var = ent$label, ratio = rr$ratio, lower = rr$lower, upper = rr$upper)
          }
        }
        r_notes <- c(
          r_notes,
          sprintf("Variance ratio: Group %s / Group %s.", lvls_first[1L], lvls_first[2L]),
          if (use_bonett_ratio) "Confidence interval based on Bonett's method (Banga & Fox, 2013)." else "Confidence interval based on the F-test."
        )
      }
    }
    report$table("varianceRatioTable", "Variance Ratio", columns = r_cols, rows = r_rows, footnotes = r_notes)
  }

  # 4. Summary Plots
  if (ready) {
    if (is_raw && isTRUE(opts$box_plot)) {
      for (ei in seq_along(dep_entries)) {
        ent <- dep_entries[[ei]]
        pid <- jaspNg::jasp_safe_slug_id("summaryPlots/boxPlot", ent$label, idx = ei)
        spec <- jaspGraphsNg::jg_boxplot(
          groups = ent$g_chr, values = ent$y, row_ids = ent$row_ids, group_order = ent$levels,
          group_label = fac_lbl, value_label = ent$label,
          show_box = TRUE, show_violin = FALSE, show_jitter = FALSE, show_outliers = TRUE,
          selectable = TRUE, width = 480L, height = 340L
        )
        spec <- .pad_boxplot_y_domain(spec, ent$y)
        report$plot(pid, sprintf("Box Plot \u2014 %s", ent$label), spec, width = 480L, height = 340L)
      }
    }

    if (isTRUE(opts$var_ratio_plot)) {
      lvls_first <- dep_entries[[1L]]$levels
      if (length(lvls_first) != 2L) {
        report$callout(
          "summaryPlots/varRatioPlot/notApplicable",
          "Variance ratio plot is only available for 2 groups.",
          level = "info", title = "Variance Ratio Plot"
        )
      } else {
        method_lbl <- if (use_bonett_ratio) "Bonett" else "F-test"
        val_lbl <- sprintf("\u03c3\u00b2(%s) / \u03c3\u00b2(%s)", lvls_first[1L], lvls_first[2L])
        for (ei in seq_along(dep_entries)) {
          ent <- dep_entries[[ei]]
          rr <- .mv_ratio_step(ent$y, ent$g_chr, ent$levels, opts$conf_level, use_bonett_ratio)
          if (!is.null(rr$error)) next
          pid <- if (nzchar(ent$label)) jaspNg::jasp_safe_slug_id("summaryPlots/varRatioPlot", ent$label, idx = ei) else "summaryPlots/varRatioPlot/summarized"
          ptitle <- if (nzchar(ent$label)) sprintf("Variance Ratio Plot \u2014 %s", ent$label) else "Variance Ratio Plot"
          spec <- jaspGraphsNg::jg_forest_plot(
            labels = method_lbl, estimates = rr$ratio, ci_lower = rr$lower, ci_upper = rr$upper,
            zero_line = TRUE, reference_value = 1.0, value_label = val_lbl, label_title = "Method",
            interval_label = sprintf("%s%% CI", pct), width = 480L, height = 220L
          )
          report$plot(pid, ptitle, spec, width = 480L, height = 220L)
        }
      }
    }

    if (isTRUE(opts$var_estimate_plot)) {
      for (ei in seq_along(dep_entries)) {
        ent <- dep_entries[[ei]]
        lbls <- character(0); ests <- numeric(0); los <- numeric(0); his <- numeric(0)
        for (lv in ent$levels) {
          sub_y <- ent$y[ent$g_chr == lv]
          if (length(sub_y) < 2L) next
          ci <- group_ci_cache[[ei]][[lv]]
          if (!is.null(ci$error) || !is.finite(ci$lower) || !is.finite(ci$upper)) next
          lbls <- c(lbls, lv)
          ests <- c(ests, jaspStatsNg::js_safe_var(sub_y))
          los  <- c(los, ci$lower)
          his  <- c(his, ci$upper)
        }
        if (length(lbls) == 0L) next
        pid <- if (nzchar(ent$label)) jaspNg::jasp_safe_slug_id("summaryPlots/varEstimatePlot", ent$label, idx = ei) else "summaryPlots/varEstimatePlot/summarized"
        ptitle <- if (nzchar(ent$label)) sprintf("Variance Estimate Plot \u2014 %s", ent$label) else "Variance Estimate Plot"
        h_px <- max(200L, 46L * length(lbls) + 60L)
        spec <- jaspGraphsNg::jg_forest_plot(
          labels = lbls, estimates = ests, ci_lower = los, ci_upper = his,
          zero_line = FALSE, value_label = "\u03c3\u00b2", label_title = fac_lbl,
          interval_label = sprintf("%s%% CI", pct), width = 480L, height = h_px
        )
        report$plot(pid, ptitle, spec, width = 480L, height = h_px)
      }
    }

    if (is_raw && isTRUE(opts$rain_cloud_plot)) {
      for (ei in seq_along(dep_entries)) {
        ent <- dep_entries[[ei]]
        pid <- jaspNg::jasp_safe_slug_id("summaryPlots/rainCloudPlot", ent$label, idx = ei)
        means_by_g <- stats::setNames(
          vapply(ent$levels, function(lv) jaspStatsNg::js_safe_mean(ent$y[ent$g_chr == lv]), numeric(1L)),
          ent$levels
        )
        y_dm <- ent$y - unname(means_by_g[ent$g_chr])
        spec <- jaspGraphsNg::jg_raincloud(
          groups = ent$g_chr, values = y_dm, row_ids = ent$row_ids, group_order = ent$levels,
          group_label = fac_lbl, value_label = ent$label,
          horizontal = isTRUE(opts$rain_cloud_plot_horizontal),
          selectable = TRUE, width = 480L, height = 320L
        )
        report$plot(pid, sprintf("Raincloud Plot (Demeaned) \u2014 %s", ent$label), spec, width = 480L, height = 320L)
      }
    }
  }

  # 5. Assumption checks (raw data only)
  if (is_raw && (isTRUE(opts$normality_test) || isTRUE(opts$qq_plot))) {
    if (isTRUE(opts$normality_test)) {
      n_rows <- list()
      small_hit <- FALSE
      if (ready) {
        for (ent in dep_entries) {
          for (lv in ent$levels) {
            sub_y <- ent$y[ent$g_chr == lv]
            if (length(sub_y) < 3L) {
              small_hit <- TRUE
              n_rows[[length(n_rows) + 1L]] <- list(varName = ent$label, group = lv, W = NA_real_, pValue = NA_real_)
            } else {
              sw <- jaspStatsNg::js_shapiro_safe(sub_y)
              n_rows[[length(n_rows) + 1L]] <- list(varName = ent$label, group = lv, W = sw$statistic, pValue = sw$p.value)
            }
          }
        }
      }
      n_fns <- "Normality is tested within each group. Significant results suggest a deviation from normality."
      if (small_hit) n_fns <- c(n_fns, "Groups with fewer than 3 observations are omitted from the test.")
      report$table(
        "assumptionChecks/normalityTest",
        "Test of Normality (Shapiro-Wilk)",
        columns = list(
          jaspNg::jasp_col("varName", "Variable", "string", combine_above = TRUE),
          jaspNg::jasp_col("group", "Group", "string"),
          jaspNg::jasp_col("W", "W", "number", symbol = "W"),
          jaspNg::jasp_col("pValue", "p", "pvalue", symbol = "p")
        ),
        rows      = n_rows,
        footnotes = n_fns
      )
    }

    if (isTRUE(opts$qq_plot) && ready) {
      plot_idx <- 0L
      for (ent in dep_entries) {
        for (lv in ent$levels) {
          plot_idx <- plot_idx + 1L
          mask <- ent$g_chr == lv
          sub_y <- ent$y[mask]; sub_r <- ent$row_ids[mask]
          pid <- jaspNg::jasp_safe_slug_id("assumptionChecks/qqPlots", paste0(ent$label, "_", lv), idx = plot_idx)
          if (length(sub_y) < 3L || jaspStatsNg::js_safe_std(sub_y) == 0.0) {
            report$callout(
              pid,
              sprintf("Group %s has insufficient observations for a Q-Q plot.", lv),
              level = "warning",
              title = sprintf("Q-Q Plot \u2014 %s (%s)", ent$label, lv)
            )
            next
          }
          spec <- jaspGraphsNg::jg_qq_plot(
            residuals = sub_y, row_ids = sub_r, standardize = TRUE,
            y_label = "Standardized Observations", ci_level = 0.95,
            selectable = TRUE, width = 460L, height = 340L
          )
          report$plot(pid, sprintf("Q-Q Plot \u2014 %s (%s)", ent$label, lv), spec, width = 460L, height = 340L)
        }
      }
    }
  }

  report
}
