# Shared utilities and pure-stats statistical primitives for `jaspClassicalTestsNg`.
# Strictly zero legacy dependencies (base R + stats + boot + jaspNg + jaspStatsNg + jaspGraphsNg).

`%||%` <- function(a, b) {
  if (is.null(a)) b else a
}

.VS_MPR_FOOTNOTE <- "* Vovk-Sellke Maximum p-Ratio: Based on a two-sided p-value, the maximum possible odds in favor of H\u2081 over H\u2080 equals 1/(-e p log(p)) for p \u2264 .37 (Sellke, Bayarri, & Berger, 2001)."

.norm_var_opt <- function(val) {
  jaspNg::jasp_cell_str(val, default = "")
}

.disp <- function(data, col) {
  col_s <- .norm_var_opt(col)
  if (!nzchar(col_s)) return("")
  out <- if (!is.null(data)) {
    tryCatch(data$display_name(col_s), error = function(e) col_s)
  } else {
    col_s
  }
  if (is.character(out) && length(out) == 1L && grepl("jasp_enc_hex_", out, fixed = TRUE)) {
    dec <- tryCatch(jaspNg::decode_jasp_token(out), error = function(e) NULL)
    if (!is.null(dec) && nzchar(dec)) return(dec)
  }
  out
}

.has_cols <- function(data, cols) {
  if (is.null(data)) return(FALSE)
  cols <- as.character(cols)
  cols <- cols[!is.na(cols) & nzchar(cols)]
  if (length(cols) == 0L) return(TRUE)
  avail <- tryCatch(data$columns, error = function(e) character(0))
  all(cols %in% avail)
}

.r_alt <- function(alt) {
  s <- tolower(trimws(as.character(alt %||% "two.sided")[1L]))
  if (identical(s, "greater")) return("greater")
  if (identical(s, "less")) return("less")
  "two.sided"
}

.tail_p <- function(stat, alt_r, df = NULL) {
  if (is.null(df)) {
    switch(alt_r,
      two.sided = 2.0 * stats::pnorm(-abs(stat)),
      greater   = stats::pnorm(stat, lower.tail = FALSE),
      less      = stats::pnorm(stat)
    )
  } else {
    switch(alt_r,
      two.sided = 2.0 * stats::pt(-abs(stat), df = df),
      greater   = stats::pt(stat, df = df, lower.tail = FALSE),
      less      = stats::pt(stat, df = df)
    )
  }
}

.fmt_ci_pct <- function(level) {
  pct <- 100.0 * as.numeric(level)[1L]
  if (abs(pct - round(pct)) < 1e-9) {
    sprintf("%d", as.integer(round(pct)))
  } else {
    format(pct, trim = TRUE, digits = 6L)
  }
}

.clean_err_msg <- function(e) {
  msg <- if (inherits(e, "condition")) conditionMessage(e) else as.character(e)[1L]
  gsub("[\r\n]+", " ", trimws(msg))
}

.coerce_nonneg_num <- function(x, label, option = NULL, integer_only = FALSE, require_any = FALSE) {
  v <- jaspNg::jasp_coerce_numeric(x, label = label, allow_na = TRUE, allow_inf = FALSE, option = option)
  ok <- !is.na(v)
  if (isTRUE(require_any) && !any(ok)) {
    jaspNg::jasp_validation_error(sprintf("%s contains no observed values.", label), option = option)
  }
  v_ok <- v[ok]
  if (any(v_ok < 0.0)) {
    jaspNg::jasp_validation_error(sprintf("%s must not contain negative values.", label), option = option)
  }
  if (isTRUE(integer_only) && any(v_ok != round(v_ok))) {
    jaspNg::jasp_validation_error(sprintf("%s must contain only integer values.", label), option = option)
  }
  v
}

# ---- Scale-invariant t-test, Z-test & descriptives helpers (Means) ----------

.z_test_one_sample <- function(x, mu = 0, sigma = 1, alt_r = "two.sided",
                               ci_mean = 0.95, ci_es = 0.95) {
  n <- length(x)
  if (n <= 1L) jaspNg::jasp_validation_error("At least 2 finite observations are required.")
  if (!is.finite(sigma) || sigma <= 0) {
    jaspNg::jasp_validation_error("Z-test standard deviation must be positive.")
  }
  est <- jaspStatsNg::js_safe_mean(x) - mu
  d <- est / sigma
  z <- sqrt(n) * d
  list(
    stat     = as.numeric(z),
    p        = as.numeric(.tail_p(z, alt_r)),
    estimate = as.numeric(est),
    conf_int = jaspStatsNg::js_z_ci(est, sigma / sqrt(n), ci_level = ci_mean, alternative = alt_r),
    d        = as.numeric(d),
    se_es    = sqrt(1 / n + (d * d) / (2 * n)),
    es_ci    = jaspStatsNg::js_z_ci(d, 1 / sqrt(n), ci_level = ci_es, alternative = alt_r)
  )
}

.two_sample_t_test <- function(g1, g2, var_equal = TRUE, alt_r = "two.sided", conf_level = 0.95) {
  n1 <- as.numeric(length(g1))
  n2 <- as.numeric(length(g2))
  ms1 <- jaspStatsNg::js_safe_mean_and_std(g1)
  ms2 <- jaspStatsNg::js_safe_mean_and_std(g2)
  m1 <- ms1$mean; m2 <- ms2$mean
  diff_m <- m1 - m2
  s1 <- ms1$sd; s2 <- ms2$sd
  s_max <- max(abs(s1), abs(s2))

  if (!is.finite(s_max) || s_max == 0) {
    return(list(
      stat = NaN, df = if (isTRUE(var_equal)) n1 + n2 - 2 else NA_real_,
      p = NaN, diff = diff_m, se = 0.0, conf_int = c(NA_real_, NA_real_),
      sp = 0.0, s_welch = 0.0, s_max = s_max, sp_scaled = 0.0, s_welch_scaled = 0.0,
      s1 = s1, s2 = s2, zero_var = TRUE
    ))
  }

  r1 <- s1 / s_max
  r2 <- s2 / s_max
  df_pool <- n1 + n2 - 2
  sp_scaled <- sqrt(((n1 - 1) * r1 * r1 + (n2 - 1) * r2 * r2) / df_pool)
  s_welch_scaled <- sqrt(0.5 * (r1 * r1 + r2 * r2))

  if (isTRUE(var_equal)) {
    df <- df_pool
    se_scaled <- sp_scaled * sqrt(1 / n1 + 1 / n2)
  } else {
    w1 <- (r1 * r1) / n1
    w2 <- (r2 * r2) / n2
    w_sum <- w1 + w2
    se_scaled <- sqrt(w_sum)
    df <- (w_sum * w_sum) / ((w1 * w1) / (n1 - 1) + (w2 * w2) / (n2 - 1))
  }
  se <- s_max * se_scaled
  scale_ref <- max(abs(m1), abs(m2))
  if (!is.finite(se) || se == 0 || (scale_ref > 0 && se <= 10 * .Machine$double.eps * scale_ref)) {
    return(list(
      stat = NaN, df = as.numeric(df), p = NaN, diff = diff_m, se = as.numeric(se),
      conf_int = c(NA_real_, NA_real_),
      sp = s_max * sp_scaled, s_welch = s_max * s_welch_scaled,
      s_max = s_max, sp_scaled = sp_scaled, s_welch_scaled = s_welch_scaled,
      s1 = s1, s2 = s2, zero_var = TRUE
    ))
  }

  t_stat <- (diff_m / s_max) / se_scaled
  list(
    stat = as.numeric(t_stat), df = as.numeric(df), p = as.numeric(.tail_p(t_stat, alt_r, df = df)),
    diff = as.numeric(diff_m), se = as.numeric(se),
    conf_int = as.numeric(jaspStatsNg::js_t_ci(diff_m, se, df, ci_level = conf_level, alternative = alt_r)),
    sp = s_max * sp_scaled, s_welch = s_max * s_welch_scaled,
    s_max = s_max, sp_scaled = sp_scaled, s_welch_scaled = s_welch_scaled,
    s1 = s1, s2 = s2, zero_var = FALSE
  )
}

.one_sample_t_test <- function(x, mu = 0, alt_r = "two.sided", conf_level = 0.95, scale_extra = 0) {
  n <- as.numeric(length(x))
  ms <- jaspStatsNg::js_safe_mean_and_std(x)
  m <- ms$mean
  diff_m <- m - mu
  s <- ms$sd
  se <- s / sqrt(n)
  df <- n - 1
  scale_ref <- max(abs(m), abs(mu), as.numeric(scale_extra))

  if (!is.finite(s) || s == 0 || !is.finite(se) || se == 0 ||
      (scale_ref > 0 && se <= 10 * .Machine$double.eps * scale_ref)) {
    return(list(
      stat = NaN, df = as.numeric(df), p = NaN, diff = as.numeric(diff_m),
      se = as.numeric(se), sd = as.numeric(s), conf_int = c(NA_real_, NA_real_), zero_var = TRUE
    ))
  }

  t_stat <- diff_m / se
  list(
    stat = as.numeric(t_stat), df = as.numeric(df), p = as.numeric(.tail_p(t_stat, alt_r, df = df)),
    diff = as.numeric(diff_m), se = as.numeric(se), sd = as.numeric(s),
    conf_int = as.numeric(jaspStatsNg::js_t_ci(diff_m, se, df, ci_level = conf_level, alternative = alt_r)),
    zero_var = FALSE
  )
}

.vec_descriptives <- function(x, ci_level = 0.95, bar_ci_level = 0.95) {
  ms <- jaspStatsNg::js_safe_mean_and_std(x)
  n <- ms$n; m <- ms$mean; s <- ms$sd
  se <- if (n > 1L) s / sqrt(n) else NA_real_
  ci <- if (n > 1L) jaspStatsNg::js_t_ci(m, se, df = n - 1L, ci_level = ci_level) else c(NA_real_, NA_real_)
  bar_ci <- if (n > 1L) jaspStatsNg::js_t_ci(m, se, df = n - 1L, ci_level = bar_ci_level) else c(NA_real_, NA_real_)
  list(
    n         = n,
    mean      = m,
    sd        = s,
    se        = se,
    cv        = if (is.finite(m) && m != 0 && is.finite(s)) s / abs(m) else NA_real_,
    ci_lo     = ci[1L],
    ci_hi     = ci[2L],
    bar_ci_lo = bar_ci[1L],
    bar_ci_hi = bar_ci[2L]
  )
}

# ---- Pure-stats partial correlation (Pearson, Spearman, Kendall) ------------

.sym_pinv <- function(M) {
  M <- 0.5 * (M + t(M))
  tryCatch(
    solve(M),
    error = function(e) {
      sv <- tryCatch(svd(M), error = function(e2) NULL)
      if (is.null(sv) || length(sv$d) == 0L || any(!is.finite(sv$d))) return(NULL)
      pos <- sv$d > sqrt(.Machine$double.eps) * max(sv$d, 0.0)
      if (!any(pos)) return(NULL)
      sv$v[, pos, drop = FALSE] %*% ((1.0 / sv$d[pos]) * t(sv$u[, pos, drop = FALSE]))
    }
  )
}

.pcor_test_pure <- function(x, y, Z, method = c("pearson", "spearman", "kendall")) {
  method <- match.arg(method)
  x <- as.numeric(x)
  y <- as.numeric(y)
  Zm <- as.matrix(Z)
  storage.mode(Zm) <- "double"
  n <- length(x)
  k <- ncol(Zm)
  na_out <- list(estimate = NA_real_, statistic = NA_real_, p_two = NA_real_, p_gt = NA_real_, p_lt = NA_real_)
  if (n < 3L || k < 1L) return(na_out)

  if (method %in% c("pearson", "spearman")) {
    df_p <- n - 2L - k
    if (df_p <= 0L) return(na_out)
    xv <- if (identical(method, "spearman")) rank(x, ties.method = "average") else x
    yv <- if (identical(method, "spearman")) rank(y, ties.method = "average") else y
    Zv <- if (identical(method, "spearman")) apply(Zm, 2L, rank, ties.method = "average") else Zm
    X_z <- cbind(1.0, Zv)
    r <- jaspStatsNg::js_safe_cor(stats::lm.fit(X_z, xv)$residuals, stats::lm.fit(X_z, yv)$residuals, method = "pearson")
    if (!is.finite(r)) return(na_out)
    if (abs(r) >= 1.0) {
      return(list(
        estimate = r, statistic = sign(r) * Inf,
        p_two = 0.0, p_gt = if (r > 0) 0.0 else 1.0, p_lt = if (r < 0) 0.0 else 1.0
      ))
    }
    t_stat <- r * sqrt(df_p / (1.0 - r * r))
    return(list(
      estimate  = r,
      statistic = t_stat,
      p_two     = .tail_p(t_stat, "two.sided", df = df_p),
      p_gt      = .tail_p(t_stat, "greater", df = df_p),
      p_lt      = .tail_p(t_stat, "less", df = df_p)
    ))
  }

  # Kendall partial correlation via precision matrix of Kendall tau-b matrix
  R <- suppressWarnings(stats::cor(cbind(x, y, Zm), method = "kendall"))
  if (any(!is.finite(R))) return(na_out)
  P <- .sym_pinv(R)
  if (is.null(P) || !is.finite(P[1L, 1L]) || !is.finite(P[2L, 2L]) || P[1L, 1L] <= 0 || P[2L, 2L] <= 0) {
    return(na_out)
  }
  r <- max(-1.0, min(1.0, -P[1L, 2L] / sqrt(P[1L, 1L] * P[2L, 2L])))
  z_stat <- r / sqrt(2.0 * (2.0 * n + 5.0) / (9.0 * n * (n - 1.0)))
  list(
    estimate  = as.numeric(r),
    statistic = as.numeric(z_stat),
    p_two     = as.numeric(.tail_p(z_stat, "two.sided")),
    p_gt      = as.numeric(.tail_p(z_stat, "greater")),
    p_lt      = as.numeric(.tail_p(z_stat, "less"))
  )
}
