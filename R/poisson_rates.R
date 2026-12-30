# Classical Poisson Rate Tests: `oneSamplePoissonRate`, `twoSamplePoissonRate`.
# Hybrid `requiresData: false` analyses using `input_mode = "multi"` so BOTH
# empty datasets (`list()`) AND open D11-encoded datasets work seamlessly.

# =============================================================================
# 7. One Sample Poisson Rate (`oneSamplePoissonRate`)
# =============================================================================

OneSamplePoissonRateOptions <- jaspNg::jasp_options(
  input_type           = jaspNg::opt_enum(c("rawData", "summarized"), default = "rawData"),
  count                = jaspNg::opt_var(default = ""),
  time                 = jaspNg::opt_var(default = ""),
  observed_occurrences = jaspNg::opt_int(default = 1L, min = 0L),
  interval             = jaspNg::opt_number(default = 1.0, min = 0.0),
  exact_test           = jaspNg::opt_bool(default = TRUE),
  normal_approx        = jaspNg::opt_bool(default = FALSE),
  test_rate            = jaspNg::opt_number(default = 1.0, min = 0.0),
  alternative          = jaspNg::opt_enum(c("two.sided", "twoSided", "greater", "less"), default = "two.sided"),
  rate_ci              = jaspNg::opt_bool(default = FALSE),
  conf_level           = jaspNg::opt_ci(default = 0.95)
)

.pr_extract_raw_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, count_col, time_col = "") {
  df <- view$to_data_frame()
  cnt <- as.numeric(df[[count_col]])
  if (any(is.infinite(cnt))) {
    jaspNg::jasp_validation_error("Count/Occurrences must not contain infinite values.", option = "count")
  }
  cnt_ok <- cnt[!is.na(cnt)]
  if (length(cnt_ok) == 0L) {
    jaspNg::jasp_validation_error("Count/Occurrences contains no observed values.", option = "count")
  }
  if (any(cnt_ok < 0)) {
    jaspNg::jasp_validation_error("Count/Occurrences must not contain negative values.", option = "count")
  }
  events <- as.integer(round(sum(cnt_ok)))
  if (nzchar(time_col)) {
    tm <- as.numeric(df[[time_col]])
    if (any(is.infinite(tm))) {
      jaspNg::jasp_validation_error("Interval must not contain infinite values.", option = "time")
    }
    tm_ok <- tm[!is.na(tm)]
    if (any(tm_ok < 0)) {
      jaspNg::jasp_validation_error("Interval must not contain negative values.", option = "time")
    }
    time_val <- sum(tm_ok)
  } else {
    time_val <- as.numeric(length(cnt_ok))
  }
  if (!is.finite(time_val) || time_val <= 0) {
    jaspNg::jasp_validation_error("Total interval must be strictly positive.")
  }
  list(events = events, time = as.numeric(time_val))
}

.pr_one_sample_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(events, time_val, test_rate, alternative, conf_level, run_exact, run_normal) {
    alt_r <- .r_alt(alternative)
    rate <- as.numeric(events) / as.numeric(time_val)
    out <- list(exact = NULL, normal = NULL)

    if (isTRUE(run_exact)) {
      pt <- stats::poisson.test(
        x           = as.integer(events),
        T           = as.numeric(time_val),
        r           = as.numeric(test_rate),
        alternative = alt_r,
        conf.level  = as.numeric(conf_level)
      )
      out$exact <- list(
        method    = "Exact",
        events    = as.integer(events),
        time      = as.numeric(time_val),
        rate      = rate,
        statistic = NA_real_,
        pValue    = as.numeric(pt$p.value),
        ciLower   = as.numeric(pt$conf.int[1L]),
        ciUpper   = as.numeric(pt$conf.int[2L])
      )
    }

    if (isTRUE(run_normal)) {
      z_stat <- (as.numeric(events) - test_rate * time_val) / sqrt(test_rate * time_val)
      p_val <- switch(alt_r,
        two.sided = 2.0 * stats::pnorm(-abs(z_stat)),
        greater   = stats::pnorm(z_stat, lower.tail = FALSE),
        less      = stats::pnorm(z_stat)
      )
      alpha <- 1.0 - conf_level
      z_crit <- stats::qnorm(1.0 - alpha / if (identical(alt_r, "two.sided")) 2.0 else 1.0)
      se <- sqrt(rate / time_val)
      ci_lo <- if (identical(alt_r, "less")) 0.0 else max(0.0, rate - z_crit * se)
      ci_hi <- if (identical(alt_r, "greater")) Inf else (rate + z_crit * se)
      out$normal <- list(
        method    = "Normal approx.",
        events    = as.integer(events),
        time      = as.numeric(time_val),
        rate      = rate,
        statistic = as.numeric(z_stat),
        pValue    = as.numeric(p_val),
        ciLower   = as.numeric(ci_lo),
        ciUpper   = as.numeric(ci_hi)
      )
    }
    out
  }

#' One-Sample Poisson Rate Test (`oneSamplePoissonRate`).
#' @export
oneSamplePoissonRate <- jaspNg::jasp_analysis(
  "oneSamplePoissonRate",
  options    = OneSamplePoissonRateOptions,
  input_mode = "multi"
) %jasp% function(datasets, opts) {
  data <- if (length(datasets) > 0L) datasets[[1L]] else NULL
  report <- jaspNg::jasp_report()

  if (!is.finite(opts$test_rate) || opts$test_rate <= 0) {
    jaspNg::jasp_validation_error("Hypothesized rate must be strictly positive.", option = "testRate")
  }

  has_any_test <- isTRUE(opts$exact_test) || isTRUE(opts$normal_approx)
  cnt_var <- .norm_var_opt(opts$count)
  tm_var  <- .norm_var_opt(opts$time)

  cols <- list(
    jaspNg::jasp_col("method", "Method", "string"),
    jaspNg::jasp_col("events", "Occurrences", "int"),
    jaspNg::jasp_col("time", "Interval", "number"),
    jaspNg::jasp_col("rate", "Rate", "number")
  )
  if (isTRUE(opts$normal_approx)) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("statistic", "z", "number", symbol = "z")
  }
  cols[[length(cols) + 1L]] <- jaspNg::jasp_col("pValue", "p", "pvalue", symbol = "p")
  if (isTRUE(opts$rate_ci)) {
    ov <- sprintf("%s%% Confidence Interval", .fmt_ci_pct(opts$conf_level))
    cols <- c(cols, list(
      jaspNg::jasp_col("ciLower", "Lower", "number", overtitle = ov),
      jaspNg::jasp_col("ciUpper", "Upper", "number", overtitle = ov)
    ))
  }

  ready <- FALSE
  ev_data <- NULL
  if (identical(opts$input_type, "rawData")) {
    if (has_any_test && nzchar(cnt_var) && .has_cols(data, c(cnt_var, tm_var))) {
      req <- unique(c(cnt_var, if (nzchar(tm_var)) tm_var))
      ev_data <- .pr_extract_raw_step(data$select(req), count_col = cnt_var, time_col = tm_var)
      ready <- TRUE
    }
  } else {
    if (!is.finite(opts$interval) || opts$interval <= 0) {
      jaspNg::jasp_validation_error("Interval must be strictly positive.", option = "interval")
    }
    if (has_any_test) {
      ev_data <- list(events = as.integer(opts$observed_occurrences), time = as.numeric(opts$interval))
      ready <- TRUE
    }
  }

  rows <- list()
  fns <- character(0)
  if (ready) {
    res <- .pr_one_sample_step(
      events      = ev_data$events,
      time_val    = ev_data$time,
      test_rate   = opts$test_rate,
      alternative = opts$alternative,
      conf_level  = opts$conf_level,
      run_exact   = opts$exact_test,
      run_normal  = opts$normal_approx
    )
    add_row <- function(rec) {
      if (is.null(rec)) return()
      r <- list(method = rec$method, events = rec$events, time = rec$time, rate = rec$rate, pValue = rec$pValue)
      if (isTRUE(opts$normal_approx)) r$statistic <- rec$statistic
      if (isTRUE(opts$rate_ci)) { r$ciLower <- rec$ciLower; r$ciUpper <- rec$ciUpper }
      rows[[length(rows) + 1L]] <<- r
    }
    add_row(res$exact)
    add_row(res$normal)

    r0 <- opts$test_rate
    alt_r <- .r_alt(opts$alternative)
    fns <- c(fns, switch(alt_r,
      two.sided = sprintf("Alternative hypothesis: Rate \u2260 %.4g.", r0),
      greater   = sprintf("Alternative hypothesis: Rate > %.4g.", r0),
      less      = sprintf("Alternative hypothesis: Rate < %.4g.", r0)
    ))
  }

  report$table("outputTable", "One-Sample Poisson Rate Test", columns = cols, rows = rows, footnotes = fns)
  report
}

# =============================================================================
# 8. Two-Sample Poisson Rate (`twoSamplePoissonRate`)
# =============================================================================

TwoSamplePoissonRateOptions <- jaspNg::jasp_options(
  input_type            = jaspNg::opt_enum(c("rawData", "summarized"), default = "rawData"),
  count                 = jaspNg::opt_var(default = ""),
  group                 = jaspNg::opt_var(default = ""),
  time                  = jaspNg::opt_var(default = ""),
  group_one_name        = jaspNg::opt_string(default = ""),
  group_one_occurrences = jaspNg::opt_int(default = 1L, min = 0L),
  group_one_interval    = jaspNg::opt_number(default = 1.0, min = 0.0),
  group_two_name        = jaspNg::opt_string(default = ""),
  group_two_occurrences = jaspNg::opt_int(default = 1L, min = 0L),
  group_two_interval    = jaspNg::opt_number(default = 1.0, min = 0.0),
  test_target           = jaspNg::opt_enum(c("difference", "ratio"), default = "difference"),
  ratio_ci              = jaspNg::opt_bool(default = FALSE),
  conf_level            = jaspNg::opt_ci(default = 0.95),
  ci_method             = jaspNg::opt_enum(c("exact", "normal"), default = "exact"),
  exact_test            = jaspNg::opt_bool(default = TRUE),
  normal_approx         = jaspNg::opt_bool(default = FALSE),
  pooled_se             = jaspNg::opt_bool(default = TRUE),
  test_ratio            = jaspNg::opt_number(default = 1.0, min = 0.0),
  test_difference       = jaspNg::opt_number(default = 0.0),
  alternative           = jaspNg::opt_enum(c("two.sided", "twoSided", "greater", "less"), default = "two.sided"),
  descriptives          = jaspNg::opt_bool(default = TRUE),
  descriptive_ci        = jaspNg::opt_bool(default = FALSE),
  descriptive_conf_level = jaspNg::opt_ci(default = 0.95)
)

.tr_extract_raw_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(view, count_col, group_col, time_col = "") {
    df <- view$to_data_frame()
    cnt <- as.numeric(df[[count_col]])
    grp <- df[[group_col]]
    tm  <- if (nzchar(time_col)) as.numeric(df[[time_col]]) else NULL

    if (any(is.infinite(cnt))) {
      jaspNg::jasp_validation_error("Count/Occurrences must not contain infinite values.", option = "count")
    }
    if (any(cnt[!is.na(cnt)] < 0)) {
      jaspNg::jasp_validation_error("Count/Occurrences must not contain negative values.", option = "count")
    }
    if (!is.null(tm)) {
      if (any(is.infinite(tm))) {
        jaspNg::jasp_validation_error("Interval must not contain infinite values.", option = "time")
      }
      if (any(tm[!is.na(tm)] < 0)) {
        jaspNg::jasp_validation_error("Interval must not contain negative values.", option = "time")
      }
    }

    lvls <- jaspNg::jasp_factor_levels(grp, observed_only = TRUE)
    if (length(lvls) != 2L) {
      jaspNg::jasp_validation_error(
        sprintf("Group variable must have exactly 2 levels (found %d).", length(lvls)),
        option = "group"
      )
    }

    grp_chr <- as.character(grp)
    groups <- vector("list", 2L)
    for (i in 1:2) {
      mask <- !is.na(grp_chr) & (grp_chr == lvls[i])
      c_sub <- cnt[mask]
      c_sub <- c_sub[!is.na(c_sub)]
      events <- as.integer(round(sum(c_sub)))
      if (!is.null(tm)) {
        t_sub <- tm[mask]
        time_val <- sum(t_sub[!is.na(t_sub)])
      } else {
        time_val <- as.numeric(length(c_sub))
      }
      if (!is.finite(time_val) || time_val <= 0) {
        jaspNg::jasp_validation_error(sprintf("Group '%s' must have a strictly positive total interval.", lvls[i]))
      }
      groups[[i]] <- list(name = lvls[i], events = events, time = as.numeric(time_val), rate = events / time_val)
    }
    groups
  }

.tr_group_desc_ci_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(events, time_val, conf_level) {
  ci <- tryCatch(
    stats::poisson.test(x = as.integer(events), T = as.numeric(time_val), conf.level = as.numeric(conf_level))$conf.int,
    error = function(e) c(NA_real_, NA_real_)
  )
  c(as.numeric(ci[1L]), as.numeric(ci[2L]))
}

.tr_mover_diff_ci <- function(g1, g2, conf_level, alt_r) {
  r1 <- g1$rate; r2 <- g2$rate; d <- r1 - r2
  lo_lim <- function(ev, tm) stats::poisson.test(ev, tm, conf.level = conf_level, alternative = "greater")$conf.int[1L]
  hi_lim <- function(ev, tm) stats::poisson.test(ev, tm, conf.level = conf_level, alternative = "less")$conf.int[2L]
  tryCatch({
    if (identical(alt_r, "two.sided")) {
      ci1 <- stats::poisson.test(g1$events, g1$time, conf.level = conf_level)$conf.int
      ci2 <- stats::poisson.test(g2$events, g2$time, conf.level = conf_level)$conf.int
      c(d - sqrt((r1 - ci1[1L])^2 + (ci2[2L] - r2)^2),
        d + sqrt((ci1[2L] - r1)^2 + (r2 - ci2[1L])^2))
    } else if (identical(alt_r, "greater")) {
      l1 <- lo_lim(g1$events, g1$time)
      u2 <- hi_lim(g2$events, g2$time)
      c(d - sqrt((r1 - l1)^2 + (u2 - r2)^2), Inf)
    } else {
      u1 <- hi_lim(g1$events, g1$time)
      l2 <- lo_lim(g2$events, g2$time)
      c(-Inf, d + sqrt((u1 - r1)^2 + (r2 - l2)^2))
    }
  }, error = function(e) c(NA_real_, NA_real_))
}

.tr_wald_diff_ci <- function(g1, g2, conf_level, alt_r) {
  se_u <- sqrt(g1$rate / g1$time + g2$rate / g2$time)
  if (!is.finite(se_u)) return(c(NA_real_, NA_real_))
  d <- g1$rate - g2$rate
  alpha <- 1.0 - conf_level
  z <- stats::qnorm(1.0 - alpha / if (identical(alt_r, "two.sided")) 2.0 else 1.0)
  if (identical(alt_r, "two.sided")) c(d - z * se_u, d + z * se_u)
  else if (identical(alt_r, "greater")) c(d - z * se_u, Inf)
  else c(-Inf, d + z * se_u)
}

.tr_ratio_ci <- function(g1, g2, test_ratio, conf_level, alt_r, ci_method) {
  warn_note <- NULL
  if (identical(ci_method, "exact")) {
    ci <- tryCatch(
      as.numeric(stats::poisson.test(
        x           = c(g1$events, g2$events),
        T           = c(g1$time, g2$time),
        r           = test_ratio,
        alternative = alt_r,
        conf.level  = conf_level
      )$conf.int),
      error = function(e) { warn_note <<- "Exact CI could not be computed."; c(NA_real_, NA_real_) }
    )
    return(list(ci = ci, warn = warn_note))
  }
  if (g1$events == 0L || g2$events == 0L) {
    return(list(ci = c(NA_real_, NA_real_), warn = "Normal approximation CI for ratio requires both event counts > 0."))
  }
  alpha <- 1.0 - conf_level
  z <- stats::qnorm(1.0 - alpha / if (identical(alt_r, "two.sided")) 2.0 else 1.0)
  log_rat <- log(g1$rate / g2$rate)
  se_lr <- sqrt(1.0 / g1$events + 1.0 / g2$events)
  ci <- if (identical(alt_r, "two.sided")) c(exp(log_rat - z * se_lr), exp(log_rat + z * se_lr))
  else if (identical(alt_r, "greater")) c(exp(log_rat - z * se_lr), Inf)
  else c(0.0, exp(log_rat + z * se_lr))
  list(ci = ci, warn = NULL)
}

.tr_two_sample_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(g1, g2, test_target, test_ratio, test_difference, alternative,
           run_exact, run_normal, pooled_se, with_ci, ci_method, conf_level) {
    alt_r <- .r_alt(alternative)
    is_diff <- identical(test_target, "difference")
    rows <- list()
    notes <- character(0)

    if (is_diff) {
      ci_pair <- if (isTRUE(with_ci)) {
        if (identical(ci_method, "exact")) .tr_mover_diff_ci(g1, g2, conf_level, alt_r)
        else .tr_wald_diff_ci(g1, g2, conf_level, alt_r)
      } else c(NA_real_, NA_real_)

      if (isTRUE(run_exact)) {
        if (test_difference != 0.0) {
          notes <- c(notes, "Exact test for the difference is only available when the hypothesized difference is 0.")
        } else {
          pt <- tryCatch(
            stats::poisson.test(x = c(g1$events, g2$events), T = c(g1$time, g2$time), r = 1.0, alternative = alt_r),
            error = function(e) list(error = .clean_err_msg(e))
          )
          if (!is.null(pt$error)) {
            notes <- c(notes, paste("Warning:", pt$error))
          } else {
            rows[[length(rows) + 1L]] <- list(
              method    = "Exact",
              rate1     = g1$rate,
              rate2     = g2$rate,
              effect    = g1$rate - g2$rate,
              statistic = NA_real_,
              pValue    = as.numeric(pt$p.value),
              ciLower   = ci_pair[1L],
              ciUpper   = ci_pair[2L]
            )
          }
        }
      }

      if (isTRUE(run_normal)) {
        diff_val <- g1$rate - g2$rate
        pooled_rate <- (as.numeric(g1$events) + as.numeric(g2$events)) / (g1$time + g2$time)
        se_pooled <- sqrt(pooled_rate * (1.0 / g1$time + 1.0 / g2$time))
        se_unpooled <- sqrt(g1$rate / g1$time + g2$rate / g2$time)
        se_use <- if (isTRUE(pooled_se)) se_pooled else se_unpooled

        if (isTRUE(pooled_se) && test_difference != 0.0) {
          notes <- c(notes, sprintf(
            "Warning: The pooled standard error assumes a hypothesized difference of 0, but the hypothesized difference is %.4g. Select the unpooled standard error instead.",
            test_difference
          ))
        }
        if (!is.finite(se_use) || se_use == 0.0) {
          notes <- c(notes, "Warning: Normal approximation for the difference could not be computed (zero standard error).")
        } else {
          z_stat <- (diff_val - test_difference) / se_use
          p_val <- switch(alt_r,
            two.sided = 2.0 * stats::pnorm(-abs(z_stat)),
            greater   = stats::pnorm(z_stat, lower.tail = FALSE),
            less      = stats::pnorm(z_stat)
          )
          rows[[length(rows) + 1L]] <- list(
            method    = "Normal approximation",
            rate1     = g1$rate,
            rate2     = g2$rate,
            effect    = diff_val,
            statistic = as.numeric(z_stat),
            pValue    = as.numeric(p_val),
            ciLower   = ci_pair[1L],
            ciUpper   = ci_pair[2L]
          )
        }
      }
    } else {
      rc_obj <- if (isTRUE(with_ci)) {
        .tr_ratio_ci(g1, g2, test_ratio, conf_level, alt_r, ci_method)
      } else {
        list(ci = c(NA_real_, NA_real_), warn = NULL)
      }
      if (!is.null(rc_obj$warn)) notes <- c(notes, paste("Warning:", rc_obj$warn))

      if (isTRUE(run_exact)) {
        pt <- tryCatch(
          stats::poisson.test(
            x = c(g1$events, g2$events), T = c(g1$time, g2$time),
            r = test_ratio, alternative = alt_r, conf.level = conf_level
          ),
          error = function(e) list(error = .clean_err_msg(e))
        )
        if (!is.null(pt$error)) {
          notes <- c(notes, paste("Warning:", pt$error))
        } else {
          rows[[length(rows) + 1L]] <- list(
            method    = "Exact",
            rate1     = g1$rate,
            rate2     = g2$rate,
            effect    = g1$rate / g2$rate,
            statistic = NA_real_,
            pValue    = as.numeric(pt$p.value),
            ciLower   = rc_obj$ci[1L],
            ciUpper   = rc_obj$ci[2L]
          )
        }
      }

      if (isTRUE(run_normal)) {
        n_tot <- as.numeric(g1$events) + as.numeric(g2$events)
        p0 <- test_ratio * g1$time / (test_ratio * g1$time + g2$time)
        if (n_tot == 0.0) {
          notes <- c(notes, "Warning: Normal approximation requires at least one observed event.")
        } else {
          p_hat <- as.numeric(g1$events) / n_tot
          z_stat <- (p_hat - p0) / sqrt(p0 * (1.0 - p0) / n_tot)
          p_val <- switch(alt_r,
            two.sided = 2.0 * stats::pnorm(-abs(z_stat)),
            greater   = stats::pnorm(z_stat, lower.tail = FALSE),
            less      = stats::pnorm(z_stat)
          )
          rows[[length(rows) + 1L]] <- list(
            method    = "Normal approximation",
            rate1     = g1$rate,
            rate2     = g2$rate,
            effect    = g1$rate / g2$rate,
            statistic = as.numeric(z_stat),
            pValue    = as.numeric(p_val),
            ciLower   = rc_obj$ci[1L],
            ciUpper   = rc_obj$ci[2L]
          )
        }
      }
    }

    list(rows = rows, notes = unique(notes))
  }

#' Two-Sample Poisson Rate Test (`twoSamplePoissonRate`).
#' @export
twoSamplePoissonRate <- jaspNg::jasp_analysis(
  "twoSamplePoissonRate",
  options    = TwoSamplePoissonRateOptions,
  input_mode = "multi"
) %jasp% function(datasets, opts) {
  data <- if (length(datasets) > 0L) datasets[[1L]] else NULL
  report <- jaspNg::jasp_report()

  if (identical(opts$test_target, "ratio") && (!is.finite(opts$test_ratio) || opts$test_ratio <= 0)) {
    jaspNg::jasp_validation_error("Hypothesized ratio must be strictly positive.", option = "testRatio")
  }

  has_any_test <- isTRUE(opts$exact_test) || isTRUE(opts$normal_approx)
  cnt_var <- .norm_var_opt(opts$count)
  grp_var <- .norm_var_opt(opts$group)
  tm_var  <- .norm_var_opt(opts$time)

  ready <- FALSE
  groups <- NULL
  if (identical(opts$input_type, "rawData")) {
    if (has_any_test && nzchar(cnt_var) && nzchar(grp_var) && .has_cols(data, c(cnt_var, grp_var, tm_var))) {
      req <- unique(c(cnt_var, grp_var, if (nzchar(tm_var)) tm_var))
      groups <- .tr_extract_raw_step(data$select(req), count_col = cnt_var, group_col = grp_var, time_col = tm_var)
      ready <- TRUE
    }
  } else {
    if (!is.finite(opts$group_one_interval) || opts$group_one_interval <= 0) {
      jaspNg::jasp_validation_error("Group 1 interval must be strictly positive.", option = "groupOneInterval")
    }
    if (!is.finite(opts$group_two_interval) || opts$group_two_interval <= 0) {
      jaspNg::jasp_validation_error("Group 2 interval must be strictly positive.", option = "groupTwoInterval")
    }
    if (has_any_test) {
      n1 <- trimws(opts$group_one_name)
      n2 <- trimws(opts$group_two_name)
      e1 <- as.integer(opts$group_one_occurrences); t1 <- as.numeric(opts$group_one_interval)
      e2 <- as.integer(opts$group_two_occurrences); t2 <- as.numeric(opts$group_two_interval)
      groups <- list(
        list(name = if (nzchar(n1)) n1 else "Group 1", events = e1, time = t1, rate = e1 / t1),
        list(name = if (nzchar(n2)) n2 else "Group 2", events = e2, time = t2, rate = e2 / t2)
      )
      ready <- TRUE
    }
  }

  # 1. Descriptives table
  if (isTRUE(opts$descriptives)) {
    desc_cols <- list(
      jaspNg::jasp_col("groupName", "Group", "string"),
      jaspNg::jasp_col("events", "Occurrences", "int"),
      jaspNg::jasp_col("time", "Interval", "number"),
      jaspNg::jasp_col("rate", "Rate", "number")
    )
    if (isTRUE(opts$descriptive_ci)) {
      ov <- sprintf("%s%% Confidence Interval", .fmt_ci_pct(opts$descriptive_conf_level))
      desc_cols <- c(desc_cols, list(
        jaspNg::jasp_col("ciLower", "Lower", "number", overtitle = ov),
        jaspNg::jasp_col("ciUpper", "Upper", "number", overtitle = ov)
      ))
    }
    desc_rows <- list()
    desc_fns <- character(0)
    if (ready) {
      for (g in groups) {
        r <- list(groupName = g$name, events = g$events, time = g$time, rate = g$rate)
        if (isTRUE(opts$descriptive_ci)) {
          ci <- .tr_group_desc_ci_step(g$events, g$time, opts$descriptive_conf_level)
          r$ciLower <- ci[1L]; r$ciUpper <- ci[2L]
        }
        desc_rows[[length(desc_rows) + 1L]] <- r
      }
      if (isTRUE(opts$descriptive_ci)) {
        desc_fns <- c(desc_fns, "Confidence interval for \u03bb based on the exact Poisson distribution.")
      }
    }
    report$table("descriptivesTable", "Descriptive Statistics", columns = desc_cols, rows = desc_rows, footnotes = desc_fns)
  }

  # 2. Main Test table
  is_diff <- identical(opts$test_target, "difference")
  eff_title <- if (is_diff) "Difference" else "Ratio"
  main_cols <- list(
    jaspNg::jasp_col("method", "Method", "string"),
    jaspNg::jasp_col("rate1", "Rate\u2081", "number"),
    jaspNg::jasp_col("rate2", "Rate\u2082", "number"),
    jaspNg::jasp_col("effect", eff_title, "number")
  )
  if (isTRUE(opts$normal_approx)) {
    main_cols[[length(main_cols) + 1L]] <- jaspNg::jasp_col("statistic", "z", "number", symbol = "z")
  }
  main_cols[[length(main_cols) + 1L]] <- jaspNg::jasp_col("pValue", "p", "pvalue", symbol = "p")
  if (isTRUE(opts$ratio_ci)) {
    ov <- sprintf("%s%% CI on %s", .fmt_ci_pct(opts$conf_level), eff_title)
    main_cols <- c(main_cols, list(
      jaspNg::jasp_col("ciLower", "Lower", "number", overtitle = ov),
      jaspNg::jasp_col("ciUpper", "Upper", "number", overtitle = ov)
    ))
  }

  main_rows <- list()
  main_fns <- character(0)
  if (ready) {
    res <- .tr_two_sample_step(
      g1              = groups[[1L]],
      g2              = groups[[2L]],
      test_target     = opts$test_target,
      test_ratio      = opts$test_ratio,
      test_difference = opts$test_difference,
      alternative     = opts$alternative,
      run_exact       = opts$exact_test,
      run_normal      = opts$normal_approx,
      pooled_se       = opts$pooled_se,
      with_ci         = opts$ratio_ci,
      ci_method       = opts$ci_method,
      conf_level      = opts$conf_level
    )
    for (rec in res$rows) {
      r <- list(method = rec$method, rate1 = rec$rate1, rate2 = rec$rate2, effect = rec$effect, pValue = rec$pValue)
      if (isTRUE(opts$normal_approx)) r$statistic <- rec$statistic
      if (isTRUE(opts$ratio_ci)) { r$ciLower <- rec$ciLower; r$ciUpper <- rec$ciUpper }
      main_rows[[length(main_rows) + 1L]] <- r
    }
    main_fns <- c(main_fns, res$notes)

    alt_r <- .r_alt(opts$alternative)
    if (is_diff) {
      d0 <- opts$test_difference
      main_fns <- c(main_fns, switch(alt_r,
        two.sided = sprintf("H\u2081: Rate\u2081 \u2212 Rate\u2082 \u2260 %.4g.", d0),
        greater   = sprintf("H\u2081: Rate\u2081 \u2212 Rate\u2082 > %.4g.", d0),
        less      = sprintf("H\u2081: Rate\u2081 \u2212 Rate\u2082 < %.4g.", d0)
      ))
      if (isTRUE(opts$ratio_ci)) {
        main_fns <- c(main_fns, if (identical(opts$ci_method, "exact")) {
          "Confidence interval for the difference based on the MOVER method combining exact single-rate Poisson intervals (Zou & Donner, 2008)."
        } else {
          "Confidence interval for the difference based on the unpooled standard-error normal approximation."
        })
      }
    } else {
      r0 <- opts$test_ratio
      main_fns <- c(main_fns, switch(alt_r,
        two.sided = sprintf("H\u2081: Rate\u2081/Rate\u2082 \u2260 %.4g.", r0),
        greater   = sprintf("H\u2081: Rate\u2081/Rate\u2082 > %.4g.", r0),
        less      = sprintf("H\u2081: Rate\u2081/Rate\u2082 < %.4g.", r0)
      ))
      if (isTRUE(opts$ratio_ci)) {
        main_fns <- c(main_fns, if (identical(opts$ci_method, "exact")) {
          "Confidence interval for the ratio based on the exact conditional Poisson method (matching the exact test)."
        } else {
          "Confidence interval for the ratio based on the Wald approximation for the log rate-ratio; the accompanying normal-approximation test uses a conditional binomial score statistic."
        })
      }
    }
    main_fns <- c(main_fns, sprintf("Group 1 = %s; Group 2 = %s.", groups[[1L]]$name, groups[[2L]]$name))
  }

  report$table("outputTable", "Two-Sample Poisson Rate Test", columns = main_cols, rows = main_rows, footnotes = main_fns)
  report
}
