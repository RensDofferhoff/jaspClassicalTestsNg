# Classical Proportions Tests: `singleProportion`, `twoProportions`, `multipleProportions`.
# Uses `stats::binom.test`, `stats::prop.test`, `stats::fisher.test`, `jaspStatsNg`, and `jaspGraphsNg`.

# =============================================================================
# 4. One Proportion (`singleProportion`)
# =============================================================================

SingleProportionOptions <- jaspNg::jasp_options(
  variables                  = jaspNg::opt_vars(default = character(0), max_levels = 50L),
  counts                     = jaspNg::opt_var(default = ""),
  test_value                 = jaspNg::opt_any(default = "0.5"),
  alternative                = jaspNg::opt_enum(c("twoSided", "two.sided", "greater", "less"), default = "twoSided"),
  ci                         = jaspNg::opt_bool(default = FALSE),
  ci_level                   = jaspNg::opt_ci(default = 0.95),
  vovk_sellke                = jaspNg::opt_bool(default = FALSE),
  descriptives_plot          = jaspNg::opt_bool(default = FALSE),
  descriptives_plot_ci_level = jaspNg::opt_ci(default = 0.95)
)

.sp_aggregate_var_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, var_col, counts_col = "") {
  df <- view$to_data_frame()
  vec_raw <- df[[var_col]]
  if (nzchar(counts_col)) {
    cnt_raw <- suppressWarnings(as.numeric(df[[counts_col]]))
    keep_c <- !is.na(cnt_raw)
    if (!any(keep_c)) {
      jaspNg::jasp_validation_error("The counts variable contains no observed values.", option = "counts")
    }
    cnt_valid <- cnt_raw[keep_c]
    if (any(!is.finite(cnt_valid))) {
      jaspNg::jasp_validation_error("Counts must not contain infinite values.", option = "counts")
    }
    if (any(cnt_valid < 0)) {
      jaspNg::jasp_validation_error("Counts must not contain negative values.", option = "counts")
    }
    if (any(cnt_valid != round(cnt_valid))) {
      jaspNg::jasp_validation_error("Counts must contain only integer values.", option = "counts")
    }
    if (any(cnt_valid > .Machine$integer.max) || sum(cnt_valid) > .Machine$integer.max) {
      jaspNg::jasp_validation_error("Counts exceed maximum supported integer value.", option = "counts")
    }
    vec_raw <- vec_raw[keep_c]
    cnt_int <- as.integer(round(cnt_valid))
  } else {
    cnt_int <- NULL
  }

  ok_v <- !is.na(vec_raw)
  lvls <- jaspNg::jasp_factor_levels(vec_raw[ok_v], observed_only = TRUE)
  if (length(lvls) == 0L) {
    return(list(levels = character(0), counts = integer(0), total = 0L))
  }
  vec_chr <- as.character(vec_raw[ok_v])
  if (!is.null(cnt_int)) {
    cnt_v <- cnt_int[ok_v]
    cnt_by_lvl <- vapply(lvls, function(lv) as.integer(sum(cnt_v[vec_chr == lv])), integer(1L), USE.NAMES = FALSE)
    n_tot <- as.integer(sum(cnt_by_lvl))
  } else {
    cnt_by_lvl <- vapply(lvls, function(lv) as.integer(sum(vec_chr == lv)), integer(1L), USE.NAMES = FALSE)
    n_tot <- as.integer(length(vec_chr))
  }
  list(levels = lvls, counts = cnt_by_lvl, total = n_tot)
}

.sp_binom_test_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(cnt, n_tot, test_val, alt_r) {
  res <- stats::binom.test(
    x           = as.integer(cnt),
    n           = as.integer(n_tot),
    p           = as.numeric(test_val),
    alternative = alt_r
  )
  list(
    counts     = as.integer(cnt),
    total      = as.integer(n_tot),
    proportion = as.numeric(cnt) / as.numeric(n_tot),
    p          = as.numeric(res$p.value)
  )
}

.sp_binom_ci_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(cnt, n_tot, test_val, alt_r, ci_level) {
  res <- stats::binom.test(
    x           = as.integer(cnt),
    n           = as.integer(n_tot),
    p           = as.numeric(test_val),
    alternative = alt_r,
    conf.level  = as.numeric(ci_level)
  )
  c(as.numeric(res$conf.int[1L]), as.numeric(res$conf.int[2L]))
}

#' One Proportion / Binomial Test (`singleProportion`).
#' @export
singleProportion <- jaspNg::jasp_analysis(
  "singleProportion",
  options    = SingleProportionOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  vars <- opts$variables[nzchar(opts$variables)]
  cnt_var <- .norm_var_opt(opts$counts)

  if (length(vars) == 0L || !.has_cols(data, c(vars, cnt_var))) {
    report$callout(
      id      = "hint",
      content = "Select one or more categorical variables to run the Binomial Test.",
      level   = "info",
      title   = "Binomial Test"
    )
    return(report)
  }

  test_val <- jaspNg::jasp_parse_formula_num(opts$test_value, default = 0.5, name = "testValue")
  test_str <- jaspNg::jasp_raw_formula_str(opts$test_value, test_val)
  alt_r <- .r_alt(opts$alternative)

  if (!is.finite(test_val) || test_val < 0.0 || test_val > 1.0) {
    jaspNg::jasp_validation_error("Test value must be between 0 and 1.", option = "testValue")
  }
  if (test_val == 1.0 && identical(alt_r, "greater")) {
    jaspNg::jasp_validation_error("Cannot test the hypothesis that the proportion is greater than 1.", option = "testValue")
  }
  if (test_val == 0.0 && identical(alt_r, "less")) {
    jaspNg::jasp_validation_error("Cannot test the hypothesis that the proportion is less than 0.", option = "testValue")
  }

  ci_lvl <- opts$ci_level
  plot_ci_lvl <- opts$descriptives_plot_ci_level

  cols <- list(
    jaspNg::jasp_col("variable", "Variable", "string"),
    jaspNg::jasp_col("level", "Level", "string"),
    jaspNg::jasp_col("counts", "Counts", "int"),
    jaspNg::jasp_col("total", "Total", "int"),
    jaspNg::jasp_col("proportion", "Proportion", "number"),
    jaspNg::jasp_col("p", "p", "pvalue")
  )
  if (isTRUE(opts$vovk_sellke)) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("vovk_sellke", "VS-MPR*", "number")
  }
  if (isTRUE(opts$ci)) {
    ov <- sprintf("%s%% CI for Proportion", .fmt_ci_pct(ci_lvl))
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("lower_ci", "Lower", "number", overtitle = ov)
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("upper_ci", "Upper", "number", overtitle = ov)
  }

  rows <- list()
  plot_payloads <- list()

  for (i in seq_along(vars)) {
    jaspNg::jasp_check_cancelled()
    v <- vars[i]
    v_disp <- .disp(data, v)
    req <- unique(c(v, if (nzchar(cnt_var)) cnt_var))
    agg <- .sp_aggregate_var_step(data$select(req), var_col = v, counts_col = cnt_var)
    if (length(agg$levels) == 0L || agg$total <= 0L) {
      jaspNg::jasp_validation_error(
        sprintf("Variable '%s' has no valid observations.", v_disp),
        option = "variables", variable = v_disp
      )
    }

    p_props <- numeric(length(agg$levels))
    p_lo    <- numeric(length(agg$levels))
    p_hi    <- numeric(length(agg$levels))

    for (li in seq_along(agg$levels)) {
      lv  <- agg$levels[li]
      cnt <- agg$counts[li]
      res <- .sp_binom_test_step(cnt, agg$total, test_val, alt_r)
      row_obj <- list(
        variable   = v_disp,
        level      = lv,
        counts     = res$counts,
        total      = res$total,
        proportion = res$proportion,
        p          = res$p
      )
      if (isTRUE(opts$vovk_sellke)) {
        row_obj$vovk_sellke <- .vovk_sellke_mpr(res$p)
      }
      if (isTRUE(opts$ci)) {
        ci_rng <- .sp_binom_ci_step(cnt, agg$total, test_val, alt_r, ci_lvl)
        row_obj$lower_ci <- ci_rng[1L]
        row_obj$upper_ci <- ci_rng[2L]
      }
      rows[[length(rows) + 1L]] <- row_obj

      if (isTRUE(opts$descriptives_plot)) {
        pci <- .sp_binom_ci_step(cnt, agg$total, test_val, "two.sided", plot_ci_lvl)
        p_props[li] <- res$proportion
        p_lo[li]    <- pci[1L]
        p_hi[li]    <- pci[2L]
      }
    }

    if (isTRUE(opts$descriptives_plot)) {
      plot_payloads[[length(plot_payloads) + 1L]] <- list(
        id       = jaspNg::jasp_safe_slug_id("plots/descriptives", v_disp, idx = i),
        title    = sprintf("Descriptives Plot \u2014 %s", v_disp),
        var_disp = v_disp,
        lvls     = agg$levels,
        props    = p_props,
        lo       = p_lo,
        hi       = p_hi
      )
    }
  }

  fn_texts <- character(0)
  if (isTRUE(opts$vovk_sellke)) {
    fn_texts <- c(fn_texts, "* Vovk-Sellke Maximum p-Ratio: Based on a two-sided p-value, the maximum possible odds in favor of H\u2081 over H\u2080 equals 1/(-e p log(p)) for p \u2264 .37 (Sellke, Bayarri, & Berger, 2001).")
  }
  hyp_fn <- if (identical(alt_r, "less")) {
    sprintf("For all tests, the alternative hypothesis specifies that the proportion is less than %s.", test_str)
  } else if (identical(alt_r, "greater")) {
    sprintf("For all tests, the alternative hypothesis specifies that the proportion is greater than %s.", test_str)
  } else {
    sprintf("Proportions tested against value: %s.", test_str)
  }
  fn_texts <- c(fn_texts, hyp_fn)

  report$table("binomial", "Binomial Test", cols, rows, footnotes = fn_texts)

  if (isTRUE(opts$descriptives_plot) && length(plot_payloads) > 0L) {
    for (pl in plot_payloads) {
      spec <- .plot_binom_descriptives(
        levels     = pl$lvls,
        props      = pl$props,
        ci_lo      = pl$lo,
        ci_hi      = pl$hi,
        test_value = test_val,
        var_label  = pl$var_disp,
        ci_level   = plot_ci_lvl,
        width      = 480L,
        height     = 320L
      )
      report$plot(pl$id, pl$title, spec, width = 480L, height = 320L)
    }
  }

  report
}

# =============================================================================
# Shared helpers for `twoProportions` and `multipleProportions`
# =============================================================================

.mp_aggregate_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(view, factor_col, succ_col, size_col = "") {
    df <- view$to_data_frame()
    fac_raw <- df[[factor_col]]
    suc_raw <- df[[succ_col]]
    sz_raw  <- if (nzchar(size_col)) df[[size_col]] else NULL

    keep <- !is.na(fac_raw) & !is.na(suc_raw)
    if (!is.null(sz_raw)) keep <- keep & !is.na(sz_raw)
    n_removed <- as.integer(sum(!keep))

    fac_kept <- fac_raw[keep]
    suc_kept <- suc_raw[keep]
    sz_kept  <- if (!is.null(sz_raw)) sz_raw[keep] else NULL

    lvls <- jaspNg::jasp_factor_levels(fac_kept, observed_only = TRUE)
    if (length(lvls) == 0L) {
      return(list(ready = FALSE, levels = character(0), successes = numeric(0), sample_size = numeric(0), n_removed = n_removed))
    }

    fac_f <- factor(as.character(fac_kept), levels = lvls)
    is_individual <- length(lvls) != length(fac_f)

    if (is_individual) {
      if (nzchar(size_col)) {
        jaspNg::jasp_validation_error(
          "No sample size should be provided when the individual successes for each factor level are specified.",
          option = "sampleSize"
        )
      }
      suc_u <- unique(suc_kept)
      if (length(suc_u) != 2L) {
        jaspNg::jasp_validation_error(
          "The successes variable must have exactly two levels when the sample size is not specified.",
          option = "successes"
        )
      }
      suc_for_tab <- if (is.factor(suc_kept)) droplevels(suc_kept) else suc_kept
      freqs <- table(fac_f, suc_for_tab)
      lvls_out <- rownames(freqs)
      succ_out <- as.numeric(freqs[, 2L])
      size_out <- as.numeric(rowSums(freqs))
    } else {
      if (!nzchar(size_col)) {
        return(list(ready = FALSE, levels = character(0), successes = numeric(0), sample_size = numeric(0), n_removed = n_removed))
      }
      ord_idx <- match(lvls, as.character(fac_f))
      lvls_out <- lvls
      succ_out <- as.numeric(suc_kept[ord_idx])
      size_out <- as.numeric(sz_kept[ord_idx])
    }

    list(
      ready       = TRUE,
      levels      = as.character(lvls_out),
      successes   = succ_out,
      sample_size = size_out,
      n_removed   = n_removed
    )
  }

.mp_validate_counts <- function(agg) {
  succ <- agg$successes
  sz   <- agg$sample_size
  if (any(!is.finite(succ)) || any(!is.finite(sz))) {
    jaspNg::jasp_validation_error("Successes and sample size must contain only finite values.")
  }
  if (any(succ < 0) || any(sz < 0)) {
    jaspNg::jasp_validation_error("Successes and sample size must be non-negative.")
  }
  if (any(succ != round(succ))) {
    jaspNg::jasp_validation_error("Invalid successes: variable must contain only integer values.", option = "successes")
  }
  if (any(sz != round(sz))) {
    jaspNg::jasp_validation_error("Invalid sample size: variable must contain only integer values.", option = "sampleSize")
  }
  if (any(succ > sz)) {
    jaspNg::jasp_validation_error("The sample size must be at least as large as the number of successes.")
  }
  if (any(sz < 1)) {
    jaspNg::jasp_validation_error("Invalid sample size: each group must contain at least one observation.", option = "sampleSize")
  }
  invisible(TRUE)
}

.mp_missing_note <- function(n_removed) {
  if (is.null(n_removed) || n_removed <= 0L) return(NULL)
  if (n_removed == 1L) {
    "1 row with missing values was removed."
  } else {
    sprintf("%d rows with missing values were removed.", as.integer(n_removed))
  }
}

.mp_binom_cis_step <- jaspNg::jasp_step(cache = "auto") %jasp% function(successes, sample_size, ci_level) {
  k <- length(successes)
  lo <- rep(NA_real_, k)
  hi <- rep(NA_real_, k)
  for (i in seq_len(k)) {
    ci <- tryCatch(
      stats::binom.test(as.integer(round(successes[i])), as.integer(round(sample_size[i])),
                        conf.level = as.numeric(ci_level))$conf.int,
      error = function(e) c(NA_real_, NA_real_)
    )
    lo[i] <- as.numeric(ci[1L])
    hi[i] <- as.numeric(ci[2L])
  }
  list(lower = lo, upper = hi)
}

.mp_emit_descriptives <- function(report, agg, opts, factor_label, ready) {
  as_counts <- identical(opts$descriptives_display, "counts")
  shows_prop <- !as_counts

  if (isTRUE(opts$descriptives_table)) {
    with_ci <- isTRUE(opts$descriptives_table_ci) && shows_prop
    cols <- list(
      jaspNg::jasp_col("level", if (nzchar(factor_label)) factor_label else "Factor", "string"),
      jaspNg::jasp_col("observed", "Observed", if (as_counts) "int" else "number"),
      jaspNg::jasp_col("size", "Sample size", "int")
    )
    if (with_ci) {
      ov <- sprintf("%s%% Confidence Interval", .fmt_ci_pct(opts$descriptives_table_ci_level))
      cols <- c(cols, list(
        jaspNg::jasp_col("lowerCI", "Lower", "number", overtitle = ov),
        jaspNg::jasp_col("upperCI", "Upper", "number", overtitle = ov)
      ))
    }

    rows <- list()
    fns <- character(0)
    if (isTRUE(ready)) {
      obs_vals <- if (as_counts) as.integer(round(agg$successes)) else (agg$successes / agg$sample_size)
      cis <- if (with_ci) .mp_binom_cis_step(agg$successes, agg$sample_size, opts$descriptives_table_ci_level) else NULL
      for (i in seq_along(agg$levels)) {
        r <- list(
          level    = agg$levels[i],
          observed = obs_vals[i],
          size     = as.integer(round(agg$sample_size[i]))
        )
        if (with_ci) {
          r$lowerCI <- cis$lower[i]
          r$upperCI <- cis$upper[i]
        }
        rows[[length(rows) + 1L]] <- r
      }
      if (with_ci) {
        fns <- c(fns, "Confidence intervals are for \u03b8 (the population proportion), based on independent binomial distributions (Clopper-Pearson).")
      }
      mn <- .mp_missing_note(agg$n_removed)
      if (!is.null(mn)) fns <- c(fns, mn)
    }
    report$table("descriptivesTable", "Descriptives", columns = cols, rows = rows, footnotes = fns)
  }

  if (isTRUE(opts$descriptives_plot) && isTRUE(ready)) {
    with_ci_p <- isTRUE(opts$descriptives_plot_ci) && shows_prop
    vals <- if (as_counts) as.numeric(agg$successes) else (agg$successes / agg$sample_size)
    cis_p <- if (with_ci_p) .mp_binom_cis_step(agg$successes, agg$sample_size, opts$descriptives_plot_ci_level) else NULL
    spec <- .plot_horizontal_bar(
      categories    = agg$levels,
      values        = vals,
      ci_lower      = if (!is.null(cis_p)) cis_p$lower else NULL,
      ci_upper      = if (!is.null(cis_p)) cis_p$upper else NULL,
      x_label       = if (nzchar(factor_label)) factor_label else "Factor",
      y_label       = if (as_counts) "Observed counts" else "Observed proportions",
      ci_level      = opts$descriptives_plot_ci_level,
      is_proportion = shows_prop,
      width         = 480L,
      height        = 320L
    )
    report$plot("descriptivesPlot", "Descriptives Plot", spec, width = 480L, height = 320L)
  }
}

# =============================================================================
# 5. Two Proportions (`twoProportions`)
# =============================================================================

TwoProportionsOptions <- jaspNg::jasp_options(
  factor                     = jaspNg::opt_var(default = ""),
  successes                  = jaspNg::opt_var(default = ""),
  sample_size                = jaspNg::opt_var(default = ""),
  alternative                = jaspNg::opt_enum(c("two.sided", "twoSided", "greater", "less"), default = "two.sided"),
  chi_squared_test           = jaspNg::opt_bool(default = TRUE),
  fisher_test                = jaspNg::opt_bool(default = FALSE),
  ci                         = jaspNg::opt_bool(default = TRUE),
  ci_level                   = jaspNg::opt_ci(default = 0.95),
  relative_risk              = jaspNg::opt_bool(default = FALSE),
  odds_ratio                 = jaspNg::opt_bool(default = FALSE),
  continuity_correction      = jaspNg::opt_bool(default = FALSE),
  vovk_sellke                = jaspNg::opt_bool(default = FALSE),
  descriptives_display       = jaspNg::opt_enum(c("counts", "proportions"), default = "counts"),
  descriptives_table         = jaspNg::opt_bool(default = FALSE),
  descriptives_table_ci      = jaspNg::opt_bool(default = FALSE),
  descriptives_table_ci_level = jaspNg::opt_ci(default = 0.95),
  descriptives_plot          = jaspNg::opt_bool(default = FALSE),
  descriptives_plot_ci       = jaspNg::opt_bool(default = TRUE),
  descriptives_plot_ci_level = jaspNg::opt_ci(default = 0.95)
)

.tp_run_tests_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(successes, sample_size, alternative, continuity_correction, run_chisq, run_fisher) {
    alt_r <- .r_alt(alternative)
    x1 <- successes[1L]; n1 <- sample_size[1L]
    x2 <- successes[2L]; n2 <- sample_size[2L]
    mat <- matrix(c(x1, n1 - x1, x2, n2 - x2), nrow = 2L, byrow = TRUE)

    chi_res <- NULL
    chi_warn <- NULL
    if (isTRUE(run_chisq)) {
      res <- tryCatch(
        withCallingHandlers(
          stats::prop.test(successes, sample_size, alternative = alt_r, correct = isTRUE(continuity_correction)),
          warning = function(w) { chi_warn <<- conditionMessage(w); invokeRestart("muffleWarning") }
        ),
        error = function(e) list(error = .clean_err_msg(e))
      )
      if (!is.null(res$error)) {
        chi_res <- res
      } else {
        chi_res <- list(
          statistic = unname(as.numeric(res$statistic)),
          df        = as.integer(round(unname(as.numeric(res$parameter)))),
          p         = as.numeric(res$p.value),
          warning   = chi_warn
        )
      }
    }

    fish_res <- NULL
    if (isTRUE(run_fisher)) {
      res <- tryCatch(
        stats::fisher.test(mat, alternative = alt_r),
        error = function(e) list(error = .clean_err_msg(e))
      )
      if (!is.null(res$error)) {
        fish_res <- res
      } else {
        fish_res <- list(p = as.numeric(res$p.value))
      }
    }

    list(chi = chi_res, fisher = fish_res)
  }

.tp_effect_sizes_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(successes, sample_size, continuity_correction, with_ci, ci_level,
           relative_risk, odds_ratio, fisher_test) {
    x1 <- successes[1L]; n1 <- sample_size[1L]
    x2 <- successes[2L]; n2 <- sample_size[2L]
    p1 <- x1 / n1;       p2 <- x2 / n2
    z  <- if (isTRUE(with_ci)) stats::qnorm(1.0 - (1.0 - ci_level) / 2.0) else NA_real_

    diff_warn <- NULL
    diff_test <- tryCatch(
      withCallingHandlers(
        stats::prop.test(successes, sample_size, alternative = "two.sided",
                         conf.level = ci_level, correct = isTRUE(continuity_correction)),
        warning = function(w) { diff_warn <<- conditionMessage(w); invokeRestart("muffleWarning") }
      ),
      error = function(e) list(error = .clean_err_msg(e))
    )
    if (!is.null(diff_test$error)) return(list(error = diff_test$error))

    ratio_ci <- function(log_est, se_log, valid) {
      if (!isTRUE(valid) || !is.finite(se_log) || !is.finite(log_est)) return(c(NA_real_, NA_real_))
      c(exp(log_est - z * se_log), exp(log_est + z * se_log))
    }

    rows <- list(list(
      measure  = "Difference (p\u2081 \u2212 p\u2082)",
      estimate = as.numeric(p1 - p2),
      lower    = if (isTRUE(with_ci)) as.numeric(diff_test$conf.int[1L]) else NA_real_,
      upper    = if (isTRUE(with_ci)) as.numeric(diff_test$conf.int[2L]) else NA_real_
    ))
    warnings <- character(0)

    if (isTRUE(relative_risk)) {
      rr <- p1 / p2
      valid <- x1 > 0 && x2 > 0
      ci_rr <- if (isTRUE(with_ci) && valid) {
        ratio_ci(log(rr), sqrt((1.0 - p1) / x1 + (1.0 - p2) / x2), TRUE)
      } else {
        c(NA_real_, NA_real_)
      }
      if (isTRUE(with_ci) && !valid) {
        warnings <- c(warnings, "The relative-risk confidence interval is undefined when a success count is zero.")
      }
      rows[[length(rows) + 1L]] <- list(
        measure = "Relative risk", estimate = as.numeric(rr),
        lower = ci_rr[1L], upper = ci_rr[2L]
      )
    }

    if (isTRUE(odds_ratio)) {
      or <- (x1 * (n2 - x2)) / (x2 * (n1 - x1))
      valid <- x1 > 0 && x2 > 0 && (n1 - x1) > 0 && (n2 - x2) > 0
      ci_or <- if (isTRUE(with_ci) && valid) {
        ratio_ci(log(or), sqrt(1 / x1 + 1 / (n1 - x1) + 1 / x2 + 1 / (n2 - x2)), TRUE)
      } else {
        c(NA_real_, NA_real_)
      }
      if (isTRUE(with_ci) && !valid) {
        warnings <- c(warnings, "The odds-ratio confidence interval is undefined when a cell count is zero.")
      }
      rows[[length(rows) + 1L]] <- list(
        measure = "Odds ratio", estimate = as.numeric(or),
        lower = ci_or[1L], upper = ci_or[2L]
      )
    }

    if (isTRUE(fisher_test)) {
      mat <- matrix(c(x1, n1 - x1, x2, n2 - x2), nrow = 2L, byrow = TRUE)
      fish_es <- tryCatch(
        stats::fisher.test(mat, alternative = "two.sided", conf.level = ci_level),
        error = function(e) NULL
      )
      if (!is.null(fish_es)) {
        rows[[length(rows) + 1L]] <- list(
          measure  = "Odds ratio (Fisher's exact)",
          estimate = unname(as.numeric(fish_es$estimate)),
          lower    = if (isTRUE(with_ci)) as.numeric(fish_es$conf.int[1L]) else NA_real_,
          upper    = if (isTRUE(with_ci)) as.numeric(fish_es$conf.int[2L]) else NA_real_
        )
      }
    }

    list(rows = rows, warnings = warnings, error = NULL)
  }

#' Comparison of Two Independent Proportions (`twoProportions`).
#' @export
twoProportions <- jaspNg::jasp_analysis(
  "twoProportions",
  options    = TwoProportionsOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  fac_var  <- .norm_var_opt(opts$factor)
  succ_var <- .norm_var_opt(opts$successes)
  size_var <- .norm_var_opt(opts$sample_size)
  fac_lbl  <- if (nzchar(fac_var)) .disp(data, fac_var) else ""

  agg <- NULL
  ready <- FALSE
  if (nzchar(fac_var) && nzchar(succ_var) && .has_cols(data, c(fac_var, succ_var, size_var))) {
    req <- unique(c(fac_var, succ_var, if (nzchar(size_var)) size_var))
    agg <- .mp_aggregate_step(data$select(req), factor_col = fac_var, succ_col = succ_var, size_col = size_var)
    if (isTRUE(agg$ready)) {
      if (length(agg$levels) != 2L) {
        jaspNg::jasp_validation_error("This analysis requires the factor to have exactly two levels.", option = "factor")
      }
      .mp_validate_counts(agg)
      ready <- TRUE
    }
  }

  # 1 & 2. Descriptives table and plot (come first in Classic)
  .mp_emit_descriptives(report, agg, opts, fac_lbl, ready)

  # 3. Main Test table
  main_cols <- list(
    jaspNg::jasp_col("test", "Test", "string"),
    jaspNg::jasp_col("statistic", "Statistic", "number"),
    jaspNg::jasp_col("df", "df", "int"),
    jaspNg::jasp_col("p", "p", "pvalue")
  )
  main_fns <- character(0)
  if (isTRUE(opts$vovk_sellke)) {
    main_cols[[length(main_cols) + 1L]] <- jaspNg::jasp_col("vovkSellke", "VS-MPR*", "number")
    main_fns <- c(main_fns, "* Vovk-Sellke Maximum p-Ratio: Based on a two-sided p-value, the maximum possible odds in favor of H\u2081 over H\u2080 equals 1/(-e p log(p)) for p \u2264 .37 (Sellke, Bayarri, & Berger, 2001).")
  }

  main_rows <- list()
  if (ready) {
    tres <- .tp_run_tests_step(
      successes             = agg$successes,
      sample_size           = agg$sample_size,
      alternative           = opts$alternative,
      continuity_correction = opts$continuity_correction,
      run_chisq             = opts$chi_squared_test,
      run_fisher            = opts$fisher_test
    )
    if (isTRUE(opts$chi_squared_test) && !is.null(tres$chi)) {
      if (!is.null(tres$chi$error)) {
        main_fns <- c(main_fns, paste("Warning:", tres$chi$error))
      } else {
        r <- list(test = "\u03c7\u00b2", statistic = tres$chi$statistic, df = tres$chi$df, p = tres$chi$p)
        if (isTRUE(opts$vovk_sellke)) r$vovkSellke <- .vovk_sellke_mpr(tres$chi$p)
        main_rows[[length(main_rows) + 1L]] <- r
        if (!is.null(tres$chi$warning)) main_fns <- c(main_fns, paste("Warning:", tres$chi$warning))
      }
    }
    if (isTRUE(opts$fisher_test) && !is.null(tres$fisher)) {
      if (!is.null(tres$fisher$error)) {
        main_fns <- c(main_fns, paste("Warning:", tres$fisher$error))
      } else {
        r <- list(test = "Fisher's exact", statistic = NA_real_, df = NA_integer_, p = tres$fisher$p)
        if (isTRUE(opts$vovk_sellke)) r$vovkSellke <- .vovk_sellke_mpr(tres$fisher$p)
        main_rows[[length(main_rows) + 1L]] <- r
      }
    }
    if (length(main_rows) > 0L) {
      main_fns <- c(main_fns, sprintf("Group 1 = %s; Group 2 = %s.", agg$levels[1L], agg$levels[2L]))
      mn <- .mp_missing_note(agg$n_removed)
      if (!is.null(mn)) main_fns <- c(main_fns, mn)
    }
  }
  report$table("mainTable", "Test of Two Proportions", columns = main_cols, rows = main_rows, footnotes = main_fns)

  # 4. Effect Sizes table
  es_cols <- list(
    jaspNg::jasp_col("measure", "", "string"),
    jaspNg::jasp_col("estimate", "Estimate", "number")
  )
  if (isTRUE(opts$ci)) {
    ov <- sprintf("%s%% Confidence Interval", .fmt_ci_pct(opts$ci_level))
    es_cols <- c(es_cols, list(
      jaspNg::jasp_col("lower", "Lower", "number", overtitle = ov),
      jaspNg::jasp_col("upper", "Upper", "number", overtitle = ov)
    ))
  }

  es_rows <- list()
  es_fns <- character(0)
  if (ready) {
    es_res <- .tp_effect_sizes_step(
      successes             = agg$successes,
      sample_size           = agg$sample_size,
      continuity_correction = opts$continuity_correction,
      with_ci               = opts$ci,
      ci_level              = opts$ci_level,
      relative_risk         = opts$relative_risk,
      odds_ratio            = opts$odds_ratio,
      fisher_test           = opts$fisher_test
    )
    if (!is.null(es_res$error)) {
      es_fns <- c(es_fns, paste("Warning:", es_res$error))
    } else {
      for (r in es_res$rows) {
        row_obj <- list(measure = r$measure, estimate = r$estimate)
        if (isTRUE(opts$ci)) {
          row_obj$lower <- r$lower
          row_obj$upper <- r$upper
        }
        es_rows[[length(es_rows) + 1L]] <- row_obj
      }
      if (length(es_res$warnings) > 0L) {
        es_fns <- c(es_fns, paste("Warning:", es_res$warnings))
      }
      es_fns <- c(es_fns, sprintf("Group 1 = %s; Group 2 = %s.", agg$levels[1L], agg$levels[2L]))
      mn <- .mp_missing_note(agg$n_removed)
      if (!is.null(mn)) es_fns <- c(es_fns, mn)
    }
  }
  report$table("effectSizeTable", "Effect Sizes", columns = es_cols, rows = es_rows, footnotes = es_fns)

  report
}

# =============================================================================
# 6. > 2 Proportions (`multipleProportions`)
# =============================================================================

MultipleProportionsOptions <- jaspNg::jasp_options(
  factor                      = jaspNg::opt_var(default = ""),
  successes                   = jaspNg::opt_var(default = ""),
  sample_size                 = jaspNg::opt_var(default = ""),
  continuity_correction       = jaspNg::opt_bool(default = FALSE),
  vovk_sellke                 = jaspNg::opt_bool(default = FALSE),
  descriptives_display        = jaspNg::opt_enum(c("counts", "proportions"), default = "counts"),
  descriptives_table          = jaspNg::opt_bool(default = FALSE),
  descriptives_table_ci       = jaspNg::opt_bool(default = FALSE),
  descriptives_table_ci_level = jaspNg::opt_ci(default = 0.95),
  descriptives_plot           = jaspNg::opt_bool(default = FALSE),
  descriptives_plot_ci        = jaspNg::opt_bool(default = TRUE),
  descriptives_plot_ci_level  = jaspNg::opt_ci(default = 0.95)
)

.mp_prop_test_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(successes, sample_size, continuity_correction) {
    warn_msg <- NULL
    res <- tryCatch(
      withCallingHandlers(
        stats::prop.test(successes, sample_size, correct = isTRUE(continuity_correction)),
        warning = function(w) { warn_msg <<- conditionMessage(w); invokeRestart("muffleWarning") }
      ),
      error = function(e) list(error = .clean_err_msg(e))
    )
    if (!is.null(res$error)) return(res)
    list(
      chisq   = unname(as.numeric(res$statistic)),
      df      = as.integer(round(unname(as.numeric(res$parameter)))),
      p       = as.numeric(res$p.value),
      warning = warn_msg,
      error   = NULL
    )
  }

#' Chi-Square Test of Equal Proportions (`multipleProportions`).
#' @export
multipleProportions <- jaspNg::jasp_analysis(
  "multipleProportions",
  options    = MultipleProportionsOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  fac_var  <- .norm_var_opt(opts$factor)
  succ_var <- .norm_var_opt(opts$successes)
  size_var <- .norm_var_opt(opts$sample_size)
  fac_lbl  <- if (nzchar(fac_var)) .disp(data, fac_var) else ""

  agg <- NULL
  ready <- FALSE
  if (nzchar(fac_var) && nzchar(succ_var) && .has_cols(data, c(fac_var, succ_var, size_var))) {
    req <- unique(c(fac_var, succ_var, if (nzchar(size_var)) size_var))
    agg <- .mp_aggregate_step(data$select(req), factor_col = fac_var, succ_col = succ_var, size_col = size_var)
    if (isTRUE(agg$ready) && length(agg$levels) >= 2L) {
      .mp_validate_counts(agg)
      ready <- TRUE
    }
  }

  # 1 & 2. Descriptives table and plot
  .mp_emit_descriptives(report, agg, opts, fac_lbl, ready)

  # 3. Main Test table
  main_cols <- list(
    jaspNg::jasp_col("chisq", "\u03c7\u00b2", "number"),
    jaspNg::jasp_col("df", "df", "int"),
    jaspNg::jasp_col("p", "p", "pvalue")
  )
  main_fns <- character(0)
  if (isTRUE(opts$vovk_sellke)) {
    main_cols[[length(main_cols) + 1L]] <- jaspNg::jasp_col("vovkSellke", "VS-MPR*", "number")
    main_fns <- c(main_fns, "* Vovk-Sellke Maximum p-Ratio: Based on a two-sided p-value, the maximum possible odds in favor of H\u2081 over H\u2080 equals 1/(-e p log(p)) for p \u2264 .37 (Sellke, Bayarri, & Berger, 2001).")
  }

  main_rows <- list()
  if (ready) {
    res <- .mp_prop_test_step(agg$successes, agg$sample_size, opts$continuity_correction)
    if (!is.null(res$error)) {
      main_fns <- c(main_fns, paste("Warning:", res$error))
    } else {
      row_obj <- list(chisq = res$chisq, df = res$df, p = res$p)
      if (isTRUE(opts$vovk_sellke)) row_obj$vovkSellke <- .vovk_sellke_mpr(res$p)
      main_rows[[1L]] <- row_obj
      if (!is.null(res$warning)) main_fns <- c(main_fns, paste("Warning:", res$warning))
      mn <- .mp_missing_note(agg$n_removed)
      if (!is.null(mn)) main_fns <- c(main_fns, mn)
    }
  }
  report$table("mainTable", "Test of Equal Proportions", columns = main_cols, rows = main_rows, footnotes = main_fns)

  report
}
