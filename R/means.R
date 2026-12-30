# Classical Means Tests: `oneSampleTests`, `independentSamplesTests`, `pairedSamplesTests`.
# Wired 1:1 to upstream `inst/qml/{oneSampleTests,independentSamplesTests,pairedSamplesTests}.qml`
# and `inst/qml/jaspTTest/*.qml` with Classic R statistical parity and per-item CAS caching.

# =============================================================================
# 1. One Sample Mean (`oneSampleTests`)
# =============================================================================

OneSampleTestsOptions <- jaspNg::jasp_options(
  dependent                     = jaspNg::opt_vars(default = character(0), min_numeric_levels = 2L),
  student                       = jaspNg::opt_bool(default = TRUE),
  wilcoxon                      = jaspNg::opt_bool(default = FALSE),
  z_test                        = jaspNg::opt_bool(default = FALSE),
  z_test_sd                     = jaspNg::opt_number(default = 1.0, min = 1e-12),
  test_value                    = jaspNg::opt_number(default = 0.0),
  alternative                   = jaspNg::opt_enum(c("twoSided", "two.sided", "greater", "less"), default = "twoSided"),
  mean_difference               = jaspNg::opt_bool(default = FALSE),
  mean_difference_ci            = jaspNg::opt_bool(default = FALSE),
  mean_difference_ci_level      = jaspNg::opt_ci(default = 0.95),
  effect_size                   = jaspNg::opt_bool(default = FALSE),
  effect_size_ci                = jaspNg::opt_bool(default = FALSE),
  effect_size_ci_level          = jaspNg::opt_ci(default = 0.95),
  vovk_sellke                   = jaspNg::opt_bool(default = FALSE),
  normality_test                = jaspNg::opt_bool(default = FALSE),
  qq_plot                       = jaspNg::opt_bool(default = FALSE),
  qq_plot_ci                    = jaspNg::opt_bool(default = FALSE),
  qq_plot_ci_level              = jaspNg::opt_ci(default = 0.95),
  descriptives                  = jaspNg::opt_bool(default = FALSE),
  descriptives_plot             = jaspNg::opt_bool(default = FALSE),
  descriptives_plot_ci_level    = jaspNg::opt_ci(default = 0.95),
  bar_plot                      = jaspNg::opt_bool(default = FALSE),
  bar_plot_error_type           = jaspNg::opt_enum(c("ci", "se"), default = "ci"),
  bar_plot_ci_level             = jaspNg::opt_ci(default = 0.95),
  bar_plot_y_axis_fixed_to_zero = jaspNg::opt_bool(default = TRUE),
  raincloud_plot                = jaspNg::opt_bool(default = FALSE),
  raincloud_plot_horizontal     = jaspNg::opt_bool(default = FALSE),
  na_action                     = jaspNg::opt_enum(c("perVariable", "perDependent", "listwise"), default = "perVariable")
)

.ct_extract_one_sample <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, keep_row_ids = NULL) {
  df <- view$to_data_frame(include_row_id = TRUE)
  rids <- df[["__row_id"]]
  x <- as.numeric(df[[2L]])
  ok <- is.finite(x)
  if (!is.null(keep_row_ids)) ok <- ok & (rids %in% keep_row_ids)
  x <- x[ok]
  rids <- as.integer(rids[ok])
  if (length(x) < 2L) {
    jaspNg::jasp_validation_error("Each variable must contain at least 2 finite observations.")
  }
  list(x = x, row_ids = rids)
}

.ct_compute_one_sample_stats <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(vec_obj, student, wilcoxon, z_test, z_test_sd, test_value, alternative,
           mean_ci_level, es_ci_level) {
    x <- vec_obj$x
    n <- as.numeric(length(x))
    alt_r <- .r_alt(alternative)
    rows <- list()
    m_ci_eff <- if (is.null(mean_ci_level)) 0.95 else mean_ci_level

    if (isTRUE(student)) {
      tt <- .one_sample_t_test(x, mu = test_value, alt_r = alt_r, conf_level = m_ci_eff)
      df_s <- tt$df
      if (isTRUE(tt$zero_var)) {
        d <- NA_real_
        se_d <- NA_real_
        es_ci <- c(NA_real_, NA_real_)
      } else {
        d <- tt$diff / tt$sd
        se_d <- sqrt((1 / n) + (d * d) / (2 * n))
        es_ci <- if (!is.null(es_ci_level) && is.finite(d)) {
          jaspStatsNg::js_noncentral_t_ci_for_d(
            t_stat       = d * sqrt(n),
            df           = df_s,
            scale_factor = 1 / sqrt(n),
            ci_level     = es_ci_level,
            alternative  = alt_r
          )
        } else {
          c(NA_real_, NA_real_)
        }
      }
      rows[[length(rows) + 1L]] <- list(
        test     = "Student",
        stat     = tt$stat,
        df       = df_s,
        p        = tt$p,
        mpr      = .vovk_sellke_mpr(tt$p),
        diff     = tt$diff,
        ci_lo    = if (!is.null(mean_ci_level) && !isTRUE(tt$zero_var)) tt$conf_int[1L] else NA_real_,
        ci_hi    = if (!is.null(mean_ci_level) && !isTRUE(tt$zero_var)) tt$conf_int[2L] else NA_real_,
        es       = as.numeric(d),
        se_es    = as.numeric(se_d),
        es_ci_lo = es_ci[1L],
        es_ci_hi = es_ci[2L]
      )
    }

    if (isTRUE(wilcoxon)) {
      # Drop zero differences so behavior matches Classic R across R versions (>= 4.6 Pratt default).
      nz <- (x - test_value) != 0
      nd <- as.numeric(sum(nz))
      if (nd > 0) {
        wt_nz <- tryCatch(
          suppressWarnings(stats::wilcox.test(
            x[nz], alternative = alt_r, mu = test_value, conf.level = m_ci_eff, conf.int = TRUE
          )),
          error = function(e) suppressWarnings(stats::wilcox.test(
            x[nz], alternative = alt_r, mu = test_value, conf.int = FALSE
          ))
        )
        v_stat <- as.numeric(wt_nz$statistic)
        p_val  <- as.numeric(wt_nz$p.value)
        hl_est <- if (!is.null(wt_nz$estimate)) as.numeric(wt_nz$estimate) - test_value else stats::median(x[nz]) - test_value
        hl_lo  <- if (!is.null(mean_ci_level) && !is.null(wt_nz$conf.int)) as.numeric(wt_nz$conf.int[1L]) - test_value else NA_real_
        hl_hi  <- if (!is.null(mean_ci_level) && !is.null(wt_nz$conf.int)) as.numeric(wt_nz$conf.int[2L]) - test_value else NA_real_
        maxw   <- (nd * (nd + 1)) / 2
        d      <- (v_stat / maxw) * 2 - 1
        w_se   <- sqrt((nd * (nd + 1) * (2 * nd + 1)) / 6) / 2
        mr_se  <- sqrt(w_se^2 * 4 / (maxw^2))
        es_ci  <- if (!is.null(es_ci_level)) jaspStatsNg::js_rank_biserial_ci(d, mr_se, ci_level = es_ci_level, alternative = alt_r) else c(NA_real_, NA_real_)
        if (all(is.finite(es_ci)) && es_ci[1L] == es_ci[2L]) es_ci <- c(NA_real_, NA_real_)
      } else {
        v_stat <- 0.0; p_val <- 1.0; hl_est <- 0.0
        hl_lo <- NA_real_; hl_hi <- NA_real_
        d <- 0.0; mr_se <- NA_real_; es_ci <- c(NA_real_, NA_real_)
      }
      rows[[length(rows) + 1L]] <- list(
        test     = "Wilcoxon",
        stat     = v_stat,
        df       = NA_real_,
        p        = p_val,
        mpr      = .vovk_sellke_mpr(p_val),
        diff     = hl_est,
        ci_lo    = hl_lo,
        ci_hi    = hl_hi,
        es       = as.numeric(d),
        se_es    = as.numeric(tanh(mr_se)),
        es_ci_lo = es_ci[1L],
        es_ci_hi = es_ci[2L]
      )
    }

    if (isTRUE(z_test)) {
      zt <- .z_test_one_sample(
        x, mu = test_value, sigma = z_test_sd, alt_r = alt_r,
        ci_mean = m_ci_eff, ci_es = if (is.null(es_ci_level)) 0.95 else es_ci_level
      )
      rows[[length(rows) + 1L]] <- list(
        test     = "Z",
        stat     = zt$stat,
        df       = NA_real_,
        p        = zt$p,
        mpr      = .vovk_sellke_mpr(zt$p),
        diff     = zt$estimate,
        ci_lo    = if (!is.null(mean_ci_level)) zt$conf_int[1L] else NA_real_,
        ci_hi    = if (!is.null(mean_ci_level)) zt$conf_int[2L] else NA_real_,
        es       = zt$d,
        se_es    = zt$se_es,
        es_ci_lo = if (!is.null(es_ci_level)) zt$es_ci[1L] else NA_real_,
        es_ci_hi = if (!is.null(es_ci_level)) zt$es_ci[2L] else NA_real_
      )
    }

    list(rows = rows)
  }

.ct_build_one_qq_step <- jaspNg::jasp_step(
  cache = "auto", max_rows = 50000L, limit_id = "plots/qq", title = "Q-Q Plot"
) %jasp% function(view, keep_row_ids, ci_level) {
  vo <- .ct_extract_one_sample(view, keep_row_ids = keep_row_ids)
  jaspGraphsNg::jg_qq_plot(
    residuals  = vo$x - mean(vo$x),
    row_ids    = vo$row_ids,
    y_label    = "Standardized Residuals",
    ci_level   = ci_level,
    selectable = TRUE,
    width      = 440L,
    height     = 320L
  )
}

.ct_build_one_raincloud_step <- jaspNg::jasp_step(
  cache = "auto", max_rows = 50000L, limit_id = "plots/raincloud", title = "Raincloud Plot"
) %jasp% function(view, keep_row_ids, dep_label, horizontal) {
  vo <- .ct_extract_one_sample(view, keep_row_ids = keep_row_ids)
  jaspGraphsNg::jg_raincloud(
    groups      = rep(dep_label, length(vo$x)),
    values      = vo$x,
    row_ids     = vo$row_ids,
    group_order = dep_label,
    group_label = "",
    value_label = dep_label,
    horizontal  = horizontal,
    selectable  = TRUE
  )
}

#' One Mean Test (`oneSampleTests`) — Student, Wilcoxon signed-rank, and Z-test.
#' @export
oneSampleTests <- jaspNg::jasp_analysis(
  "oneSampleTests",
  options    = OneSampleTestsOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  if (length(opts$dependent) == 0L) {
    report$callout(
      id      = "hint",
      content = "Assign at least one variable to run a One Sample T-Test.",
      level   = "info",
      title   = "One Sample T-Test"
    )
    return(report)
  }

  n_tests <- as.integer(isTRUE(opts$student)) + as.integer(isTRUE(opts$wilcoxon)) + as.integer(isTRUE(opts$z_test))
  if (n_tests == 0L) {
    jaspNg::jasp_validation_error("Select at least one test (Student, Wilcoxon signed-rank, or Z test).")
  }

  keep_rids <- NULL
  if (identical(opts$na_action, "listwise") && length(opts$dependent) > 1L) {
    lw_df <- data$select(opts$dependent)$to_data_frame(include_row_id = TRUE)
    ok_lw <- rep(TRUE, nrow(lw_df))
    for (ci in seq_along(opts$dependent)) {
      ok_lw <- ok_lw & is.finite(as.numeric(lw_df[[ci + 1L]]))
    }
    keep_rids <- as.integer(lw_df[["__row_id"]][ok_lw])
  }

  mean_ci_lvl <- opts$mean_difference_ci_level
  es_ci_lvl   <- opts$effect_size_ci_level
  desc_ci_lvl <- opts$descriptives_plot_ci_level
  bar_ci_lvl  <- opts$bar_plot_ci_level
  qq_ci_lvl   <- if (isTRUE(opts$qq_plot_ci)) opts$qq_plot_ci_level else NULL

  stat_sym <- if (n_tests > 1L) "Statistic" else if (isTRUE(opts$wilcoxon)) "V" else if (isTRUE(opts$z_test)) "Z" else "t"
  loc_lbl  <- if (n_tests > 1L) "Location Difference" else if (isTRUE(opts$wilcoxon)) "Hodges-Lehmann Estimate" else "Mean Difference"
  es_lbl   <- if (n_tests > 1L) "Effect Size" else if (isTRUE(opts$wilcoxon)) "Rank-Biserial Correlation" else "Cohen's d"

  main_cols <- list(jaspNg::jasp_col("var", "", "string", combine_above = TRUE))
  if (n_tests > 1L) {
    main_cols <- c(main_cols, list(jaspNg::jasp_col("test", "Test", "string")))
  }
  main_cols <- c(main_cols, list(jaspNg::jasp_col("stat", stat_sym, "number", symbol = stat_sym)))
  if (isTRUE(opts$student)) {
    main_cols <- c(main_cols, list(jaspNg::jasp_col("df", "df", "number", symbol = "df")))
  }
  main_cols <- c(main_cols, list(jaspNg::jasp_col("p", "p", "pvalue", symbol = "p")))
  if (isTRUE(opts$vovk_sellke)) {
    main_cols <- c(main_cols, list(jaspNg::jasp_col("mpr", "VS-MPR", "number")))
  }
  if (isTRUE(opts$mean_difference)) {
    main_cols <- c(main_cols, list(jaspNg::jasp_col("diff", loc_lbl, "number")))
    if (isTRUE(opts$mean_difference_ci)) {
      pct <- as.integer(round(mean_ci_lvl * 100))
      main_cols <- c(main_cols, list(
        jaspNg::jasp_col("ci_lo", sprintf("%d%% CI Lower", pct), "number"),
        jaspNg::jasp_col("ci_hi", sprintf("%d%% CI Upper", pct), "number")
      ))
    }
  }
  if (isTRUE(opts$effect_size)) {
    main_cols <- c(main_cols, list(
      jaspNg::jasp_col("es", es_lbl, "number"),
      jaspNg::jasp_col("se_es", sprintf("SE %s", es_lbl), "number")
    ))
    if (isTRUE(opts$effect_size_ci)) {
      pct <- as.integer(round(es_ci_lvl * 100))
      main_cols <- c(main_cols, list(
        jaspNg::jasp_col("es_ci_lo", sprintf("%d%% CI Lower (ES)", pct), "number"),
        jaspNg::jasp_col("es_ci_hi", sprintf("%d%% CI Upper (ES)", pct), "number")
      ))
    }
  }

  main_rows <- list()
  norm_rows <- list()
  desc_rows <- list()
  per_dep   <- list()

  pb <- jaspNg::jasp_progress("Computing One Sample T-Test", total = length(opts$dependent))

  mean_ci_arg <- if (isTRUE(opts$mean_difference) && isTRUE(opts$mean_difference_ci)) mean_ci_lvl else NULL
  es_ci_arg   <- if (isTRUE(opts$effect_size) && isTRUE(opts$effect_size_ci)) es_ci_lvl else NULL
  z_sd_arg    <- if (isTRUE(opts$z_test)) opts$z_test_sd else NULL
  need_desc   <- isTRUE(opts$descriptives) || isTRUE(opts$descriptives_plot) || isTRUE(opts$bar_plot)

  for (idx in seq_along(opts$dependent)) {
    jaspNg::jasp_check_cancelled()
    dep <- opts$dependent[idx]
    dep_lbl <- .disp(data, dep)
    view <- data$select(dep)
    vo <- .ct_extract_one_sample(view, keep_row_ids = keep_rids)
    st <- .ct_compute_one_sample_stats(
      vec_obj       = vo,
      student       = opts$student,
      wilcoxon      = opts$wilcoxon,
      z_test        = opts$z_test,
      z_test_sd     = z_sd_arg,
      test_value    = opts$test_value,
      alternative   = opts$alternative,
      mean_ci_level = mean_ci_arg,
      es_ci_level   = es_ci_arg
    )
    desc_d <- if (need_desc) {
      .vec_descriptives(vo$x, ci_level = desc_ci_lvl, bar_ci_level = bar_ci_lvl)
    } else NULL
    per_dep[[idx]] <- list(view = view, label = dep_lbl, stats = st, desc = desc_d)

    for (r in st$rows) {
      row <- list(var = dep_lbl, stat = r$stat, p = r$p)
      if (n_tests > 1L) row$test <- r$test
      if (isTRUE(opts$student)) row$df <- r$df
      if (isTRUE(opts$vovk_sellke)) row$mpr <- r$mpr
      if (isTRUE(opts$mean_difference)) {
        row$diff <- r$diff
        if (isTRUE(opts$mean_difference_ci)) { row$ci_lo <- r$ci_lo; row$ci_hi <- r$ci_hi }
      }
      if (isTRUE(opts$effect_size)) {
        row$es <- r$es; row$se_es <- r$se_es
        if (isTRUE(opts$effect_size_ci)) { row$es_ci_lo <- r$es_ci_lo; row$es_ci_hi <- r$es_ci_hi }
      }
      main_rows[[length(main_rows) + 1L]] <- row
    }

    if (isTRUE(opts$normality_test)) {
      sw <- jaspStatsNg::js_shapiro_safe(vo$x)
      norm_rows[[length(norm_rows) + 1L]] <- list(var = dep_lbl, w = sw$statistic, p = sw$p.value)
    }
    if (isTRUE(opts$descriptives)) {
      d <- desc_d
      desc_rows[[length(desc_rows) + 1L]] <- list(
        var = dep_lbl, n = d$n, mean = d$mean, sd = d$sd, se = d$se, cv = d$cv
      )
    }
    pb$advance(1, sprintf("Finished %s", dep_lbl))
  }

  dir_txt <- switch(.r_alt(opts$alternative), greater = "greater than", less = "less than", "different from")
  notes <- sprintf("Alternative hypothesis specifies that the location is %s %g.", dir_txt, opts$test_value)
  report$table("ttest_main", "One Sample T-Test", columns = main_cols, rows = main_rows, footnotes = notes)

  if (isTRUE(opts$normality_test)) {
    report$table(
      "assumption_normality", "Test of Normality (Shapiro-Wilk)",
      columns = list(
        jaspNg::jasp_col("var", "", "string"),
        jaspNg::jasp_col("w", "W", "number", symbol = "W"),
        jaspNg::jasp_col("p", "p", "pvalue", symbol = "p")
      ),
      rows = norm_rows,
      footnotes = "Significant results suggest a deviation from normality."
    )
  }

  if (isTRUE(opts$descriptives)) {
    report$table(
      "descriptives", "Descriptives",
      columns = list(
        jaspNg::jasp_col("var", "", "string"),
        jaspNg::jasp_col("n", "N", "int", symbol = "N"),
        jaspNg::jasp_col("mean", "Mean", "number"),
        jaspNg::jasp_col("sd", "SD", "number"),
        jaspNg::jasp_col("se", "SE", "number"),
        jaspNg::jasp_col("cv", "Coefficient of variation", "number")
      ),
      rows = desc_rows
    )
  }

  for (idx in seq_along(per_dep)) {
    entry <- per_dep[[idx]]
    dep_lbl <- entry$label
    d <- entry$desc

    if (isTRUE(opts$descriptives_plot)) {
      spec <- jaspGraphsNg::jg_descriptives_interval(
        groups          = dep_lbl,
        estimates       = d$mean,
        ci_lower        = d$ci_lo,
        ci_upper        = d$ci_hi,
        group_label     = "",
        value_label     = dep_lbl,
        interval_label  = sprintf("%d%% CI", as.integer(round(desc_ci_lvl * 100))),
        connect_groups  = FALSE,
        reference_value = opts$test_value,
        width           = 420L,
        height          = 300L
      )
      pid <- jaspNg::jasp_safe_slug_id("plots/desc", dep_lbl, idx = idx)
      report$plot(pid, sprintf("Descriptives Plot \u2014 %s", dep_lbl), spec)
    }

    if (isTRUE(opts$bar_plot)) {
      if (identical(opts$bar_plot_error_type, "se")) {
        lo <- d$mean - d$se; hi <- d$mean + d$se
      } else {
        lo <- d$bar_ci_lo; hi <- d$bar_ci_hi
      }
      spec <- jaspGraphsNg::jg_bar_plot(
        groups          = dep_lbl,
        estimates       = d$mean,
        ci_lower        = lo,
        ci_upper        = hi,
        group_label     = "",
        value_label     = dep_lbl,
        interval_label  = if (identical(opts$bar_plot_error_type, "se")) "SE" else sprintf("%d%% CI", as.integer(round(bar_ci_lvl * 100))),
        fix_zero        = isTRUE(opts$bar_plot_y_axis_fixed_to_zero),
        reference_value = opts$test_value,
        width           = 420L,
        height          = 300L
      )
      pid <- jaspNg::jasp_safe_slug_id("plots/bar", dep_lbl, idx = idx)
      report$plot(pid, sprintf("Bar Plot \u2014 %s", dep_lbl), spec)
    }

    if (isTRUE(opts$qq_plot)) {
      pid <- jaspNg::jasp_safe_slug_id("plots/qq", dep_lbl, idx = idx)
      report$optional(pid, function() {
        spec <- .ct_build_one_qq_step(entry$view, keep_row_ids = keep_rids, ci_level = qq_ci_lvl)
        report$plot(pid, sprintf("Q-Q Plot \u2014 %s", dep_lbl), spec)
      }, title = sprintf("Q-Q Plot \u2014 %s", dep_lbl))
    }

    if (isTRUE(opts$raincloud_plot)) {
      pid <- jaspNg::jasp_safe_slug_id("plots/raincloud", dep_lbl, idx = idx)
      report$optional(pid, function() {
        spec <- .ct_build_one_raincloud_step(
          entry$view, keep_row_ids = keep_rids,
          dep_label = dep_lbl, horizontal = isTRUE(opts$raincloud_plot_horizontal)
        )
        report$plot(pid, sprintf("Raincloud Plot \u2014 %s", dep_lbl), spec)
      }, title = sprintf("Raincloud Plot \u2014 %s", dep_lbl))
    }
  }

  report
}

# =============================================================================
# 2. Two Independent Means (`independentSamplesTests`)
# =============================================================================

IndependentSamplesTestsOptions <- jaspNg::jasp_options(
  dependent                       = jaspNg::opt_vars(default = character(0), min_numeric_levels = 2L),
  group                           = jaspNg::opt_var(default = NULL, min_levels = 2L, max_levels = 2L),
  # Note: jaspClassicalTests's TTestIndependentSamples.qml checks Welch by default, not Student
  student                         = jaspNg::opt_bool(default = FALSE),
  welch                           = jaspNg::opt_bool(default = TRUE),
  mann_whitney_u                  = jaspNg::opt_bool(default = FALSE),
  alternative                     = jaspNg::opt_enum(c("twoSided", "two.sided", "greater", "less"), default = "twoSided"),
  mean_difference                 = jaspNg::opt_bool(default = FALSE),
  mean_difference_ci              = jaspNg::opt_bool(default = FALSE),
  mean_difference_ci_level        = jaspNg::opt_ci(default = 0.95),
  effect_size                     = jaspNg::opt_bool(default = FALSE),
  effect_size_type                = jaspNg::opt_enum(c("cohen", "glass", "hedges"), default = "cohen"),
  effect_size_ci                  = jaspNg::opt_bool(default = FALSE),
  effect_size_ci_level            = jaspNg::opt_ci(default = 0.95),
  vovk_sellke                     = jaspNg::opt_bool(default = FALSE),
  normality_test                  = jaspNg::opt_bool(default = FALSE),
  equality_of_variances_test      = jaspNg::opt_bool(default = FALSE),
  equality_of_variances_test_type = jaspNg::opt_enum(c("brownForsythe", "levene"), default = "brownForsythe"),
  qq_plot                         = jaspNg::opt_bool(default = FALSE),
  qq_plot_ci                      = jaspNg::opt_bool(default = FALSE),
  qq_plot_ci_level                = jaspNg::opt_ci(default = 0.95),
  descriptives                    = jaspNg::opt_bool(default = FALSE),
  descriptives_plot               = jaspNg::opt_bool(default = FALSE),
  descriptives_plot_ci_level      = jaspNg::opt_ci(default = 0.95),
  bar_plot                        = jaspNg::opt_bool(default = FALSE),
  bar_plot_error_type             = jaspNg::opt_enum(c("ci", "se"), default = "ci"),
  bar_plot_ci_level               = jaspNg::opt_ci(default = 0.95),
  bar_plot_y_axis_fixed_to_zero   = jaspNg::opt_bool(default = TRUE),
  raincloud_plot                  = jaspNg::opt_bool(default = FALSE),
  raincloud_plot_horizontal       = jaspNg::opt_bool(default = FALSE),
  na_action                       = jaspNg::opt_enum(c("perDependent", "listwise"), default = "perDependent")
)

.ct_extract_two_groups <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, keep_row_ids = NULL) {
  df <- view$to_data_frame(include_row_id = TRUE)
  rids <- df[["__row_id"]]
  y <- as.numeric(df[[2L]])
  g_raw <- df[[3L]]

  ok <- is.finite(y) & !is.na(g_raw)
  if (!is.null(keep_row_ids)) ok <- ok & (rids %in% keep_row_ids)
  y <- y[ok]
  g <- as.character(g_raw[ok])
  rids <- as.integer(rids[ok])

  lvls <- jaspNg::jasp_factor_levels(g_raw[ok], observed_only = TRUE)
  if (length(lvls) != 2L) {
    jaspNg::jasp_validation_error(
      sprintf("Grouping variable must have exactly 2 non-empty levels (found %d).", length(lvls)),
      option = "group"
    )
  }
  g1 <- y[g == lvls[1L]]
  g2 <- y[g == lvls[2L]]
  if (length(g1) < 2L || length(g2) < 2L) {
    jaspNg::jasp_validation_error("Each group must contain at least 2 finite observations.")
  }

  m1 <- mean(g1); m2 <- mean(g2)
  resid <- ifelse(g == lvls[1L], y - m1, y - m2)
  sd_r <- jaspStatsNg::js_safe_std(resid)
  std_resid <- if (is.finite(sd_r) && sd_r > 0) resid / sd_r else resid

  list(
    levels    = lvls,
    g1        = g1,
    g2        = g2,
    y         = y,
    g         = g,
    row_ids   = rids,
    residuals = resid,
    std_resid = std_resid
  )
}

.ct_compute_indep_stats <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(split_obj, student, welch, mann_whitney_u, alternative,
           effect_size_type, mean_ci_level, es_ci_level) {
    g1 <- split_obj$g1
    g2 <- split_obj$g2
    n1 <- as.numeric(length(g1))
    n2 <- as.numeric(length(g2))
    m1 <- mean(g1); m2 <- mean(g2)
    s1 <- jaspStatsNg::js_safe_std(g1); s2 <- jaspStatsNg::js_safe_std(g2)
    s_max <- max(abs(s1), abs(s2))
    r1 <- if (is.finite(s_max) && s_max > 0) s1 / s_max else 0.0
    r2 <- if (is.finite(s_max) && s_max > 0) s2 / s_max else 0.0
    alt_r <- .r_alt(alternative)
    m_ci_eff <- if (is.null(mean_ci_level)) 0.95 else mean_ci_level

    a_df <- n1 + n2 - 2
    sp_scaled <- sqrt(((n1 - 1) * r1 * r1 + (n2 - 1) * r2 * r2) / a_df)
    s_welch_scaled <- sqrt(0.5 * (r1 * r1 + r2 * r2))
    j_hedges <- jaspStatsNg::js_hedges_j(a_df)

    calc_es <- function(df_test, is_welch = FALSE) {
      if (is.null(effect_size_type)) {
        return(list(es = NA_real_, se_es = NA_real_, es_ci_lo = NA_real_, es_ci_hi = NA_real_))
      }
      diff_m <- m1 - m2
      s_den_scaled <- if (is_welch) s_welch_scaled else sp_scaled
      if (identical(effect_size_type, "glass")) {
        d <- if (is.finite(s2) && s2 > 0) diff_m / s2 else NA_real_
        j_factor <- 1.0
        ni_sum <- n2
        df_es <- n2 - 1
      } else if (identical(effect_size_type, "hedges")) {
        d <- if (is.finite(s_max) && s_max > 0 && s_den_scaled > 0) ((diff_m / s_max) / s_den_scaled) * j_hedges else NA_real_
        j_factor <- j_hedges
        ni_sum <- n1 + n2
        df_es <- df_test
      } else {
        d <- if (is.finite(s_max) && s_max > 0 && s_den_scaled > 0) (diff_m / s_max) / s_den_scaled else NA_real_
        j_factor <- 1.0
        ni_sum <- n1 + n2
        df_es <- df_test
      }
      se_d <- if (is.finite(d)) {
        sqrt(j_factor^2 * ((n1 + n2) / (n1 * n2) + (d * d) / (2 * ni_sum)))
      } else NA_real_
      es_ci <- c(NA_real_, NA_real_)
      if (!is.null(es_ci_level) && is.finite(d) && is.finite(df_es) && df_es > 0) {
        es_ci <- jaspStatsNg::js_noncentral_t_ci_for_d(
          t_stat       = d * sqrt((n1 * n2) / (n1 + n2)),
          df           = df_es,
          scale_factor = sqrt((n1 + n2) / (n1 * n2)),
          ci_level     = es_ci_level,
          alternative  = alt_r
        )
      }
      list(es = as.numeric(d), se_es = as.numeric(se_d), es_ci_lo = es_ci[1L], es_ci_hi = es_ci[2L])
    }

    rows <- list()

    if (isTRUE(student)) {
      tt <- .two_sample_t_test(g1, g2, var_equal = TRUE, alt_r = alt_r, conf_level = m_ci_eff)
      df_s <- tt$df
      es <- if (isTRUE(tt$zero_var)) list(es = NA_real_, se_es = NA_real_, es_ci_lo = NA_real_, es_ci_hi = NA_real_) else calc_es(df_s, is_welch = FALSE)
      rows[[length(rows) + 1L]] <- list(
        test = "Student", stat = tt$stat, df = df_s,
        p = tt$p, mpr = .vovk_sellke_mpr(tt$p),
        diff = tt$diff, se = tt$se,
        ci_lo = if (!is.null(mean_ci_level)) tt$conf_int[1L] else NA_real_,
        ci_hi = if (!is.null(mean_ci_level)) tt$conf_int[2L] else NA_real_,
        es = es$es, se_es = es$se_es, es_ci_lo = es$es_ci_lo, es_ci_hi = es$es_ci_hi
      )
    }

    if (isTRUE(welch)) {
      tt <- .two_sample_t_test(g1, g2, var_equal = FALSE, alt_r = alt_r, conf_level = m_ci_eff)
      df_w <- tt$df
      es <- if (isTRUE(tt$zero_var)) list(es = NA_real_, se_es = NA_real_, es_ci_lo = NA_real_, es_ci_hi = NA_real_) else calc_es(df_w, is_welch = TRUE)
      rows[[length(rows) + 1L]] <- list(
        test = "Welch", stat = tt$stat, df = df_w,
        p = tt$p, mpr = .vovk_sellke_mpr(tt$p),
        diff = tt$diff, se = tt$se,
        ci_lo = if (!is.null(mean_ci_level)) tt$conf_int[1L] else NA_real_,
        ci_hi = if (!is.null(mean_ci_level)) tt$conf_int[2L] else NA_real_,
        es = es$es, se_es = es$se_es, es_ci_lo = es$es_ci_lo, es_ci_hi = es$es_ci_hi
      )
    }

    if (isTRUE(mann_whitney_u)) {
      wt <- tryCatch(
        suppressWarnings(stats::wilcox.test(g1, g2, alternative = alt_r, conf.int = TRUE, conf.level = m_ci_eff)),
        error = function(e) suppressWarnings(stats::wilcox.test(g1, g2, alternative = alt_r, conf.int = FALSE))
      )
      u_stat <- as.numeric(wt$statistic)
      r_rb <- (2.0 * u_stat) / (n1 * n2) - 1.0
      w_se <- sqrt((n1 * n2 * (n1 + n2 + 1)) / 12)
      rank_bis_se <- sqrt(4 * (1 / (n1 * n2)^2) * w_se^2)
      es_ci <- if (!is.null(es_ci_level)) jaspStatsNg::js_rank_biserial_ci(r_rb, rank_bis_se, ci_level = es_ci_level, alternative = alt_r) else c(NA_real_, NA_real_)
      rows[[length(rows) + 1L]] <- list(
        test = "Mann-Whitney", stat = u_stat, df = NA_real_,
        p = as.numeric(wt$p.value), mpr = .vovk_sellke_mpr(as.numeric(wt$p.value)),
        diff = if (!is.null(wt$estimate)) as.numeric(wt$estimate) else (stats::median(g1) - stats::median(g2)),
        se = NA_real_,
        ci_lo = if (!is.null(mean_ci_level) && !is.null(wt$conf.int)) as.numeric(wt$conf.int[1L]) else NA_real_,
        ci_hi = if (!is.null(mean_ci_level) && !is.null(wt$conf.int)) as.numeric(wt$conf.int[2L]) else NA_real_,
        es = as.numeric(r_rb), se_es = as.numeric(tanh(rank_bis_se)),
        es_ci_lo = es_ci[1L], es_ci_hi = es_ci[2L]
      )
    }

    list(rows = rows)
  }

.ct_build_indep_raincloud_step <- jaspNg::jasp_step(
  cache = "auto", max_rows = 50000L, limit_id = "plots/raincloud", title = "Raincloud Plot"
) %jasp% function(view, keep_row_ids, group_label, value_label, horizontal) {
  split_obj <- .ct_extract_two_groups(view, keep_row_ids = keep_row_ids)
  jaspGraphsNg::jg_raincloud(
    groups      = split_obj$g,
    values      = split_obj$y,
    row_ids     = split_obj$row_ids,
    group_order = split_obj$levels,
    group_label = group_label,
    value_label = value_label,
    horizontal  = horizontal,
    selectable  = TRUE
  )
}

.ct_build_indep_qq_step <- jaspNg::jasp_step(
  cache = "auto", max_rows = 50000L, limit_id = "plots/qq", title = "Q-Q Plot"
) %jasp% function(view, keep_row_ids, ci_level) {
  split_obj <- .ct_extract_two_groups(view, keep_row_ids = keep_row_ids)
  jaspGraphsNg::jg_qq_plot(
    residuals  = split_obj$residuals,
    row_ids    = split_obj$row_ids,
    y_label    = "Standardized Residuals",
    ci_level   = ci_level,
    selectable = TRUE,
    width      = 440L,
    height     = 320L
  )
}

#' Two Independent Means Test (`independentSamplesTests`) — Student, Welch, Mann-Whitney.
#' @export
independentSamplesTests <- jaspNg::jasp_analysis(
  "independentSamplesTests",
  options    = IndependentSamplesTestsOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  if (length(opts$dependent) == 0L || is.null(opts$group) || !nzchar(.norm_var_opt(opts$group))) {
    report$callout(
      id      = "hint",
      content = "Assign at least one Dependent Variable and a two-level Grouping Variable.",
      level   = "info",
      title   = "Independent Samples T-Test"
    )
    return(report)
  }

  if (!isTRUE(opts$student) && !isTRUE(opts$welch) && !isTRUE(opts$mann_whitney_u)) {
    jaspNg::jasp_validation_error("Select at least one test (Student, Welch, or Mann-Whitney).")
  }

  keep_rids <- NULL
  if (identical(opts$na_action, "listwise") && length(opts$dependent) > 1L) {
    lw_df <- data$select(c(opts$dependent, opts$group))$to_data_frame(include_row_id = TRUE)
    ok_lw <- !is.na(lw_df[[ncol(lw_df)]])
    for (ci in seq_along(opts$dependent)) {
      ok_lw <- ok_lw & is.finite(as.numeric(lw_df[[ci + 1L]]))
    }
    keep_rids <- as.integer(lw_df[["__row_id"]][ok_lw])
  }

  mean_ci_lvl <- opts$mean_difference_ci_level
  es_ci_lvl   <- opts$effect_size_ci_level
  desc_ci_lvl <- opts$descriptives_plot_ci_level
  bar_ci_lvl  <- opts$bar_plot_ci_level
  qq_ci_lvl   <- if (isTRUE(opts$qq_plot_ci)) opts$qq_plot_ci_level else NULL

  grp_lbl  <- .disp(data, opts$group)
  es_label <- switch(opts$effect_size_type, cohen = "Cohen's d", glass = "Glass's delta", hedges = "Hedges' g")

  stat_sym <- if (isTRUE(opts$mann_whitney_u) && (isTRUE(opts$student) || isTRUE(opts$welch))) {
    "Statistic"
  } else if (isTRUE(opts$mann_whitney_u)) {
    "W"
  } else {
    "t"
  }

  main_cols <- list(
    jaspNg::jasp_col("var", "", "string", combine_above = TRUE),
    jaspNg::jasp_col("test", "Test", "string"),
    jaspNg::jasp_col("stat", stat_sym, "number", symbol = stat_sym),
    jaspNg::jasp_col("df", "df", "number", symbol = "df"),
    jaspNg::jasp_col("p", "p", "pvalue", symbol = "p")
  )
  if (isTRUE(opts$vovk_sellke)) {
    main_cols <- c(main_cols, list(jaspNg::jasp_col("mpr", "VS-MPR", "number")))
  }
  if (isTRUE(opts$mean_difference)) {
    main_cols <- c(main_cols, list(
      jaspNg::jasp_col("diff", "Mean Difference", "number"),
      jaspNg::jasp_col("se", "SE Difference", "number")
    ))
    if (isTRUE(opts$mean_difference_ci)) {
      pct <- as.integer(round(mean_ci_lvl * 100))
      main_cols <- c(main_cols, list(
        jaspNg::jasp_col("ci_lo", sprintf("%d%% CI Lower", pct), "number"),
        jaspNg::jasp_col("ci_hi", sprintf("%d%% CI Upper", pct), "number")
      ))
    }
  }
  if (isTRUE(opts$effect_size)) {
    main_cols <- c(main_cols, list(
      jaspNg::jasp_col("es", es_label, "number"),
      jaspNg::jasp_col("se_es", "SE Effect Size", "number")
    ))
    if (isTRUE(opts$effect_size_ci)) {
      pct <- as.integer(round(es_ci_lvl * 100))
      main_cols <- c(main_cols, list(
        jaspNg::jasp_col("es_ci_lo", sprintf("%d%% CI Lower (ES)", pct), "number"),
        jaspNg::jasp_col("es_ci_hi", sprintf("%d%% CI Upper (ES)", pct), "number")
      ))
    }
  }

  main_rows <- list()
  desc_rows <- list()
  norm_rows <- list()
  var_rows  <- list()
  per_dep   <- list()

  pb <- jaspNg::jasp_progress("Computing Independent Samples T-Test", total = length(opts$dependent))

  es_type_arg <- if (isTRUE(opts$effect_size)) opts$effect_size_type else NULL
  mean_ci_arg <- if (isTRUE(opts$mean_difference) && isTRUE(opts$mean_difference_ci)) mean_ci_lvl else NULL
  es_ci_arg   <- if (isTRUE(opts$effect_size) && isTRUE(opts$effect_size_ci)) es_ci_lvl else NULL
  need_desc   <- isTRUE(opts$descriptives) || isTRUE(opts$descriptives_plot) || isTRUE(opts$bar_plot)

  for (idx in seq_along(opts$dependent)) {
    jaspNg::jasp_check_cancelled()
    dep <- opts$dependent[idx]
    dep_lbl <- .disp(data, dep)
    view <- data$select(c(dep, opts$group))
    split_obj <- .ct_extract_two_groups(view, keep_row_ids = keep_rids)
    stats_res <- .ct_compute_indep_stats(
      split_obj        = split_obj,
      student          = opts$student,
      welch            = opts$welch,
      mann_whitney_u   = opts$mann_whitney_u,
      alternative      = opts$alternative,
      effect_size_type = es_type_arg,
      mean_ci_level    = mean_ci_arg,
      es_ci_level      = es_ci_arg
    )
    desc_list <- NULL
    if (need_desc) {
      n1_i <- length(split_obj$g1); n2_i <- length(split_obj$g2)
      all_ranks <- if (isTRUE(opts$descriptives) && isTRUE(opts$mann_whitney_u)) {
        rank(c(split_obj$g1, split_obj$g2))
      } else NULL
      desc_list <- lapply(seq_len(2L), function(i) {
        gv <- if (i == 1L) split_obj$g1 else split_obj$g2
        d <- .vec_descriptives(gv, ci_level = desc_ci_lvl, bar_ci_level = bar_ci_lvl)
        d$group <- split_obj$levels[i]
        if (!is.null(all_ranks)) {
          rk <- if (i == 1L) all_ranks[seq_len(n1_i)] else all_ranks[n1_i + seq_len(n2_i)]
          d$mean_rank <- mean(rk)
          d$sum_rank  <- sum(rk)
        }
        d
      })
    }
    per_dep[[idx]] <- list(view = view, split = split_obj, stats = stats_res, desc = desc_list, label = dep_lbl)

    for (r in stats_res$rows) {
      row <- list(var = dep_lbl, test = r$test, stat = r$stat, df = r$df, p = r$p)
      if (isTRUE(opts$vovk_sellke)) row$mpr <- r$mpr
      if (isTRUE(opts$mean_difference)) {
        row$diff <- r$diff; row$se <- r$se
        if (isTRUE(opts$mean_difference_ci)) { row$ci_lo <- r$ci_lo; row$ci_hi <- r$ci_hi }
      }
      if (isTRUE(opts$effect_size)) {
        row$es <- r$es; row$se_es <- r$se_es
        if (isTRUE(opts$effect_size_ci)) { row$es_ci_lo <- r$es_ci_lo; row$es_ci_hi <- r$es_ci_hi }
      }
      main_rows[[length(main_rows) + 1L]] <- row
    }

    if (isTRUE(opts$descriptives)) {
      for (d in desc_list) {
        drow <- list(
          var = dep_lbl, group = d$group, n = d$n,
          mean = d$mean, sd = d$sd, se = d$se, cv = d$cv
        )
        if (isTRUE(opts$mann_whitney_u)) {
          drow$mean_rank <- d$mean_rank
          drow$sum_rank  <- d$sum_rank
        }
        desc_rows[[length(desc_rows) + 1L]] <- drow
      }
    }
    if (isTRUE(opts$normality_test)) {
      sw <- jaspStatsNg::js_shapiro_safe(split_obj$residuals)
      norm_rows[[length(norm_rows) + 1L]] <- list(var = dep_lbl, w = sw$statistic, p = sw$p.value)
    }
    if (isTRUE(opts$equality_of_variances_test)) {
      lv <- jaspStatsNg::js_levene_test(
        split_obj$y, split_obj$g,
        center = if (identical(opts$equality_of_variances_test_type, "levene")) "mean" else "median"
      )
      var_rows[[length(var_rows) + 1L]] <- list(var = dep_lbl, f = lv$statistic, df1 = lv$df1, df2 = lv$df2, p = lv$p.value)
    }

    pb$advance(1, sprintf("Finished %s", dep_lbl))
  }

  report$table("ttest_main", "Independent Samples T-Test", columns = main_cols, rows = main_rows)

  if (isTRUE(opts$normality_test)) {
    report$table(
      "assumption_normality", "Test of Normality (Shapiro-Wilk)",
      columns = list(
        jaspNg::jasp_col("var", "Residuals", "string"),
        jaspNg::jasp_col("w", "W", "number", symbol = "W"),
        jaspNg::jasp_col("p", "p", "pvalue", symbol = "p")
      ),
      rows = norm_rows,
      footnotes = "Significant results suggest a deviation from normality."
    )
  }

  if (isTRUE(opts$equality_of_variances_test)) {
    eq_title <- if (identical(opts$equality_of_variances_test_type, "levene")) {
      "Test of Equality of Variances (Levene's)"
    } else {
      "Test of Equality of Variances (Brown-Forsythe)"
    }
    report$table(
      "assumption_equality", eq_title,
      columns = list(
        jaspNg::jasp_col("var", "", "string"),
        jaspNg::jasp_col("f", "F", "number", symbol = "F"),
        jaspNg::jasp_col("df1", "df1", "number", symbol = "df1"),
        jaspNg::jasp_col("df2", "df2", "number", symbol = "df2"),
        jaspNg::jasp_col("p", "p", "pvalue", symbol = "p")
      ),
      rows = var_rows
    )
  }

  if (isTRUE(opts$descriptives)) {
    desc_cols <- list(
      jaspNg::jasp_col("var", "", "string", combine_above = TRUE),
      jaspNg::jasp_col("group", grp_lbl, "string"),
      jaspNg::jasp_col("n", "N", "int", symbol = "N"),
      jaspNg::jasp_col("mean", "Mean", "number"),
      jaspNg::jasp_col("sd", "SD", "number"),
      jaspNg::jasp_col("se", "SE", "number"),
      jaspNg::jasp_col("cv", "Coefficient of variation", "number")
    )
    if (isTRUE(opts$mann_whitney_u)) {
      desc_cols <- c(desc_cols, list(
        jaspNg::jasp_col("mean_rank", "Mean Rank", "number"),
        jaspNg::jasp_col("sum_rank", "Sum Rank", "number")
      ))
    }
    report$table("group_descriptives", "Group Descriptives", columns = desc_cols, rows = desc_rows)
  }

  for (idx in seq_along(per_dep)) {
    entry <- per_dep[[idx]]
    dep_lbl <- entry$label
    desc <- entry$desc
    groups <- if (!is.null(desc)) vapply(desc, `[[`, character(1L), "group") else NULL
    means  <- if (!is.null(desc)) vapply(desc, `[[`, numeric(1L), "mean") else NULL

    if (isTRUE(opts$descriptives_plot)) {
      ci_lo <- vapply(desc, `[[`, numeric(1L), "ci_lo")
      ci_hi <- vapply(desc, `[[`, numeric(1L), "ci_hi")
      spec <- jaspGraphsNg::jg_descriptives_interval(
        groups         = groups,
        estimates      = means,
        ci_lower       = ci_lo,
        ci_upper       = ci_hi,
        group_label    = grp_lbl,
        value_label    = dep_lbl,
        interval_label = sprintf("%d%% CI", as.integer(round(desc_ci_lvl * 100)))
      )
      pid <- jaspNg::jasp_safe_slug_id("plots/desc", dep_lbl, idx = idx)
      report$plot(pid, sprintf("Descriptives Plot \u2014 %s", dep_lbl), spec)
    }

    if (isTRUE(opts$bar_plot)) {
      if (identical(opts$bar_plot_error_type, "se")) {
        se_v <- vapply(desc, `[[`, numeric(1L), "se")
        lo <- means - se_v; hi <- means + se_v
      } else {
        lo <- vapply(desc, `[[`, numeric(1L), "bar_ci_lo")
        hi <- vapply(desc, `[[`, numeric(1L), "bar_ci_hi")
      }
      spec <- jaspGraphsNg::jg_bar_plot(
        groups         = groups,
        estimates      = means,
        ci_lower       = lo,
        ci_upper       = hi,
        group_label    = grp_lbl,
        value_label    = dep_lbl,
        interval_label = if (identical(opts$bar_plot_error_type, "se")) "SE" else sprintf("%d%% CI", as.integer(round(bar_ci_lvl * 100))),
        fix_zero       = isTRUE(opts$bar_plot_y_axis_fixed_to_zero)
      )
      pid <- jaspNg::jasp_safe_slug_id("plots/bar", dep_lbl, idx = idx)
      report$plot(pid, sprintf("Bar Plot \u2014 %s", dep_lbl), spec)
    }

    if (isTRUE(opts$qq_plot)) {
      pid <- jaspNg::jasp_safe_slug_id("plots/qq", dep_lbl, idx = idx)
      report$optional(pid, function() {
        spec <- .ct_build_indep_qq_step(entry$view, keep_row_ids = keep_rids, ci_level = qq_ci_lvl)
        report$plot(pid, sprintf("Q-Q Plot \u2014 %s", dep_lbl), spec)
      }, title = sprintf("Q-Q Plot \u2014 %s", dep_lbl))
    }

    if (isTRUE(opts$raincloud_plot)) {
      pid <- jaspNg::jasp_safe_slug_id("plots/raincloud", dep_lbl, idx = idx)
      report$optional(pid, function() {
        spec <- .ct_build_indep_raincloud_step(
          entry$view, keep_row_ids = keep_rids,
          group_label = grp_lbl, value_label = dep_lbl,
          horizontal = isTRUE(opts$raincloud_plot_horizontal)
        )
        report$plot(pid, sprintf("Raincloud Plot \u2014 %s", dep_lbl), spec)
      }, title = sprintf("Raincloud Plot \u2014 %s", dep_lbl))
    }
  }

  report
}

# =============================================================================
# 3. Two Dependent Means (`pairedSamplesTests`)
# =============================================================================

PairedSamplesTestsOptions <- jaspNg::jasp_options(
  pairs                                = jaspNg::opt_pairs(default = list(), min_numeric_levels = 2L),
  student                              = jaspNg::opt_bool(default = TRUE),
  wilcoxon                             = jaspNg::opt_bool(default = FALSE),
  alternative                          = jaspNg::opt_enum(c("twoSided", "two.sided", "greater", "less"), default = "twoSided"),
  mean_difference                      = jaspNg::opt_bool(default = FALSE),
  mean_difference_ci                   = jaspNg::opt_bool(default = FALSE),
  mean_difference_ci_level             = jaspNg::opt_ci(default = 0.95),
  effect_size                          = jaspNg::opt_bool(default = FALSE),
  effect_size_correction               = jaspNg::opt_bool(default = FALSE),
  effect_size_ci                       = jaspNg::opt_bool(default = FALSE),
  effect_size_ci_level                 = jaspNg::opt_ci(default = 0.95),
  vovk_sellke                          = jaspNg::opt_bool(default = FALSE),
  normality_test                       = jaspNg::opt_bool(default = FALSE),
  qq_plot                              = jaspNg::opt_bool(default = FALSE),
  qq_plot_ci                           = jaspNg::opt_bool(default = FALSE),
  qq_plot_ci_level                     = jaspNg::opt_ci(default = 0.95),
  descriptives                         = jaspNg::opt_bool(default = FALSE),
  descriptives_plot                    = jaspNg::opt_bool(default = FALSE),
  descriptives_plot_ci_level           = jaspNg::opt_ci(default = 0.95),
  bar_plot                             = jaspNg::opt_bool(default = FALSE),
  bar_plot_error_type                  = jaspNg::opt_enum(c("ci", "se"), default = "ci"),
  bar_plot_ci_level                    = jaspNg::opt_ci(default = 0.95),
  bar_plot_y_axis_fixed_to_zero        = jaspNg::opt_bool(default = TRUE),
  raincloud_plot                       = jaspNg::opt_bool(default = FALSE),
  difference_raincloud_plot            = jaspNg::opt_bool(default = FALSE),
  difference_raincloud_plot_horizontal = jaspNg::opt_bool(default = FALSE),
  na_action                            = jaspNg::opt_enum(c("perDependent", "listwise"), default = "perDependent")
)

.ct_extract_pair <- jaspNg::jasp_step(cache = "auto") %jasp% function(view, keep_row_ids = NULL) {
  df <- view$to_data_frame(include_row_id = TRUE)
  rids <- df[["__row_id"]]
  c1 <- as.numeric(df[[2L]])
  c2 <- as.numeric(df[[3L]])
  ok <- is.finite(c1) & is.finite(c2)
  if (!is.null(keep_row_ids)) ok <- ok & (rids %in% keep_row_ids)
  c1 <- c1[ok]; c2 <- c2[ok]; rids <- as.integer(rids[ok])
  if (length(c1) < 2L) {
    jaspNg::jasp_validation_error("Each pair must contain at least 2 complete finite observations.")
  }
  list(c1 = c1, c2 = c2, diffs = c1 - c2, row_ids = rids)
}

.ct_compute_paired_stats <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(pair_obj, student, wilcoxon, alternative, effect_size_correction,
           mean_ci_level, es_ci_level) {
    c1 <- pair_obj$c1
    c2 <- pair_obj$c2
    diffs <- pair_obj$diffs
    n <- as.numeric(length(c1))
    alt_r <- .r_alt(alternative)
    m_ci_eff <- if (is.null(mean_ci_level)) 0.95 else mean_ci_level
    rows <- list()

    if (isTRUE(student)) {
      tt <- .one_sample_t_test(
        diffs, mu = 0, alt_r = alt_r, conf_level = m_ci_eff,
        scale_extra = max(abs(mean(c1)), abs(mean(c2)))
      )
      df_s <- tt$df
      t_stat <- tt$stat
      sed <- tt$se
      r_cor <- jaspStatsNg::js_safe_cor(c1, c2, method = "pearson")
      if (isTRUE(tt$zero_var)) {
        d <- NA_real_; se_d <- NA_real_; es_ci <- c(NA_real_, NA_real_)
      } else {
        d <- if (isTRUE(effect_size_correction)) {
          if (is.finite(r_cor)) sqrt(2 * max(0, 1 - r_cor) / n) * t_stat else NA_real_
        } else {
          mean(diffs) / tt$sd
        }
        se_d <- if (is.finite(d) && is.finite(r_cor)) {
          sqrt(((1 / n) + (d * d) / (2 * n)) * (2 * max(0, 1 - r_cor)))
        } else NA_real_
        es_ci <- if (!is.null(es_ci_level) && is.finite(d)) {
          jaspStatsNg::js_noncentral_t_ci_for_d(
            t_stat       = d * sqrt(n),
            df           = df_s,
            scale_factor = 1 / sqrt(n),
            ci_level     = es_ci_level,
            alternative  = alt_r
          )
        } else c(NA_real_, NA_real_)
      }

      ci_lo <- if (is.null(mean_ci_level) || isTRUE(tt$zero_var)) NA_real_ else if (identical(alt_r, "less")) -Inf else tt$conf_int[1L]
      ci_hi <- if (is.null(mean_ci_level) || isTRUE(tt$zero_var)) NA_real_ else if (identical(alt_r, "greater")) Inf else tt$conf_int[2L]

      rows[[length(rows) + 1L]] <- list(
        test = "Student", stat = t_stat, zstat = NA_real_, df = df_s,
        p = tt$p, mpr = .vovk_sellke_mpr(tt$p),
        diff = tt$diff, se = as.numeric(sed),
        ci_lo = ci_lo, ci_hi = ci_hi,
        es = as.numeric(d), se_es = as.numeric(se_d),
        es_ci_lo = es_ci[1L], es_ci_hi = es_ci[2L]
      )
    }

    if (isTRUE(wilcoxon)) {
      nz <- diffs != 0
      nd <- as.numeric(sum(nz))
      if (nd > 0) {
        wt_nz <- tryCatch(
          suppressWarnings(stats::wilcox.test(
            c1[nz], c2[nz], paired = TRUE, conf.level = m_ci_eff, conf.int = TRUE, alternative = alt_r
          )),
          error = function(e) suppressWarnings(stats::wilcox.test(
            c1[nz], c2[nz], paired = TRUE, conf.int = FALSE, alternative = alt_r
          ))
        )
        w_stat <- as.numeric(wt_nz$statistic)
        p_val  <- as.numeric(wt_nz$p.value)
        hl_est <- if (!is.null(wt_nz$estimate)) as.numeric(wt_nz$estimate) else stats::median(diffs[nz])
        ci_lo  <- if (is.null(mean_ci_level)) NA_real_ else if (identical(alt_r, "less")) -Inf else if (!is.null(wt_nz$conf.int)) as.numeric(wt_nz$conf.int[1L]) else NA_real_
        ci_hi  <- if (is.null(mean_ci_level)) NA_real_ else if (identical(alt_r, "greater")) Inf else if (!is.null(wt_nz$conf.int)) as.numeric(wt_nz$conf.int[2L]) else NA_real_
        maxw   <- (nd * (nd + 1)) / 2
        d      <- (w_stat / maxw) * 2 - 1
        zstat  <- (w_stat - (nd * (nd + 1)) / 4) / sqrt(((nd * (nd + 1)) * (2 * nd + 1)) / 24)
        w_se   <- sqrt((nd * (nd + 1) * (2 * nd + 1)) / 6) / 2
        mr_se  <- sqrt(w_se^2 * 4 / (maxw^2))
        es_ci  <- if (!is.null(es_ci_level)) jaspStatsNg::js_rank_biserial_ci(d, mr_se, ci_level = es_ci_level, alternative = alt_r) else c(NA_real_, NA_real_)
      } else {
        w_stat <- 0.0; p_val <- 1.0; hl_est <- 0.0
        ci_lo <- if (is.null(mean_ci_level)) NA_real_ else if (identical(alt_r, "less")) -Inf else NA_real_
        ci_hi <- if (is.null(mean_ci_level)) NA_real_ else if (identical(alt_r, "greater")) Inf else NA_real_
        d <- 0.0; zstat <- NA_real_; mr_se <- NA_real_; es_ci <- c(NA_real_, NA_real_)
      }
      rows[[length(rows) + 1L]] <- list(
        test = "Wilcoxon", stat = w_stat, zstat = as.numeric(zstat), df = NA_real_,
        p = p_val, mpr = .vovk_sellke_mpr(p_val),
        diff = hl_est, se = NA_real_,
        ci_lo = ci_lo, ci_hi = ci_hi,
        es = as.numeric(d), se_es = as.numeric(tanh(mr_se)),
        es_ci_lo = es_ci[1L], es_ci_hi = es_ci[2L]
      )
    }

    list(rows = rows)
  }

.ct_build_paired_qq_step <- jaspNg::jasp_step(
  cache = "auto", max_rows = 50000L, limit_id = "plots/qq", title = "Q-Q Plot"
) %jasp% function(view, keep_row_ids, ci_level) {
  po <- .ct_extract_pair(view, keep_row_ids = keep_row_ids)
  jaspGraphsNg::jg_qq_plot(
    residuals  = po$diffs - mean(po$diffs),
    row_ids    = po$row_ids,
    y_label    = "Standardized Residuals",
    ci_level   = ci_level,
    selectable = TRUE,
    width      = 440L,
    height     = 320L
  )
}

.ct_build_paired_raincloud_step <- jaspNg::jasp_step(
  cache = "auto", max_rows = 50000L, limit_id = "plots/raincloud", title = "Raincloud Plot"
) %jasp% function(view, keep_row_ids, lbl1, lbl2) {
  po <- .ct_extract_pair(view, keep_row_ids = keep_row_ids)
  n <- length(po$c1)
  jaspGraphsNg::jg_raincloud(
    groups      = c(rep(lbl1, n), rep(lbl2, n)),
    values      = c(po$c1, po$c2),
    row_ids     = c(po$row_ids, po$row_ids),
    group_order = c(lbl1, lbl2),
    group_label = "Measure",
    value_label = "Value",
    horizontal  = FALSE,
    selectable  = TRUE
  )
}

.ct_build_paired_diff_raincloud_step <- jaspNg::jasp_step(
  cache = "auto", max_rows = 50000L, limit_id = "plots/diff_raincloud", title = "Raincloud Difference Plot"
) %jasp% function(view, keep_row_ids, pair_label, horizontal) {
  po <- .ct_extract_pair(view, keep_row_ids = keep_row_ids)
  jaspGraphsNg::jg_raincloud(
    groups      = rep(pair_label, length(po$diffs)),
    values      = po$diffs,
    row_ids     = po$row_ids,
    group_order = pair_label,
    group_label = "",
    value_label = sprintf("Difference (%s)", pair_label),
    horizontal  = horizontal,
    selectable  = TRUE
  )
}

#' Two Dependent Means Test (`pairedSamplesTests`) — Student and Wilcoxon signed-rank.
#' @export
pairedSamplesTests <- jaspNg::jasp_analysis(
  "pairedSamplesTests",
  options    = PairedSamplesTestsOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  pairs <- opts$pairs

  if (length(pairs) == 0L) {
    report$callout(
      id      = "hint",
      content = "Assign at least one variable pair to run a Paired Samples T-Test.",
      level   = "info",
      title   = "Paired Samples T-Test"
    )
    return(report)
  }

  if (!isTRUE(opts$student) && !isTRUE(opts$wilcoxon)) {
    jaspNg::jasp_validation_error("Select at least one test (Student or Wilcoxon signed-rank).")
  }

  all_vars <- unique(unlist(pairs, use.names = FALSE))
  keep_rids <- NULL
  if (identical(opts$na_action, "listwise") && length(all_vars) > 2L) {
    lw_df <- data$select(all_vars)$to_data_frame(include_row_id = TRUE)
    ok_lw <- rep(TRUE, nrow(lw_df))
    for (ci in seq_along(all_vars)) {
      ok_lw <- ok_lw & is.finite(as.numeric(lw_df[[ci + 1L]]))
    }
    keep_rids <- as.integer(lw_df[["__row_id"]][ok_lw])
  }

  mean_ci_lvl <- opts$mean_difference_ci_level
  es_ci_lvl   <- opts$effect_size_ci_level
  desc_ci_lvl <- opts$descriptives_plot_ci_level
  bar_ci_lvl  <- opts$bar_plot_ci_level
  qq_ci_lvl   <- if (isTRUE(opts$qq_plot_ci)) opts$qq_plot_ci_level else NULL

  both_tests <- isTRUE(opts$student) && isTRUE(opts$wilcoxon)
  stat_sym <- if (both_tests) "Statistic" else if (isTRUE(opts$wilcoxon)) "W" else "t"
  loc_lbl  <- if (both_tests) "Location Parameter" else if (isTRUE(opts$wilcoxon)) "Hodges-Lehmann Estimate" else "Mean Difference"
  es_lbl   <- if (both_tests) "Effect Size" else if (isTRUE(opts$wilcoxon)) "Rank-Biserial Correlation" else "Cohen's d"

  main_cols <- list(
    jaspNg::jasp_col("v1", "Measure 1", "string", combine_above = TRUE),
    jaspNg::jasp_col("v2", "Measure 2", "string", combine_above = TRUE)
  )
  if (both_tests) {
    main_cols <- c(main_cols, list(jaspNg::jasp_col("test", "Test", "string")))
  }
  main_cols <- c(main_cols, list(jaspNg::jasp_col("stat", stat_sym, "number", symbol = stat_sym)))
  if (isTRUE(opts$wilcoxon)) {
    main_cols <- c(main_cols, list(jaspNg::jasp_col("zstat", "z", "number", symbol = "z")))
  }
  main_cols <- c(main_cols, list(
    jaspNg::jasp_col("df", "df", "number", symbol = "df"),
    jaspNg::jasp_col("p", "p", "pvalue", symbol = "p")
  ))
  if (isTRUE(opts$vovk_sellke)) {
    main_cols <- c(main_cols, list(jaspNg::jasp_col("mpr", "VS-MPR", "number")))
  }
  if (isTRUE(opts$mean_difference)) {
    main_cols <- c(main_cols, list(jaspNg::jasp_col("diff", loc_lbl, "number")))
    if (isTRUE(opts$student)) {
      main_cols <- c(main_cols, list(jaspNg::jasp_col("se", "SE Difference", "number")))
    }
    if (isTRUE(opts$mean_difference_ci)) {
      pct <- as.integer(round(mean_ci_lvl * 100))
      main_cols <- c(main_cols, list(
        jaspNg::jasp_col("ci_lo", sprintf("%d%% CI Lower", pct), "number"),
        jaspNg::jasp_col("ci_hi", sprintf("%d%% CI Upper", pct), "number")
      ))
    }
  }
  if (isTRUE(opts$effect_size)) {
    main_cols <- c(main_cols, list(
      jaspNg::jasp_col("es", es_lbl, "number"),
      jaspNg::jasp_col("se_es", sprintf("SE %s", es_lbl), "number")
    ))
    if (isTRUE(opts$effect_size_ci)) {
      pct <- as.integer(round(es_ci_lvl * 100))
      main_cols <- c(main_cols, list(
        jaspNg::jasp_col("es_ci_lo", sprintf("%d%% CI Lower (ES)", pct), "number"),
        jaspNg::jasp_col("es_ci_hi", sprintf("%d%% CI Upper (ES)", pct), "number")
      ))
    }
  }

  main_rows <- list()
  norm_rows <- list()
  per_pair  <- list()

  pb <- jaspNg::jasp_progress("Computing Paired Samples T-Test", total = length(pairs))

  es_corr_arg <- if (isTRUE(opts$effect_size) && isTRUE(opts$student)) isTRUE(opts$effect_size_correction) else NULL
  mean_ci_arg <- if (isTRUE(opts$mean_difference) && isTRUE(opts$mean_difference_ci)) mean_ci_lvl else NULL
  es_ci_arg   <- if (isTRUE(opts$effect_size) && isTRUE(opts$effect_size_ci)) es_ci_lvl else NULL

  for (idx in seq_along(pairs)) {
    jaspNg::jasp_check_cancelled()
    p1 <- pairs[[idx]][1L]; p2 <- pairs[[idx]][2L]
    if (identical(p1, p2)) {
      jaspNg::jasp_validation_error(
        sprintf("Paired variables must be distinct (got '%s' twice).", .disp(data, p1)),
        option = "pairs",
        variable = .disp(data, p1)
      )
    }
    lbl1 <- .disp(data, p1)
    lbl2 <- .disp(data, p2)
    pair_lbl <- sprintf("%s - %s", lbl1, lbl2)
    view <- data$select(c(p1, p2))
    po <- .ct_extract_pair(view, keep_row_ids = keep_rids)
    st <- .ct_compute_paired_stats(
      pair_obj               = po,
      student                = opts$student,
      wilcoxon               = opts$wilcoxon,
      alternative            = opts$alternative,
      effect_size_correction = es_corr_arg,
      mean_ci_level          = mean_ci_arg,
      es_ci_level            = es_ci_arg
    )
    per_pair[[idx]] <- list(view = view, po = po, lbl1 = lbl1, lbl2 = lbl2, pair_lbl = pair_lbl, stats = st)

    for (r in st$rows) {
      row <- list(v1 = lbl1, v2 = lbl2, stat = r$stat, df = r$df, p = r$p)
      if (both_tests) row$test <- r$test
      if (isTRUE(opts$wilcoxon)) row$zstat <- r$zstat
      if (isTRUE(opts$vovk_sellke)) row$mpr <- r$mpr
      if (isTRUE(opts$mean_difference)) {
        row$diff <- r$diff
        if (isTRUE(opts$student)) row$se <- r$se
        if (isTRUE(opts$mean_difference_ci)) { row$ci_lo <- r$ci_lo; row$ci_hi <- r$ci_hi }
      }
      if (isTRUE(opts$effect_size)) {
        row$es <- r$es; row$se_es <- r$se_es
        if (isTRUE(opts$effect_size_ci)) { row$es_ci_lo <- r$es_ci_lo; row$es_ci_hi <- r$es_ci_hi }
      }
      main_rows[[length(main_rows) + 1L]] <- row
    }

    if (isTRUE(opts$normality_test)) {
      sw <- jaspStatsNg::js_shapiro_safe(po$diffs)
      norm_rows[[length(norm_rows) + 1L]] <- list(v1 = lbl1, v2 = lbl2, w = sw$statistic, p = sw$p.value)
    }

    pb$advance(1, sprintf("Finished %s", pair_lbl))
  }

  notes <- if (isTRUE(opts$effect_size_correction)) {
    "Cohen's d corrected for correlation between observations."
  } else NULL
  report$table("ttest_main", "Paired Samples T-Test", columns = main_cols, rows = main_rows, footnotes = notes)

  if (isTRUE(opts$normality_test)) {
    report$table(
      "assumption_normality", "Test of Normality (Shapiro-Wilk)",
      columns = list(
        jaspNg::jasp_col("v1", "Measure 1", "string"),
        jaspNg::jasp_col("v2", "Measure 2", "string"),
        jaspNg::jasp_col("w", "W", "number", symbol = "W"),
        jaspNg::jasp_col("p", "p", "pvalue", symbol = "p")
      ),
      rows = norm_rows,
      footnotes = "Significant results suggest a deviation from normality."
    )
  }

  if (isTRUE(opts$descriptives)) {
    desc_rows <- list()
    for (v in all_vars) {
      v_df <- data$select(v)$to_data_frame(include_row_id = TRUE)
      vals <- as.numeric(v_df[[2L]])
      if (!is.null(keep_rids)) vals <- vals[v_df[["__row_id"]] %in% keep_rids]
      dv <- .vec_descriptives(vals, ci_level = desc_ci_lvl, bar_ci_level = bar_ci_lvl)
      desc_rows[[length(desc_rows) + 1L]] <- list(
        var = .disp(data, v), n = dv$n, mean = dv$mean, sd = dv$sd, se = dv$se, cv = dv$cv
      )
    }
    report$table(
      "descriptives", "Descriptives",
      columns = list(
        jaspNg::jasp_col("var", "", "string"),
        jaspNg::jasp_col("n", "N", "int", symbol = "N"),
        jaspNg::jasp_col("mean", "Mean", "number"),
        jaspNg::jasp_col("sd", "SD", "number"),
        jaspNg::jasp_col("se", "SE", "number"),
        jaspNg::jasp_col("cv", "Coefficient of variation", "number")
      ),
      rows = desc_rows
    )
  }

  need_pair_desc <- isTRUE(opts$descriptives_plot) || isTRUE(opts$bar_plot)
  for (idx in seq_along(per_pair)) {
    entry <- per_pair[[idx]]
    groups <- c(entry$lbl1, entry$lbl2)
    d1 <- NULL; d2 <- NULL; means <- NULL
    if (need_pair_desc) {
      d1 <- .vec_descriptives(entry$po$c1, ci_level = desc_ci_lvl, bar_ci_level = bar_ci_lvl)
      d2 <- .vec_descriptives(entry$po$c2, ci_level = desc_ci_lvl, bar_ci_level = bar_ci_lvl)
      means <- c(d1$mean, d2$mean)
    }

    if (isTRUE(opts$descriptives_plot)) {
      morey_hw <- jaspStatsNg::js_morey_ci(cbind(entry$po$c1, entry$po$c2), ci_level = desc_ci_lvl)
      spec <- jaspGraphsNg::jg_descriptives_interval(
        groups         = groups,
        estimates      = means,
        ci_lower       = means - morey_hw,
        ci_upper       = means + morey_hw,
        group_label    = "Measure",
        value_label    = "Mean",
        interval_label = sprintf("%d%% CI", as.integer(round(desc_ci_lvl * 100))),
        width          = 420L,
        height         = 300L
      )
      pid <- jaspNg::jasp_safe_slug_id("plots/desc", entry$pair_lbl, idx = idx)
      report$plot(pid, sprintf("Descriptives Plot \u2014 %s", entry$pair_lbl), spec)
    }

    if (isTRUE(opts$bar_plot)) {
      morey_se <- jaspStatsNg::js_morey_se(cbind(entry$po$c1, entry$po$c2))
      spec <- jaspGraphsNg::jg_pair_bar(
        label1      = entry$lbl1,
        label2      = entry$lbl2,
        mean1       = d1$mean,
        mean2       = d2$mean,
        se1         = morey_se[1L],
        se2         = morey_se[2L],
        n           = length(entry$po$c1),
        error_type  = opts$bar_plot_error_type,
        ci_level    = bar_ci_lvl,
        fix_zero    = isTRUE(opts$bar_plot_y_axis_fixed_to_zero),
        group_label = "Measure",
        value_label = "Mean",
        se_label    = "SE",
        width       = 420L,
        height      = 300L
      )
      pid <- jaspNg::jasp_safe_slug_id("plots/bar", entry$pair_lbl, idx = idx)
      report$plot(pid, sprintf("Bar Plot \u2014 %s", entry$pair_lbl), spec)
    }

    if (isTRUE(opts$qq_plot)) {
      pid <- jaspNg::jasp_safe_slug_id("plots/qq", entry$pair_lbl, idx = idx)
      report$optional(pid, function() {
        spec <- .ct_build_paired_qq_step(entry$view, keep_row_ids = keep_rids, ci_level = qq_ci_lvl)
        report$plot(pid, sprintf("Q-Q Plot \u2014 %s", entry$pair_lbl), spec)
      }, title = sprintf("Q-Q Plot \u2014 %s", entry$pair_lbl))
    }

    if (isTRUE(opts$raincloud_plot)) {
      pid <- jaspNg::jasp_safe_slug_id("plots/raincloud", entry$pair_lbl, idx = idx)
      report$optional(pid, function() {
        spec <- .ct_build_paired_raincloud_step(entry$view, keep_row_ids = keep_rids, lbl1 = entry$lbl1, lbl2 = entry$lbl2)
        report$plot(pid, sprintf("Raincloud Plot \u2014 %s", entry$pair_lbl), spec)
      }, title = sprintf("Raincloud Plot \u2014 %s", entry$pair_lbl))
    }

    if (isTRUE(opts$difference_raincloud_plot)) {
      pid <- jaspNg::jasp_safe_slug_id("plots/diff_raincloud", entry$pair_lbl, idx = idx)
      report$optional(pid, function() {
        spec <- .ct_build_paired_diff_raincloud_step(
          entry$view, keep_row_ids = keep_rids,
          pair_label = entry$pair_lbl,
          horizontal = isTRUE(opts$difference_raincloud_plot_horizontal)
        )
        report$plot(pid, sprintf("Raincloud Difference Plot \u2014 %s", entry$pair_lbl), spec)
      }, title = sprintf("Raincloud Difference Plot \u2014 %s", entry$pair_lbl))
    }
  }

  report
}
