# Theme-free Vega-Lite v6 thin plot wrappers for `jaspClassicalTestsNg`.
# Delegates directly to `jaspGraphsNg` wherever canonical charts cover every required option;
# keeps thin local wrappers only where `jaspGraphsNg` lacks `[0, 1]` proportion domain,
# horizontal error-bar bars, or prediction-interval bands on `jg_scatter`.

.plot_binom_descriptives <- function(levels, props, ci_lo, ci_hi, test_value,
                                     var_label, ci_level = 0.95,
                                     width = 480L, height = 320L) {
  ci_pct <- as.integer(round(ci_level * 100))
  y_title <- sprintf("Proportion (%d%% CI)", ci_pct)
  x_title <- as.character(var_label)[1L]
  lvls <- as.character(levels)
  df <- data.frame(
    level = lvls, prop = as.numeric(props), lo = as.numeric(ci_lo), hi = as.numeric(ci_hi),
    stringsAsFactors = FALSE
  )
  y_scale <- jaspGraphsNg::vl_scale(domain = c(0.0, 1.0))
  x_enc <- jaspGraphsNg::vl_n("level", title = x_title, sort = lvls)

  ref_rule <- jaspGraphsNg::vl_chart(data.frame(y = as.numeric(test_value)[1L])) |>
    jaspGraphsNg::vl_mark_rule(strokeDash = c(5, 4), opacity = 0.65, strokeWidth = 1.2) |>
    jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale))

  err <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_errorbar(ticks = list(size = 12), rule = list(strokeWidth = 1.5)) |>
    jaspGraphsNg::vl_encode(
      x  = x_enc,
      y  = jaspGraphsNg::vl_q("lo", title = y_title, scale = y_scale),
      y2 = jaspGraphsNg::vl_field("hi")
    )

  pts <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, size = 85, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = x_enc,
      y = jaspGraphsNg::vl_q("prop", title = y_title, scale = y_scale),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("level:N", title = x_title),
        jaspGraphsNg::vl_tooltip("prop:Q", format = ".3f", title = "Proportion"),
        jaspGraphsNg::vl_tooltip("lo:Q", format = ".3f", title = sprintf("%d%% CI Lower", ci_pct)),
        jaspGraphsNg::vl_tooltip("hi:Q", format = ".3f", title = sprintf("%d%% CI Upper", ci_pct))
      )
    )

  jaspGraphsNg::vl_layer(ref_rule, err, pts) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

.plot_horizontal_bar <- function(categories, values,
                                 ci_lower = NULL, ci_upper = NULL,
                                 x_label = "Factor", y_label = "Observed counts",
                                 ci_level = 0.95, is_proportion = FALSE,
                                 width = 480L, height = 320L) {
  cats <- as.character(categories)
  vals <- as.numeric(values)
  x_title <- as.character(x_label)[1L]
  y_title <- as.character(y_label)[1L]
  has_err <- !is.null(ci_lower) && !is.null(ci_upper) &&
    length(ci_lower) == length(vals) && length(ci_upper) == length(vals)

  df <- data.frame(category = cats, val = vals, stringsAsFactors = FALSE)
  y_enc <- jaspGraphsNg::vl_n("category", title = x_title, sort = cats)
  x_scale <- if (isTRUE(is_proportion)) jaspGraphsNg::vl_scale(domain = c(0.0, 1.0)) else jaspGraphsNg::vl_scale(zero = TRUE)
  tt <- list(
    jaspGraphsNg::vl_tooltip("category:N", title = x_title),
    jaspGraphsNg::vl_tooltip("val:Q", format = if (isTRUE(is_proportion)) ".3f" else ".0f", title = y_title)
  )

  if (has_err) {
    lo_num <- as.numeric(ci_lower)
    hi_num <- as.numeric(ci_upper)
    df$ci_lo <- ifelse(is.finite(lo_num), lo_num, vals)
    df$ci_hi <- ifelse(is.finite(hi_num), hi_num, vals)
    ci_pct <- as.integer(round(ci_level * 100))
    tt <- c(tt, list(
      jaspGraphsNg::vl_tooltip("ci_lo:Q", format = ".3f", title = sprintf("%d%% CI Lower", ci_pct)),
      jaspGraphsNg::vl_tooltip("ci_hi:Q", format = ".3f", title = sprintf("%d%% CI Upper", ci_pct))
    ))
  }

  bars <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_bar(opacity = 0.85, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      y = y_enc,
      x = jaspGraphsNg::vl_q("val", title = y_title, scale = x_scale),
      tooltip = tt
    )
  if (!has_err) {
    return(bars |> jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height)))
  }

  err <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_errorbar(ticks = list(size = 12), rule = list(strokeWidth = 1.5)) |>
    jaspGraphsNg::vl_encode(
      y  = y_enc,
      x  = jaspGraphsNg::vl_q("ci_lo", title = y_title, scale = x_scale),
      x2 = jaspGraphsNg::vl_field("ci_hi")
    )

  jaspGraphsNg::vl_layer(bars, err) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

.plot_scatter_with_pi <- function(x, y, row_ids = NULL, x_label = "X", y_label = "Y",
                                  regression = TRUE, show_ci = FALSE,
                                  ci_level = 0.95, show_pi = FALSE, pi_level = 0.95,
                                  marginal = FALSE, stat_text = NULL,
                                  width = 460L, height = 340L) {
  xv <- as.numeric(x)
  yv <- as.numeric(y)
  ok <- is.finite(xv) & is.finite(yv)
  if (!any(ok)) return(NULL)
  xc <- xv[ok]
  yc <- yv[ok]
  rc <- if (!is.null(row_ids) && length(row_ids) >= length(ok)) {
    as.integer(row_ids[ok])
  } else {
    seq.int(0L, length.out = length(xc))
  }

  wrap_stat_header <- function(spec) {
    if (is.null(stat_text) || !nzchar(as.character(stat_text)[1L])) return(spec)
    hdr <- jaspGraphsNg::vl_chart(data.frame(txt = as.character(stat_text)[1L], stringsAsFactors = FALSE)) |>
      jaspGraphsNg::vl_mark_text(align = "left", baseline = "middle", fontSize = 11) |>
      jaspGraphsNg::vl_encode(
        x    = jaspGraphsNg::vl_value(6),
        text = jaspGraphsNg::vl_text("txt")
      ) |>
      jaspGraphsNg::vl_properties(width = as.integer(width), height = 22L)
    jaspGraphsNg::vl_vconcat(hdr, spec, spacing = 4L)
  }

  base <- jaspGraphsNg::jg_scatter(
    x               = xc,
    y               = yc,
    row_ids         = rc,
    x_label         = x_label,
    y_label         = y_label,
    regression      = isTRUE(regression),
    regression_type = "linear",
    regression_ci   = isTRUE(show_ci),
    ci_level        = ci_level,
    marginal        = isTRUE(marginal),
    selectable      = TRUE,
    width           = as.integer(width),
    height          = as.integer(height)
  )

  if (!isTRUE(show_pi) || !isTRUE(regression) || length(xc) < 3L || diff(range(xc)) <= 0) {
    return(wrap_stat_header(base))
  }

  fit <- tryCatch(jaspNg::jasp_strip_model_env(stats::lm(y ~ x, data = data.frame(x = xc, y = yc))),
                  error = function(e) NULL)
  if (is.null(fit)) return(wrap_stat_header(base))
  gx <- seq(min(xc), max(xc), length.out = 60L)
  pr <- tryCatch(
    suppressWarnings(stats::predict(fit, newdata = data.frame(x = gx), interval = "prediction", level = pi_level)),
    error = function(e) NULL
  )
  if (is.null(pr) || any(!is.finite(pr))) return(wrap_stat_header(base))

  x_pad <- max((max(xc) - min(xc)) * 0.05, 1e-6)
  y_all <- c(yc, as.numeric(pr[, "lwr"]), as.numeric(pr[, "upr"]))
  y_all <- y_all[is.finite(y_all)]
  y_pad <- max((max(y_all) - min(y_all)) * 0.04, 1e-6)
  sc_x <- if (isTRUE(marginal)) jaspGraphsNg::vl_scale(domain = c(min(xc) - x_pad, max(xc) + x_pad), zero = FALSE, nice = TRUE) else jaspGraphsNg::vl_scale(zero = FALSE)
  sc_y <- if (isTRUE(marginal)) jaspGraphsNg::vl_scale(domain = c(min(y_all) - y_pad, max(y_all) + y_pad), zero = FALSE, nice = TRUE) else jaspGraphsNg::vl_scale(zero = FALSE)

  pi_layers <- lapply(c("lwr", "upr"), function(col_nm) {
    jaspGraphsNg::vl_chart(data.frame(x = gx, y = as.numeric(pr[, col_nm]))) |>
      jaspGraphsNg::vl_mark_line(strokeDash = c(4, 4), strokeWidth = 1.4, opacity = 0.7, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", title = x_label, scale = sc_x),
        y = jaspGraphsNg::vl_q("y", title = y_label, scale = sc_y)
      )
  })

  if (isTRUE(marginal) && !is.null(base$vconcat) && length(base$vconcat) >= 2L &&
      !is.null(base$vconcat[[2L]]$hconcat) && length(base$vconcat[[2L]]$hconcat) >= 1L) {
    # Keep main panel & marginals aligned on the expanded PI y-domain
    patch_panel_scales <- function(panel) {
      if (!is.null(panel$layer)) {
        panel$layer <- lapply(panel$layer, patch_panel_scales)
      }
      if (!is.null(panel$encoding$x$scale)) panel$encoding$x$scale <- sc_x
      if (!is.null(panel$encoding$y$scale)) panel$encoding$y$scale <- sc_y
      panel
    }
    if (!is.null(base$vconcat[[1L]]$encoding$x$scale)) {
      base$vconcat[[1L]]$encoding$x$scale <- sc_x
    } else if (!is.null(base$vconcat[[1L]]$layer)) {
      base$vconcat[[1L]]$layer <- lapply(base$vconcat[[1L]]$layer, function(l) {
        if (!is.null(l$encoding$x$scale)) l$encoding$x$scale <- sc_x
        l
      })
    }
    main_panel <- patch_panel_scales(base$vconcat[[2L]]$hconcat[[1L]])
    if (!is.null(main_panel$layer)) {
      main_panel$layer <- c(main_panel$layer, pi_layers)
    } else {
      main_panel <- jaspGraphsNg::vl_layer(c(list(main_panel), pi_layers)) |>
        jaspGraphsNg::vl_properties(width = main_panel$width, height = main_panel$height)
    }
    base$vconcat[[2L]]$hconcat[[1L]] <- main_panel
    if (length(base$vconcat[[2L]]$hconcat) >= 2L) {
      rp <- base$vconcat[[2L]]$hconcat[[2L]]
      if (!is.null(rp$layer)) {
        rp$layer <- lapply(rp$layer, function(l) {
          if (!is.null(l$encoding$y$scale)) l$encoding$y$scale <- sc_y
          l
        })
      } else if (!is.null(rp$encoding$y$scale)) {
        rp$encoding$y$scale <- sc_y
      }
      base$vconcat[[2L]]$hconcat[[2L]] <- rp
    }
    return(wrap_stat_header(base))
  }

  base_layers <- if (!is.null(base$layer)) base$layer else list(base)
  out <- jaspGraphsNg::vl_layer(c(base_layers, pi_layers)) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
  wrap_stat_header(out)
}

.pad_boxplot_y_domain <- function(spec, values, pad_frac = 0.06) {
  vals <- as.numeric(values)
  vals <- vals[is.finite(vals)]
  if (length(vals) == 0L || is.null(spec$layer) || length(spec$layer) == 0L) return(spec)
  y_min <- min(vals)
  y_max <- max(vals)
  y_span <- y_max - y_min
  y_pad <- if (y_span > 0.0) max(y_span * pad_frac, 1e-6) else max(abs(y_max) * 0.05, 1.0)
  padded_scale <- jaspGraphsNg::vl_scale(domain = c(y_min - y_pad, y_max + y_pad), zero = FALSE, nice = TRUE)
  for (i in seq_along(spec$layer)) {
    enc <- spec$layer[[i]]$encoding
    if (!is.null(enc) && !is.null(enc$y) && !is.null(enc$y$scale)) {
      spec$layer[[i]]$encoding$y$scale <- padded_scale
    }
  }
  spec
}
