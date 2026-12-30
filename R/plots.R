# Theme-free Vega-Lite v6 plot builders for `jaspClassicalTestsNg`.
# Uses `vl_text()` for text annotations, keeps data.frames lazy for Arrow sidecars,
# sets `clip = TRUE` on curves/ribbons/points/bars, and preserves explicit factor order.

.plot_binom_descriptives <- function(levels, props, ci_lo, ci_hi, test_value,
                                     var_label, ci_level = 0.95,
                                     width = 480L, height = 320L) {
  ci_pct <- as.integer(round(ci_level * 100))
  y_title <- sprintf("Proportion (%d%% CI)", ci_pct)
  x_title <- as.character(var_label)[1L]
  lvls <- as.character(levels)
  df <- data.frame(
    level = lvls,
    prop  = as.numeric(props),
    lo    = as.numeric(ci_lo),
    hi    = as.numeric(ci_hi),
    stringsAsFactors = FALSE
  )
  ref_df <- data.frame(y = as.numeric(test_value)[1L])
  y_scale <- jaspGraphsNg::vl_scale(domain = c(0.0, 1.0))
  x_enc <- jaspGraphsNg::vl_n("level", title = x_title, sort = lvls)

  ref_rule <- jaspGraphsNg::vl_chart(ref_df) |>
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

  df <- data.frame(
    category = cats,
    val      = vals,
    stringsAsFactors = FALSE
  )
  y_enc <- jaspGraphsNg::vl_n("category", title = x_title, sort = cats)
  x_scale <- if (isTRUE(is_proportion)) {
    jaspGraphsNg::vl_scale(domain = c(0.0, 1.0))
  } else {
    jaspGraphsNg::vl_scale(zero = TRUE)
  }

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
      y       = y_enc,
      x       = jaspGraphsNg::vl_q("val", title = y_title, scale = x_scale),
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

.plot_cor_heatmap <- function(cor_mat, labels, method_label = "Pearson's r",
                              width = 440L, height = 360L) {
  n <- length(labels)
  if (n < 2L) return(NULL)
  mat <- as.matrix(cor_mat)
  mat[!is.finite(mat)] <- 0.0
  jaspGraphsNg::jg_heatmap(
    row_labels   = labels,
    col_labels   = labels,
    values       = mat,
    value_label  = method_label,
    annotate     = TRUE,
    value_format = ".2f",
    color_scheme = "redblue",
    domain       = c(-1.0, 1.0),
    domain_mid   = 0.0,
    width        = as.integer(width),
    height       = as.integer(height)
  )
}

.plot_scatter_with_pi <- function(x, y, row_ids = NULL, x_label = "X", y_label = "Y",
                                  regression = TRUE, show_ci = FALSE,
                                  ci_level = 0.95, show_pi = FALSE, pi_level = 0.95,
                                  marginal = FALSE, width = 460L, height = 340L) {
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
    return(base)
  }

  fit <- tryCatch(jaspNg::jasp_strip_model_env(stats::lm(y ~ x, data = data.frame(x = xc, y = yc))),
                  error = function(e) NULL)
  if (is.null(fit)) return(base)
  gx <- seq(min(xc), max(xc), length.out = 60L)
  pr <- tryCatch(
    suppressWarnings(stats::predict(fit, newdata = data.frame(x = gx), interval = "prediction", level = pi_level)),
    error = function(e) NULL
  )
  if (is.null(pr) || any(!is.finite(pr))) return(base)

  x_pad <- max((max(xc) - min(xc)) * 0.05, 1e-6)
  y_pad <- max((max(yc) - min(yc)) * 0.05, 1e-6)
  sc_x <- if (isTRUE(marginal)) {
    jaspGraphsNg::vl_scale(domain = c(min(xc) - x_pad, max(xc) + x_pad), zero = FALSE)
  } else {
    jaspGraphsNg::vl_scale(zero = FALSE)
  }
  sc_y <- if (isTRUE(marginal)) {
    jaspGraphsNg::vl_scale(domain = c(min(yc) - y_pad, max(yc) + y_pad), zero = FALSE)
  } else {
    jaspGraphsNg::vl_scale(zero = FALSE)
  }

  pi_lo <- jaspGraphsNg::vl_chart(data.frame(x = gx, y = as.numeric(pr[, "lwr"]))) |>
    jaspGraphsNg::vl_mark_line(strokeDash = c(4, 4), strokeWidth = 1.4, opacity = 0.7, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", title = x_label, scale = sc_x),
      y = jaspGraphsNg::vl_q("y", title = y_label, scale = sc_y)
    )
  pi_hi <- jaspGraphsNg::vl_chart(data.frame(x = gx, y = as.numeric(pr[, "upr"]))) |>
    jaspGraphsNg::vl_mark_line(strokeDash = c(4, 4), strokeWidth = 1.4, opacity = 0.7, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", title = x_label, scale = sc_x),
      y = jaspGraphsNg::vl_q("y", title = y_label, scale = sc_y)
    )

  if (isTRUE(marginal) && !is.null(base$vconcat) && length(base$vconcat) >= 2L &&
      !is.null(base$vconcat[[2L]]$hconcat) && length(base$vconcat[[2L]]$hconcat) >= 1L) {
    main_panel <- base$vconcat[[2L]]$hconcat[[1L]]
    if (!is.null(main_panel$layer)) {
      main_panel$layer <- c(main_panel$layer, list(pi_lo, pi_hi))
    } else {
      main_panel <- jaspGraphsNg::vl_layer(list(main_panel, pi_lo, pi_hi)) |>
        jaspGraphsNg::vl_properties(width = main_panel$width, height = main_panel$height)
    }
    base$vconcat[[2L]]$hconcat[[1L]] <- main_panel
    return(base)
  }

  base_layers <- if (!is.null(base$layer)) base$layer else list(base)
  jaspGraphsNg::vl_layer(c(base_layers, list(pi_lo, pi_hi))) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}
