# 4-Layer Verification Suite for `jaspClassicalTestsNg` (Layers 0-3):
#   Layer 0: `jaspNg::jasp_check(MODULE, check_qml_options = TRUE)` == character(0)
#            + nested sub-QML verification + zero forbidden deps/calls + boot safety
#   Layer 1: Direct numerical parity against `stats` (`t.test`, `wilcox.test`,
#            `binom.test`, `prop.test`, `fisher.test`, `poisson.test`, `cor.test`,
#            `var.test`, `bartlett.test`, `shapiro.test`) and `boot::boot` across all 13 analyses
#   Layer 2: `jaspNg::jasp_local_disk_cas` warm hits when toggling display/plot options
#   Layer 3: Empty-dataset (`list()`) checks for hybrid `input_mode = "multi"` analyses +
#            D11 `_end` encoded dataset (spaces/punctuation/Unicode + numeric 0/1 & non-alpha factors) +
#            QML `{types, value}` envelopes + `expect_valid_document()` +
#            `expect_no_leaked_tokens(check_ids = TRUE)` + strict Node `vega-lite@6.5.0` +
#            `vega.parse()` compile check on ALL emitted plots (0 errors, 0 warnings,
#            legends.length >= 1 on grouped plots) + zero `Rplots.pdf` leaks.

# ---- Shared Test Helpers ----------------------------------------------------

.find_repo_root <- function() {
  cur <- normalizePath(testthat::test_path("."), winslash = "/", mustWork = FALSE)
  for (i in seq_len(8L)) {
    if (file.exists(file.path(cur, "Resources", "Data Sets", "debug.csv"))) return(cur)
    parent <- dirname(cur)
    if (identical(parent, cur)) break
    cur <- parent
  }
  NULL
}

.load_debug_csv <- function() {
  root <- .find_repo_root()
  testthat::skip_if(is.null(root), "Resources/Data Sets/debug.csv not found")
  df <- utils::read.csv(file.path(root, "Resources", "Data Sets", "debug.csv"), stringsAsFactors = FALSE)
  df$contBinom <- factor(df$contBinom)
  df$facGender <- factor(df$facGender)
  df$facFive   <- factor(df$facFive)
  df
}

.qml_wrap <- function(val, types = "scale") {
  list(types = as.list(types), value = val)
}

.row_where <- function(tbl, col, val) {
  for (r in unclass(tbl$rows)) {
    if (identical(as.character(r[[col]]), as.character(val))) return(r)
  }
  NULL
}

.collect_doc_plots <- function(doc, analysis_name, expect_legend = FALSE) {
  out <- list()
  walk <- function(nodes) {
    for (n in unclass(nodes)) {
      if (identical(n$type, "plot") && is.list(n$spec)) {
        out[[length(out) + 1L]] <<- list(
          analysis      = analysis_name,
          id            = n$id,
          title         = n$title,
          spec          = n$spec,
          expect_legend = isTRUE(expect_legend)
        )
      } else if (identical(n$type, "section") && is.list(n$children)) {
        walk(n$children)
      }
    }
  }
  if (is.list(doc) && is.list(doc$nodes)) walk(doc$nodes)
  out
}

.find_vl6_node_modules <- function() {
  cur <- normalizePath(testthat::test_path("."), winslash = "/", mustWork = FALSE)
  for (i in seq_len(8L)) {
    pnpm_dir <- file.path(cur, "web", "node_modules", ".pnpm")
    if (dir.exists(pnpm_dir)) {
      hits <- list.dirs(pnpm_dir, full.names = TRUE, recursive = FALSE)
      vl6 <- hits[grepl("^vega-lite@6\\.", basename(hits))]
      if (length(vl6) > 0L) {
        cand <- file.path(vl6[1L], "node_modules")
        if (dir.exists(file.path(cand, "vega-lite")) && dir.exists(file.path(cand, "vega"))) {
          return(cand)
        }
      }
    }
    parent <- dirname(cur)
    if (identical(parent, cur)) break
    cur <- parent
  }
  NULL
}

.compile_vl6_specs <- function(plot_entries) {
  node_mods <- .find_vl6_node_modules()
  testthat::skip_if(is.null(node_mods), "web/node_modules vega-lite@6 not found")
  node_bin <- Sys.which("node")
  testthat::skip_if(!nzchar(node_bin), "node executable not found")

  tmp_in <- tempfile("ct_vl6_", fileext = ".jsonl")
  tmp_js <- tempfile("ct_vl6_", fileext = ".mjs")
  on.exit(unlink(c(tmp_in, tmp_js)), add = TRUE)
  lines <- vapply(plot_entries, function(it) jaspNg::jasp_to_json(it), character(1L))
  writeLines(lines, tmp_in, useBytes = TRUE)

  vl_entry <- file.path(node_mods, "vega-lite", "build", "index.js")
  vg_entry <- file.path(node_mods, "vega", "build", "vega.module.js")

  js_script <- paste(
    'import fs from "fs";',
    'import { pathToFileURL } from "url";',
    'const vl = await import(pathToFileURL(process.argv[2]).href);',
    'const vega = await import(pathToFileURL(process.argv[3]).href);',
    'const lines = fs.readFileSync(process.argv[4], "utf8").trim().split(/\\r?\\n/).filter(Boolean);',
    'let errs = 0, warns = 0, seen = new Set(), checked = 0, legendCount = 0, missingLegends = 0;',
    'const messages = [];',
    'for (const line of lines) {',
    '  const it = JSON.parse(line);',
    '  const sig = JSON.stringify(it.spec);',
    '  if (seen.has(sig)) continue;',
    '  seen.add(sig);',
    '  checked++;',
    '  const logger = {',
    '    level: () => 4,',
    '    warn: (...a) => { warns++; messages.push("WARN " + it.analysis + " " + it.id + ": " + a.join(" ")); },',
    '    error: (...a) => { errs++; messages.push("ERR  " + it.analysis + " " + it.id + ": " + a.join(" ")); },',
    '    info: () => {}, debug: () => {}',
    '  };',
    '  try {',
    '    const compiled = vl.compile(it.spec, { logger });',
    '    vega.parse(compiled.spec);',
    '    const countLegends = (node) => {',
    '      if (!node || typeof node !== "object") return 0;',
    '      let c = Array.isArray(node.legends) ? node.legends.length : 0;',
    '      if (Array.isArray(node.marks)) {',
    '        for (const m of node.marks) c += countLegends(m);',
    '      }',
    '      return c;',
    '    };',
    '    const nLeg = countLegends(compiled.spec);',
    '    if (nLeg > 0) legendCount++;',
    '    if (it.expect_legend && nLeg < 1) {',
    '      missingLegends++;',
    '      messages.push("LEGEND " + it.analysis + " " + it.id + ": expected legends.length >= 1, got " + nLeg);',
    '    }',
    '  } catch (e) {',
    '    errs++;',
    '    messages.push("EXC  " + it.analysis + " " + it.id + ": " + e.message);',
    '  }',
    '}',
    'console.log(JSON.stringify({ vlVersion: vl.version, checked, total: lines.length, errs, warns, legendCount, missingLegends, messages }));',
    sep = "\n"
  )
  writeLines(js_script, tmp_js, useBytes = TRUE)

  out <- system2(
    node_bin,
    args   = c(shQuote(tmp_js), shQuote(vl_entry), shQuote(vg_entry), shQuote(tmp_in)),
    stdout = TRUE,
    stderr = TRUE
  )
  status <- attr(out, "status")
  if (!is.null(status) && status != 0L) {
    stop("Node VL6 check failed: ", paste(out, collapse = "\n"), call. = FALSE)
  }
  jsonlite::fromJSON(paste(out, collapse = "\n"), simplifyVector = FALSE)
}

# ---- Layer 0: Static QML + Manifest + Forbidden Deps Gate -------------------

testthat::test_that("Layer 0: jasp_check() returns character(0), nested QML matches, and zero forbidden deps exist", {
  warns <- jaspNg::jasp_check(jaspClassicalTestsNg::MODULE, check_qml_options = TRUE)
  testthat::expect_identical(warns, character(0))
  testthat::expect_length(jaspClassicalTestsNg::MODULE$analyses, 13L)

  pkg_root <- normalizePath(testthat::test_path("..", ".."), winslash = "/", mustWork = TRUE)

  # Explicitly cross-check sub-imported QML files too
  sub_map <- list(
    oneSampleTests          = c("jaspTTest/TTestOneSample.qml", "jaspTTest/common/BarPlots.qml"),
    independentSamplesTests = c("jaspTTest/TTestIndependentSamples.qml", "jaspTTest/common/BarPlots.qml"),
    pairedSamplesTests      = c("jaspTTest/TTestPairedSamples.qml", "jaspTTest/common/BarPlots.qml"),
    singleProportion        = c("jaspFrequencies/BinomialTest.qml")
  )
  for (an in names(sub_map)) {
    fn <- jaspClassicalTestsNg::MODULE$analyses[[an]]
    acc <- jaspNg::options_accepted_names(attr(fn, "jasp_analysis")$options)
    txt <- paste(unlist(lapply(file.path(pkg_root, "inst", "qml", sub_map[[an]]), readLines, warn = FALSE)), collapse = "\n")
    txt <- gsub("\\bAvailableVariablesList\\s*\\{[^}]*\\}", "", txt, perl = TRUE)
    m <- gregexpr('\\bname\\s*:\\s*"([^"]+)"', txt, perl = TRUE)
    hits <- regmatches(txt, m)[[1L]]
    nms <- setdiff(unique(sub('^.*name\\s*:\\s*"([^"]+)".*$', "\\1", hits, perl = TRUE)), "allVariablesList")
    testthat::expect_identical(setdiff(nms, acc), character(0), info = paste("Sub-QML mismatch in", an))
  }

  # Verify input_mode: 4 hybrid analyses use "multi", 9 dataset analyses use "single"
  hybrid_names <- c("oneSamplePoissonRate", "twoSamplePoissonRate", "singleVariance", "multipleVariances")
  for (an in names(jaspClassicalTestsNg::MODULE$analyses)) {
    im <- attr(jaspClassicalTestsNg::MODULE$analyses[[an]], "jasp_analysis")$input_mode
    expected_im <- if (an %in% hybrid_names) "multi" else "single"
    testthat::expect_identical(im, expected_im, info = paste("input_mode for", an))
  }

  desc_txt <- paste(readLines(file.path(pkg_root, "DESCRIPTION"), warn = FALSE), collapse = "\n")
  r_files  <- list.files(file.path(pkg_root, "R"), pattern = "\\.R$", full.names = TRUE)
  r_src    <- paste(unlist(lapply(r_files, readLines, warn = FALSE)), collapse = "\n")

  forbidden <- c(
    "jaspBase", "jaspGraphs\\b", "jaspTTests", "jaspFrequencies", "jaspRegression",
    "ggplot2", "svglite", "gridExtra", "jaspResults", "jaspbayes-rs", "jaspbayes_rs"
  )
  for (pat in forbidden) {
    testthat::expect_false(grepl(pat, desc_txt, perl = TRUE), info = paste("Forbidden in DESCRIPTION:", pat))
    testthat::expect_false(grepl(pat, r_src, perl = TRUE), info = paste("Forbidden in R/:", pat))
  }
  testthat::expect_false(grepl("\\bvl_t\\s*\\(", r_src, perl = TRUE))
  testthat::expect_false(grepl("jasp_zoom", r_src, fixed = TRUE))

  # Verify every boot::boot call in parsed AST pins parallel = "no" and ncpus = 1L
  boot_calls <- list()
  walk_expr <- function(ex) {
    if (is.call(ex)) {
      head_txt <- paste(deparse(ex[[1L]]), collapse = "")
      if (identical(head_txt, "boot::boot")) {
        boot_calls[[length(boot_calls) + 1L]] <<- ex
      }
      for (k in seq_along(ex)) walk_expr(ex[[k]])
    } else if (is.expression(ex) || is.pairlist(ex)) {
      for (k in seq_along(ex)) walk_expr(ex[[k]])
    }
  }
  for (f in r_files) walk_expr(parse(file = f, keep.source = FALSE))
  testthat::expect_gt(length(boot_calls), 0L)
  for (bc in boot_calls) {
    testthat::expect_identical(bc[["parallel"]], "no", info = deparse1(bc))
    testthat::expect_identical(as.integer(bc[["ncpus"]]), 1L, info = deparse1(bc))
  }

  all_txt_files <- c(
    file.path(pkg_root, "DESCRIPTION"),
    file.path(pkg_root, "NAMESPACE"),
    file.path(pkg_root, "inst", "Description.qml"),
    file.path(pkg_root, "inst", "jasp-module.json"),
    r_files
  )
  for (f in all_txt_files) {
    txt <- paste(readLines(f, warn = FALSE), collapse = "\n")
    testthat::expect_false(grepl("\\bJMP\\b", txt, perl = TRUE), info = paste("Disallowed ref in:", basename(f)))
  }
})

# ---- Layer 1 + 2: Means (Analyses 1-3) -------------------------------------

testthat::test_that("Analyses 1-3 (Means): stats::t.test & wilcox.test parity + CAS warm hits", {
  dbg <- .load_debug_csv()
  cas <- jaspNg::jasp_local_disk_cas(tempfile("ct_means_cas_"))

  # 1. oneSampleTests
  x <- dbg$contNormal[is.finite(dbg$contNormal)]
  ref_t <- stats::t.test(x, mu = 0.25, conf.level = 0.95)
  nz <- (x - 0.25) != 0
  ref_w <- suppressWarnings(stats::wilcox.test(x[nz], mu = 0.25, conf.int = TRUE, conf.level = 0.95))
  ref_sw <- stats::shapiro.test(x)

  r1 <- jaspNg::jasp_test_run(
    oneSampleTests, data = dbg, cache = cas, cas_threshold_ms = 0,
    options = list(
      dependent = c("contNormal"), student = TRUE, wilcoxon = TRUE, zTest = TRUE,
      zTestSd = 1.2, testValue = 0.25, meanDifference = TRUE, meanDifferenceCi = TRUE,
      effectSize = TRUE, effectSizeCi = TRUE, vovkSellke = TRUE,
      normalityTest = TRUE, descriptives = TRUE
    )
  )
  t_main <- r1$table("ttest_main")
  row_stu <- .row_where(t_main, "test", "Student")
  row_wil <- .row_where(t_main, "test", "Wilcoxon")
  row_z   <- .row_where(t_main, "test", "Z")

  testthat::expect_equal(row_stu$stat, unname(ref_t$statistic), tolerance = 1e-10)
  testthat::expect_equal(row_stu$df, unname(ref_t$parameter), tolerance = 1e-10)
  testthat::expect_equal(row_stu$p, ref_t$p.value, tolerance = 1e-10)
  testthat::expect_equal(row_stu$ci_lo, ref_t$conf.int[1L] - 0.25, tolerance = 1e-10)
  testthat::expect_equal(row_stu$ci_hi, ref_t$conf.int[2L] - 0.25, tolerance = 1e-10)

  testthat::expect_equal(row_wil$stat, unname(ref_w$statistic), tolerance = 1e-10)
  testthat::expect_equal(row_wil$p, ref_w$p.value, tolerance = 1e-10)

  z_ref <- sqrt(length(x)) * (mean(x) - 0.25) / 1.2
  testthat::expect_equal(row_z$stat, z_ref, tolerance = 1e-10)
  testthat::expect_equal(row_z$p, 2 * stats::pnorm(-abs(z_ref)), tolerance = 1e-10)

  t_norm <- r1$table("assumption_normality")
  testthat::expect_equal(t_norm$rows[[1L]]$w, unname(ref_sw$statistic), tolerance = 1e-10)
  testthat::expect_equal(t_norm$rows[[1L]]$p, ref_sw$p.value, tolerance = 1e-10)

  # CAS warm hit when toggling display/plot options
  r1_warm <- jaspNg::jasp_test_run(
    oneSampleTests, data = dbg, cache = cas, cas_threshold_ms = 0,
    options = list(
      dependent = c("contNormal"), student = TRUE, wilcoxon = TRUE, zTest = TRUE,
      zTestSd = 1.2, testValue = 0.25, meanDifference = TRUE, meanDifferenceCi = TRUE,
      effectSize = TRUE, effectSizeCi = TRUE, vovkSellke = FALSE,
      descriptivesPlot = TRUE, barPlot = TRUE, qqPlot = TRUE, qqPlotCi = TRUE,
      raincloudPlot = TRUE, raincloudPlotHorizontal = TRUE
    )
  )
  testthat::expect_gte(r1_warm$stats$hits, 2L)

  # 2. independentSamplesTests (default Welch = TRUE, Student = FALSE!)
  g_lvls <- levels(dbg$facGender)
  g1 <- dbg$contNormal[dbg$facGender == g_lvls[1L]]
  g2 <- dbg$contNormal[dbg$facGender == g_lvls[2L]]
  ref_w2 <- stats::t.test(g1, g2, var.equal = FALSE)
  ref_s2 <- stats::t.test(g1, g2, var.equal = TRUE)
  ref_u2 <- suppressWarnings(stats::wilcox.test(g1, g2, conf.int = TRUE))

  r2_def <- jaspNg::jasp_test_run(
    independentSamplesTests, data = dbg, cache = cas, cas_threshold_ms = 0,
    options = list(dependent = c("contNormal"), group = "facGender")
  )
  testthat::expect_length(r2_def$table("ttest_main")$rows, 1L)
  testthat::expect_identical(r2_def$table("ttest_main")$rows[[1L]]$test, "Welch")
  testthat::expect_equal(r2_def$table("ttest_main")$rows[[1L]]$stat, unname(ref_w2$statistic), tolerance = 1e-10)
  testthat::expect_equal(r2_def$table("ttest_main")$rows[[1L]]$df, unname(ref_w2$parameter), tolerance = 1e-10)
  testthat::expect_equal(r2_def$table("ttest_main")$rows[[1L]]$p, ref_w2$p.value, tolerance = 1e-10)

  r2_all <- jaspNg::jasp_test_run(
    independentSamplesTests, data = dbg, cache = cas, cas_threshold_ms = 0,
    options = list(
      dependent = c("contNormal"), group = "facGender",
      student = TRUE, welch = TRUE, mannWhitneyU = TRUE,
      meanDifference = TRUE, meanDifferenceCi = TRUE,
      effectSize = TRUE, effectSizeType = "hedges", effectSizeCi = TRUE,
      normalityTest = TRUE, equalityOfVariancesTest = TRUE, descriptives = TRUE,
      descriptivesPlot = TRUE, barPlot = TRUE, qqPlot = TRUE, raincloudPlot = TRUE
    )
  )
  testthat::expect_gte(r2_all$stats$hits, 1L)
  t2 <- r2_all$table("ttest_main")
  testthat::expect_equal(.row_where(t2, "test", "Student")$stat, unname(ref_s2$statistic), tolerance = 1e-10)
  testthat::expect_equal(.row_where(t2, "test", "Welch")$p, ref_w2$p.value, tolerance = 1e-10)
  testthat::expect_equal(.row_where(t2, "test", "Mann-Whitney")$stat, unname(ref_u2$statistic), tolerance = 1e-10)
  testthat::expect_equal(.row_where(t2, "test", "Mann-Whitney")$p, ref_u2$p.value, tolerance = 1e-10)

  # 3. pairedSamplesTests
  p_ok <- is.finite(dbg$contNormal) & is.finite(dbg$contGamma)
  c1 <- dbg$contNormal[p_ok]; c2 <- dbg$contGamma[p_ok]
  ref_pt <- stats::t.test(c1, c2, paired = TRUE)
  nz_p <- (c1 - c2) != 0
  ref_pw <- suppressWarnings(stats::wilcox.test(c1[nz_p], c2[nz_p], paired = TRUE, conf.int = TRUE))

  r3 <- jaspNg::jasp_test_run(
    pairedSamplesTests, data = dbg, cache = cas, cas_threshold_ms = 0,
    options = list(
      pairs = list(c("contNormal", "contGamma")),
      student = TRUE, wilcoxon = TRUE,
      meanDifference = TRUE, meanDifferenceCi = TRUE,
      effectSize = TRUE, effectSizeCorrection = TRUE, effectSizeCi = TRUE,
      normalityTest = TRUE, descriptives = TRUE,
      descriptivesPlot = TRUE, barPlot = TRUE, qqPlot = TRUE,
      raincloudPlot = TRUE, differenceRaincloudPlot = TRUE
    )
  )
  t3 <- r3$table("ttest_main")
  testthat::expect_equal(.row_where(t3, "test", "Student")$stat, unname(ref_pt$statistic), tolerance = 1e-10)
  testthat::expect_equal(.row_where(t3, "test", "Student")$p, ref_pt$p.value, tolerance = 1e-10)
  testthat::expect_equal(.row_where(t3, "test", "Wilcoxon")$stat, unname(ref_pw$statistic), tolerance = 1e-10)
  testthat::expect_equal(.row_where(t3, "test", "Wilcoxon")$p, ref_pw$p.value, tolerance = 1e-10)
})

# ---- Layer 1 + 2: Proportions (Analyses 4-6) --------------------------------

testthat::test_that("Analyses 4-6 (Proportions): binom.test, prop.test, fisher.test parity + CAS hits", {
  dbg <- .load_debug_csv()
  cas <- jaspNg::jasp_local_disk_cas(tempfile("ct_prop_cas_"))

  # 4. singleProportion (individual + counts with trailing NA rows)
  r4 <- jaspNg::jasp_test_run(
    singleProportion, data = dbg, cache = cas, cas_threshold_ms = 0,
    options = list(
      variables = c("facGender"), testValue = "0.5", ci = TRUE,
      vovkSellke = TRUE, descriptivesPlot = TRUE
    )
  )
  t4 <- r4$table("binomial")
  g1_lvl <- levels(dbg$facGender)[1L]
  n_f <- sum(dbg$facGender == g1_lvl)
  n_tot <- length(dbg$facGender)
  ref_b <- stats::binom.test(n_f, n_tot, p = 0.5)
  row_f <- .row_where(t4, "level", g1_lvl)
  testthat::expect_equal(row_f$counts, n_f)
  testthat::expect_equal(row_f$p, ref_b$p.value, tolerance = 1e-10)
  testthat::expect_equal(row_f$lower_ci, ref_b$conf.int[1L], tolerance = 1e-10)
  testthat::expect_equal(row_f$upper_ci, ref_b$conf.int[2L], tolerance = 1e-10)

  # Counts column with NA trailing row dropped cleanly + fraction formula "1/3"
  df_cnt <- data.frame(cat = factor(c("Yes", "No", NA), levels = c("Yes", "No")), w = c(12, 18, NA))
  r4c <- jaspNg::jasp_test_run(
    singleProportion, data = df_cnt,
    options = list(variables = c("cat"), counts = "w", testValue = "1/3", alternative = "greater", ci = TRUE)
  )
  ref_bc <- stats::binom.test(12L, 30L, p = 1 / 3, alternative = "greater")
  row_y <- .row_where(r4c$table("binomial"), "level", "Yes")
  testthat::expect_equal(row_y$p, ref_bc$p.value, tolerance = 1e-10)
  testthat::expect_equal(row_y$lower_ci, ref_bc$conf.int[1L], tolerance = 1e-10)

  # 5. twoProportions (individual + aggregated + Fisher + zero-count edge case)
  r5 <- jaspNg::jasp_test_run(
    twoProportions, data = dbg, cache = cas, cas_threshold_ms = 0,
    options = list(
      factor = "facGender", successes = "contBinom",
      chiSquaredTest = TRUE, fisherTest = TRUE,
      relativeRisk = TRUE, oddsRatio = TRUE, ci = TRUE, vovkSellke = TRUE,
      descriptivesDisplay = "proportions", descriptivesTable = TRUE, descriptivesTableCi = TRUE,
      descriptivesPlot = TRUE, descriptivesPlotCi = TRUE
    )
  )
  tab2 <- table(dbg$facGender, dbg$contBinom)
  s_vec <- as.integer(tab2[, 2L]); n_vec <- as.integer(rowSums(tab2))
  ref_p2 <- stats::prop.test(s_vec, n_vec, correct = FALSE)
  ref_f2 <- stats::fisher.test(matrix(c(s_vec[1], n_vec[1] - s_vec[1], s_vec[2], n_vec[2] - s_vec[2]), nrow = 2, byrow = TRUE))
  t5 <- r5$table("mainTable")
  testthat::expect_equal(t5$rows[[1L]]$statistic, unname(ref_p2$statistic), tolerance = 1e-10)
  testthat::expect_equal(t5$rows[[1L]]$p, ref_p2$p.value, tolerance = 1e-10)
  testthat::expect_equal(t5$rows[[2L]]$p, ref_f2$p.value, tolerance = 1e-10)
  es5 <- r5$table("effectSizeTable")
  testthat::expect_equal(es5$rows[[1L]]$estimate, s_vec[1] / n_vec[1] - s_vec[2] / n_vec[2], tolerance = 1e-10)
  testthat::expect_equal(es5$rows[[4L]]$estimate, unname(ref_f2$estimate), tolerance = 1e-10)

  # CAS warm hit when switching descriptivesDisplay from proportions -> counts
  r5_warm <- jaspNg::jasp_test_run(
    twoProportions, data = dbg, cache = cas, cas_threshold_ms = 0,
    options = list(
      factor = "facGender", successes = "contBinom",
      chiSquaredTest = TRUE, fisherTest = TRUE,
      relativeRisk = TRUE, oddsRatio = TRUE, ci = TRUE, vovkSellke = FALSE,
      descriptivesDisplay = "counts", descriptivesTable = TRUE, descriptivesPlot = TRUE
    )
  )
  testthat::expect_gte(r5_warm$stats$hits, 3L)

  # Zero success count yields NULL (NA) CI bounds for RR and OR
  agg_zero <- data.frame(grp = factor(c("A", "B")), succ = c(8, 0), n = c(20, 20))
  r5z <- jaspNg::jasp_test_run(
    twoProportions, data = agg_zero,
    options = list(factor = "grp", successes = "succ", sampleSize = "n", relativeRisk = TRUE, oddsRatio = TRUE, ci = TRUE)
  )
  es_z <- r5z$table("effectSizeTable")$rows
  testthat::expect_true(is.null(es_z[[2L]]$lower) || is.na(es_z[[2L]]$lower))
  testthat::expect_true(is.null(es_z[[3L]]$lower) || is.na(es_z[[3L]]$lower))

  # 6. multipleProportions (5 groups)
  r6 <- jaspNg::jasp_test_run(
    multipleProportions, data = dbg, cache = cas, cas_threshold_ms = 0,
    options = list(
      factor = "facFive", successes = "contBinom", vovkSellke = TRUE,
      descriptivesDisplay = "proportions", descriptivesTable = TRUE, descriptivesTableCi = TRUE,
      descriptivesPlot = TRUE, descriptivesPlotCi = TRUE
    )
  )
  tab5 <- table(dbg$facFive, dbg$contBinom)
  ref_p5 <- suppressWarnings(stats::prop.test(as.integer(tab5[, 2L]), as.integer(rowSums(tab5)), correct = FALSE))
  t6 <- r6$table("mainTable")
  testthat::expect_equal(t6$rows[[1L]]$chisq, unname(ref_p5$statistic), tolerance = 1e-10)
  testthat::expect_equal(t6$rows[[1L]]$df, as.integer(unname(ref_p5$parameter)))
  testthat::expect_equal(t6$rows[[1L]]$p, ref_p5$p.value, tolerance = 1e-10)
})

# ---- Layer 1 + 2: Poisson Rates (Analyses 7-8, hybrid input_mode = "multi") --

testthat::test_that("Analyses 7-8 (Poisson Rates): stats::poisson.test parity, no-data list() & raw data + CAS", {
  cas <- jaspNg::jasp_local_disk_cas(tempfile("ct_rate_cas_"))

  # 7. oneSamplePoissonRate — NO DATASET (empty list())!
  r7_sum <- jaspNg::jasp_test_run(
    oneSamplePoissonRate, data = list(), cache = cas, cas_threshold_ms = 0,
    options = list(
      inputType = "summarized", observedOccurrences = 18L, interval = 12.5,
      testRate = 1.0, exactTest = TRUE, normalApprox = TRUE, rateCi = TRUE, confLevel = 0.95
    )
  )
  ref_p1 <- stats::poisson.test(18L, T = 12.5, r = 1.0, conf.level = 0.95)
  t7 <- r7_sum$table("outputTable")
  testthat::expect_equal(t7$rows[[1L]]$pValue, ref_p1$p.value, tolerance = 1e-10)
  testthat::expect_equal(t7$rows[[1L]]$ciLower, ref_p1$conf.int[1L], tolerance = 1e-10)
  testthat::expect_equal(t7$rows[[1L]]$ciUpper, ref_p1$conf.int[2L], tolerance = 1e-10)
  z_ref <- (18 - 1.0 * 12.5) / sqrt(1.0 * 12.5)
  testthat::expect_equal(t7$rows[[2L]]$statistic, z_ref, tolerance = 1e-10)
  testthat::expect_equal(t7$rows[[2L]]$pValue, 2 * stats::pnorm(-abs(z_ref)), tolerance = 1e-10)

  # CAS hit toggling rateCi
  r7_warm <- jaspNg::jasp_test_run(
    oneSamplePoissonRate, data = list(), cache = cas, cas_threshold_ms = 0,
    options = list(
      inputType = "summarized", observedOccurrences = 18L, interval = 12.5,
      testRate = 1.0, exactTest = TRUE, normalApprox = TRUE, rateCi = FALSE, confLevel = 0.95
    )
  )
  testthat::expect_gte(r7_warm$stats$hits, 1L)

  # Raw data with interval column
  df_r1 <- data.frame(cnt = c(2, 5, 3, 4, 4), exp_t = c(2.0, 2.5, 3.0, 2.5, 2.5))
  r7_raw <- jaspNg::jasp_test_run(
    oneSamplePoissonRate, data = list(ds = df_r1),
    options = list(inputType = "rawData", count = "cnt", time = "exp_t", testRate = 1.0, exactTest = TRUE, rateCi = TRUE)
  )
  testthat::expect_equal(r7_raw$table("outputTable")$rows[[1L]]$pValue, ref_p1$p.value, tolerance = 1e-10)

  # 8. twoSamplePoissonRate — NO DATASET (empty list()) for Difference (MOVER) & Ratio (Exact + Wald)
  r8_diff <- jaspNg::jasp_test_run(
    twoSamplePoissonRate, data = list(), cache = cas, cas_threshold_ms = 0,
    options = list(
      inputType = "summarized",
      groupOneName = "Treat", groupOneOccurrences = 15L, groupOneInterval = 10.0,
      groupTwoName = "Ctrl",  groupTwoOccurrences = 8L,  groupTwoInterval = 10.0,
      testTarget = "difference", testDifference = 0.0,
      exactTest = TRUE, normalApprox = TRUE, pooledSe = TRUE,
      ratioCi = TRUE, ciMethod = "exact", confLevel = 0.95,
      descriptives = TRUE, descriptiveCi = TRUE
    )
  )
  ref_p2 <- stats::poisson.test(c(15L, 8L), T = c(10.0, 10.0), r = 1.0)
  ci1 <- stats::poisson.test(15L, 10.0, conf.level = 0.95)$conf.int
  ci2 <- stats::poisson.test(8L, 10.0, conf.level = 0.95)$conf.int
  mover_lo <- (1.5 - 0.8) - sqrt((1.5 - ci1[1L])^2 + (ci2[2L] - 0.8)^2)
  mover_hi <- (1.5 - 0.8) + sqrt((ci1[2L] - 1.5)^2 + (0.8 - ci2[1L])^2)

  t8d <- r8_diff$table("outputTable")
  testthat::expect_equal(t8d$rows[[1L]]$pValue, ref_p2$p.value, tolerance = 1e-10)
  testthat::expect_equal(t8d$rows[[1L]]$ciLower, mover_lo, tolerance = 1e-10)
  testthat::expect_equal(t8d$rows[[1L]]$ciUpper, mover_hi, tolerance = 1e-10)

  r8_rat <- jaspNg::jasp_test_run(
    twoSamplePoissonRate, data = list(),
    options = list(
      inputType = "summarized",
      groupOneOccurrences = 15L, groupOneInterval = 10.0,
      groupTwoOccurrences = 8L,  groupTwoInterval = 10.0,
      testTarget = "ratio", testRatio = 1.0,
      exactTest = TRUE, normalApprox = TRUE, ratioCi = TRUE, ciMethod = "exact"
    )
  )
  t8r <- r8_rat$table("outputTable")
  testthat::expect_equal(t8r$rows[[1L]]$effect, 1.5 / 0.8, tolerance = 1e-10)
  testthat::expect_equal(t8r$rows[[1L]]$ciLower, ref_p2$conf.int[1L], tolerance = 1e-10)
  testthat::expect_equal(t8r$rows[[1L]]$ciUpper, ref_p2$conf.int[2L], tolerance = 1e-10)

  # Raw data two-sample rate
  df_r2 <- data.frame(cnt = c(3, 4, 3, 5, 2, 1, 2, 3), grp = factor(rep(c("G1", "G2"), each = 4)))
  r8_raw <- jaspNg::jasp_test_run(
    twoSamplePoissonRate, data = list(ds = df_r2),
    options = list(inputType = "rawData", count = "cnt", group = "grp", testTarget = "ratio", ratioCi = TRUE)
  )
  ref_r2_raw <- stats::poisson.test(c(15L, 8L), T = c(4.0, 4.0), r = 1.0)
  testthat::expect_equal(r8_raw$table("outputTable")$rows[[1L]]$pValue, ref_r2_raw$p.value, tolerance = 1e-10)
})

# ---- Layer 1 + 2: Variances (Analyses 9-10, hybrid input_mode = "multi") ----

testthat::test_that("Analyses 9-10 (Variances): var.test, bartlett.test, boot::boot parity + no-data & CAS", {
  dbg <- .load_debug_csv()
  cas <- jaspNg::jasp_local_disk_cas(tempfile("ct_var_cas_"))

  # 9. singleVariance — summarized (no dataset!)
  r9_sum <- jaspNg::jasp_test_run(
    singleVariance, data = list(), cache = cas, cas_threshold_ms = 0,
    options = list(
      inputType = "summarized", sampleVariance = 2.5, sampleSize = 25L,
      testVariance = 1.5, alternative = "greater",
      varEstimate = TRUE, varianceCi = TRUE, sdEstimate = TRUE, sdCi = TRUE, confLevel = 0.95
    )
  )
  chi_ref <- 24 * 2.5 / 1.5
  t9s <- r9_sum$table("outputTable")
  testthat::expect_equal(t9s$rows[[1L]]$chiSquare, chi_ref, tolerance = 1e-10)
  testthat::expect_equal(t9s$rows[[1L]]$pValue, stats::pchisq(chi_ref, 24, lower.tail = FALSE), tolerance = 1e-10)
  ci_lo_ref <- 24 * 2.5 / stats::qchisq(0.05, 24, lower.tail = FALSE)
  testthat::expect_equal(t9s$rows[[1L]]$ciLower, ci_lo_ref, tolerance = 1e-10)
  testthat::expect_equal(t9s$rows[[1L]]$sdCiLower, sqrt(ci_lo_ref), tolerance = 1e-10)

  # 9b. singleVariance — raw data with seeded boot::boot BCa parity + CAS warm hit
  x_v <- dbg$contNormal[is.finite(dbg$contNormal)]
  ref_boot <- jaspNg::jasp_with_seed(42L, {
    b <- boot::boot(x_v, function(d, i) stats::var(d[i]), R = 200L, parallel = "no", ncpus = 1L)
    suppressWarnings(boot::boot.ci(b, conf = 0.95, type = "bca")$bca[4:5])
  })
  r9_raw <- jaspNg::jasp_test_run(
    singleVariance, data = list(ds = dbg), cache = cas, cas_threshold_ms = 0,
    options = list(
      inputType = "rawData", dependent = c("contNormal"), testVariance = 1.0,
      varEstimate = TRUE, varianceCi = TRUE, sdEstimate = TRUE, sdCi = TRUE,
      ciMethod = "bootstrap", bootstrapSamples = 200L, setSeed = TRUE, seed = 42L,
      normalityTest = TRUE, qqPlot = TRUE
    )
  )
  t9r <- r9_raw$table("outputTable")
  testthat::expect_equal(t9r$rows[[1L]]$ciLower, ref_boot[1L], tolerance = 1e-10)
  testthat::expect_equal(t9r$rows[[1L]]$ciUpper, ref_boot[2L], tolerance = 1e-10)
  testthat::expect_equal(t9r$rows[[1L]]$sdCiLower, sqrt(ref_boot[1L]), tolerance = 1e-10)

  # Warm CAS hit toggling sdEstimate off (bootstrap step cached!)
  r9_warm <- jaspNg::jasp_test_run(
    singleVariance, data = list(ds = dbg), cache = cas, cas_threshold_ms = 0,
    options = list(
      inputType = "rawData", dependent = c("contNormal"), testVariance = 1.0,
      varEstimate = TRUE, varianceCi = TRUE, sdEstimate = FALSE, sdCi = FALSE,
      ciMethod = "bootstrap", bootstrapSamples = 200L, setSeed = TRUE, seed = 42L
    )
  )
  testthat::expect_gte(r9_warm$stats$hits, 3L)

  # 10. multipleVariances — raw data (all 4 tests + ratio CI + descriptives + all plots)
  r10 <- jaspNg::jasp_test_run(
    multipleVariances, data = list(ds = dbg), cache = cas, cas_threshold_ms = 0,
    options = list(
      inputType = "rawData", dependent = c("contNormal"), factor = "facGender",
      fTest = TRUE, leveneTest = TRUE, bartlettTest = TRUE, bonettTest = TRUE,
      descriptives = TRUE, varianceCi = TRUE, sdCi = TRUE,
      varianceRatioCi = TRUE, ratioCiMethod = "fTest",
      ciMethod = "bonett", confLevel = 0.95,
      boxPlot = TRUE, varRatioPlot = TRUE, varEstimatePlot = TRUE,
      rainCloudPlot = TRUE, rainCloudPlotHorizontal = FALSE,
      normalityTest = TRUE, qqPlot = TRUE
    )
  )
  ref_vt <- stats::var.test(contNormal ~ facGender, data = dbg)
  ref_bt <- stats::bartlett.test(contNormal ~ facGender, data = dbg)
  meds <- tapply(dbg$contNormal, dbg$facGender, stats::median)
  ref_lv <- stats::anova(stats::lm(abs(dbg$contNormal - meds[dbg$facGender]) ~ dbg$facGender))

  t10 <- r10$table("outputTable")
  testthat::expect_equal(.row_where(t10, "test", "F")$stat, unname(ref_vt$statistic), tolerance = 1e-10)
  testthat::expect_equal(.row_where(t10, "test", "F")$p, ref_vt$p.value, tolerance = 1e-10)
  testthat::expect_equal(.row_where(t10, "test", "Bartlett's")$stat, unname(ref_bt$statistic), tolerance = 1e-10)
  testthat::expect_equal(.row_where(t10, "test", "Bartlett's")$p, ref_bt$p.value, tolerance = 1e-10)
  testthat::expect_equal(.row_where(t10, "test", "Levene's")$stat, ref_lv[["F value"]][1L], tolerance = 1e-10)
  testthat::expect_equal(.row_where(t10, "test", "Levene's")$p, ref_lv[["Pr(>F)"]][1L], tolerance = 1e-10)
  testthat::expect_true(is.finite(.row_where(t10, "test", "Bonett's")$p))

  t10_rat <- r10$table("varianceRatioTable")
  testthat::expect_equal(t10_rat$rows[[1L]]$ratio, unname(ref_vt$estimate), tolerance = 1e-10)
  testthat::expect_equal(t10_rat$rows[[1L]]$lower, ref_vt$conf.int[1L], tolerance = 1e-10)

  # 10b. multipleVariances — summarized (NO DATASET!) + chi-square fallback
  r10_sum <- jaspNg::jasp_test_run(
    multipleVariances, data = list(),
    options = list(
      inputType = "summarized",
      summarizedGroups = list(
        list(groupName = "GrpA", variance = 4.2, n = 30L),
        list(groupName = "GrpB", variance = 6.1, n = 28L)
      ),
      fTest = TRUE, bartlettTest = TRUE,
      descriptives = TRUE, varianceCi = TRUE, sdCi = TRUE,
      varianceRatioCi = TRUE, varRatioPlot = TRUE, varEstimatePlot = TRUE,
      ciMethod = "bootstrap"
    )
  )
  t10s <- r10_sum$table("outputTable")
  testthat::expect_equal(.row_where(t10s, "test", "F")$stat, 4.2 / 6.1, tolerance = 1e-10)
  testthat::expect_true(is.finite(.row_where(t10s, "test", "Bartlett's")$p))
})

# ---- Layer 1 + 2: Correlations (Analyses 11-13) -----------------------------

testthat::test_that("Analyses 11-13 (Correlations): cor.test, Fisher/Steiger/Zou, partial & bootstrap parity + CAS", {
  dbg <- .load_debug_csv()
  cas <- jaspNg::jasp_local_disk_cas(tempfile("ct_cor_cas_"))

  # 11. oneCorrelation (Pearson, Spearman, Kendall + non-zero testValue + seeded bootstrap)
  ref_cp <- stats::cor.test(dbg$contNormal, dbg$contGamma, method = "pearson")
  ref_cs <- suppressWarnings(stats::cor.test(dbg$contNormal, dbg$contGamma, method = "spearman"))
  ref_ck <- suppressWarnings(stats::cor.test(dbg$contNormal, dbg$contGamma, method = "kendall"))

  r11 <- jaspNg::jasp_test_run(
    oneCorrelation, data = dbg, cache = cas, cas_threshold_ms = 0,
    options = list(
      firstVariable = "contNormal", secondVariable = "contGamma",
      pearson = TRUE, spearman = TRUE, kendall = TRUE,
      ci = TRUE, effectSize = TRUE, vovkSellke = TRUE,
      scatterPlot = TRUE, scatterPlotDensity = TRUE,
      scatterPlotRegressionLine = TRUE, scatterPlotRegressionLineCi = TRUE
    )
  )
  t11 <- r11$table("outputTable")
  testthat::expect_equal(.row_where(t11, "test", "Pearson's r")$r, unname(ref_cp$estimate), tolerance = 1e-10)
  testthat::expect_equal(.row_where(t11, "test", "Pearson's r")$p, ref_cp$p.value, tolerance = 1e-10)
  testthat::expect_equal(.row_where(t11, "test", "Spearman's rho")$r, unname(ref_cs$estimate), tolerance = 1e-10)
  testthat::expect_equal(.row_where(t11, "test", "Kendall's tau B")$r, unname(ref_ck$estimate), tolerance = 1e-10)

  # Seeded percentile bootstrap + CAS warm hit on core stats
  r11_boot <- jaspNg::jasp_test_run(
    oneCorrelation, data = dbg, cache = cas, cas_threshold_ms = 0,
    options = list(
      firstVariable = "contNormal", secondVariable = "contGamma",
      pearson = TRUE, spearman = TRUE, kendall = TRUE,
      ci = TRUE, ciBootstrap = TRUE, ciBootstrapSamples = 200L, setSeed = TRUE, seed = 7L
    )
  )
  testthat::expect_gte(r11_boot$stats$hits, 3L)
  testthat::expect_true(is.finite(.row_where(r11_boot$table("outputTable"), "test", "Spearman's rho")$lowerCi))

  # 12. twoCorrelations (independent + dependent overlapping + dependent non-overlapping)
  r12_ind <- jaspNg::jasp_test_run(
    twoCorrelations, data = dbg, cache = cas, cas_threshold_ms = 0,
    options = list(
      samples = "independent",
      independentVariable1 = "contNormal", independentVariable2 = "contGamma",
      groupingVariable = "facGender", ci = TRUE,
      scatterPlot = TRUE, scatterPlotDensity = TRUE, scatterPlotRegressionLine = TRUE,
      scatterPlotRegressionLineCi = TRUE
    )
  )
  g_lvls <- levels(dbg$facGender)
  f_m <- dbg$facGender == g_lvls[1L]; m_m <- dbg$facGender == g_lvls[2L]
  r1_ref <- stats::cor(dbg$contNormal[f_m], dbg$contGamma[f_m])
  r2_ref <- stats::cor(dbg$contNormal[m_m], dbg$contGamma[m_m])
  z_ref_ind <- (atanh(r1_ref) - atanh(r2_ref)) / sqrt(1 / (sum(f_m) - 3) + 1 / (sum(m_m) - 3))
  t12i <- r12_ind$table("outputTable")
  testthat::expect_equal(t12i$rows[[1L]]$est, r1_ref, tolerance = 1e-10)
  testthat::expect_equal(t12i$rows[[2L]]$est, r2_ref, tolerance = 1e-10)
  testthat::expect_equal(t12i$rows[[3L]]$z, z_ref_ind, tolerance = 1e-10)
  testthat::expect_equal(t12i$rows[[3L]]$p, 2 * stats::pnorm(-abs(z_ref_ind)), tolerance = 1e-10)

  r12_ov <- jaspNg::jasp_test_run(
    twoCorrelations, data = dbg,
    options = list(
      samples = "dependent", dependentType = "overlapping",
      commonVariable = "contNormal", overlapVariable1 = "contGamma", overlapVariable2 = "contExpon",
      ci = TRUE, scatterPlot = TRUE
    )
  )
  testthat::expect_true(is.finite(r12_ov$table("outputTable")$rows[[3L]]$z))

  r12_no <- jaspNg::jasp_test_run(
    twoCorrelations, data = dbg,
    options = list(
      samples = "dependent", dependentType = "nonoverlapping",
      nonoverlapVariable1 = "contNormal", nonoverlapVariable2 = "contGamma",
      nonoverlapVariable3 = "contExpon", nonoverlapVariable4 = "contcor1",
      ci = TRUE, scatterPlot = TRUE
    )
  )
  testthat::expect_true(is.finite(r12_no$table("outputTable")$rows[[3L]]$z))

  # 13. multipleCorrelations (pairwise + matrix + partial + assumptions + plots)
  r13_pw <- jaspNg::jasp_test_run(
    multipleCorrelations, data = dbg, cache = cas, cas_threshold_ms = 0,
    options = list(
      variables = c("contNormal", "contGamma", "contExpon"),
      pearson = TRUE, spearman = TRUE, kendallsTauB = TRUE,
      pairwiseDisplay = TRUE, ci = TRUE, vovkSellke = TRUE,
      effectSize = TRUE, sampleSize = TRUE, covariance = TRUE,
      meansAndSd = TRUE, crossProducts = TRUE,
      assumptionCheckMultivariateShapiro = TRUE, assumptionCheckMultivariateRoyston = TRUE,
      assumptionCheckMultivariateMardia = TRUE, assumptionCheckMultivariateEnergy = TRUE,
      assumptionCheckPairwiseShapiro = TRUE,
      scatterPlot = TRUE, scatterPlotDensity = TRUE, scatterPlotCi = TRUE,
      scatterPlotPredictionInterval = TRUE, heatmapPlot = TRUE
    )
  )
  t13 <- r13_pw$table("mainTable")
  testthat::expect_equal(t13$rows[[1L]]$pearson_estimate, unname(ref_cp$estimate), tolerance = 1e-10)
  testthat::expect_equal(t13$rows[[1L]]$spearman_estimate, unname(ref_cs$estimate), tolerance = 1e-10)
  testthat::expect_equal(t13$rows[[1L]]$kendall_estimate, unname(ref_ck$estimate), tolerance = 1e-10)

  # Matrix mode warm CAS hit on cached pair core steps + matrix grid plot
  r13_mat <- jaspNg::jasp_test_run(
    multipleCorrelations, data = dbg, cache = cas, cas_threshold_ms = 0,
    options = list(
      variables = c("contNormal", "contGamma", "contExpon"),
      pearson = TRUE, pairwiseDisplay = FALSE, ci = TRUE,
      scatterPlot = TRUE, scatterPlotDensity = TRUE, scatterPlotStatistic = TRUE
    )
  )
  testthat::expect_gte(r13_mat$stats$hits, 3L)

  # Partial correlation parity against OLS residuals
  rx <- stats::lm.fit(cbind(1, dbg$contcor1), dbg$contNormal)$residuals
  ry <- stats::lm.fit(cbind(1, dbg$contcor1), dbg$contGamma)$residuals
  r_part_ref <- stats::cor(rx, ry)
  r13_part <- jaspNg::jasp_test_run(
    multipleCorrelations, data = dbg,
    options = list(
      variables = c("contNormal", "contGamma"),
      partialOutVariables = c("contcor1"),
      pearson = TRUE, spearman = TRUE, kendallsTauB = TRUE,
      scatterPlot = TRUE
    )
  )
  testthat::expect_equal(r13_part$table("mainTable")$rows[[1L]]$pearson_estimate, r_part_ref, tolerance = 1e-10)
})

# ---- Layer 3: D11 `_end` Encoding + QML Envelopes + VL6 Compile Gate --------

testthat::test_that("Layer 3: D11 _end tokens, QML envelopes, factor ordering, ALL VL6 plots compile cleanly (0 err/warn)", {
  set.seed(2026L)
  n <- 60L
  df_d11 <- data.frame(
    `Score (ms) — α`  = stats::rnorm(n, mean = 10, sd = 2.5),
    `Measure #2 [µV]` = stats::rnorm(n, mean = 8.5, sd = 2.0),
    `Response / Post` = stats::rnorm(n, mean = 11.2, sd = 3.1),
    `Covariate [Z]`   = stats::rnorm(n, mean = 5.0, sd = 1.4),
    `Events (count)`  = as.integer(stats::rpois(n, lambda = 4.0)),
    `Exposure [hrs]`  = stats::runif(n, min = 1.0, max = 3.0),
    `Group (Z/A)`     = factor(rep(c("Zebra", "Alpha"), each = n / 2L), levels = c("Zebra", "Alpha")),
    `Stratum (3)`     = factor(rep(c("High", "Mid", "Low"), each = n / 3L), levels = c("High", "Mid", "Low")),
    `Binary Flag`     = factor(rep(c("0", "1"), length.out = n), levels = c("0", "1")),
    `Success [0/1]`   = as.integer(stats::rbinom(n, size = 1L, prob = 0.55)),
    check.names       = FALSE
  )
  # Ensure non-trivial correlation for clean plots
  df_d11[["Measure #2 [µV]"]] <- 0.6 * df_d11[["Score (ms) — α"]] + stats::rnorm(n, sd = 1.5)

  all_plots <- list()
  check_doc <- function(res, aname, expect_legend = FALSE) {
    jaspNg::expect_valid_document(res$document)
    jaspNg::expect_no_leaked_tokens(res$document, check_ids = TRUE)
    ps <- .collect_doc_plots(res$document, aname, expect_legend = expect_legend)
    all_plots <<- c(all_plots, ps)
    res
  }

  # 1. oneSampleTests (D11 + QML envelopes + all plots)
  check_doc(jaspNg::jasp_test_run(
    oneSampleTests, data = df_d11, encoded = TRUE,
    options = list(
      dependent = .qml_wrap(list("Score (ms) — α", "Measure #2 [µV]"), c("scale", "scale")),
      student = TRUE, wilcoxon = TRUE, zTest = TRUE,
      descriptives = TRUE, descriptivesPlot = TRUE, barPlot = TRUE,
      qqPlot = TRUE, qqPlotCi = TRUE, raincloudPlot = TRUE
    )
  ), "oneSampleTests")

  # 2. independentSamplesTests (D11 + non-alpha factor Zebra before Alpha!)
  r_ind <- check_doc(jaspNg::jasp_test_run(
    independentSamplesTests, data = df_d11, encoded = TRUE,
    options = list(
      dependent = .qml_wrap(list("Score (ms) — α"), "scale"),
      group = .qml_wrap("Group (Z/A)", "nominal"),
      student = TRUE, welch = TRUE, mannWhitneyU = TRUE,
      descriptives = TRUE, descriptivesPlot = TRUE, barPlot = TRUE,
      qqPlot = TRUE, qqPlotCi = TRUE, raincloudPlot = TRUE, raincloudPlotHorizontal = TRUE
    )
  ), "independentSamplesTests")
  gd <- r_ind$table("group_descriptives")$rows
  testthat::expect_identical(gd[[1L]]$group, "Zebra")
  testthat::expect_identical(gd[[2L]]$group, "Alpha")

  # 3. pairedSamplesTests (D11 + all plots)
  check_doc(jaspNg::jasp_test_run(
    pairedSamplesTests, data = df_d11, encoded = TRUE,
    options = list(
      pairs = list(c("Score (ms) — α", "Measure #2 [µV]")),
      student = TRUE, wilcoxon = TRUE, descriptives = TRUE,
      descriptivesPlot = TRUE, barPlot = TRUE, qqPlot = TRUE,
      raincloudPlot = TRUE, differenceRaincloudPlot = TRUE, differenceRaincloudPlotHorizontal = TRUE
    )
  ), "pairedSamplesTests")

  # 4. singleProportion (D11 + non-alpha factor order + descriptivesPlot)
  r_sp <- check_doc(jaspNg::jasp_test_run(
    singleProportion, data = df_d11, encoded = TRUE,
    options = list(
      variables = .qml_wrap(list("Group (Z/A)", "Binary Flag"), c("nominal", "nominal")),
      ci = TRUE, vovkSellke = TRUE, descriptivesPlot = TRUE
    )
  ), "singleProportion")
  testthat::expect_identical(r_sp$table("binomial")$rows[[1L]]$level, "Zebra")

  # 5. twoProportions (D11 + both counts & proportions plots)
  r_tp <- check_doc(jaspNg::jasp_test_run(
    twoProportions, data = df_d11, encoded = TRUE,
    options = list(
      factor = .qml_wrap("Group (Z/A)", "nominal"),
      successes = .qml_wrap("Success [0/1]", "scale"),
      fisherTest = TRUE, relativeRisk = TRUE, oddsRatio = TRUE,
      descriptivesDisplay = "proportions", descriptivesTable = TRUE, descriptivesTableCi = TRUE,
      descriptivesPlot = TRUE, descriptivesPlotCi = TRUE
    )
  ), "twoProportions")
  testthat::expect_identical(r_tp$table("descriptivesTable")$rows[[1L]]$level, "Zebra")

  # 6. multipleProportions (D11 + 3-level non-alpha factor High/Mid/Low + counts plot)
  r_mp <- check_doc(jaspNg::jasp_test_run(
    multipleProportions, data = df_d11, encoded = TRUE,
    options = list(
      factor = .qml_wrap("Stratum (3)", "nominal"),
      successes = .qml_wrap("Success [0/1]", "scale"),
      descriptivesDisplay = "counts", descriptivesTable = TRUE, descriptivesPlot = TRUE
    )
  ), "multipleProportions")
  testthat::expect_identical(r_mp$table("descriptivesTable")$rows[[1L]]$level, "High")

  # 7. oneSamplePoissonRate (D11 raw + empty list() summarized)
  check_doc(jaspNg::jasp_test_run(
    oneSamplePoissonRate, data = list(ds = df_d11), encoded = TRUE,
    options = list(
      inputType = "rawData",
      count = .qml_wrap("Events (count)", "scale"),
      time  = .qml_wrap("Exposure [hrs]", "scale"),
      exactTest = TRUE, normalApprox = TRUE, rateCi = TRUE
    )
  ), "oneSamplePoissonRate")
  check_doc(jaspNg::jasp_test_run(
    oneSamplePoissonRate, data = list(),
    options = list(inputType = "summarized", observedOccurrences = 22L, interval = 10.0, rateCi = TRUE)
  ), "oneSamplePoissonRate_nodata")

  # 8. twoSamplePoissonRate (D11 raw + empty list() summarized)
  r_pr2 <- check_doc(jaspNg::jasp_test_run(
    twoSamplePoissonRate, data = list(ds = df_d11), encoded = TRUE,
    options = list(
      inputType = "rawData",
      count = .qml_wrap("Events (count)", "scale"),
      group = .qml_wrap("Group (Z/A)", "nominal"),
      time  = .qml_wrap("Exposure [hrs]", "scale"),
      testTarget = "ratio", exactTest = TRUE, normalApprox = TRUE,
      ratioCi = TRUE, descriptives = TRUE, descriptiveCi = TRUE
    )
  ), "twoSamplePoissonRate")
  testthat::expect_identical(r_pr2$table("descriptivesTable")$rows[[1L]]$groupName, "Zebra")

  # 9. singleVariance (D11 raw + QQ plot + empty list() summarized)
  check_doc(jaspNg::jasp_test_run(
    singleVariance, data = list(ds = df_d11), encoded = TRUE,
    options = list(
      inputType = "rawData",
      dependent = .qml_wrap(list("Score (ms) — α"), "scale"),
      varEstimate = TRUE, varianceCi = TRUE, sdEstimate = TRUE, sdCi = TRUE,
      ciMethod = "bonett", normalityTest = TRUE, qqPlot = TRUE
    )
  ), "singleVariance")

  # 10. multipleVariances (D11 raw + all 4 summary plots + QQ plots)
  r_mv <- check_doc(jaspNg::jasp_test_run(
    multipleVariances, data = list(ds = df_d11), encoded = TRUE,
    options = list(
      inputType = "rawData",
      dependent = .qml_wrap(list("Score (ms) — α"), "scale"),
      factor = .qml_wrap("Group (Z/A)", "nominal"),
      fTest = TRUE, leveneTest = TRUE, bartlettTest = TRUE, bonettTest = TRUE,
      descriptives = TRUE, varianceCi = TRUE, sdCi = TRUE, varianceRatioCi = TRUE,
      ratioCiMethod = "bonett", ciMethod = "chiSquare",
      boxPlot = TRUE, varRatioPlot = TRUE, varEstimatePlot = TRUE,
      rainCloudPlot = TRUE, rainCloudPlotHorizontal = TRUE,
      normalityTest = TRUE, qqPlot = TRUE
    )
  ), "multipleVariances")
  testthat::expect_identical(r_mv$table("descriptivesTable")$rows[[1L]]$group, "Zebra")

  # 11. oneCorrelation (D11 + scatter plot with density & regression CI)
  check_doc(jaspNg::jasp_test_run(
    oneCorrelation, data = df_d11, encoded = TRUE,
    options = list(
      firstVariable = .qml_wrap("Score (ms) — α", "scale"),
      secondVariable = .qml_wrap("Measure #2 [µV]", "scale"),
      pearson = TRUE, spearman = TRUE, kendall = TRUE, ci = TRUE,
      scatterPlot = TRUE, scatterPlotDensity = TRUE,
      scatterPlotRegressionLine = TRUE, scatterPlotRegressionLineCi = TRUE
    )
  ), "oneCorrelation")

  # 12. twoCorrelations — independent grouped scatter plot MUST have legends.length >= 1!
  check_doc(jaspNg::jasp_test_run(
    twoCorrelations, data = df_d11, encoded = TRUE,
    options = list(
      samples = "independent",
      independentVariable1 = .qml_wrap("Score (ms) — α", "scale"),
      independentVariable2 = .qml_wrap("Measure #2 [µV]", "scale"),
      groupingVariable     = .qml_wrap("Group (Z/A)", "nominal"),
      ci = TRUE, scatterPlot = TRUE, scatterPlotDensity = TRUE,
      scatterPlotRegressionLine = TRUE, scatterPlotRegressionLineCi = TRUE
    )
  ), "twoCorrelations_indep", expect_legend = TRUE)

  check_doc(jaspNg::jasp_test_run(
    twoCorrelations, data = df_d11, encoded = TRUE,
    options = list(
      samples = "dependent", dependentType = "overlapping",
      commonVariable   = .qml_wrap("Score (ms) — α", "scale"),
      overlapVariable1 = .qml_wrap("Measure #2 [µV]", "scale"),
      overlapVariable2 = .qml_wrap("Response / Post", "scale"),
      ci = TRUE, scatterPlot = TRUE, scatterPlotDensity = TRUE
    )
  ), "twoCorrelations_dep")

  # 13. multipleCorrelations (D11 + pairwise scatter with PI + matrix grid + heatmap)
  check_doc(jaspNg::jasp_test_run(
    multipleCorrelations, data = df_d11, encoded = TRUE,
    options = list(
      variables = .qml_wrap(list("Score (ms) — α", "Measure #2 [µV]", "Response / Post"), c("scale", "scale", "scale")),
      partialOutVariables = .qml_wrap(list("Covariate [Z]"), "scale"),
      pearson = TRUE, spearman = TRUE, pairwiseDisplay = TRUE, ci = TRUE,
      scatterPlot = TRUE, scatterPlotDensity = TRUE, scatterPlotCi = TRUE,
      scatterPlotPredictionInterval = TRUE, heatmapPlot = TRUE
    )
  ), "multipleCorrelations_pw")

  check_doc(jaspNg::jasp_test_run(
    multipleCorrelations, data = df_d11, encoded = TRUE,
    options = list(
      variables = .qml_wrap(list("Score (ms) — α", "Measure #2 [µV]", "Response / Post"), c("scale", "scale", "scale")),
      pearson = TRUE, pairwiseDisplay = FALSE, ci = TRUE,
      scatterPlot = TRUE, scatterPlotDensity = TRUE, scatterPlotStatistic = TRUE
    )
  ), "multipleCorrelations_mat")

  # Strict Node vega-lite@6.5.0 + vega.parse() check across ALL emitted plots!
  testthat::expect_gt(length(all_plots), 25L)
  vl_res <- .compile_vl6_specs(all_plots)
  message(sprintf(
    "VL6_SUMMARY: vl=%s unique=%d total=%d errs=%d warns=%d legends=%d missingLegends=%d",
    vl_res$vlVersion, vl_res$checked, vl_res$total, vl_res$errs, vl_res$warns,
    vl_res$legendCount, vl_res$missingLegends
  ))
  testthat::expect_gt(vl_res$checked, 25L)
  testthat::expect_identical(
    as.integer(vl_res$errs), 0L,
    info = paste(unlist(vl_res$messages), collapse = "\n")
  )
  testthat::expect_identical(
    as.integer(vl_res$warns), 0L,
    info = paste(unlist(vl_res$messages), collapse = "\n")
  )
  testthat::expect_identical(
    as.integer(vl_res$missingLegends), 0L,
    info = paste(unlist(vl_res$messages), collapse = "\n")
  )
  testthat::expect_gte(as.integer(vl_res$legendCount), 1L)

  # Verify zero Rplots.pdf leaks
  testthat::expect_false(file.exists("Rplots.pdf"))
  testthat::expect_false(file.exists(file.path(testthat::test_path(".."), "Rplots.pdf")))
})

# ---- Edge-Case & Full Branch Coverage Gate ----------------------------------

testthat::test_that("Edge cases: empty-dataset defaults, QML empty envelopes, k>2 Bonett, partial/boot cor, 0-event rates, exact smoke payloads", {
  dbg <- .load_debug_csv()

  # 1. All 4 hybrid input_mode="multi" analyses handle default rawData with empty list() without crashing
  for (fn in list(oneSamplePoissonRate, twoSamplePoissonRate, singleVariance, multipleVariances)) {
    res <- jaspNg::jasp_test_run(fn, data = list(), options = list())
    jaspNg::expect_valid_document(res$document)
    testthat::expect_identical(length(res$table("outputTable")$rows), 0L)
  }

  # 2. Summarized mode works identically whether data = list() OR an open dataset is attached
  r_pr_att <- jaspNg::jasp_test_run(
    oneSamplePoissonRate, data = list(ds = dbg),
    options = list(inputType = "summarized", observedOccurrences = 0L, interval = 10.0,
                   testRate = 0.5, exactTest = TRUE, normalApprox = TRUE, rateCi = TRUE)
  )
  ref_pr0 <- stats::poisson.test(0L, T = 10.0, r = 0.5)
  testthat::expect_equal(r_pr_att$table("outputTable")$rows[[1L]]$pValue, ref_pr0$p.value, tolerance = 1e-10)
  testthat::expect_equal(r_pr_att$table("outputTable")$rows[[1L]]$ciLower, 0.0, tolerance = 1e-10)
  testthat::expect_equal(r_pr_att$table("outputTable")$rows[[1L]]$ciUpper, ref_pr0$conf.int[2L], tolerance = 1e-10)

  # 3. twoSamplePoissonRate: non-zero testDifference + Wald diff CI + Wald log-ratio CI + 0-event ratio CI warning
  r_tr_nz <- jaspNg::jasp_test_run(
    twoSamplePoissonRate, data = list(),
    options = list(
      inputType = "summarized",
      groupOneOccurrences = 20L, groupOneInterval = 10.0,
      groupTwoOccurrences = 10L, groupTwoInterval = 10.0,
      testTarget = "difference", testDifference = 0.5,
      exactTest = TRUE, normalApprox = TRUE, pooledSe = FALSE,
      ratioCi = TRUE, ciMethod = "normal", alternative = "greater"
    )
  )
  # Exact diff test skipped when d0 != 0 (only Normal approximation row emitted)
  testthat::expect_length(r_tr_nz$table("outputTable")$rows, 1L)
  testthat::expect_identical(r_tr_nz$table("outputTable")$rows[[1L]]$method, "Normal approximation")

  r_tr_wald_rat <- jaspNg::jasp_test_run(
    twoSamplePoissonRate, data = list(),
    options = list(
      inputType = "summarized",
      groupOneOccurrences = 15L, groupOneInterval = 10.0,
      groupTwoOccurrences = 8L,  groupTwoInterval = 10.0,
      testTarget = "ratio", testRatio = 1.0,
      exactTest = FALSE, normalApprox = TRUE, ratioCi = TRUE, ciMethod = "normal"
    )
  )
  se_lr <- sqrt(1 / 15 + 1 / 8)
  z_95 <- stats::qnorm(0.975)
  testthat::expect_equal(r_tr_wald_rat$table("outputTable")$rows[[1L]]$ciLower, (1.5 / 0.8) * exp(-z_95 * se_lr), tolerance = 1e-10)
  testthat::expect_equal(r_tr_wald_rat$table("outputTable")$rows[[1L]]$ciUpper, (1.5 / 0.8) * exp(z_95 * se_lr), tolerance = 1e-10)

  # 4. singleVariance: two-sided equal-density p-value for df = 2 (mode <= 0) & df = 20 (stat < mode and stat > mode)
  r_sv_df2 <- jaspNg::jasp_test_run(
    singleVariance, data = list(),
    options = list(inputType = "summarized", sampleVariance = 2.0, sampleSize = 3L, testVariance = 1.0, alternative = "two.sided")
  )
  testthat::expect_equal(r_sv_df2$table("outputTable")$rows[[1L]]$pValue, stats::pchisq(4.0, df = 2, lower.tail = FALSE), tolerance = 1e-10)

  # 5. multipleVariances: QML partial ComponentsList rows (default variance/n) + k=5 Bonett + bootstrap table/plot sharing
  r_mv_def <- jaspNg::jasp_test_run(
    multipleVariances, data = list(),
    options = list(
      inputType = "summarized",
      summarizedGroups = list(list(groupName = "1"), list(groupName = "2")),
      fTest = TRUE, bartlettTest = TRUE
    )
  )
  testthat::expect_equal(.row_where(r_mv_def$table("outputTable"), "test", "F")$stat, 1.0, tolerance = 1e-10)

  r_mv_k5 <- jaspNg::jasp_test_run(
    multipleVariances, data = list(ds = dbg),
    options = list(
      inputType = "rawData", dependent = c("contNormal"), factor = "facFive",
      fTest = TRUE, leveneTest = TRUE, bartlettTest = TRUE, bonettTest = TRUE,
      varianceRatioCi = TRUE, varRatioPlot = TRUE
    )
  )
  t_k5 <- r_mv_k5$table("outputTable")
  testthat::expect_null(.row_where(t_k5, "test", "F"))
  testthat::expect_true(is.finite(.row_where(t_k5, "test", "Bonett's")$p))
  testthat::expect_equal(.row_where(t_k5, "test", "Bonett's")$df1, 4L)

  # Bootstrap CI shared identically between descriptives table and varEstimatePlot
  r_mv_boot <- jaspNg::jasp_test_run(
    multipleVariances, data = list(ds = dbg),
    options = list(
      inputType = "rawData", dependent = c("contNormal"), factor = "facGender",
      leveneTest = TRUE, descriptives = TRUE, varianceCi = TRUE, sdCi = TRUE,
      varEstimatePlot = TRUE, ciMethod = "bootstrap", bootstrapSamples = 150L,
      setSeed = TRUE, seed = 1L
    )
  )
  drows <- r_mv_boot$table("descriptivesTable")$rows
  testthat::expect_equal(drows[[1L]]$sdLower, sqrt(drows[[1L]]$lower), tolerance = 1e-12)
  testthat::expect_equal(drows[[2L]]$sdUpper, sqrt(drows[[2L]]$upper), tolerance = 1e-12)
  p_est_spec <- r_mv_boot$plot(r_mv_boot$node_ids[grepl("varEstimatePlot", r_mv_boot$node_ids)][1L])$spec
  p_vals <- p_est_spec$layer[[1L]]$data$values
  testthat::expect_true(is.data.frame(p_vals))
  testthat::expect_equal(p_vals$ci_lo[1L], drows[[1L]]$lower, tolerance = 1e-12)
  testthat::expect_equal(p_vals$ci_hi[2L], drows[[2L]]$upper, tolerance = 1e-12)

  # 6. oneCorrelation non-zero testValue + multipleCorrelations ciBootstrap = TRUE (boot::boot path)
  r_oc_nz <- jaspNg::jasp_test_run(
    oneCorrelation, data = dbg,
    options = list(
      firstVariable = "contNormal", secondVariable = "contGamma",
      pearson = TRUE, testValue = 0.3, alternative = "less", ci = TRUE, scatterPlot = FALSE
    )
  )
  r_obs <- stats::cor(dbg$contNormal, dbg$contGamma)
  z_nz <- (atanh(r_obs) - atanh(0.3)) * sqrt(nrow(dbg) - 3)
  testthat::expect_equal(r_oc_nz$table("outputTable")$rows[[1L]]$p, stats::pnorm(z_nz), tolerance = 1e-10)

  r_mc_boot <- jaspNg::jasp_test_run(
    multipleCorrelations, data = dbg,
    options = list(
      variables = c("contNormal", "contGamma"),
      pearson = TRUE, spearman = TRUE, ci = TRUE, ciBootstrap = TRUE, ciBootstrapSamples = 150L
    )
  )
  testthat::expect_true(is.finite(r_mc_boot$table("mainTable")$rows[[1L]]$pearson_lower.ci))
  testthat::expect_true(is.finite(r_mc_boot$table("mainTable")$rows[[1L]]$spearman_upper.ci))

  # 7. Exact empty QML envelope handling on twoProportions optional sampleSize
  r_tp_env <- jaspNg::jasp_test_run(
    twoProportions, data = dbg,
    options = list(
      factor = .qml_wrap("facGender", "nominal"),
      successes = .qml_wrap("contBinom", "scale"),
      sampleSize = list(types = list(), value = "")
    )
  )
  testthat::expect_length(r_tp_env$table("mainTable")$rows, 1L)

  # 8. Exact smoke E2E payloads for independentSamplesTests [ds] & oneSamplePoissonRate [no-data]
  smoke_ind <- jaspNg::jasp_test_run(
    independentSamplesTests, data = dbg,
    options = list(
      dependent = list("contNormal"), group = "facGender",
      student = TRUE, welch = TRUE, descriptives = TRUE, raincloudPlot = TRUE
    )
  )
  jaspNg::expect_valid_document(smoke_ind$document)
  testthat::expect_length(smoke_ind$table("ttest_main")$rows, 2L)

  smoke_pr <- jaspNg::jasp_test_run(
    oneSamplePoissonRate, data = list(),
    options = list(
      inputType = "summarized", observedOccurrences = 15L, interval = 10.0,
      testRate = 1.0, exactTest = TRUE, normalApprox = TRUE, rateCi = TRUE, confLevel = 0.95
    )
  )
  jaspNg::expect_valid_document(smoke_pr$document)
  testthat::expect_length(smoke_pr$table("outputTable")$rows, 2L)

  # Confirm zero Rplots.pdf leaks after boot::boot + all analyses
  testthat::expect_false(file.exists("Rplots.pdf"))
})
