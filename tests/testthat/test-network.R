sm <- function(...) nma_data(omnimeta::smoking, study, treatment, "OR", event = quit, n = n, better = "higher", ...)

test_that("network estimates, inconsistency and contributions agree with netmeta", {
  skip_if_not_installed("netmeta"); skip_if_not_installed("meta")
  f <- nma(sm(), "DL"); p <- meta::pairwise(treat = treatment, event = quit, n = n, studlab = study, data = omnimeta::smoking, sm = "OR"); g <- netmeta::netmeta(p, method.tau = "DL"); o <- f$trts
  expect_equal(f$random$TE, g$TE.random[o, o], tolerance = 1e-6); expect_equal(f$random$se, g$seTE.random[o, o], tolerance = 1e-6); expect_equal(f$tau2, g$tau^2, tolerance = 1e-6)
  expect_equal(nma_inconsistency(f)$decomp$Q, netmeta::decomp.design(g)$Q.decomp$Q, tolerance = 1e-6)
  a <- contributions(f)$comparison["Self-help vs No contact", "No contact vs Individual counselling"]; b <- netmeta::netcontrib(g)$random; r <- grepl("No contact", rownames(b)) & grepl("Self-help", rownames(b)); s <- grepl("No contact", colnames(b)) & grepl("Individual", colnames(b))
  expect_equal(a, 100 * b[r, s], tolerance = 1e-4)
})

test_that("internal consistency of network quantities", {
  f <- nma(sm()); expect_equal(f$random$TE["Self-help", "No contact"], f$random$TE["Self-help", "Individual counselling"] - f$random$TE["No contact", "Individual counselling"])
  expect_equal(mean(p_scores(f)), 0.5, tolerance = 1e-8); cb <- contributions(f, method = "randomwalk"); expect_equal(unname(rowSums(cb$comparison)), rep(100, 6)); expect_equal(unname(rowSums(cb$study)), rep(100, 6))
  i <- nma_inconsistency(f); z <- omnimeta:::.netheat(f); expect_equal(unname(z$Q_inc - i$detach$Q[1]), sum(z$Q[, 1]), tolerance = 1e-6)
  g <- nma(sm(reference = "No contact")); expect_equal(g$random$TE[f$trts, f$trts], f$random$TE, tolerance = 1e-6)
})

test_that("contrast and arm-level input give the same answer", {
  a <- nma(sm(), "DL"); p <- omnimeta:::.pairs(a$nd); b <- nma(nma_data_contrast(p, study, treat1, treat2, "OR", te = te, se = se, reference = a$ref, better = "higher"), "DL")
  expect_equal(a$random$TE, b$random$TE, tolerance = 1e-6); expect_equal(a$tau2, b$tau2, tolerance = 1e-6)
})

test_that("two-treatment networks reduce to pairwise meta-analysis", {
  d <- rbind(data.frame(s = bcg$study, t = "Vaccine", e = bcg$tb_vac, n = bcg$n_vac), data.frame(s = bcg$study, t = "Control", e = bcg$tb_ctl, n = bcg$n_ctl))
  f <- nma(nma_data(d, s, t, "OR", event = e, n = n, reference = "Control")); g <- ma(es_calc(bcg, "OR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl), ci = "z"); expect_equal(f$random$TE[2, 1], g$random$est, tolerance = 1e-6); expect_equal(f$tau2, g$tau2, tolerance = 1e-6)
  h <- nma(nma_data(d, s, t, "OR", event = e, n = n, reference = "Control"), ci = "HK"); expect_s3_class(h, "om_nma"); expect_s3_class(plot_forest(h), "ggplot")
})

test_that("disconnected networks are reported", {
  d <- data.frame(s = c(1, 1, 2, 2), t = c("A", "B", "C", "D"), e = 5:8, n = 50); nd <- nma_data(d, s, t, "OR", event = e, n = n); expect_error(nma(nd), "disconnected"); expect_match(paste(nd$notes, collapse = " "), "disconnected")
})

test_that("component model reproduces the additive decomposition of Q", {
  skip_if_not_installed("netmeta"); skip_if_not_installed("meta"); skip_on_cran()
  nd <- nma_data(depression, study, treatment, "OR", event = responders, n = n, reference = "UC", better = "higher"); x <- nma_components(nd, "Placebo", method = "DL")
  g <- netmeta::netcomb(netmeta::netmeta(meta::pairwise(treat = treatment, event = responders, n = n, studlab = study, data = depression, sm = "OR"), method.tau = "DL"), inactive = "Placebo"); expect_equal(x$Q, g$Q.additive, tolerance = 1e-6); expect_equal(unname(x$additivity["p"]), g$pval.Q.diff, tolerance = 1e-6)
})

test_that("bivariate diagnostic model agrees with mada reference values", {
  x <- ma_dta(dvt, tp, fp, fn, tn, study)   # mada 0.5.11: 0.7466, 0.0502, AUC 0.8719
  expect_equal(unname(x$sens[1]), 0.74664, tolerance = 1e-4); expect_equal(unname(1 - x$spec[1]), 0.05022, tolerance = 1e-3); expect_equal(x$auc, 0.87187, tolerance = 1e-4)
})

test_that("node-splitting does not depend on the reference treatment", {
  key <- function(x) { x <- as.data.frame(x); f <- x$treat1 > x$treat2; g <- ifelse(f, -1, 1); d <- data.frame(k = ifelse(f, paste(x$treat2, x$treat1), paste(x$treat1, x$treat2)), dir = g * x$direct, ind = g * x$indirect, p = x$p); d[order(d$k), ] }
  R <- lapply(c("No contact", "Individual counselling", "Self-help"), function(r) key(node_split(nma(sm(reference = r)))))
  for (i in 2:3) { expect_equal(R[[1]]$k, R[[i]]$k); expect_equal(R[[1]]$dir, R[[i]]$dir, tolerance = 1e-5); expect_equal(R[[1]]$ind, R[[i]]$ind, tolerance = 1e-5); expect_equal(R[[1]]$p, R[[i]]$p, tolerance = 1e-5) }
})

test_that("without multi-arm studies node-splitting equals back-calculation from the network estimate", {
  nd <- sm(); two <- names(nd$studies)[vapply(nd$studies, function(s) length(s$trts) == 2, TRUE)]; f <- nma(omnimeta:::.keep_studies(nd, two), "FE"); x <- as.data.frame(node_split(f, model = "common")); d <- omnimeta:::.direct(f$nd)
  for (i in seq_len(nrow(x))) { j <- which(d$treat1 == x$treat1[i] & d$treat2 == x$treat2[i]); vn <- f$common$se[x$treat1[i], x$treat2[i]]^2; vd <- d$se[j]^2; vi <- 1 / (1 / vn - 1 / vd); expect_equal(x$direct[i], d$te[j], tolerance = 1e-6); expect_equal(x$indirect[i], vi * (x$network[i] / vn - d$te[j] / vd), tolerance = 1e-6) }
})
