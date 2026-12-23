bin <- function(m) es_calc(bcg, m, study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)

test_that("effect sizes agree with metafor", {
  skip_if_not_installed("metafor")
  for (m in c("OR", "RR", "RD", "PETO")) {
    a <- bin(m); b <- metafor::escalc(m, ai = tb_vac, n1i = n_vac, ci = tb_ctl, n2i = n_ctl, data = bcg)
    expect_equal(a$.yi, as.numeric(b$yi)); expect_equal(a$.sei^2, as.numeric(b$vi))
  }
  a <- es_calc(stroke_los, "SMD", study = study, m1 = m1, sd1 = sd1, n1 = n1, m2 = m2, sd2 = sd2, n2 = n2)
  b <- metafor::escalc("SMD", m1i = m1, sd1i = sd1, n1i = n1, m2i = m2, sd2i = sd2, n2i = n2, data = stroke_los)
  expect_equal(a$.yi, as.numeric(b$yi)); expect_equal(a$.sei^2, as.numeric(b$vi))
})

test_that("random-effects models agree with metafor for every tau2 estimator", {
  skip_if_not_installed("metafor")
  e <- bin("OR")
  for (m in c("REML", "DL", "ML", "PM", "EB", "SJ", "HE", "HS")) {
    a <- ma(e, m); b <- metafor::rma(e$.yi, e$.sei^2, method = m, test = "knha", control = list(threshold = 1e-10, maxiter = 1000))
    expect_equal(a$tau2, b$tau2, tolerance = 1e-3); expect_equal(a$random$est, as.numeric(b$beta), tolerance = 1e-3); expect_equal(a$random$p, b$pval, tolerance = 1e-2)
  }
})

test_that("GLMM recovers the between-study variance (UM.FS model)", {
  skip_if_not_installed("metafor"); skip_if_not_installed("lme4"); skip_on_cran()
  a <- ma(bin("OR"), pooling = "GLMM")
  b <- suppressWarnings(metafor::rma.glmm(measure = "OR", ai = tb_vac, n1i = n_vac, ci = tb_ctl, n2i = n_ctl, data = bcg, model = "UM.FS", nAGQ = 1))
  expect_equal(a$tau2, b$tau2, tolerance = 5e-3); expect_equal(a$random$est, as.numeric(b$beta), tolerance = 5e-3)
})

test_that("reference values are reproduced without other packages", {
  f <- ma(bin("RR"), "DL", ci = "z")   # published DerSimonian-Laird result: RR 0.49 (0.34 to 0.70)
  expect_equal(round(exp(c(f$random$est, f$random$lower, f$random$upper)), 2), c(0.49, 0.34, 0.70))
  expect_equal(ma(bin("OR"), pooling = "MH")$common$est, -0.4734, tolerance = 1e-3)
})

test_that("hazard ratio routes are equivalent", {
  d <- data.frame(id = c("a", "b", "c", "d"), te = c(log(.8), NA, NA, NA), se = c(.1, NA, NA, NA), hr = c(NA, .8, NA, .8),
                  lo = c(NA, .8 * exp(-1.959964 * .1), NA, NA), hi = c(NA, .8 * exp(1.959964 * .1), NA, NA), oe = c(NA, NA, log(.8) * 100, NA), v = c(NA, NA, 100, NA),
                  p = c(NA, NA, NA, 2 * pnorm(-abs(log(.8) / .1))))
  e <- es_calc(d, "HR", study = id, te = te, se = se, est = hr, lower = lo, upper = hi, oe = oe, v = v, pval = p)
  expect_equal(e$.yi, rep(log(.8), 4), tolerance = 1e-6); expect_equal(e$.sei, rep(.1, 4), tolerance = 1e-6)
})

test_that("zero-event studies are handled as documented", {
  d <- data.frame(s = 1:3, a = c(0, 0, 5), b = c(0, 4, 6))
  e <- es_calc(d, "OR", study = s, e1 = a, n1 = 50, e2 = b, n2 = 50)
  expect_equal(nrow(e), 2); expect_match(attr(e, "notes")[1], "excluded"); expect_equal(nrow(es_calc(d, "RD", study = s, e1 = a, n1 = 50, e2 = b, n2 = 50)), 3)
})

test_that("small-study methods agree with metafor", {
  skip_if_not_installed("metafor"); e <- bin("OR"); f <- ma(e, "DL", ci = "z"); r <- metafor::rma(e$.yi, e$.sei^2, method = "DL")
  t1 <- trim_fill(f); t2 <- metafor::trimfill(r); expect_equal(t1$k0, t2$k0); expect_equal(t1$adjusted$random$est, as.numeric(t2$beta), tolerance = 1e-5)
  s1 <- selection_model(f, direction = "less"); s2 <- suppressWarnings(metafor::selmodel(metafor::rma(e$.yi, e$.sei^2, method = "ML"), type = "stepfun", steps = .025, alternative = "less"))
  expect_equal(s1$est, as.numeric(s2$beta), tolerance = 1e-2); expect_equal(influence_ma(f)$cook, unname(influence(metafor::rma(e$.yi, e$.sei^2, method = "DL"))$inf$cook.d), tolerance = 1e-3)
})

test_that("invalid input gives clear errors", {
  expect_error(es_calc(bcg, "OR", study = study, e1 = tb_vac, n1 = n_vac), "e2"); expect_error(es_calc(bcg, "XX"), "Unknown measure"); expect_error(ma(data.frame()), "es_calc")
  expect_error(es_calc(data.frame(h = -1, l = .1, u = 2), "HR", est = h, lower = l, upper = u), "positive"); expect_error(ma(bin("OR"), mods = ~latitude, subgroup = "allocation"), "either")
})

test_that("a Hartung-Knapp interval narrower than the classical one is reported", {
  d <- data.frame(s = 1:5, y = c(-.40, -.41, -.39, -.40, -.42), se = c(.3, .4, .35, .5, .45)); e <- es_calc(d, "GEN", study = s, te = y, se = se)
  f <- ma(e); expect_match(paste(f$notes, collapse = " "), "narrower"); g <- ma(e, hk_adhoc = TRUE); expect_no_match(paste(g$notes, collapse = " "), "narrower"); expect_gt(g$random$se, f$random$se)
  expect_no_match(paste(ma(bin("RR"))$notes, collapse = " "), "narrower")
})
