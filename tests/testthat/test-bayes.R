or <- function() es_calc(bcg, "OR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)

test_that("grid posterior matches brute-force numerical integration", {
  e <- or(); y <- e$.yi; v <- e$.sei^2; f <- ma_bayes(e, likelihood = "normal", prior_mu = c(0, 2), prior_tau = tau_prior("halfnormal", 0.5), n_iter = 10000)
  g <- expand.grid(mu = seq(-2.5, 1, length.out = 301), tau = seq(1e-3, 3, length.out = 301)); l <- vapply(seq_len(nrow(g)), function(i) sum(dnorm(y, g$mu[i], sqrt(v + g$tau[i]^2), log = TRUE)), 1) + dnorm(g$mu, 0, 2, log = TRUE) + dnorm(g$tau, 0, .5, log = TRUE)
  w <- exp(l - max(l)); w <- w / sum(w); expect_equal(f$summary$mean, sum(w * g$mu), tolerance = 0.01); expect_equal(f$tau$mean, sum(w * g$tau), tolerance = 0.01); expect_equal(f$summary$sd, sqrt(sum(w * g$mu^2) - sum(w * g$mu)^2), tolerance = 0.02)
  expect_equal(f$lml, log(sum(exp(l - max(l)))) + max(l) + log(2) + log(diff(sort(unique(g$mu)))[1] * diff(sort(unique(g$tau)))[1]), tolerance = 0.01)
})

test_that("exact likelihood sampler converges and is close to JAGS", {
  skip_on_cran(); nd <- nma_data(smoking, study, treatment, "OR", event = quit, n = n, better = "higher"); f <- nma_bayes(nd, n_iter = 1500, n_warmup = 700)
  expect_true(all(omnimeta:::.diag_table(f)$Rhat < 1.02)); expect_equal(f$divergent, 0)
  # JAGS 4.3.2, 40000 draws, tau ~ half-normal(1): d = 0.25, -0.83, -0.35; tau = 0.79; Dbar = 54.3
  expect_equal(unname(f$est$TE[-1, 1]), c(0.250, -0.832, -0.353), tolerance = 0.06); expect_equal(f$tau$est, 0.792, tolerance = 0.04); expect_equal(f$dic$Dbar, 54.33, tolerance = 0.02)
})

test_that("log and complementary log-log links match JAGS reference values", {
  skip_on_cran(); f <- ma_bayes(es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl), likelihood = "exact"); expect_equal(f$summary$est, -0.727, tolerance = 0.03); expect_equal(f$tau$est, 0.606, tolerance = 0.03)
  h <- nma_bayes(nma_data(smoking, study, treatment, "HR", event = quit, n = n, better = "higher")); expect_equal(unname(h$est$TE["No contact", 1]), -0.755, tolerance = 0.03); expect_equal(h$tau$est, 0.703, tolerance = 0.04)
})

test_that("contrast-level Bayesian network agrees with the frequentist one under vague priors", {
  nd <- nma_data_contrast(hr_network, study, treat1, treat2, "HR", est = hr, lower = lower, upper = upper, reference = "Chemo"); a <- nma_bayes(nd, "common"); b <- nma(nd)$common; expect_equal(a$est$TE[-1, 1], b$TE[-1, 1], tolerance = 0.01); expect_equal(a$est$se[-1, 1], b$se[-1, 1], tolerance = 0.03)
})

test_that("priors integrate to one", {
  p <- list(tau_prior("halfnormal", .7), tau_prior("halfcauchy", .5), tau_prior("halft", .5, df = 3), tau_prior("uniform", 2), tau_prior("exponential", .4), turner_prior("any"), tau_prior("invgamma", shape = 2, rate = 1))
  for (q in p) expect_equal(integrate(function(t) exp(q$logd(t)), 0, if (q$dist == "uniform") 2 else Inf, subdivisions = 2000)$value, 1, tolerance = 1e-3)
})

test_that("ranks are coherent", { nd <- nma_data_contrast(hr_network, study, treat1, treat2, "HR", est = hr, lower = lower, upper = upper); f <- nma_bayes(nd); expect_equal(unname(rowSums(f$ranks$prob)), rep(1, 5)); expect_equal(mean(f$ranks$sucra), .5); expect_equal(unname(1 - (f$ranks$mean - 1) / 4), unname(f$ranks$sucra)) })
