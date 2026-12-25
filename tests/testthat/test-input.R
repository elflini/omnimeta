nd <- nma_data(omnimeta::smoking, study, treatment, "OR", event = quit, n = n, better = "higher"); net <- nma(nd)
es <- es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl); fit <- ma(es); bay <- ma_bayes(es)
bnt <- suppressWarnings(nma_bayes(nd, n_iter = 200, n_warmup = 200)); dta <- ma_dta(dvt, tp, fp, fn, tn, study)
cnm <- nma_components(nma_data(depression, study, treatment, "OR", event = responders, n = n, reference = "UC", better = "higher"), inactive = "Placebo")

test_that("functions for nma() fits reject every other object", {
  for (f in list(nma_inconsistency, loop_inconsistency, direct_evidence, contributions, nma_leave_one_out, p_scores, tab_inconsistency, plot_netheat))
    for (x in list(fit, bay, bnt, dta, cnm, es, nd, bcg)) expect_error(f(x), "must come from nma\\(\\)")
  expect_error(direct_evidence(fit), "not from ma\\(\\)"); expect_error(contributions(bnt), "not from nma_bayes\\(\\)")
  for (x in list(fit, bay, dta, cnm, es, nd)) { expect_error(node_split(x), "must come from nma\\(\\) or nma_bayes\\(\\)"); expect_error(tab_ranks(x), "must come from nma\\(\\) or nma_bayes\\(\\)") }
})

test_that("functions for intermediate results say which function to call first", {
  p <- list(tab_node_split = "node_split", tab_loops = "loop_inconsistency", tab_contributions = "contributions", tab_refits = "leave_one_out", tab_nma_loo = "nma_leave_one_out", tab_components = "nma_components", tab_dta = "ma_dta", plot_sroc = "ma_dta", plot_fagan = "ma_dta")
  for (n in names(p)) for (x in list(fit, net, es, bcg)) expect_error(get(n)(x), paste0("must come from ", p[[n]], "\\(\\)"))
  expect_error(plot_forest(nd), "nma\\(\\) first"); expect_error(plot_forest(es), "ma\\(\\) first"); expect_error(plot_gosh(net), "gosh_ma"); expect_error(plot_devdev(bnt), "'ume' must come from"); expect_error(plot_devdev(net, net), "compare_models")
  expect_error(plot_rank_heat(net), "named list of fits"); expect_error(plot_rank_heat(list(a = fit, b = net)), "must come from nma"); expect_error(tab_league(net, fit), "'fit2'"); expect_error(tab_absolute(cnm, 0.3), "must come from"); expect_error(tab_absolute(es), "must come from")
  expect_error(jags_code(net), "nma_data"); expect_error(nma_components(net), "nma_data"); expect_error(nma_subset(net), "nma_data"); expect_error(compare_models(net), "nma_data"); expect_error(bayes_factors(fit), "es_calc"); expect_error(ma(bcg), "not a plain data frame")
  expect_error(save_tables(net, tempfile(fileext = ".html")), "all_tables"); expect_error(save_plot(net, tempfile(fileext = ".png")), "must be a plot")
})

test_that("a misspelled model is an error, not a common-effect result", {
  for (m in c("Random", "fixed")) for (f in list(direct_evidence, contributions, loop_inconsistency, p_scores, plot_netheat, tab_ranks, tab_league, node_split)) expect_error(f(net, model = m), "must be \"random\" or \"common\"")
  expect_error(tab_components(cnm, model = "fixed"), "must be"); expect_error(tab_absolute(fit, 0.1, model = "fixed"), "must be")
})

test_that("levels, risks and priors are checked", {
  expect_error(ma(es, level = 95), "between 0 and 1"); expect_error(ma_bayes(es, level = 95), "between 0 and 1"); expect_error(nma(nd, level = 95), "between 0 and 1"); expect_error(nma_bayes(nd, level = 95), "between 0 and 1"); expect_error(sd_from_ci(1, 2, 10, 95), "between 0 and 1"); expect_error(ma_dta(dvt, tp, fp, fn, tn, level = 95), "between 0 and 1")
  expect_error(es_calc(data.frame(a = .8, b = .6, c = 1), "HR", est = a, lower = b, upper = c, ci_level = 95), "'ci_level'")
  expect_error(or_to_rr(0.5, 30), "risk between 0 and 1"); expect_error(hr_to_rr(0.5, 30), "risk"); expect_error(rr_to_or(0.5, -1), "risk"); expect_warning(r <- rr_to_or(c(0.5, 3), 0.5), "NaN"); expect_equal(r, c(1 / 3, NaN))
  expect_error(ma_bayes(es, prior_tau = "halfnormal"), "tau_prior"); expect_error(ma_bayes(es, prior_tau = 0.5), "tau_prior"); expect_error(nma_bayes(nd, prior_tau = 0.5), "tau_prior"); expect_error(bayes_factors(es, prior_tau = 1), "tau_prior")
  expect_equal(nrow(prior_sensitivity(bay, tau_prior("halfnormal", 0.5))), 1)
})
