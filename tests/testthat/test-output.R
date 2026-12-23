test_that("every table and figure can be produced and written", {
  skip_on_cran(); e <- es_calc(bcg, "OR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl); nd <- nma_data_contrast(hr_network, study, treat1, treat2, "HR", est = hr, lower = lower, upper = upper, reference = "Chemo"); d <- tempfile(); dir.create(d)
  L <- list(ma(e), ma(e, mods = ~latitude), ma(e, subgroup = "allocation"), ma_bayes(e, likelihood = "normal"), nma(nd), nma(nd, covariate = "median_age"), nma_bayes(nd), ma_dta(dvt, tp, fp, fn, tn, study))
  for (f in L) { tb <- all_tables(f, node_split = FALSE); expect_gt(length(tb), 0); for (t in tb) expect_s3_class(t, "om_table"); pl <- all_plots(f, node_split = FALSE); expect_gt(length(pl), 1); for (p in pl) expect_no_error(ggplot2::ggplotGrob(p)) }
  expect_equal(names(attr(all_tables(L[[5]]), "skipped")), "absolute")   # no comparator risk in contrast data; f <- file.path(d, "r.html"); om_report(L[[5]], f, dpi = 40); expect_gt(file.size(f), 1e5)
  for (x in c("html", "csv", "md", "tex")) expect_true(file.exists(save_tables(tab_league(L[[5]]), file.path(d, paste0("t.", x)))))
})
test_that("base64 encoder is correct", { f <- tempfile(); for (s in c("M", "Ma", "Man", "Many")) { writeBin(charToRaw(s), f); expect_equal(omnimeta:::.b64(f), c(M = "TQ==", Ma = "TWE=", Man = "TWFu", Many = "TWFueQ==")[[s]]) } })
