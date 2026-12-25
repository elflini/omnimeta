## ----setup, include = FALSE------------------------------------------------------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", dpi = 110, fig.align = "center", out.width = "100%")
library(omnimeta)
options(width = 125)
show_plot <- function(p) { f <- tempfile(fileext = ".png"); save_plot(p, f, dpi = 110); knitr::include_graphics(f) }


## body { max-width: 980px; }
## pre, pre code { white-space: pre-wrap; }
## h1 { margin-top: 1.8em; }

## --------------------------------------------------------------------------------------------------------------------------
es <- es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
head(es[, c(".study", ".yi", ".sei")], 3)


## --------------------------------------------------------------------------------------------------------------------------
d <- data.frame(id = c("A", "B", "C"), hr = c(0.80, 0.70, NA), lo = c(0.60, NA, NA), hi = c(1.07, NA, NA),
                p = c(NA, 0.03, NA), oe = c(NA, NA, -8.2), v = c(NA, NA, 30))
es_calc(d, "HR", study = id, est = hr, lower = lo, upper = hi, pval = p, oe = oe, v = v)


## --------------------------------------------------------------------------------------------------------------------------
fit <- ma(es, labels = c("BCG", "No vaccine"))
fit


## ----echo = FALSE----------------------------------------------------------------------------------------------------------
show_plot(plot_forest(fit, sort = "effect"))


## --------------------------------------------------------------------------------------------------------------------------
tab_subgroup(ma(es, subgroup = "allocation"))
reg <- ma(es, mods = ~ latitude)
tab_metareg(reg)


## ----echo = FALSE----------------------------------------------------------------------------------------------------------
show_plot(plot_bubble(reg, "latitude"))


## --------------------------------------------------------------------------------------------------------------------------
bias_tests(fit)
tab_bias_adjusted(fit)


## --------------------------------------------------------------------------------------------------------------------------
bay <- ma_bayes(es, prior_tau = tau_prior("halfnormal", 0.5), likelihood = "normal")
bay
prior_sensitivity(bay)


## --------------------------------------------------------------------------------------------------------------------------
nd <- nma_data(smoking, study, treatment, "OR", event = quit, n = n,
               reference = "No contact", better = "higher")
tab_network(nd)


## ----echo = FALSE, out.width = "75%"---------------------------------------------------------------------------------------
show_plot(plot_network(nd))


## --------------------------------------------------------------------------------------------------------------------------
net <- nma(nd)
bnt <- nma_bayes(nd, n_iter = 1500, n_warmup = 700)
tab_league(net, bnt)
tab_ranks(bnt)


## ----echo = FALSE----------------------------------------------------------------------------------------------------------
show_plot(plot_forest(net))


## --------------------------------------------------------------------------------------------------------------------------
tab_inconsistency(net)
tab_node_split(node_split(net))


## ----echo = FALSE----------------------------------------------------------------------------------------------------------
show_plot(plot_contributions(contributions(net)))


## --------------------------------------------------------------------------------------------------------------------------
hd <- nma_data_contrast(hr_network, study, treat1, treat2, "HR", est = hr, lower = lower, upper = upper,
                        reference = "Chemo")
tab_reference(nma_bayes(hd))


## ----eval = FALSE----------------------------------------------------------------------------------------------------------
# om_report(net, "report.html", rob = NULL)          # 모든 표·그림을 담은 HTML 한 파일
# save_tables(all_tables(net), "tables.docx")        # .xlsx .html .md .tex .csv도 가능
# save_plot(plot_forest(net), "forest.pdf")          # 내용에 맞는 크기로 저장
# all_plots(net, folder = "figures", device = "tiff")
# cat(jags_code(nd)$code)                            # 부록용 JAGS 코드

