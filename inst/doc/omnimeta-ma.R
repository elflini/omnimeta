## ----setup, include = FALSE------------------------------------------------------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", fig.align = "center", out.width = "100%")
options(width = 125)
registerS3method("knit_print", "ggplot", function(x, ...) {
  f <- tempfile(fileext = ".png"); omnimeta::save_plot(x, f, dpi = 110); knitr::include_graphics(f)
}, envir = asNamespace("knitr"))


## body { max-width: 980px; }
## pre, pre code { white-space: pre-wrap; }
## h1 { margin-top: 1.8em; }

## ----eval = FALSE----------------------------------------------------------------------------------------------------------
# library(omnimeta)
# es  <- es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)  # 효과크기
# fit <- ma(es)                                                                               # 통합
# om_report(fit, "report.html")                                                               # 모든 표와 그림


## ----include = FALSE-------------------------------------------------------------------------------------------------------
library(omnimeta)


## --------------------------------------------------------------------------------------------------------------------------
list.files(system.file("extdata", package = "omnimeta"))
d <- read.csv(system.file("extdata", "ma_binary.csv", package = "omnimeta"), fileEncoding = "UTF-8")
head(d, 3)


## --------------------------------------------------------------------------------------------------------------------------
es <- es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
es


## --------------------------------------------------------------------------------------------------------------------------
fit <- ma(es, labels = c("BCG", "No vaccine"), better = "lower")
fit


## --------------------------------------------------------------------------------------------------------------------------
plot_forest(fit, sort = "effect")


## --------------------------------------------------------------------------------------------------------------------------
sub <- ma(es, subgroup = "allocation")
tab_subgroup(sub)


## --------------------------------------------------------------------------------------------------------------------------
reg <- ma(es, mods = ~ latitude)
tab_metareg(reg)
predict(reg, data.frame(latitude = c(13, 33, 55)))


## --------------------------------------------------------------------------------------------------------------------------
plot_bubble(reg, "latitude", labels = TRUE)


## --------------------------------------------------------------------------------------------------------------------------
tab_refits(leave_one_out(fit))
plot_forest(cumulative(fit, order = "year"))


## --------------------------------------------------------------------------------------------------------------------------
plot_funnel(fit)
bias_tests(fit)
tab_bias_adjusted(fit)


## --------------------------------------------------------------------------------------------------------------------------
tab_absolute(fit, baseline = c(0.005, 0.02, 0.10))


## --------------------------------------------------------------------------------------------------------------------------
md <- es_calc(stroke_los, "MD", study = study, m1 = m1, sd1 = sd1, n1 = n1, m2 = m2, sd2 = sd2, n2 = n2)
fit_md <- ma(md, labels = c("Specialist", "Routine"))
fit_md
plot_forest(fit_md)


## --------------------------------------------------------------------------------------------------------------------------
mean_sd_from_quantiles(median = 12, q1 = 8, q3 = 18, n = 60)     # 중앙값과 사분위수
sd_from_se(0.9, n = 60)                                          # 표준오차
sd_from_ci(10.2, 13.8, n = 60)                                   # 평균의 신뢰구간
sd_change(sd_base = 7, sd_final = 8, r = 0.5)                    # 변화량의 SD (상관 가정)
combine_groups(n = c(30, 28), mean = c(11, 13), sd = c(6, 7))    # 두 군을 하나로


## --------------------------------------------------------------------------------------------------------------------------
h <- read.csv(system.file("extdata", "ma_hazard_ratio_simulated.csv", package = "omnimeta"))
hr <- es_calc(h, "HR", study = study, est = hr, lower = lower, upper = upper)
fit_hr <- ma(hr, labels = c("Drug A", "Chemo"))
fit_hr


## --------------------------------------------------------------------------------------------------------------------------
if (requireNamespace("survival", quietly = TRUE)) {
  lung <- transform(survival::lung, event = status - 1, group = ifelse(sex == 1, "Male", "Female"))
  hr_from_ipd(lung, time = time, status = event, group = group, reference = "Female")
}


## --------------------------------------------------------------------------------------------------------------------------
tab_absolute(fit_hr, baseline = 0.40)


## --------------------------------------------------------------------------------------------------------------------------
irr <- es_calc(warfarin, "IRR", study = study, e1 = e1, t1 = t1, e2 = e2, t2 = t2)
ma(irr, labels = c("Warfarin", "Control"))


## --------------------------------------------------------------------------------------------------------------------------
p <- es_calc(vasospasm, "PLO", study = study, e1 = events, n1 = n)
fit_p <- ma(p)
fit_p
plot_forest(fit_p)


## --------------------------------------------------------------------------------------------------------------------------
ft <- ma(es_calc(vasospasm, "PFT", study = study, e1 = events, n1 = n))
ex <- ma_bayes(p)                               # 이항분포를 그대로 쓰는 정확우도
tab_summary(ft)
tab_summary(ex)


## --------------------------------------------------------------------------------------------------------------------------
r <- es_calc(adherence, "ZCOR", study = study, r = r, n1 = n)
ma(r)


## --------------------------------------------------------------------------------------------------------------------------
rare <- data.frame(id = paste("Trial", 1:6), e1 = c(0, 1, 0, 2, 0, 3), n1 = c(120, 200, 90, 310, 75, 420),
                   e2 = c(2, 3, 0, 5, 1, 6), n2 = c(118, 205, 92, 305, 80, 415))
o <- es_calc(rare, "OR", study = id, e1 = e1, n1 = n1, e2 = e2, n2 = n2)
fit_o <- ma(o)
fit_o


## --------------------------------------------------------------------------------------------------------------------------
ma(o, hk_adhoc = TRUE)


## ----eval = requireNamespace("lme4", quietly = TRUE)-----------------------------------------------------------------------
ma(o, pooling = "Peto")$common[, c("est", "lower", "upper")] |> exp()     # Peto
ma(o, pooling = "MH")$common[, c("est", "lower", "upper")] |> exp()       # Mantel-Haenszel
ma(o, pooling = "GLMM")$random[, c("est", "lower", "upper")] |> exp()     # 이항 GLMM


## --------------------------------------------------------------------------------------------------------------------------
dta <- ma_dta(dvt, tp = tp, fp = fp, fn = fn, tn = tn, study = study)
tab_dta(dta, prevalence = c(0.1, 0.3))
plot_sroc(dta)


## --------------------------------------------------------------------------------------------------------------------------
sapply(split(dvt, dvt$patients), function(x) {
  f <- ma_dta(x, tp, fp, fn, tn, study)
  c(sensitivity = f$sens[["est"]], specificity = f$spec[["est"]])
}) |> round(2)


## --------------------------------------------------------------------------------------------------------------------------
bay <- ma_bayes(irr, labels = c("Warfarin", "Control"))
bay
plot_posterior(bay)


## --------------------------------------------------------------------------------------------------------------------------
prior_sensitivity(bay)
tab_diagnostics(bay)


## --------------------------------------------------------------------------------------------------------------------------
turner_prior("mortality", "pharma-control")


## ----eval = FALSE----------------------------------------------------------------------------------------------------------
# om_report(fit, "report.html")                       # 모든 표와 그림을 한 파일로
# save_tables(all_tables(fit), "tables.docx")         # Word 표 (.xlsx .html .csv도 가능)
# save_plot(plot_forest(fit), "forest.pdf")           # 투고용 벡터 그림
# save_plot(plot_forest(fit), "forest.tiff", dpi = 600)
# all_plots(fit, folder = "figures", device = "png")  # 그림을 폴더에 한꺼번에

