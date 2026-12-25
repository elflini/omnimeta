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
# nd  <- nma_data(smoking, study, treatment, "OR", event = quit, n = n,
#                 reference = "No contact", better = "higher")   # 자료
# fit <- nma(nd)                                                 # 빈도주의
# bay <- nma_bayes(nd)                                           # 베이지안
# om_report(fit, "report.html")                                  # 모든 표와 그림


## ----include = FALSE-------------------------------------------------------------------------------------------------------
library(omnimeta)


## --------------------------------------------------------------------------------------------------------------------------
d <- read.csv(system.file("extdata", "nma_arm_binary.csv", package = "omnimeta"), fileEncoding = "UTF-8")
d[3:7, ]


## --------------------------------------------------------------------------------------------------------------------------
w <- data.frame(id = 1:2, t1 = c("A", "A"), t2 = c("B", "C"), t3 = c(NA, "D"),
                r1 = c(3, 5), r2 = c(6, 4), r3 = c(NA, 7), n1 = c(50, 60), n2 = c(52, 61), n3 = c(NA, 59))
arms_from_wide(w, "id", c("t1", "t2", "t3"), event = c("r1", "r2", "r3"), n = c("n1", "n2", "n3"))


## --------------------------------------------------------------------------------------------------------------------------
nd <- nma_data(smoking, study, treatment, "OR", event = quit, n = n,
               reference = "No contact", better = "higher")
tab_network(nd)
tab_treatments(nd)


## --------------------------------------------------------------------------------------------------------------------------
plot_network(nd)


## --------------------------------------------------------------------------------------------------------------------------
plot_transitivity(nd, "year")


## --------------------------------------------------------------------------------------------------------------------------
fit <- nma(nd)
fit


## --------------------------------------------------------------------------------------------------------------------------
plot_forest(fit)


## --------------------------------------------------------------------------------------------------------------------------
tab_league(fit)


## --------------------------------------------------------------------------------------------------------------------------
tab_ranks(fit)


## --------------------------------------------------------------------------------------------------------------------------
tab_inconsistency(fit)


## --------------------------------------------------------------------------------------------------------------------------
split <- node_split(fit)
plot_forest(split)


## --------------------------------------------------------------------------------------------------------------------------
cb <- contributions(fit)
plot_contributions(cb)


## --------------------------------------------------------------------------------------------------------------------------
loo <- tab_nma_loo(nma_leave_one_out(fit))
loo[c(1, 2, 7), ]


## --------------------------------------------------------------------------------------------------------------------------
plot_funnel(fit, order = c("Group counselling", "Individual counselling", "Self-help", "No contact"))


## --------------------------------------------------------------------------------------------------------------------------
tab_sof(fit, baseline = 0.10,
        certainty = c("Group counselling" = "Low", "Individual counselling" = "Moderate", "Self-help" = "Very low"))


## --------------------------------------------------------------------------------------------------------------------------
dm <- nma_data(diabetes, study, treatment, "MD", mean = mean, sd = sd, n = n,
               reference = "Placebo", better = "lower")
fit_dm <- nma(dm)
plot_network(dm)
plot_forest(fit_dm)


## --------------------------------------------------------------------------------------------------------------------------
tab_inconsistency(fit_dm)
plot_netheat(fit_dm)


## --------------------------------------------------------------------------------------------------------------------------
subset(nma_inconsistency(fit_dm)$detach, Q < 10)


## --------------------------------------------------------------------------------------------------------------------------
h <- read.csv(system.file("extdata", "nma_contrast_hr_simulated.csv", package = "omnimeta"))
tail(h, 4)


## --------------------------------------------------------------------------------------------------------------------------
hd <- nma_data_contrast(h, study, treat1, treat2, "HR", est = hr, lower = lower, upper = upper,
                        n1 = n1, n2 = n2, reference = "Chemo", better = "lower")
fit_hr <- nma(hd)
tab_league(fit_hr)


## --------------------------------------------------------------------------------------------------------------------------
s <- node_split(fit_hr)
tab_node_split(s)[, c("Comparison", "Direct", "Indirect", "p")]


## --------------------------------------------------------------------------------------------------------------------------
cm <- compare_models(nd)
cm


## --------------------------------------------------------------------------------------------------------------------------
plot_devdev(cm)


## --------------------------------------------------------------------------------------------------------------------------
bay <- nma_bayes(nd)
bay
tab_ranks(bay)
plot_ranks(bay, "rankogram")


## --------------------------------------------------------------------------------------------------------------------------
d <- bay$draws$d                                                        # 무처치 대비 log OR
mean(d[, "Group counselling"] > d[, "Individual counselling"])          # 집단이 개별보다 나을 확률
mean(exp(d[, "Group counselling"]) > 1.25)                              # OR이 1.25보다 클 확률


## --------------------------------------------------------------------------------------------------------------------------
tab_league(fit, bay)


## --------------------------------------------------------------------------------------------------------------------------
tab_diagnostics(bay)
plot_trace(bay)


## --------------------------------------------------------------------------------------------------------------------------
prior_sensitivity(bay)


## ----eval = FALSE----------------------------------------------------------------------------------------------------------
# node_split(bay)          # 비교마다 모형을 다시 적합하므로 시간이 걸립니다
# jags_code(nd)$code       # 부록에 넣을 JAGS 코드


## --------------------------------------------------------------------------------------------------------------------------
reg <- nma(hd, covariate = "median_age")
tab_metareg(reg)


## --------------------------------------------------------------------------------------------------------------------------
recent <- nma(nma_subset(nd, studies = year >= 1985))
tab_reference(recent)


## --------------------------------------------------------------------------------------------------------------------------
dp <- nma_data(depression, study, treatment, "OR", event = responders, n = n,
               reference = "UC", better = "higher")
cn <- nma_components(dp, inactive = "Placebo")
plot_forest(cn)
tab_components(cn)


## --------------------------------------------------------------------------------------------------------------------------
combo <- "Face-to-face CBT + SSRI"
std <- nma(dp)$random
round(exp(c(standard = std$TE[combo, "UC"], lower = std$lower[combo, "UC"], upper = std$upper[combo, "UC"])), 1)
add <- subset(cn$random$trt, treatment == combo)
round(exp(c(additive = add$est, lower = add$lower, upper = add$upper)), 1)
subset(depression, study %in% study[treatment == combo])


## ----eval = requireNamespace("lme4", quietly = TRUE)-----------------------------------------------------------------------
nma(nd, pooling = "GLMM")


## ----error = TRUE----------------------------------------------------------------------------------------------------------
try({
x <- data.frame(s = c(1, 1, 2, 2, 3, 3), t = c("A", "B", "B", "A", "C", "D"), e = c(5, 9, 7, 4, 6, 8), n = 50)
bad <- nma_data(x, s, t, "OR", event = e, n = n)
nma(bad)
})


## --------------------------------------------------------------------------------------------------------------------------
set.seed(11)
arms <- unique(rbind(data.frame(study = h$study, treat = h$treat1, n = h$n1),
                     data.frame(study = h$study, treat = h$treat2, n = h$n2)))
arms <- arms[order(arms$study, arms$treat), ]
risk <- c("Chemo" = 0.30, "Drug A" = 0.22, "Drug B" = 0.25, "Drug C" = 0.38, "Drug A + B" = 0.45)
arms$ae <- rbinom(nrow(arms), arms$n, risk[arms$treat])
fit_ae <- nma(nma_data(arms, study, treat, "OR", event = ae, n = n, reference = "Chemo", better = "lower"))

tab_league(fit_hr, fit_ae)
plot_rank_scatter(list(Survival = fit_hr, Safety = fit_ae))


## --------------------------------------------------------------------------------------------------------------------------
set.seed(3)
rob <- setNames(sample(c("Low", "Some concerns", "High"), 24, replace = TRUE, prob = c(.5, .3, .2)), names(nd$studies))
plot_rob_contributions(cb, rob)


## ----eval = FALSE----------------------------------------------------------------------------------------------------------
# om_report(fit, "report.html")                       # 모든 표와 그림을 한 파일로
# save_tables(tab_league(fit), "league.docx")         # Word 표 (.xlsx .html .csv도 가능)
# save_plot(plot_network(nd), "network.pdf")          # 투고용 벡터 그림
# all_plots(fit, folder = "figures", device = "png")  # 그림을 폴더에 한꺼번에

