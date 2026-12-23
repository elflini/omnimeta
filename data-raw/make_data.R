# Example data. Published data sets come from the 'metadat' package (GPL >= 2).
library(metadat)
u <- function(x) iconv(x, to = "ASCII//TRANSLIT")
d <- dat.bcg
bcg <- data.frame(study = paste(u(d$author), d$year), year = d$year, tb_vac = d$tpos, n_vac = d$tpos + d$tneg,
  tb_ctl = d$cpos, n_ctl = d$cpos + d$cneg, latitude = d$ablat, allocation = d$alloc)
d <- dat.normand1999
stroke_los <- data.frame(study = d$source, n1 = d$n1i, m1 = d$m1i, sd1 = d$sd1i, n2 = d$n2i, m2 = d$m2i, sd2 = d$sd2i)
d <- dat.hart1999
warfarin <- data.frame(study = d$study, year = d$year, e1 = d$x1i, t1 = d$t1i, e2 = d$x2i, t2 = d$t2i, prevention = d$prevtype)
d <- dat.pritz1997
vasospasm <- data.frame(study = u(d$authors), events = d$xi, n = d$ni)
d <- dat.molloy2014
adherence <- data.frame(study = paste(u(d$authors), d$year), n = d$ni, r = d$ri, design = d$design, age = d$meanage, quality = d$quality)
d <- dat.hasselblad1998
smoking <- data.frame(study = paste(u(d$authors), d$year), treatment = c(no_contact = "No contact", self_help = "Self-help",
  ind_counseling = "Individual counselling", grp_counseling = "Group counselling")[as.character(d$trt)], quit = d$xi, n = d$ni, year = d$year)
smoking$study <- make.unique(ave(smoking$study, d$study, FUN = function(z) z[1]))[match(d$study, d$study)]
smoking$study <- paste0(smoking$study)
d <- dat.senn2013
cap <- function(x) paste0(toupper(substr(x, 1, 1)), substring(x, 2))
diabetes <- data.frame(study = u(d$study), treatment = cap(as.character(d$treatment)), n = d$ni, mean = d$mi, sd = d$sdi)
d <- dat.linde2016
depression <- data.frame(study = paste0(u(d$author), " ", d$year, " (", d$id, ")"), treatment = as.character(d$int), responders = d$resp, n = d$n, year = d$year)
d <- dat.kearon1998
dvt <- na.omit(data.frame(study = u(d$study), year = d$year, patients = d$patients, tp = d$tp, fn = d$np - d$tp, fp = d$nn - d$tn, tn = d$tn))
rownames(dvt) <- NULL
# Simulated network of hazard ratios (no real trials)
set.seed(20261)
tr <- c("Chemo", "Drug A", "Drug B", "Drug C", "Drug A + B"); truth <- c(0, -.25, -.15, -.35, -.45); names(truth) <- tr
pr <- rbind(c(2,1),c(2,1),c(2,1),c(2,1),c(3,1),c(3,1),c(3,1),c(4,1),c(4,1),c(3,2),c(3,2),c(5,2),c(5,2),c(5,3),c(4,2),c(5,4))
hr_network <- do.call(rbind, lapply(seq_len(nrow(pr)), function(i) { ev <- round(runif(1, 120, 420)); se <- sqrt(4 / ev); a <- tr[pr[i, 1]]; b <- tr[pr[i, 2]]
  te <- rnorm(1, truth[a] - truth[b], sqrt(se^2 + .08^2)); n <- round(ev / .7 / 2)
  data.frame(study = sprintf("Trial %02d", i), treat1 = a, treat2 = b, hr = round(exp(te), 2), lower = round(exp(te - 1.96 * se), 2), upper = round(exp(te + 1.96 * se), 2), n1 = n, n2 = n, median_age = round(rnorm(1, 62, 4), 1), year = sample(2010:2024, 1)) }))
# one three-arm trial, all pairwise comparisons, 250 events per pair
v <- .008; th <- c(0, -.22, -.40); nm <- tr[c(1, 2, 5)]; cb <- rbind(c(2, 1), c(3, 1), c(3, 2)); s <- sqrt(2 * v)
hr_network <- rbind(hr_network, data.frame(study = "Trial 17", treat1 = nm[cb[, 1]], treat2 = nm[cb[, 2]], hr = round(exp(th[cb[, 1]] - th[cb[, 2]]), 3), lower = round(exp(th[cb[, 1]] - th[cb[, 2]] - 1.96 * s), 3),
  upper = round(exp(th[cb[, 1]] - th[cb[, 2]] + 1.96 * s), 3), n1 = 178, n2 = 178, median_age = 63.4, year = 2021))
rownames(hr_network) <- NULL
# Simulated risk-of-bias judgements for the BCG trials (illustration of the plots only)
set.seed(7); lv <- c("Low", "Some concerns", "High")
rob_example <- data.frame(study = bcg$study, D1 = sample(lv, 13, TRUE, c(.6, .3, .1)), D2 = sample(lv, 13, TRUE, c(.5, .4, .1)), D3 = sample(lv, 13, TRUE, c(.7, .2, .1)),
  D4 = sample(lv, 13, TRUE, c(.6, .2, .2)), D5 = sample(lv, 13, TRUE, c(.6, .35, .05)))
rob_example$Overall <- apply(rob_example[-1], 1, function(z) if ("High" %in% z) "High" else if ("Some concerns" %in% z) "Some concerns" else "Low")
for (n in c("bcg", "stroke_los", "warfarin", "vasospasm", "adherence", "smoking", "diabetes", "depression", "dvt", "hr_network", "rob_example")) {
  x <- get(n); x[] <- lapply(x, function(z) if (is.factor(z)) as.character(z) else unname(z)); assign(n, x); save(list = n, file = file.path("data", paste0(n, ".rda")), version = 2, compress = "xz") }
