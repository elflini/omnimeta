# Tables ----------------------------------------------------------------------------------

.is_bayes <- function(fit) inherits(fit, c("om_bma", "om_bnma", "om_bume"))
.is_nma <- function(fit) inherits(fit, c("om_nma", "om_bnma"))
.is_ma <- function(fit) inherits(fit, c("om_ma", "om_bma"))
.need_nma <- function(fit, arg = "fit") .need_obj(fit, c("om_nma", "om_bnma"), arg)
.need_bayes <- function(fit) if (!.is_bayes(fit)) .need_obj(fit, c("om_bma", "om_bnma"))
.lev <- function(fit) 100 * fit$opt$level
.ci_word <- function(fit) sprintf("%g%% %s", .lev(fit), if (.is_bayes(fit)) "CrI" else "CI")
.est <- function(fit, model = "random") if (inherits(fit, "om_bnma")) fit$est else .eff(fit, model)
.model_lab <- function(fit, model = "random") { m <- if (.is_bayes(fit)) fit$model else model; paste(m, if (m == "common") "effect" else "effects") }
.meas <- function(fit) .minfo(fit$measure)
.b <- function(x, fit) .bt(x, fit$measure, if (.is_ma(fit)) .hm_n(fit) else NULL)

#' Study-level results table
#'
#' @param fit A fit from [ma()] or [ma_bayes()].
#' @param digits Decimal places of the effect estimates.
#' @return An `om_table`.
#' @examples
#' es <- es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
#' tab_studies(ma(es))
#' @export
tab_studies <- function(fit, digits = 2) {
  .need_obj(fit, c("om_ma", "om_bma"))
  es <- fit$es; z <- stats::qnorm(1 - (1 - fit$opt$level) / 2); n <- es$.n1; me <- fit$measure; L <- fit$labels
  d <- data.frame(Study = es$.study, stringsAsFactors = FALSE); g <- function(v) es[[paste0(".", v)]]
  if (.is_single(me)) L <- c("", "")
  pre <- function(l) if (nzchar(l)) paste0(l, " ") else ""
  for (j in 1:2) { l <- pre(L[j]); e <- g(paste0("e", j)); m <- g(paste0("m", j)); nn <- g(paste0("n", j)); tt <- g(paste0("t", j))
    if (!is.null(e) && !is.null(nn) && me != "HR") d[[trimws(paste0(l, "events/total"))]] <- ifelse(is.na(e), "", paste0(e, "/", nn))
    else if (!is.null(e) && !is.null(tt)) d[[trimws(paste0(l, "events/person-time"))]] <- ifelse(is.na(e), "", paste0(e, "/", format(tt, trim = TRUE)))
    else if (!is.null(m)) { d[[trimws(paste0(l, "mean (SD)"))]] <- paste0(.fmt(m, digits), " (", .fmt(g(paste0("sd", j)), digits), ")"); d[[trimws(paste0(l, "N"))]] <- nn }
    else if (!is.null(nn)) d[[trimws(paste0(l, "N"))]] <- nn }
  d[[paste0(.meas(fit)$abbr, " (", .lev(fit), "% CI)")]] <- .fmt_ci(.bt(es$.yi, me, n), .bt(es$.yi - z * es$.sei, me, n), .bt(es$.yi + z * es$.sei, me, n), digits)
  if (inherits(fit, "om_ma")) { d[["Weight, common (%)"]] <- .fmt(100 * fit$w_common, 1); d[["Weight, random (%)"]] <- .fmt(100 * fit$w_random, 1) }
  else if (is.null(fit$mods)) { q <- apply(fit$draws$theta, 2, stats::quantile, c(.5, (1 - fit$opt$level) / 2, 1 - (1 - fit$opt$level) / 2)); d[[paste0("Shrunken estimate (", .ci_word(fit), ")")]] <- .fmt_ci(.bt(q[1, ], me, n), .bt(q[2, ], me, n), .bt(q[3, ], me, n), digits) }
  om_table(d, "Study results", fit$notes)
}

#' Pooled results table
#'
#' @param fit A fit from [ma()] or [ma_bayes()].
#' @param digits Decimal places.
#' @return An `om_table`. For meta-regressions, the coefficient table.
#' @examples
#' es <- es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
#' tab_summary(ma(es))
#' @export
tab_summary <- function(fit, digits = 2) {
  .need_obj(fit, c("om_ma", "om_bma"))
  if (!is.null(fit$mods)) return(tab_metareg(fit))
  ab <- .meas(fit)$abbr; ci <- paste0(ab, " (", .ci_word(fit), ")")
  if (.is_bayes(fit)) { s <- fit$summary
    d <- data.frame(Quantity = c(paste0("Pooled ", ci), if (fit$model == "random") c(paste0(.lev(fit), "% predictive interval"), paste0("tau (", .ci_word(fit), ")")), if (!is.na(fit$p_less)) sprintf("P(%s < %g)", ab, .b(.meas(fit)$null, fit)), "Studies", "DIC", "Residual deviance (data points)"),
      Value = c(.fmt_ci(.b(s$est, fit), .b(s$lower, fit), .b(s$upper, fit), digits), if (fit$model == "random") c(paste(.fmt(.b(fit$pred[1], fit), digits), "to", .fmt(.b(fit$pred[2], fit), digits)), .fmt_ci(fit$tau$est, fit$tau$lower, fit$tau$upper, 3)), if (!is.na(fit$p_less)) .fmt(fit$p_less, 3), fit$k, .fmt(fit$dic$DIC, 1), sprintf("%.1f (%d)", fit$dic$Dbar, as.integer(fit$dic$n_data))))
    return(om_table(d, sprintf("Pooled result, Bayesian %s-effects model", fit$model), c(sprintf("Priors: mu ~ normal(%g, %g\u00b2)%s.", fit$prior_mu[1], fit$prior_mu[2], if (fit$model == "random") paste0("; tau ~ ", fit$prior_tau$label) else ""), "Point estimates are posterior medians.")))
  }
  f <- function(r) .fmt_ci(.b(r$est, fit), .b(r$lower, fit), .b(r$upper, fit), digits)
  d <- data.frame(Model = c("Common effect", "Random effects"), Studies = fit$k, est = c(f(fit$common), f(fit$random)), p = c(fit$common$p, fit$random$p),
    pi = c("", if (anyNA(fit$pred)) "" else paste(.fmt(.b(fit$pred[1], fit), digits), "to", .fmt(.b(fit$pred[2], fit), digits))), tau2 = c("", .fmt(fit$tau2, 4)), I2 = c(sprintf("%.1f%%", 100 * fit$I2), ""), Q = c(sprintf("%.2f (%d), p %s", fit$Q, fit$df, .ptx(fit$pQ)), ""), stringsAsFactors = FALSE)
  if (fit$df < 1) d$I2 <- d$Q <- ""
  names(d) <- c("Model", "Studies", ci, "p", paste0(.lev(fit), "% prediction interval"), "tau\u00b2", "I\u00b2", "Q (df)")
  om_table(d, "Pooled result", c(sprintf("Random effects: %s.", .model_words(fit)), if (!anyNA(fit$I2_ci)) sprintf("%g%% CI of I\u00b2: %.1f%% to %.1f%%; of tau\u00b2: %s to %s.", .lev(fit), 100 * fit$I2_ci[1], 100 * fit$I2_ci[2], .fmt(fit$tau2_ci[1], 4), .fmt(fit$tau2_ci[2], 4)), fit$notes))
}

#' Subgroup and meta-regression tables
#'
#' @param fit For `tab_subgroup()` a fit from [ma()] with `subgroup`; for `tab_metareg()` a fit from [ma()],
#'   [ma_bayes()], [nma()] or [nma_bayes()] with moderators or a covariate.
#' @param digits Decimal places.
#' @return An `om_table`.
#' @examples
#' es <- es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
#' tab_subgroup(ma(es, subgroup = "allocation"))
#' tab_metareg(ma(es, mods = ~ latitude))
#' @export
tab_subgroup <- function(fit, digits = 2) {
  if (is.null(fit$subgroup)) .stopf("The fit has no subgroups. Use ma(es, subgroup = ...).")
  s <- fit$subgroup; f <- function(r) .fmt_ci(.b(r$est, fit), .b(r$lower, fit), .b(r$upper, fit), digits)
  d <- data.frame(Subgroup = c(s$levels, "Overall"), Studies = c(vapply(s$fits, `[[`, 1L, "k"), fit$k), cm = c(vapply(s$fits, function(z) f(z$common), ""), f(fit$common)), rn = c(vapply(s$fits, function(z) f(z$random), ""), f(fit$random)),
    tau2 = .fmt(c(vapply(s$fits, `[[`, 1, "tau2"), fit$tau2), 4), I2 = c(vapply(s$fits, function(z) if (is.na(z$I2)) "" else sprintf("%.1f%%", 100 * z$I2), ""), sprintf("%.1f%%", 100 * fit$I2)), stringsAsFactors = FALSE)
  ab <- .meas(fit)$abbr; names(d) <- c("Subgroup", "Studies", paste0("Common effect ", ab, " (", .ci_word(fit), ")"), paste0("Random effects ", ab, " (", .ci_word(fit), ")"), "tau\u00b2", "I\u00b2")
  t <- function(z, m) sprintf("Test for subgroup differences (%s): Q = %.2f, df = %d, p %s.", m, z[1], as.integer(z[2]), .ptx(z[3]))
  om_table(d, "Subgroup analysis", c(t(s$test_random, "random effects"), t(s$test_common, "common effect"), if (fit$opt$tau_common) "A common tau\u00b2 was assumed across subgroups."))
}

#' @rdname tab_subgroup
#' @export
tab_metareg <- function(fit, digits = 3) {
  by <- .is_bayes(fit); r <- if (.is_nma(fit)) fit$reg else if (is.null(fit$mods)) NULL else if (by) fit$coefs else cbind(term = rownames(fit$random), fit$random)
  if (is.null(r)) .stopf("The fit has no moderators or covariate.")
  d <- data.frame(Term = r$term, Estimate = .fmt(r$est, digits + 1), CI = paste(.fmt(r$lower, digits + 1), "to", .fmt(r$upper, digits + 1)), stringsAsFactors = FALSE)
  if (.meas(fit)$scale == "log") d$`exp(estimate)` <- .fmt(exp(r$est), digits)
  if (!by) d$p <- r$p
  names(d)[3] <- .ci_word(fit); nt <- "Coefficients are on the analysis scale."
  if (.is_nma(fit)) nt <- c(nt, sprintf("Covariate '%s' centred at %.5g; interaction: %s.", fit$covariate, fit$cov_center, fit$interaction), sprintf("tau\u00b2 = %s.", .fmt(fit$tau2, 4)))
  else if (!by) nt <- c(nt, if (!is.null(fit$pQM)) sprintf("Test of moderators: %s = %.2f, p %s.", if (is.finite(fit$QM_df[2])) sprintf("F(%d, %d)", as.integer(fit$QM_df[1]), as.integer(fit$QM_df[2])) else sprintf("QM (df = %d)", as.integer(fit$QM_df[1])), fit$QM, .ptx(fit$pQM)),
    sprintf("Residual tau\u00b2 = %s; explained heterogeneity R\u00b2 = %s.", .fmt(fit$tau2, 4), if (is.null(fit$R2) || is.na(fit$R2)) "not estimable" else sprintf("%.1f%%", 100 * fit$R2)))
  om_table(d, "Meta-regression", nt)
}

#' Sensitivity tables for pairwise meta-analysis
#'
#' `tab_refits()` formats leave-one-out or cumulative results, `tab_influence()` the influence diagnostics, and
#' `tab_bias_adjusted()` gathers trim-and-fill, PET-PEESE and the selection model next to the unadjusted estimate.
#'
#' @param x Result of [leave_one_out()] or [cumulative()].
#' @param fit A fit from [ma()].
#' @param digits Decimal places.
#' @return An `om_table`.
#' @examples
#' es <- es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
#' fit <- ma(es)
#' tab_refits(leave_one_out(fit))
#' tab_influence(fit)
#' tab_bias_adjusted(fit)
#' @export
tab_refits <- function(x, digits = 2) {
  .need_obj(x, c("om_loo", "om_cum"), "x")
  fit <- attr(x, "fit"); d <- data.frame(Study = x$label, Studies = x$k, est = .fmt_ci(.b(x$est, fit), .b(x$lower, fit), .b(x$upper, fit), digits), p = x$p, tau2 = .fmt(x$tau2, 4), I2 = ifelse(is.na(x$I2), "", sprintf("%.1f%%", 100 * x$I2)), stringsAsFactors = FALSE)
  names(d)[c(3, 5, 6)] <- c(paste0(.meas(fit)$abbr, " (", .ci_word(fit), ")"), "tau\u00b2", "I\u00b2"); om_table(d, if (inherits(x, "om_loo")) "Leave-one-out analysis (random effects)" else "Cumulative meta-analysis (random effects)")
}
#' @rdname tab_refits
#' @export
tab_influence <- function(fit) {
  d <- influence_ma(fit); d <- as.data.frame(d); class(d) <- "data.frame"; d$influential <- ifelse(d$influential, "yes", "")
  names(d) <- c("Study", "Studentised residual", "DFFITS", "Cook's distance", "Covariance ratio", "tau\u00b2 deleted", "Q deleted", "Hat", "Weight (%)", "Influential"); om_table(d, "Influence diagnostics", "Flagged by the thresholds of Viechtbauer and Cheung (2010).")
}
#' @rdname tab_refits
#' @export
tab_bias_adjusted <- function(fit, digits = 2) {
  .need_ma(fit); .plain_only(fit); f <- function(e, l, u) .fmt_ci(.b(e, fit), .b(l, fit), .b(u, fit), digits); r <- fit$random; o <- list(c("Random effects, unadjusted", f(r$est, r$lower, r$upper), ""))
  t <- trim_fill(fit); a <- t$adjusted$random; o[[2]] <- c("Trim-and-fill (L0)", f(a$est, a$lower, a$upper), sprintf("%d study(ies) imputed on the %s", t$k0, t$side))
  if (fit$k >= 4) { p <- pet_peese(fit); for (i in 1:2) o[[length(o) + 1]] <- c(c("PET", "PEESE")[i], f(p$Estimate[i], p$Lower[i], p$Upper[i]), if (grepl(c("PET\\)", "PEESE")[i], p$Method[3])) "chosen by the conditional rule" else "") }
  s <- tryCatch(suppressWarnings(selection_model(fit)), error = function(e) NULL); if (!is.null(s) && s$ok) o[[length(o) + 1]] <- c("Selection model (3PSM)", f(s$est, s$lower, s$upper), sprintf("test of no selection: p %s", .ptx(s$LRT_p)))
  d <- as.data.frame(do.call(rbind, o)); names(d) <- c("Method", paste0(.meas(fit)$abbr, " (", .ci_word(fit), ")"), "Remark"); om_table(d, "Estimates adjusted for small-study effects", if (fit$k < 10) "Fewer than 10 studies: adjusted estimates are unreliable.")
}

#' Absolute effects
#'
#' Translates a relative effect into risks per 1000 and numbers needed to treat for assumed comparator risks.
#'
#' @param fit Any fit with measure `OR`, `RR`, `RD` or `HR`.
#' @param baseline Assumed risk in the comparator group (in networks, under the reference treatment). Several values are
#'   allowed. Defaults to the pooled observed comparator risk.
#' @param model `"random"` or `"common"` (frequentist fits).
#' @return An `om_table`. For `HR`, the baseline risk refers to the time horizon of interest.
#' @examples
#' es <- es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
#' tab_absolute(ma(es), baseline = c(0.01, 0.05))
#' @export
tab_absolute <- function(fit, baseline = NULL, model = "random") {
  .need_obj(fit, c("om_ma", "om_bma", "om_nma", "om_bnma")); if (!.is_bayes(fit)) model <- .model_arg(model); me <- fit$measure; if (!me %in% c("OR", "PETO", "RR", "RD", "HR")) .stopf("Absolute effects need OR, RR, RD or HR.")
  if (is.null(baseline)) {
    b <- if (.is_nma(fit) && !is.null(fit$nd$arms) && "event" %in% names(fit$nd$arms)) { a <- fit$nd$arms[fit$nd$arms$treat == fit$ref, ]; sum(a$event) / sum(a$n) } else if (.is_ma(fit) && !is.null(fit$es$.e2) && !is.null(fit$es$.n2)) sum(fit$es$.e2) / sum(fit$es$.n2)
    if (is.null(b)) .stopf("Give the comparator risk in 'baseline'."); baseline <- signif(b, 2)
  }
  if (any(baseline <= 0 | baseline >= 1)) .stopf("'baseline' must lie between 0 and 1.")
  risk <- function(x, p0) pmin(pmax(switch(me, OR = , PETO = stats::plogis(stats::qlogis(p0) + x), RR = p0 * exp(x), RD = p0 + x, HR = 1 - (1 - p0)^exp(x)), 0), 1)
  if (.is_nma(fit)) { e <- .est(fit, model); q <- data.frame(t = paste(fit$trts[-1], "vs", fit$ref), est = e$TE[-1, 1], lower = e$lower[-1, 1], upper = e$upper[-1, 1]) } else { s <- if (.is_bayes(fit)) fit$summary else fit[[model]]; q <- data.frame(t = paste(fit$labels, collapse = " vs "), est = s$est, lower = s$lower, upper = s$upper) }
  d <- do.call(rbind, lapply(baseline, function(p0) { r <- cbind(risk(q$est, p0), risk(q$lower, p0), risk(q$upper, p0)); k <- 1000 * (r - p0); nn <- ifelse(abs(r[, 1] - p0) < 1e-9, NA, ceiling(round(1 / abs(r[, 1] - p0), 6))); sig <- sign(k[, 2]) == sign(k[, 3])
    g <- function(z) sprintf("%s%d", ifelse(round(z) > 0, "+", ""), as.integer(round(z)))
    data.frame(Comparison = q$t, base = sprintf("%g", 1000 * p0), risk = sprintf("%.0f (%.0f to %.0f)", 1000 * r[, 1], 1000 * r[, 2], 1000 * r[, 3]), diff = sprintf("%s (%s to %s)", g(k[, 1]), g(k[, 2]), g(k[, 3])), NNT = ifelse(sig & !is.na(nn), as.character(nn), "interval includes no effect"), stringsAsFactors = FALSE) }))
  names(d) <- c("Comparison", "Comparator risk per 1000", "Corresponding risk per 1000", "Difference per 1000", "Number needed to treat (benefit or harm)"); om_table(d, "Absolute effects", sprintf("Relative effects from the %s model with %s; uncertainty of the comparator risk is not included.", .model_lab(fit, model), .ci_word(fit)))
}

# Bayesian -----------------------------------------------------------------------------------

#' Bayesian model tables
#'
#' `tab_diagnostics()` reports split R-hat, effective sample size and Monte Carlo error; `tab_fit()` the deviance
#' information criterion; `tab_deviance()` the contribution of each data point to the residual deviance.
#'
#' @param fit A fit from [ma_bayes()] or [nma_bayes()].
#' @return An `om_table`.
#' @examples
#' es <- es_calc(warfarin, "IRR", study = study, e1 = e1, t1 = t1, e2 = e2, t2 = t2)
#' fit <- ma_bayes(es, likelihood = "normal")
#' tab_diagnostics(fit)
#' tab_fit(fit)
#' @export
tab_diagnostics <- function(fit) {
  .need_bayes(fit); d <- .diag_table(fit); d$MCSE <- formatC(d$MCSE, format = "g", digits = 2)
  if (is.null(fit$chains)) d$Rhat <- NULL
  om_table(d, "Sampling diagnostics", if (is.null(fit$chains)) "Draws are independent samples from the posterior; no convergence check is needed." else sprintf("Split R-hat over %d chains; divergent transitions: %d.", fit$chains, as.integer(fit$divergent)))
}
#' @rdname tab_diagnostics
#' @export
tab_fit <- function(fit) { .need_bayes(fit); d <- fit$dic
  om_table(data.frame(Model = paste0(fit$model, " effects", if (!is.null(fit$type)) paste0(", ", fit$type)), Dbar = d$Dbar, pD = d$pD, DIC = d$DIC, `Data points` = d$n_data, check.names = FALSE), "Model fit") }
#' @rdname tab_diagnostics
#' @export
tab_deviance <- function(fit) { .need_bayes(fit); d <- fit$dev; if (all(is.na(d$treatment))) d$treatment <- NULL
  names(d) <- c(study = "Study", treatment = "Treatment", dev = "Residual deviance", leverage = "Leverage", n = "Data points")[names(d)]; om_table(d, "Residual deviance contributions") }

# Network ------------------------------------------------------------------------------------------

#' Describe a network
#'
#' `tab_network()` gives overall characteristics, `tab_treatments()` one row per treatment, `tab_designs()` one row per study
#' design and `tab_comparisons()` one row per direct comparison.
#'
#' @param x Network data, or a fit from [nma()] or [nma_bayes()].
#' @param fit A fit from [nma()] or [nma_bayes()].
#' @param digits Decimal places.
#' @return An `om_table`.
#' @examples
#' nd <- nma_data(smoking, study, treatment, "OR", event = quit, n = n, better = "higher")
#' tab_network(nd)
#' tab_treatments(nd)
#' tab_designs(nd)
#' tab_comparisons(nma(nd))
#' @export
tab_network <- function(x) {
  nd <- .nd(x); m <- vapply(nd$studies, function(s) length(s$trts), 1L); K <- length(nd$trts); dc <- nrow(unique(.pairs(nd)[c("treat1", "treat2")])); N <- sum(vapply(nd$studies, function(s) sum(s$n), 1)); Cm <- length(unique(nd$subnets))
  d <- c(Studies = length(nd$studies), `Two-arm studies` = sum(m == 2), `Multi-arm studies` = sum(m > 2), Treatments = K, `Possible comparisons` = K * (K - 1) / 2, `Comparisons with direct evidence` = dc, Designs = length(unique(.design_of(nd))), `Independent loops` = dc - K + Cm, `Sub-networks` = Cm, Participants = if (is.na(N)) NULL else N, Events = if (!is.null(nd$arms$event)) sum(nd$arms$event))
  om_table(data.frame(Characteristic = names(d), Value = unname(d)), "Network characteristics", nd$notes)
}
.nd <- function(x) if (inherits(x, "om_nd")) x else if (!is.null(x$nd)) x$nd else .stopf("Expected network data or a network fit.")
#' @rdname tab_network
#' @export
tab_treatments <- function(x) {
  nd <- .nd(x); al <- do.call(rbind, lapply(nd$studies, function(s) data.frame(t = s$trts, n = s$n))); p <- .pairs(nd); a <- nd$arms; d <- data.frame(Treatment = nd$trts, Studies = vapply(nd$trts, function(t) sum(al$t == t), 1L), stringsAsFactors = FALSE)
  if (!anyNA(al$n)) d$Participants <- vapply(nd$trts, function(t) sum(al$n[al$t == t]), 1)
  if (!is.null(a$event)) { d$Events <- vapply(nd$trts, function(t) sum(a$event[a$treat == t]), 1); den <- if (is.null(a$n)) a$time else a$n; r <- d$Events / vapply(nd$trts, function(t) sum(den[a$treat == t]), 1); if (is.null(a$n)) d$`Crude rate` <- .fmt(r, 4) else d$`Crude risk` <- sprintf("%.1f%%", 100 * r) }
  if (!is.null(a$mean)) d$`Weighted mean` <- vapply(nd$trts, function(t) { i <- a$treat == t; sum(a$n[i] * a$mean[i]) / sum(a$n[i]) }, 1)
  d$`Direct comparators` <- vapply(nd$trts, function(t) length(unique(c(p$treat1[p$treat2 == t], p$treat2[p$treat1 == t]))), 1L); om_table(d, "Treatments in the network")
}
#' @rdname tab_network
#' @export
tab_designs <- function(x) { nd <- .nd(x); g <- .design_of(nd); u <- unique(g[order(vapply(nd$studies, function(s) length(s$trts), 1L), g)]); om_table(data.frame(Design = u, Arms = lengths(strsplit(u, " : ", fixed = TRUE)), Studies = vapply(u, function(z) sum(g == z), 1L), Labels = vapply(u, function(z) paste(names(g)[g == z], collapse = "; "), "")), "Study designs") }
#' @rdname tab_network
#' @export
tab_comparisons <- function(fit, digits = 2) {
  .need_nma(fit); d <- .direct(fit$nd, fit$tau2, fit$opt$level); f <- function(e, l, u) .fmt_ci(.b(e, fit), .b(l, fit), .b(u, fit), digits); e <- .est(fit); i <- cbind(d$treat1, d$treat2)
  o <- data.frame(Comparison = paste(d$treat1, "vs", d$treat2), Studies = d$k, stringsAsFactors = FALSE); if (!anyNA(d$n)) o$Participants <- d$n
  o[[paste0("Direct ", .meas(fit)$abbr, " (", .lev(fit), "% CI)")]] <- f(d$te, d$lower, d$upper); o[[paste0("Network ", .meas(fit)$abbr, " (", .ci_word(fit), ")")]] <- f(e$TE[i], e$lower[i], e$upper[i]); o[["I\u00b2"]] <- ifelse(is.na(d$I2), "", sprintf("%.1f%%", 100 * d$I2)); o[["tau\u00b2"]] <- .fmt(d$tau2, 4)
  om_table(o, "Direct comparisons", "Direct estimates are inverse-variance pooled with the network tau\u00b2; I\u00b2 and tau\u00b2 are comparison-specific (REML).")
}

#' Effects versus the reference
#'
#' @param fit A fit from [nma()] or [nma_bayes()].
#' @param reference Comparator; defaults to the reference of the network.
#' @param model `"random"` or `"common"` (frequentist fits).
#' @param digits Decimal places.
#' @return An `om_table`, ordered by rank.
#' @examples
#' nd <- nma_data(smoking, study, treatment, "OR", event = quit, n = n, better = "higher")
#' tab_reference(nma(nd), reference = "No contact")
#' @export
tab_reference <- function(fit, reference = NULL, model = "random", digits = 2) {
  .need_nma(fit); r <- reference %||% fit$ref; if (!r %in% fit$trts) .stopf("Unknown treatment '%s'.", r); e <- .est(fit, model); s <- .score(fit, model); o <- setdiff(names(sort(s, decreasing = TRUE)), r); by <- .is_bayes(fit)
  d <- data.frame(Treatment = o, est = .fmt_ci(.b(e$TE[o, r], fit), .b(e$lower[o, r], fit), .b(e$upper[o, r], fit), digits), stringsAsFactors = FALSE); names(d)[2] <- paste0(.meas(fit)$abbr, " (", .ci_word(fit), ")")
  if (!is.null(e$pred_lower) && (!by || fit$model == "random")) d[[paste0(.lev(fit), "% prediction interval")]] <- paste(.fmt(.b(e$pred_lower[o, r], fit), digits), "to", .fmt(.b(e$pred_upper[o, r], fit), digits))
  if (by) d$`P(better than comparator)` <- .fmt(if (fit$better == "lower") e$p[o, r] else 1 - e$p[o, r], 3) else d$p <- e$p[o, r]
  om_table(d, sprintf("Effects versus %s (%s)", r, .model_lab(fit, model)))
}
.score <- function(fit, model = "random") if (inherits(fit, "om_bnma")) fit$ranks$sucra else p_scores(fit, model)

#' League table
#'
#' Treatments run from best to worst along the diagonal. Every cell compares the better-ranked with the worse-ranked
#' treatment: below the diagonal the column treatment versus the row treatment, above it the row treatment versus the
#' column treatment.
#'
#' @param fit A fit from [nma()] or [nma_bayes()].
#' @param fit2 Optional second fit with the same treatments (another outcome, or the Bayesian counterpart) shown in the upper triangle.
#' @param upper Without `fit2`: `"direct"` shows direct evidence only, `"same"` repeats the network estimates, `"blank"` leaves it empty.
#' @param model `"random"` or `"common"` (frequentist fits).
#' @param order Treatment order; defaults to the ranking.
#' @param digits Decimal places.
#' @return An `om_table` with treatments on the diagonal.
#' @examples
#' nd <- nma_data(smoking, study, treatment, "OR", event = quit, n = n, better = "higher")
#' tab_league(nma(nd))
#' @export
tab_league <- function(fit, fit2 = NULL, upper = c("direct", "same", "blank"), model = "random", order = NULL, digits = 2) {
  .need_nma(fit); upper <- match.arg(upper); o <- order %||% names(sort(.score(fit, model), decreasing = TRUE)); if (!setequal(o, fit$trts)) .stopf("'order' must contain every treatment exactly once.")
  K <- length(o); M <- matrix("", K, K); diag(M) <- o; g <- function(f, a, b) { e <- .est(f, model); .fmt_ci(.b(e$TE[a, b], f), .b(e$lower[a, b], f), .b(e$upper[a, b], f), digits) }
  if (!is.null(fit2)) { .need_nma(fit2, "fit2"); if (!all(o %in% fit2$trts)) .stopf("'fit2' must contain the same treatments.") }
  D <- if (is.null(fit2) && upper == "direct") .direct(fit$nd, if (model == "random" || .is_bayes(fit)) fit$tau2 else 0, fit$opt$level)
  for (i in seq_len(K)) for (j in seq_len(K)) if (i > j) M[i, j] <- g(fit, o[j], o[i]) else if (i < j) {
    if (!is.null(fit2)) M[i, j] <- g(fit2, o[i], o[j]) else if (upper == "same") M[i, j] <- g(fit, o[i], o[j])
    else if (upper == "direct") { z <- which(D$treat1 == o[i] & D$treat2 == o[j]); s <- 1; if (!length(z)) { z <- which(D$treat1 == o[j] & D$treat2 == o[i]); s <- -1 }; M[i, j] <- if (length(z)) .fmt_ci(.b(s * D$te[z], fit), .b(min(s * c(D$lower[z], D$upper[z])), fit), .b(max(s * c(D$lower[z], D$upper[z])), fit), digits) else "." } }
  d <- as.data.frame(M, stringsAsFactors = FALSE); names(d) <- strrep(" ", seq_len(K))
  ab <- .meas(fit)$abbr; t <- om_table(d, sprintf("League table: %s (%s)", ab, .ci_word(fit)), c(sprintf("Lower triangle: network estimates (%s), column treatment versus row treatment.", .model_lab(fit, model)),
    if (!is.null(fit2)) sprintf("Upper triangle: %s (%s), row treatment versus column treatment.", .meas(fit2)$abbr, .ci_word(fit2)) else switch(upper, direct = "Upper triangle: direct evidence only, row treatment versus column treatment; '.' means no direct evidence.", same = "Upper triangle: network estimates, row treatment versus column treatment."),
    "Treatments are ordered from best to worst."))
  attr(t, "league") <- TRUE; t
}

#' Ranking tables
#'
#' @param fit A fit from [nma()] or [nma_bayes()].
#' @param model `"random"` or `"common"` (frequentist fits).
#' @return `tab_ranks()` gives P-scores or SUCRA with mean and median ranks; the note reports the precision of the treatment
#'   hierarchy (POTH). `tab_rank_probs()` gives the probability of each rank (Bayesian fits).
#' @references Salanti G et al. J Clin Epidemiol 2011;64:163-171. Rücker G, Schwarzer G. BMC Med Res Methodol 2015;15:58.
#' @examples
#' nd <- nma_data(smoking, study, treatment, "OR", event = quit, n = n, better = "higher")
#' tab_ranks(nma(nd))
#' @export
tab_ranks <- function(fit, model = "random") {
  .need_nma(fit); s <- sort(.score(fit, model), decreasing = TRUE); o <- names(s); K <- length(s); poth <- sum((s - mean(s))^2) / K / ((K + 1) / (12 * (K - 1)))
  if (.is_bayes(fit)) { r <- fit$ranks; d <- data.frame(Treatment = o, SUCRA = .fmt(100 * s, 1), `P(best)` = .fmt(r$prob[o, 1], 3), `Mean rank` = .fmt(r$mean[o], 1), `Median rank (95% CrI)` = sprintf("%g (%g to %g)", r$median[o], r$lower[o], r$upper[o]), check.names = FALSE) }
  else d <- data.frame(Treatment = o, `P-score` = .fmt(100 * s, 1), `Expected rank` = .fmt(1 + (K - 1) * (1 - s), 1), check.names = FALSE)
  om_table(d, "Treatment ranking", c(sprintf("Precision of the hierarchy (POTH) = %.2f; 1 means a certain and 0 an uninformative ranking.", poth), sprintf("Favourable: %s values.", fit$better)))
}
#' @rdname tab_ranks
#' @export
tab_rank_probs <- function(fit) { if (!inherits(fit, "om_bnma")) .stopf("Rank probabilities need a fit from nma_bayes()."); o <- names(sort(fit$ranks$sucra, decreasing = TRUE)); P <- fit$ranks$prob[o, , drop = FALSE]; d <- data.frame(Treatment = o, P, check.names = FALSE); names(d)[-1] <- paste("Rank", seq_along(o)); om_table(d, "Rank probabilities") }

#' Heterogeneity and inconsistency tables
#'
#' @param fit A fit from [nma()].
#' @param x Result of [node_split()], [loop_inconsistency()] or [contributions()].
#' @param by For contributions, `"comparison"` or `"study"`.
#' @param all For contributions by study, show every network estimate instead of those versus the reference only?
#' @param digits Decimal places.
#' @return An `om_table`.
#' @examples
#' nd <- nma_data(smoking, study, treatment, "OR", event = quit, n = n, better = "higher")
#' fit <- nma(nd)
#' tab_inconsistency(fit)
#' tab_node_split(node_split(fit))
#' tab_loops(loop_inconsistency(fit))
#' tab_contributions(contributions(fit))
#' @name inconsistency_tables
NULL
#' @rdname inconsistency_tables
#' @export
tab_inconsistency <- function(fit) {
  .need_obj(fit, c("om_nma", "om_incons")); i <- if (inherits(fit, "om_incons")) fit else nma_inconsistency(fit); f <- i$fit; a <- i$decomp; b <- i$dbt
  d <- data.frame(Test = c(a$Source, paste0("Design-by-treatment interaction, ", sub("^R", "r", b$Model))), Q = c(a$Q, b$Q), df = c(a$df, b$df), p = c(a$p, b$p), t2 = c(rep("", nrow(a)), .fmt(b$tau2_within, 4))); names(d)[5] <- "tau\u00b2"
  om_table(d, "Heterogeneity and inconsistency", c(sprintf("Network tau\u00b2 = %s (%s to %s); I\u00b2 = %.1f%%.", .fmt(f$tau2, 4), .fmt(f$tau2_ci[1], 4), .fmt(f$tau2_ci[2], 4), 100 * f$I2), "The first three rows assume a common effect."))
}
#' @rdname inconsistency_tables
#' @export
tab_node_split <- function(x, digits = 2) {
  .need_obj(x, "om_split", "x")
  me <- attr(x, "measure"); r <- .minfo(me)$scale == "log"; f <- function(v, b = TRUE) .fmt_ci(.bt(x[[v]], me), .bt(x[[paste0(v, "_lower")]], me), .bt(x[[paste0(v, "_upper")]], me), digits); ci <- if (attr(x, "bayes")) "CrI" else "CI"
  d <- data.frame(Comparison = paste(x$treat1, "vs", x$treat2), Studies = x$k, Direct = f("direct"), Indirect = f("indirect"), Network = f("network"), Difference = f("diff"), p = x$p, stringsAsFactors = FALSE); if (r) names(d)[6] <- "Ratio of ratios"
  om_table(d, "Direct versus indirect evidence", sprintf("%s with %g%% %s. The last effect column compares direct with indirect evidence.%s", .minfo(me)$abbr, 100 * attr(x, "level"), ci, if (attr(x, "bayes")) " p is the two-sided Bayesian p-value." else ""))
}
#' @rdname inconsistency_tables
#' @export
tab_loops <- function(x, digits = 2) { .need_obj(x, "om_loops", "x"); if (!nrow(x)) return(om_table(data.frame(Loop = "No closed loops with independent evidence"), "Loop-specific inconsistency")); me <- attr(x, "measure"); r <- .minfo(me)$scale == "log"; g <- if (r) exp else identity
  d <- data.frame(Loop = x$loop, a = .fmt_ci(g(x$IF), g(x$lower), g(x$upper), digits), p = x$p); names(d)[2] <- if (r) "Ratio of ratios (95% CI)" else "Inconsistency factor (95% CI)"; om_table(d, "Loop-specific inconsistency") }
#' @rdname inconsistency_tables
#' @export
tab_contributions <- function(x, by = c("comparison", "study"), all = FALSE) {
  .need_obj(x, "om_contrib", "x"); by <- match.arg(by); M <- x[[by]]; nt <- sprintf("%s method, %s effects.", c(shortestpath = "Shortest-path", randomwalk = "Random-walk")[[x$method]], x$model)
  if (by == "study") { ref <- x$fit$ref; h <- !all & x$fit$trts[1] == ref; if (h) { M <- M[endsWith(rownames(M), paste(" vs", ref)), , drop = FALSE]; nt <- c(nt, sprintf("Network estimates versus %s; use all = TRUE for every comparison.", ref)) }; M <- t(M) }
  d <- data.frame(rownames(M), apply(M, 2, sprintf, fmt = "%.1f"), check.names = FALSE, stringsAsFactors = FALSE); if (nrow(M) == 1) { d <- data.frame(rownames(M), t(sprintf("%.1f", M))); names(d)[-1] <- colnames(M) }
  names(d)[1] <- if (by == "study") "Study" else "Network estimate"; om_table(d, sprintf("Percentage contribution of each %s", if (by == "study") "study" else "direct comparison"), nt)
}

#' Component model table
#'
#' @param x Result of [nma_components()].
#' @param model `"random"` or `"common"`.
#' @param digits Decimal places.
#' @return An `om_table`.
#' @examples
#' nd <- nma_data(depression, study, treatment, "OR", event = responders, n = n,
#'                reference = "UC", better = "higher")
#' tab_components(nma_components(nd, inactive = "Placebo"))
#' @export
tab_components <- function(x, model = "random", digits = 2) { .need_obj(x, "om_cnma", "x"); r <- .eff(x, model)$comp; me <- x$measure; d <- data.frame(Component = r$component, est = .fmt_ci(.bt(r$est, me), .bt(r$lower, me), .bt(r$upper, me), digits), p = r$p); names(d)[2] <- paste0("Incremental ", .minfo(me)$abbr, " (", 100 * x$opt$level, "% CI)"); a <- x$additivity
  om_table(d, "Component effects (additive model)", c(if (!is.null(a)) sprintf("Test of additivity against the standard network model: Q = %.2f, df = %d, p %s.", a[1], as.integer(a[2]), .ptx(a[3])), sprintf("tau\u00b2 = %s; inactive component: %s.", .fmt(x$tau2, 4), x$inactive))) }

#' Summary of findings for a network
#'
#' Combines relative effects, absolute effects, ranking and the certainty ratings supplied by the user.
#'
#' @param fit A fit from [nma()] or [nma_bayes()].
#' @param baseline Comparator risk, see [tab_absolute()]. Ignored for measures without absolute effects.
#' @param certainty Optional named vector of ratings (`"High"`, `"Moderate"`, `"Low"`, `"Very low"`), named by treatment.
#' @param model `"random"` or `"common"` (frequentist fits).
#' @return An `om_table`. omnimeta does not derive the certainty rating itself: that is a judgement.
#' @examples
#' nd <- nma_data(smoking, study, treatment, "OR", event = quit, n = n,
#'                reference = "No contact", better = "higher")
#' tab_sof(nma(nd), certainty = c("Self-help" = "Low"))
#' @export
tab_sof <- function(fit, baseline = NULL, certainty = NULL, model = "random") {
  .need_nma(fit); d <- tab_reference(fit, model = model)[, 1:2]; class(d) <- "data.frame"; p <- .direct(fit$nd); k <- function(t) sum(p$k[(p$treat1 == t & p$treat2 == fit$ref) | (p$treat2 == t & p$treat1 == fit$ref)])
  d$`Direct studies` <- vapply(d$Treatment, k, 1); if (fit$measure %in% c("OR", "RR", "RD", "HR")) { a <- tryCatch(tab_absolute(fit, baseline, model), error = function(e) NULL); if (!is.null(a)) { i <- match(paste(d$Treatment, "vs", fit$ref), a$Comparison); d$`Comparator risk per 1000` <- a[[2]][i]; d$`Difference per 1000` <- a[[4]][i] } }
  s <- .score(fit, model); d[[if (.is_bayes(fit)) "SUCRA" else "P-score"]] <- .fmt(100 * s[d$Treatment], 1); d$Certainty <- if (is.null(certainty)) "not rated" else ifelse(is.na(certainty[d$Treatment]), "not rated", certainty[d$Treatment]); om_table(d, sprintf("Summary of findings versus %s", fit$ref), "Certainty ratings are supplied by the user.")
}

#' Leave-one-out table for networks
#'
#' @param x Result of [nma_leave_one_out()].
#' @param digits Decimal places.
#' @return An `om_table`, one row per omitted study.
#' @examples
#' nd <- nma_data(smoking, study, treatment, "OR", event = quit, n = n, better = "higher")
#' tab_nma_loo(nma_leave_one_out(nma(nd)))
#' @export
tab_nma_loo <- function(x, digits = 2) { .need_obj(x, "om_nma_loo", "x"); fit <- attr(x, "fit"); u <- unique(x$omitted); t <- fit$trts[-1]; d <- data.frame(`Omitted study` = u, check.names = FALSE); for (z in t) { y <- x[x$treatment == z, ]; y <- y[match(u, y$omitted), ]; d[[paste(z, "vs", fit$ref)]] <- .fmt_ci(.b(y$est, fit), .b(y$lower, fit), .b(y$upper, fit), digits) }
  y <- x[match(u, x$omitted), ]; d[["tau\u00b2"]] <- .fmt(y$tau2, 4); d[["I\u00b2"]] <- sprintf("%.1f%%", 100 * y$I2); sk <- attr(x, "skipped"); om_table(d, "Leave-one-out analysis of the network", if (length(sk)) sprintf("Not removable without losing a treatment or disconnecting the network: %s.", paste(sk, collapse = "; "))) }

# Export ----------------------------------------------------------------------------------------------

.html_esc <- function(x) { x <- gsub("&", "&amp;", as.character(x), fixed = TRUE); x <- gsub("<", "&lt;", x, fixed = TRUE); gsub(">", "&gt;", x, fixed = TRUE) }
.html_table <- function(t, digits = 3) { y <- .plain_table(t, digits); num <- vapply(t, is.numeric, TRUE); lg <- isTRUE(attr(t, "league")); hd <- if (lg) "" else paste0("<thead><tr>", paste0("<th", ifelse(num, " class=\"n\"", ""), ">", .html_esc(names(y)), "</th>", collapse = ""), "</tr></thead>")
  M <- vapply(seq_along(y), function(j) .html_esc(y[[j]]), character(nrow(y))); M <- matrix(M, nrow(y)); rows <- vapply(seq_len(nrow(y)), function(i) paste0("<tr>", paste0("<td class=\"", ifelse(num, "n", ""), if (lg) ifelse(seq_along(y) == i, " d", "") else "", "\">", M[i, ], "</td>", collapse = ""), "</tr>"), "")
  nt <- attr(t, "notes"); paste0("<figure class=\"tb\"><figcaption>", .html_esc(attr(t, "title")), "</figcaption><div class=\"sc\"><table>", hd, "<tbody>", paste(rows, collapse = "\n"), "</tbody></table></div>", if (length(nt)) paste0("<p class=\"nt\">", paste(.html_esc(nt), collapse = "<br>"), "</p>"), "</figure>") }
.css <- "body{font:15px/1.5 system-ui,'Segoe UI','Apple SD Gothic Neo','Malgun Gothic',sans-serif;color:#191919;background:#fff;max-width:1080px;margin:0 auto;padding:32px 20px 80px}h1{font-size:28px;margin:0 0 4px}h2{font-size:20px;margin:48px 0 8px;border-bottom:1px solid #d9d9d9;padding-bottom:6px}figure{margin:24px 0}figcaption{font-weight:600;margin-bottom:8px}.sc{overflow-x:auto}table{border-collapse:collapse;font-size:13.5px;border-top:1.5px solid #191919;border-bottom:1.5px solid #191919}th{text-align:left;border-bottom:1px solid #191919;padding:6px 14px 6px 4px;vertical-align:bottom}td{padding:5px 14px 5px 4px;border-bottom:1px solid #ececec;font-variant-numeric:tabular-nums;vertical-align:top}.n{text-align:right}.d{font-weight:600;background:#eef4fc}.nt,.mt{color:#595959;font-size:13px;margin:8px 0}img{max-width:100%;height:auto}pre{white-space:pre-wrap;background:#f6f6f6;padding:14px;font-size:13px;overflow-x:auto}nav a{margin-right:16px;color:#1b64be}"

#' Export tables
#'
#' @param x An `om_table`, a data frame, or a (nested) list of them such as the result of [all_tables()].
#' @param file Output file. The extension chooses the format: `.docx` (\pkg{flextable}, \pkg{officer}), `.xlsx` (\pkg{openxlsx}), `.html`,
#'   `.md`, `.tex` or `.csv`. With `.csv` and several tables, one numbered file per table is written.
#' @param digits Decimal places for numeric columns.
#' @return The file path(s), invisibly.
#' @examples
#' nd <- nma_data(smoking, study, treatment, "OR", event = quit, n = n, better = "higher")
#' f <- tempfile(fileext = ".html")
#' save_tables(list(tab_league(nma(nd)), tab_ranks(nma(nd))), f)
#' @export
save_tables <- function(x, file, digits = 3) {
  if (!is.list(x) || (!is.data.frame(x) && length(intersect(class(x), names(.makers))))) .stopf("'x' must be a table or a list of tables. For a fitted model use save_tables(all_tables(fit), file).")
  if (is.data.frame(x)) x <- list(x) else { fl <- function(l) if (is.data.frame(l)) list(l) else do.call(c, lapply(unname(l), fl)); x <- fl(x) }
  x <- lapply(x, function(t) if (inherits(t, "om_table")) t else om_table(t)); ext <- tolower(sub(".*\\.", "", file)); ttl <- function(t, i) { s <- attr(t, "title"); sprintf("Table %d. %s", i, if (nzchar(s)) s else "") }
  if (ext == "html") writeLines(enc2utf8(c("<!DOCTYPE html><html><head><meta charset=\"utf-8\"><title>Tables</title><style>", .css, "</style></head><body>", vapply(x, .html_table, "", digits = digits), "</body></html>")), file, useBytes = TRUE)
  else if (ext == "csv") { f <- if (length(x) == 1) file else sprintf("%s_%02d.csv", sub("\\.csv$", "", file, ignore.case = TRUE), seq_along(x)); for (i in seq_along(x)) utils::write.csv(.plain_table(x[[i]], digits), f[i], row.names = FALSE, fileEncoding = "UTF-8"); return(invisible(f)) }
  else if (ext == "md") { o <- unlist(lapply(seq_along(x), function(i) { y <- .plain_table(x[[i]], digits); y[] <- lapply(y, function(v) gsub("|", "\\|", v, fixed = TRUE)); c(paste0("**", ttl(x[[i]], i), "**"), "", paste0("| ", paste(names(y), collapse = " | "), " |"), paste0("|", strrep("---|", ncol(y))), paste0("| ", do.call(paste, c(unname(y), sep = " | ")), " |"), "", attr(x[[i]], "notes"), "") })); writeLines(enc2utf8(o), file, useBytes = TRUE) }
  else if (ext == "tex") { es <- function(v) { v <- gsub("([%&#_$])", "\\\\\\1", v); v <- gsub("\u00b2", "$^2$", v); gsub("<", "$<$", v, fixed = TRUE) }
    o <- unlist(lapply(seq_along(x), function(i) { y <- .plain_table(x[[i]], digits); y[] <- lapply(y, es); c("\\begin{table}[htbp]", paste0("\\caption{", es(attr(x[[i]], "title")), "}"), paste0("\\begin{tabular}{", strrep("l", ncol(y)), "}"), "\\hline", paste(paste(es(names(y)), collapse = " & "), "\\\\ \\hline"), paste(do.call(paste, c(unname(y), sep = " & ")), "\\\\"), "\\hline", "\\end{tabular}", if (length(attr(x[[i]], "notes"))) paste0("\\\\[2pt]\\footnotesize ", es(paste(attr(x[[i]], "notes"), collapse = " "))), "\\end{table}", "") })); writeLines(enc2utf8(o), file, useBytes = TRUE) }
  else if (ext == "xlsx") { .need("openxlsx", "to write .xlsx files"); wb <- openxlsx::createWorkbook(); used <- character()
    for (i in seq_along(x)) { t <- x[[i]]; nm <- substr(gsub("[^[:alnum:] ]", "", paste(i, attr(t, "title"))), 1, 31); openxlsx::addWorksheet(wb, nm, gridLines = FALSE); y <- as.data.frame(t); class(y) <- "data.frame"; openxlsx::writeData(wb, nm, attr(t, "title"), startRow = 1); openxlsx::addStyle(wb, nm, openxlsx::createStyle(textDecoration = "bold", fontSize = 12), 1, 1)
      lg <- isTRUE(attr(t, "league")); openxlsx::writeData(wb, nm, y, startRow = 3, colNames = !lg, headerStyle = openxlsx::createStyle(textDecoration = "bold", border = "TopBottom", wrapText = TRUE, valign = "bottom")); w <- pmin(48, pmax(8, vapply(seq_along(y), function(j) max(.txtw(c(if (lg) "" else names(y)[j], .plain_table(t, digits)[[j]]))), 1) + 2)); openxlsx::setColWidths(wb, nm, seq_along(y), w)
      for (j in which(vapply(y, is.numeric, TRUE))) if (any(abs(y[[j]] - round(y[[j]])) > 1e-9, na.rm = TRUE)) openxlsx::addStyle(wb, nm, openxlsx::createStyle(numFmt = paste0("0.", strrep("0", digits))), 3 + seq_len(nrow(y)), j)
      if (length(attr(t, "notes"))) openxlsx::writeData(wb, nm, attr(t, "notes"), startRow = 5 + nrow(y)) }
    openxlsx::saveWorkbook(wb, file, overwrite = TRUE) }
  else if (ext == "docx") { .need("flextable", "to write .docx files"); .need("officer", "to write .docx files"); doc <- officer::read_docx(); wide <- any(vapply(x, ncol, 1L) > 6); fw <- if (wide) 9.3 else 6.3
    for (i in seq_along(x)) { t <- x[[i]]; y <- .plain_table(t, digits); hd <- names(y); if (ncol(y) > (if (isTRUE(attr(t, "league"))) 5 else 8)) y[] <- lapply(y, function(v) sub("^(-?[0-9.]+) \\(", "\\1\n(", v)); names(y) <- paste0("c", seq_along(y)); w <- vapply(seq_along(y), function(j) min(40, max(8.5, .txtw(y[[j]]), max(.txtw(unlist(strsplit(hd[j], " ")))))), 1); fs <- if (sum(w) > 130) 7 else if (sum(w) > 95) 8 else 9
      ft <- flextable::set_header_labels(flextable::flextable(y), values = stats::setNames(as.list(hd), names(y))); if (isTRUE(attr(t, "league"))) { ft <- flextable::delete_part(ft, "header"); for (j in seq_along(y)) ft <- flextable::bold(ft, j, j) } else ft <- flextable::bold(ft, part = "header")
      ft <- flextable::fontsize(ft, size = fs, part = "all"); ft <- flextable::padding(ft, padding = 2, part = "all"); ft <- flextable::width(ft, seq_along(y), fw * w / sum(w)); ft <- flextable::set_table_properties(ft, layout = "fixed")
      doc <- officer::body_add_fpar(doc, officer::fpar(officer::ftext(ttl(t, i), officer::fp_text(bold = TRUE, font.size = 11)), fp_p = officer::fp_par(keep_with_next = TRUE))); doc <- flextable::body_add_flextable(doc, ft, align = "left"); for (z in attr(t, "notes")) doc <- officer::body_add_fpar(doc, officer::fpar(officer::ftext(z, officer::fp_text(font.size = 9)))); doc <- officer::body_add_par(doc, "") }
    if (wide) doc <- officer::body_set_default_section(doc, officer::prop_section(page_size = officer::page_size(orient = "landscape"), page_margins = officer::page_mar(.8, .8, .8, .8, 0, 0, 0)))
    print(doc, target = file) }
  else .stopf("Unsupported extension '.%s'. Use docx, xlsx, html, md, tex or csv.", ext)
  invisible(file)
}
