# Figures for pairwise meta-analysis -----------------------------------------------------------

.pl <- function(fit) { if (!.is_ma(fit)) .stopf("'fit' must come from ma() or ma_bayes()."); if (!is.null(fit$mods)) .stopf("This plot needs a fit without moderators.") }
.center <- function(fit) if (.is_bayes(fit)) fit$summary$est else if (fit$opt$method == "FE") fit$common$est else fit$random$est
.lab_out <- function(d, i, size = 3) ggplot2::geom_text(data = d[i, , drop = FALSE], .aes(x, y, label = lab), size = size, colour = .col$ink, hjust = "inward", vjust = -.9, check_overlap = TRUE)

#' Funnel plots
#'
#' Contour-enhanced funnel plot for pairwise fits (optionally with trim-and-fill studies) and comparison-adjusted
#' funnel plot for networks.
#'
#' @param x A fit from [ma()], [ma_bayes()] or [nma()], or the result of [trim_fill()].
#' @param contours Shade the regions of statistical significance?
#' @param labels Label studies outside the pseudo-confidence region?
#' @param order For networks: treatments from the one expected to be favoured by small-study effects (e.g. newest) to
#'   the least favoured. Effects are oriented as earlier versus later in this order. Defaults to the ranking with the
#'   network reference last.
#' @param title Plot title.
#' @param ... Passed between methods.
#' @return A ggplot.
#' @references Chaimani A et al. PLoS One 2013;8:e76654.
#' @examples
#' es <- es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
#' plot_funnel(ma(es))
#' plot_funnel(trim_fill(ma(es)))
#' @export
plot_funnel <- function(x, ...) UseMethod("plot_funnel")
.funnel <- function(d, mu, me, contours, title, null, xlab, caption = NULL, lab = NULL) {
  sm <- max(d$se) * 1.08; ss <- seq(1e-4, sm, length.out = 80); xr <- range(d$x, mu - 1.96 * sm, mu + 1.96 * sm); xr <- xr + c(-.05, .05) * diff(xr); p <- ggplot2::ggplot(d, .aes(x, se))
  if (contours && !is.na(null)) { z <- stats::qnorm(c(.95, .975, .995)); lv <- c("p > 0.10", "0.05 < p < 0.10", "0.01 < p < 0.05", "p < 0.01"); sh <- c("#ffffff", "#e3e3e3", "#cfcfcf", "#b9b9b9"); B <- list(); b <- c(0, z, 1e3)
    for (i in 1:4) for (s in c(-1, 1)) { a <- null + s * b[i] * ss; e <- null + s * b[i + 1] * ss; B[[length(B) + 1]] <- data.frame(se = ss, lo = pmax(pmin(a, e), xr[1]), hi = pmin(pmax(a, e), xr[2]), g = lv[i], w = paste(i, s)) }
    B <- do.call(rbind, B); B$hi <- pmax(B$hi, B$lo); B$g <- factor(B$g, lv); p <- p + ggplot2::geom_ribbon(data = B, .aes(y = se, xmin = lo, xmax = hi, fill = g, group = w), inherit.aes = FALSE, orientation = "y") + ggplot2::scale_fill_manual(values = stats::setNames(sh, lv), name = "Two-sided p", guide = ggplot2::guide_legend(override.aes = list(colour = .col$grey, linewidth = .2))) }
  p <- p + ggplot2::annotate("segment", x = mu, xend = mu + c(-1.96, 1.96) * sm, y = 0, yend = sm, linetype = "dashed", colour = .col$mute, linewidth = .4) + ggplot2::annotate("segment", x = mu, xend = mu, y = 0, yend = sm, colour = .col$mute, linewidth = .4)
  p <- p + (if (!is.null(d$filled) && any(d$filled)) list(ggplot2::geom_point(.aes(shape = filled), size = 2.4, colour = .col$blue, fill = "white", stroke = .8), ggplot2::scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 21), labels = c(`FALSE` = "Observed", `TRUE` = "Imputed"), name = NULL)) else ggplot2::geom_point(size = 2.4, colour = .col$blue))
  if (!is.null(lab)) { o <- abs(d$x - mu) > 1.96 * d$se; if (any(o)) p <- p + ggplot2::geom_text(data = data.frame(x = d$x, se = d$se, lab = lab)[o, ], .aes(label = lab), size = 2.9, vjust = -.9, colour = .col$ink, check_overlap = TRUE) }
  .size(p + ggplot2::scale_y_reverse(name = "Standard error", limits = c(sm, 0), expand = ggplot2::expansion(mult = c(0, .02))) + .xscale(me, NULL, xlab, ggplot2::expansion(0)) + ggplot2::coord_cartesian(xlim = xr) + .thm(grid = "none") + ggplot2::theme(panel.border = ggplot2::element_rect(fill = NA, colour = .col$grey, linewidth = .4)) + ggplot2::labs(title = title, caption = caption), 7, 5.4)
}
utils::globalVariables("filled")
#' @rdname plot_funnel
#' @export
plot_funnel.default <- function(x, contours = TRUE, labels = FALSE, title = "Funnel plot", ...) { .pl(x); es <- x$es; .funnel(data.frame(x = es$.yi, se = es$.sei), .center(x), x$measure, contours, title, .minfo(x$measure)$null, .sc_lab(x$measure), lab = if (labels) es$.study) }
#' @rdname plot_funnel
#' @export
plot_funnel.om_trimfill <- function(x, contours = FALSE, title = "Funnel plot with trim-and-fill", ...) { es <- x$es; .funnel(data.frame(x = es$.yi, se = es$.sei, filled = seq_len(nrow(es)) > x$original$k), x$adjusted$random$est, x$original$measure, contours, title, .minfo(x$original$measure)$null, .sc_lab(x$original$measure), sprintf("%d study(ies) imputed on the %s (%s estimator); the vertical line is the adjusted estimate.", x$k0, x$side, x$estimator)) }
.funnel_nma <- function(x, order = NULL, title = "Comparison-adjusted funnel plot") {
  nd <- x$nd; o <- order %||% c(setdiff(names(sort(.score(x), decreasing = TRUE)), nd$ref), nd$ref); if (!all(nd$trts %in% o)) .stopf("'order' must contain every treatment.")
  p <- .pairs(nd); D <- .direct(nd); f <- match(p$treat1, o) < match(p$treat2, o); mu <- D$te_common[match(paste(p$treat1, p$treat2), paste(D$treat1, D$treat2))]; d <- data.frame(x = ifelse(f, 1, -1) * (p$te - mu), se = p$se, cmp = ifelse(f, paste(p$treat1, "vs", p$treat2), paste(p$treat2, "vs", p$treat1)))
  e <- if (nrow(d) > 2) summary(stats::lm(x ~ se, d, weights = 1 / se^2))$coefficients; list(d = d, egger = e, order = o, n1 = sum(D$k == 1))
}
#' @rdname plot_funnel
#' @export
plot_funnel.om_nma <- function(x, order = NULL, title = "Comparison-adjusted funnel plot", ...) {
  z <- .funnel_nma(x, order); me <- x$measure; p <- .funnel(z$d, 0, me, FALSE, title, 0, paste0("Effect minus comparison-specific pooled effect", if (.minfo(me)$scale == "log") " (ratio, log scale)" else ""), paste0(if (!is.null(z$egger) && nrow(z$egger) == 2) sprintf("Egger-type test: p %s. ", .ptx(z$egger[2, 4])), if (z$n1 > 0) sprintf("%d comparison(s) with a single study lie at zero. ", z$n1), "Orientation: ", paste(z$order, collapse = " > "), "."))
  u <- unique(z$d$cmp); if (length(u) <= 3) { p$layers <- p$layers[-length(p$layers)]; p <- .size(p + ggplot2::geom_point(.aes(colour = cmp), size = 2.4) + ggplot2::scale_colour_manual(values = .col$cat, name = NULL), 7, 5.6) }
  p <- .size(p + ggplot2::theme(plot.caption = ggplot2::element_text(size = 8)), 7, 5.6); p$labels$caption <- paste(strwrap(p$labels$caption, 105), collapse = "\n"); p
}
utils::globalVariables("cmp")
#' @rdname plot_funnel
#' @export
plot_funnel.om_bnma <- plot_funnel.om_nma

#' Diagnostic figures for pairwise meta-analysis
#'
#' * `plot_radial()`: Galbraith plot.
#' * `plot_labbe()`: L'Abbe plot of arm-level risks with the pooled effect as a curve.
#' * `plot_baujat()`: contribution to Q against influence on the pooled estimate.
#' * `plot_influence()`: panels of influence diagnostics.
#' * `plot_qq()`: normal quantile plot of standardised residuals.
#' * `plot_gosh()`: heterogeneity against effect over all subsets of studies.
#' * `plot_drapery()`: p-value functions of the studies and the pooled estimate.
#' * `plot_doi()`: Doi plot with the LFK index.
#' * `plot_tau2()`: profile likelihood of tau-squared.
#' * `plot_bubble()`: meta-regression bubble plot.
#'
#' @param fit A fit from [ma()].
#' @param x Result of [gosh_ma()], or a fit from [ma()].
#' @param highlight For `plot_gosh()`, a study whose subsets are highlighted.
#' @param mod For `plot_bubble()`, the numeric moderator on the x axis. Other moderators are held at their mean or
#'   first level.
#' @param labels Label studies?
#' @return A ggplot.
#' @references Baujat B et al. Stat Med 2002;21:2641-2652. Rücker G, Schwarzer G. Res Synth Methods 2021;12:2-13.
#' @examples
#' es <- es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
#' fit <- ma(es)
#' plot_radial(fit)
#' plot_labbe(fit)
#' plot_baujat(fit)
#' plot_influence(fit)
#' plot_qq(fit)
#' plot_gosh(gosh_ma(fit, max_subsets = 1000))
#' plot_drapery(fit)
#' plot_doi(fit)
#' plot_tau2(fit)
#' plot_bubble(ma(es, mods = ~ latitude), "latitude")
#' @name ma_figures
NULL

#' @rdname ma_figures
#' @export
plot_radial <- function(fit) {
  .pl(fit); y <- fit$es$.yi; s <- sqrt(fit$es$.sei^2 + (if (.is_bayes(fit) || fit$opt$method == "FE") 0 else fit$tau2)); b <- .center(fit); d <- data.frame(x = 1 / s, y = y / s, lab = fit$es$.study); m <- max(d$x) * 1.05
  .size(ggplot2::ggplot(d, .aes(x, y)) + ggplot2::annotate("polygon", x = c(0, m, m, 0), y = c(-1.96, b * m - 1.96, b * m + 1.96, 1.96), fill = .col$light, alpha = .5) + ggplot2::annotate("segment", x = 0, xend = m, y = 0, yend = b * m, colour = .col$blue, linewidth = .7) + ggplot2::geom_hline(yintercept = 0, colour = .col$grey, linewidth = .3) + ggplot2::geom_point(size = 2.3, colour = .col$ink) + .lab_out(d, abs(d$y - b * d$x) > 1.96) +
    ggplot2::scale_x_continuous(limits = c(0, m), expand = ggplot2::expansion(mult = c(0, .02))) + ggplot2::labs(title = "Radial (Galbraith) plot", x = "Inverse standard error (including tau\u00b2)", y = "Standardised effect (z)", caption = "Slope: pooled estimate on the analysis scale; band: \u00b11.96.") + .thm(), 6.5, 5)
}
#' @rdname ma_figures
#' @export
plot_labbe <- function(fit) {
  .pl(fit); me <- fit$measure; d <- .raw_arms(fit$es, .minfo(me)$type); if (is.null(d) || !"n1" %in% names(d)) .stopf("The L'Abbe plot needs events and sample sizes for both arms."); b <- .center(fit); z <- data.frame(x = d$e2 / d$n2, y = d$e1 / d$n1, n = d$n1 + d$n2); m <- min(1, max(z$x, z$y) * 1.1); q <- seq(1e-4, m, length.out = 200)
  g <- switch(me, OR = , PETO = stats::plogis(stats::qlogis(q) + b), RR = q * exp(b), RD = q + b, ASD = sin(pmin(pmax(asin(sqrt(q)) + b, 0), pi / 2))^2); C <- data.frame(x = q, y = g)[g >= 0 & g <= m, ]
  .size(ggplot2::ggplot(z, .aes(x, y)) + ggplot2::annotate("segment", x = 0, y = 0, xend = m, yend = m, linetype = "dashed", colour = .col$mute, linewidth = .4) + ggplot2::geom_line(data = C, colour = .col$blue, linewidth = .8) + ggplot2::geom_point(.aes(size = n), shape = 21, fill = .col$light, colour = .col$blue, stroke = .7, alpha = .85) + ggplot2::scale_size_area(max_size = 11, guide = "none") + ggplot2::coord_equal(xlim = c(0, m), ylim = c(0, m)) +
    ggplot2::labs(title = "L'Abb\u00e9 plot", x = paste("Risk,", fit$labels[2]), y = paste("Risk,", fit$labels[1]), caption = sprintf("Solid line: pooled %s. Dashed line: no difference. Area is proportional to sample size.", .minfo(me)$abbr)) + .thm(), 6, 6.2)
}
#' @rdname ma_figures
#' @export
plot_baujat <- function(fit) {
  .pl(fit); y <- fit$es$.yi; w <- 1 / fit$es$.sei^2; mu <- sum(w * y) / sum(w); inf <- vapply(seq_along(y), function(i) { m <- sum(w[-i] * y[-i]) / sum(w[-i]); (mu - m)^2 * sum(w[-i]) }, 1); d <- data.frame(x = w * (y - mu)^2, y = inf, lab = fit$es$.study); o <- rank(-(d$x / max(d$x, 1e-9) + d$y / max(d$y, 1e-9)), ties.method = "first") <= 4
  .size(ggplot2::ggplot(d, .aes(x, y)) + ggplot2::geom_point(size = 2.4, colour = .col$blue) + .lab_out(d, o) + ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(.05, .15))) + ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(.05, .12))) + ggplot2::labs(title = "Baujat plot", x = "Contribution to Cochran's Q", y = "Influence on the common-effect estimate") + .thm(), 6.5, 5)
}
#' @rdname ma_figures
#' @export
plot_influence <- function(fit) {
  d <- influence_ma(fit); k <- nrow(d); p <- ncol(fit$X); v <- c(rstudent = "Studentised residual", dffits = "DFFITS", cook = "Cook's distance", cov_ratio = "Covariance ratio", tau2_del = "tau\u00b2 without study", Q_del = "Q without study", hat = "Hat value", weight = "Weight (%)"); L <- do.call(rbind, lapply(names(v), function(n) data.frame(study = factor(d$study, rev(d$study)), x = d[[n]], what = v[[n]], influential = d$influential))); L$what <- factor(L$what, v)
  R <- data.frame(what = factor(v[c("rstudent", "rstudent", "dffits", "dffits", "cook", "cov_ratio", "hat", "tau2_del")], v), x = c(-1.96, 1.96, c(-3, 3) * sqrt(p / (k - p)), stats::qchisq(.5, p), 1, 3 * p / k, fit$tau2))
  .size(ggplot2::ggplot(L, .aes(x, study)) + ggplot2::geom_vline(data = R, .aes(xintercept = x), linetype = "dashed", colour = .col$mute, linewidth = .35) + ggplot2::geom_point(.aes(colour = influential, shape = influential), size = 2) + ggplot2::facet_wrap(~what, nrow = 2, scales = "free_x") + ggplot2::scale_colour_manual(values = c(`FALSE` = .col$blue, `TRUE` = .col$red), labels = c(`FALSE` = "Not flagged", `TRUE` = "Influential"), name = NULL, drop = FALSE) + ggplot2::scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17), labels = c(`FALSE` = "Not flagged", `TRUE` = "Influential"), name = NULL, drop = FALSE) +
    ggplot2::scale_x_continuous(n.breaks = 4) + ggplot2::labs(title = "Influence diagnostics", x = NULL, y = NULL) + .thm(10) + ggplot2::theme(panel.spacing = ggplot2::unit(14, "pt")), 10, max(5, 2.4 + .36 * k))
}
#' @rdname ma_figures
#' @export
plot_qq <- function(fit) {
  .need_ma(fit); if (fit$k < 3) .stopf("The normal quantile plot needs at least 3 studies."); y <- fit$es$.yi; v <- fit$es$.sei^2; f <- .wls(y, v, fit$X, fit$tau2); h <- rowSums((fit$X %*% f$vcov) * fit$X); r <- sort(f$resid / sqrt(v + fit$tau2 - h)); k <- length(r); q <- stats::qnorm(stats::ppoints(k)); S <- .with_seed(1, matrix(stats::rnorm(1000 * k), k)); S <- apply(S, 2, sort); B <- data.frame(x = q, lo = apply(S, 1, .quant, .025), hi = apply(S, 1, .quant, .975))
  .size(ggplot2::ggplot(data.frame(x = q, y = r), .aes(x, y)) + ggplot2::geom_ribbon(data = B, .aes(x = x, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = .col$light, alpha = .5) + ggplot2::geom_abline(slope = 1, intercept = 0, colour = .col$blue, linewidth = .6) + ggplot2::geom_point(size = 2.2, colour = .col$ink) + ggplot2::labs(title = "Normal quantile plot", x = "Theoretical quantile", y = "Standardised residual", caption = "Band: pointwise 95% simulation envelope.") + .thm(), 5.5, 5)
}
#' @rdname ma_figures
#' @export
plot_gosh <- function(x, highlight = NULL) {
  if (inherits(x, "om_ma")) x <- gosh_ma(x); fit <- attr(x, "fit"); M <- attr(x, "incl"); d <- data.frame(x = x$est, y = 100 * x$I2); if (nrow(d) > 1.5e4) { i <- seq(1, nrow(d), length.out = 1.5e4); d <- d[i, ]; M <- M[i, , drop = FALSE] }
  p <- ggplot2::ggplot(d, .aes(x, y)); if (is.null(highlight)) p <- p + ggplot2::geom_point(size = .6, alpha = .15, colour = .col$blue) else { if (!highlight %in% colnames(M)) .stopf("Unknown study '%s'.", highlight); d$h <- M[, highlight]; p <- ggplot2::ggplot(d, .aes(x, y, colour = h)) + ggplot2::geom_point(size = .6, alpha = .25) + ggplot2::scale_colour_manual(values = c(`TRUE` = .col$orange, `FALSE` = .col$blue), labels = c(`TRUE` = paste("with", highlight), `FALSE` = paste("without", highlight)), name = NULL, guide = ggplot2::guide_legend(override.aes = list(alpha = 1, size = 2.5))) }
  .size(p + .xscale(fit$measure, name = paste("Common-effect", .sc_lab(fit$measure))) + ggplot2::scale_y_continuous(limits = c(0, 100)) + ggplot2::labs(title = "GOSH plot", y = "I\u00b2 (%)", caption = sprintf("%s subsets of the %d studies.", format(nrow(x), big.mark = ","), fit$k)) + .thm(), 6.5, 5.2)
}
#' @rdname ma_figures
#' @export
plot_drapery <- function(fit) {
  .pl(fit); .need_ma(fit); y <- fit$es$.yi; s <- fit$es$.sei; r <- range(y - 2 * s, y + 2 * s); g <- seq(r[1], r[2], length.out = 400); pf <- function(b, se, df = Inf) 2 * (if (is.finite(df)) stats::pt(-abs((g - b) / se), df) else stats::pnorm(-abs((g - b) / se)))
  S <- do.call(rbind, lapply(seq_along(y), function(i) data.frame(x = g, y = pf(y[i], s[i]), g = i))); P <- rbind(data.frame(x = g, y = pf(fit$common$est, fit$common$se), what = "Common effect"), data.frame(x = g, y = pf(fit$random$est, fit$random$se, fit$random$df), what = "Random effects"), if (!anyNA(fit$pred)) data.frame(x = g, y = pf(fit$random$est, sqrt(fit$tau2 + fit$random$se^2), if (fit$opt$pred_df == "k-1") fit$k - 1 else fit$k - 2), what = "Prediction"))
  P$what <- factor(P$what, c("Common effect", "Random effects", "Prediction")); .size(ggplot2::ggplot() + ggplot2::geom_line(data = S, .aes(x, y, group = g), colour = .col$grey, linewidth = .3) + ggplot2::geom_hline(yintercept = .05, linetype = "dotted", colour = .col$mute) + ggplot2::geom_line(data = P, .aes(x, y, colour = what, linetype = what), linewidth = .9) + ggplot2::scale_colour_manual(values = .col$cat[c(3, 1, 2)], name = NULL, drop = FALSE) + ggplot2::scale_linetype_manual(values = c("solid", "solid", "longdash"), name = NULL, drop = FALSE) +
    .xscale(fit$measure, name = .sc_lab(fit$measure)) + ggplot2::scale_y_continuous(limits = c(0, 1), breaks = c(0, .05, .25, .5, .75, 1)) + ggplot2::labs(title = "Drapery plot", y = "p-value", caption = "Grey: individual studies. Dotted line: p = 0.05.") + .thm(), 7, 5)
}
#' @rdname ma_figures
#' @export
plot_doi <- function(fit) {
  .pl(fit); if (fit$k < 3) .stopf("The Doi plot needs at least 3 studies."); z <- .doi(fit); d <- data.frame(x = fit$es$.yi, y = abs(z$z)); d <- d[order(d$x), ]; a <- abs(z$lfk); .size(ggplot2::ggplot(d, .aes(x, y)) + ggplot2::geom_vline(xintercept = d$x[which.min(d$y)], linetype = "dashed", colour = .col$mute, linewidth = .4) + ggplot2::geom_line(colour = .col$blue, linewidth = .7) + ggplot2::geom_point(size = 2.3, colour = .col$blue) + ggplot2::scale_y_reverse() + .xscale(fit$measure, name = .sc_lab(fit$measure)) +
    ggplot2::labs(title = "Doi plot", y = "|z|", caption = sprintf("LFK index = %.2f (%s).", z$lfk, if (a <= 1) "no asymmetry" else if (a <= 2) "minor asymmetry" else "major asymmetry")) + .thm(), 6.5, 5)
}
#' @rdname ma_figures
#' @export
plot_tau2 <- function(fit) {
  .need_ma(fit); y <- fit$es$.yi; v <- fit$es$.sei^2; X <- fit$X; k <- length(y); t0 <- .tau2_est(y, v, X, "REML"); hi <- max(.tau2_ci(y, v, X)[2], 4 * t0, stats::median(v), na.rm = TRUE); ll <- function(t) { f <- .wls(y, v, X, t); -0.5 * (sum(log(v + t)) + f$Q + as.numeric(determinant(t(X * f$w) %*% X)$modulus)) }; g <- seq(0, hi, length.out = 300); L <- vapply(g, ll, 1) - ll(t0); g <- g[L > -8]; L <- L[L > -8]
  .size(ggplot2::ggplot(data.frame(x = g, y = L), .aes(x, y)) + ggplot2::geom_hline(yintercept = -stats::qchisq(.95, 1) / 2, linetype = "dashed", colour = .col$mute, linewidth = .4) + ggplot2::geom_line(colour = .col$blue, linewidth = .8) + ggplot2::geom_vline(xintercept = t0, colour = .col$mute, linewidth = .4) + ggplot2::labs(title = "Profile likelihood of the between-study variance", x = "tau\u00b2", y = "Restricted log-likelihood ratio", caption = sprintf("REML estimate: %s. Values above the dashed line form the 95%% likelihood interval.", .fmt(t0, 3))) + .thm(), 6.5, 4.6)
}
#' @rdname ma_figures
#' @export
plot_bubble <- function(fit, mod = NULL, labels = FALSE) {
  if (!inherits(fit, "om_ma") || is.null(fit$mods)) .stopf("plot_bubble() needs a fit from ma() with moderators."); D <- as.data.frame(fit$es); class(D) <- "data.frame"; vs <- all.vars(fit$mods); mod <- mod %||% vs[vapply(vs, function(z) is.numeric(D[[z]]), TRUE)][1]; if (is.na(mod) || !is.numeric(D[[mod]])) .stopf("'mod' must be a numeric moderator."); nw <- D[rep(1, 100), vs, drop = FALSE]
  for (z in vs) nw[[z]] <- if (z == mod) seq(min(D[[z]]), max(D[[z]]), length.out = 100) else if (is.numeric(D[[z]])) mean(D[[z]]) else sort(unique(as.character(D[[z]])))[1]
  P <- stats::predict(fit, nw, transform = FALSE); P$x <- nw[[mod]]; d <- data.frame(x = D[[mod]], y = D$.yi, w = fit$w_random, lab = D$.study); r <- .minfo(fit$measure)$scale == "log"
  p <- ggplot2::ggplot(d, .aes(x, y)) + ggplot2::geom_ribbon(data = P, .aes(x = x, ymin = pred_lower, ymax = pred_upper), inherit.aes = FALSE, fill = "#f2f2f2") + ggplot2::geom_ribbon(data = P, .aes(x = x, ymin = lower, ymax = upper), inherit.aes = FALSE, fill = .col$light, alpha = .8) + ggplot2::geom_line(data = P, .aes(x = x, y = est), inherit.aes = FALSE, colour = .col$blue, linewidth = .8) + ggplot2::geom_point(.aes(size = w), shape = 21, fill = "white", colour = .col$ink, stroke = .7) + ggplot2::scale_size_area(max_size = 8, guide = "none")
  if (!is.na(.minfo(fit$measure)$null)) p <- p + ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = .col$mute, linewidth = .35); if (labels) p <- p + ggplot2::geom_text(.aes(label = lab), size = 2.8, hjust = "inward", vjust = -1.3, check_overlap = TRUE)
  if (r) p <- p + ggplot2::scale_y_continuous(breaks = function(l) .breaks(l, TRUE), labels = function(b) .num(exp(b))); cf <- fit$random[rownames(fit$random) == mod, ]
  .size(p + ggplot2::labs(title = "Meta-regression", x = mod, y = .sc_lab(fit$measure), caption = paste0(if (nrow(cf)) sprintf("Slope = %s, p %s. ", .fmt(cf$est, 4), .ptx(cf$p)), "Blue band: confidence interval; grey band: prediction interval.")) + .thm(), 6.8, 5)
}
utils::globalVariables(c("pred_lower", "pred_upper"))

# Bayesian -----------------------------------------------------------------------------------------------

#' Posterior and sampler figures
#'
#' `plot_posterior()` shows posterior densities with the median and credible interval, together with the prior for tau.
#' `plot_trace()` and `plot_acf()` are sampler diagnostics. `plot_leverage()` shows leverage against the square root of the residual deviance,
#' with parabolas of constant contribution to the DIC.
#'
#' @param fit A fit from [ma_bayes()] or [nma_bayes()].
#' @param max_par Maximum number of parameters shown.
#' @return A ggplot.
#' @references Dias S et al. NICE DSU Technical Support Document 2, 2011 (updated 2016).
#' @examples
#' es <- es_calc(warfarin, "IRR", study = study, e1 = e1, t1 = t1, e2 = e2, t2 = t2)
#' fit <- ma_bayes(es)
#' plot_posterior(fit)
#' plot_trace(fit)
#' plot_acf(fit)
#' plot_leverage(fit)
#' @name bayes_figures
NULL
#' @rdname bayes_figures
#' @export
plot_posterior <- function(fit, max_par = 12) {
  if (!.is_bayes(fit)) .stopf("'fit' must be Bayesian."); P <- .par_draws(fit); r <- .meas(fit)$scale == "log" && is.null(fit$reg) && is.null(fit$mods); if (.is_nma(fit)) colnames(P) <- sub("^d\\[(.*)\\]$", paste0("\\1 vs ", fit$ref), colnames(P)); eff <- colnames(P) != "tau"
  if (inherits(fit, "om_bma") && is.null(fit$mods)) { nm <- paste("Pooled", if (r) paste("log", .meas(fit)$abbr) else .meas(fit)$abbr); if (.meas(fit)$scale %in% c("logit", "tanh")) P[, 1] <- .b(P[, 1], fit); colnames(P)[1] <- nm; if (!is.null(fit$draws$pred)) { P <- cbind(P[, 1, drop = FALSE], Predicted = .b2(fit$draws$pred, fit), P[, -1, drop = FALSE]); colnames(P)[2] <- "Effect in a new study" } } else if (r) colnames(P)[eff] <- paste0(colnames(P)[eff], " (log ", .meas(fit)$abbr, ")")
  colnames(P)[colnames(P) == "tau"] <- "tau"; if (ncol(P) > max_par) P <- P[, c(seq_len(max_par - 1), ncol(P))]; q <- (1 - fit$opt$level) / 2
  D <- list(); I <- list(); for (n in colnames(P)) { v <- P[, n]; lim <- .quant(v, c(.001, .999)); z <- if (n == "tau") { u <- stats::density(c(v, -v), n = 1024); k <- u$x >= 0 & u$x <= lim[2]; data.frame(x = u$x[k], y = 2 * u$y[k]) } else { u <- stats::density(v, from = lim[1], to = lim[2]); data.frame(x = u$x, y = u$y) }; z$what <- n; D[[n]] <- z; s <- .quant(v, c(q, .5, 1 - q)); I[[n]] <- data.frame(what = n, lo = s[1], est = s[2], hi = s[3], txt = .fmt_ci(s[2], s[1], s[3])) }
  D <- do.call(rbind, D); I <- do.call(rbind, I); lv <- colnames(P); D$what <- factor(D$what, lv); I$what <- factor(I$what, lv); A <- merge(D, I[c("what", "lo", "hi")], by = "what"); A <- A[A$x >= A$lo & A$x <= A$hi, ]; Pr <- NULL; if (fit$model == "random") { g <- seq(1e-3, max(D$x[D$what == "tau"]), length.out = 200); Pr <- data.frame(x = g, y = exp(fit$prior_tau$logd(g)), what = factor("tau", lv)); Pr$y <- pmin(Pr$y, 1.2 * max(D$y[D$what == "tau"])) }
  p <- ggplot2::ggplot(D, .aes(x, y)) + ggplot2::geom_area(data = A, .aes(x, y), fill = .col$light) + ggplot2::geom_line(colour = .col$blue, linewidth = .7) + ggplot2::geom_vline(data = I, .aes(xintercept = est), colour = .col$ink, linewidth = .4) + ggplot2::geom_text(data = I, .aes(x = Inf, y = Inf, label = txt), hjust = 1.02, vjust = 1.4, size = 3, colour = .col$ink)
  if (!is.null(Pr)) p <- p + ggplot2::geom_line(data = Pr, linetype = "dashed", colour = .col$orange, linewidth = .6); n <- length(lv); nc <- if (n <= 4) min(n, 2) else 3
  .size(p + ggplot2::facet_wrap(~what, scales = "free", ncol = nc) + ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, .22))) + ggplot2::labs(title = "Posterior distributions", x = NULL, y = "Density", caption = paste0("Shaded: ", .ci_word(fit), "; line: median.", if (!is.null(Pr)) " Dashed orange: prior for tau.")) + .thm(10, "x") + ggplot2::theme(axis.text.y = ggplot2::element_blank()), 3.4 * nc + .6, 2.1 * ceiling(n / nc) + 1)
}
.b2 <- function(v, fit) if (.meas(fit)$scale %in% c("logit", "tanh")) .b(v, fit) else v
#' @rdname bayes_figures
#' @export
plot_trace <- function(fit, max_par = 9) {
  if (!.is_bayes(fit)) .stopf("'fit' must be Bayesian."); P <- .par_draws(fit); if (ncol(P) > max_par) P <- P[, c(seq_len(max_par - 1), ncol(P))]; ch <- fit$chains %||% 1; n <- nrow(P) / ch; th <- seq(1, n, length.out = min(n, 1000)); D <- do.call(rbind, lapply(colnames(P), function(v) do.call(rbind, lapply(seq_len(ch), function(k) data.frame(x = th, y = P[(k - 1) * n + th, v], chain = factor(k), what = v))))); D$what <- factor(D$what, colnames(P)); np <- ncol(P); nc <- if (np <= 3) 1 else if (np <= 6) 2 else 3
  .size(ggplot2::ggplot(D, .aes(x, y, colour = chain)) + ggplot2::geom_line(linewidth = .2, alpha = .75) + ggplot2::facet_wrap(~what, scales = "free_y", ncol = nc) + ggplot2::scale_colour_manual(values = .col$cat[rep_len(1:8, ch)], name = "Chain", guide = if (ch > 1) ggplot2::guide_legend(override.aes = list(linewidth = 1)) else "none") + ggplot2::labs(title = "Trace plots", x = "Iteration", y = NULL, caption = if (is.null(fit$chains)) "Independent draws from the posterior.") + .thm(10), 3.2 * nc + 2, 1.5 * ceiling(np / nc) + 1.4)
}
#' @rdname bayes_figures
#' @export
plot_acf <- function(fit, max_par = 9) {
  if (!.is_bayes(fit)) .stopf("'fit' must be Bayesian."); P <- .par_draws(fit); if (ncol(P) > max_par) P <- P[, c(seq_len(max_par - 1), ncol(P))]; ch <- fit$chains %||% 1; D <- do.call(rbind, lapply(colnames(P), function(v) { m <- matrix(P[, v], ncol = ch); a <- rowMeans(apply(m, 2, function(z) stats::acf(z, 30, plot = FALSE)$acf[, 1, 1])); data.frame(lag = 0:30, y = a, what = v) })); D$what <- factor(D$what, colnames(P)); np <- ncol(P); nc <- min(3, np)
  .size(ggplot2::ggplot(D, .aes(lag, y)) + ggplot2::geom_hline(yintercept = 0, colour = .col$grey, linewidth = .3) + ggplot2::geom_segment(.aes(xend = lag, yend = 0), colour = .col$blue, linewidth = .9) + ggplot2::facet_wrap(~what, ncol = nc) + ggplot2::labs(title = "Autocorrelation", x = "Lag", y = "Autocorrelation (mean over chains)") + .thm(10), 2.8 * nc + .8, 1.8 * ceiling(np / nc) + 1)
}
#' @rdname bayes_figures
#' @export
plot_leverage <- function(fit) {
  if (!.is_bayes(fit)) .stopf("'fit' must be Bayesian."); d <- fit$dev; d$x <- sqrt(d$dev); d$y <- d$leverage; d$lab <- if (all(is.na(d$treatment))) d$study else paste0(d$study, ", ", d$treatment); m <- max(2.2, d$x) * 1.05; C <- do.call(rbind, lapply(1:4, function(c) { x <- seq(0, m, length.out = 100); data.frame(x = x, y = c - x^2, level = factor(c)) })); C <- C[C$y >= 0, ]
  .size(ggplot2::ggplot(d, .aes(x, y)) + ggplot2::geom_line(data = C, .aes(group = level), colour = .col$grey, linewidth = .4) + ggplot2::geom_text(data = C[!duplicated(C$level), ], .aes(label = paste("DIC", level)), colour = .col$mute, size = 2.8, hjust = 0, vjust = -.4) + ggplot2::geom_point(size = 2, colour = .col$blue, alpha = .8) + .lab_out(d, d$dev + d$leverage > 3) + ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(.02, .1))) + ggplot2::labs(title = "Leverage plot", x = "Square root of the residual deviance", y = "Leverage", caption = "Points beyond the line labelled DIC 3 contribute poorly to model fit.") + .thm(), 6.5, 5.2)
}
