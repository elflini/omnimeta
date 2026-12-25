#' Risk-of-bias figures
#'
#' @param data Data frame with a study column followed by one column per domain. Judgements may be `"Low"`,
#'   `"Some concerns"`, `"Unclear"`, `"Moderate"`, `"High"`, `"Serious"`, `"Critical"` or `"No information"`; the initials
#'   L, S, U, M, H, C and NI also work.
#' @param study Name of the study column.
#' @param domains Optional labels of the domains, in column order.
#' @param weights For the summary, optional study weights (e.g. from [ma()]).
#' @return A ggplot.
#' @examples
#' plot_rob_traffic(rob_example)
#' plot_rob_summary(rob_example)
#' @export
plot_rob_traffic <- function(data, study = names(data)[1], domains = NULL) {
  dm <- setdiff(names(data), study); lb <- domains %||% dm; d <- do.call(rbind, lapply(seq_along(dm), function(j) data.frame(y = as.character(data[[study]]), x = lb[j], val = .rob_fix(data[[dm[j]]])))); d$x <- factor(d$x, lb); d$y <- factor(d$y, rev(unique(as.character(data[[study]])))); d$lab <- .rob_sym[d$val]; k <- nrow(data)
  .size(ggplot2::ggplot(d, .aes(x, y)) + ggplot2::geom_tile(fill = "white", colour = .col$grid, linewidth = .4) + ggplot2::geom_point(.aes(fill = val), shape = 21, size = 6.2, colour = "white") + ggplot2::geom_text(.aes(label = lab), colour = "white", fontface = "bold", size = 3.8) + .rob_scale(d$val) + ggplot2::scale_x_discrete(position = "top", expand = c(0, 0)) + ggplot2::scale_y_discrete(expand = c(0, 0)) + ggplot2::labs(title = "Risk of bias by study", x = NULL, y = NULL) + .thm(11, "none"), .62 * length(lb) + 3.4, .33 * k + 1.7)
}
#' @rdname plot_rob_traffic
#' @export
plot_rob_summary <- function(data, study = names(data)[1], domains = NULL, weights = NULL) {
  dm <- setdiff(names(data), study); lb <- domains %||% dm; w <- weights %||% rep(1, nrow(data)); if (length(w) != nrow(data)) .stopf("'weights' must have one value per study."); d <- do.call(rbind, lapply(seq_along(dm), function(j) { v <- .rob_fix(data[[dm[j]]]); t <- tapply(w, v, sum) / sum(w); data.frame(y = lb[j], grp = names(t), val = 100 * as.numeric(t)) })); d$y <- factor(d$y, rev(lb)); u <- names(.rob_col)[names(.rob_col) %in% d$grp]; d$grp <- factor(d$grp, rev(u))
  .size(ggplot2::ggplot(d, .aes(val, y, fill = grp)) + ggplot2::geom_col(width = .66, colour = "white", linewidth = .6) + ggplot2::geom_text(.aes(label = ifelse(val >= 7, sprintf("%.0f%%", val), "")), position = ggplot2::position_stack(vjust = .5), size = 3.1, colour = .col$ink) + .rob_scale(u) + ggplot2::scale_x_continuous(expand = c(0, 0), limits = c(0, 100.01)) + ggplot2::labs(title = "Risk of bias by domain", x = if (is.null(weights)) "Percentage of studies" else "Percentage of weight", y = NULL) + .thm(11, "none"), 7, .36 * length(lb) + 1.8)
}

#' PRISMA 2020 flow diagram
#'
#' @param databases,registers Records identified.
#' @param duplicates,automation,other_removed Records removed before screening.
#' @param screened,excluded Records screened and excluded.
#' @param sought,not_retrieved Reports sought and not retrieved.
#' @param assessed Reports assessed for eligibility.
#' @param reasons Named vector of exclusion reasons with counts.
#' @param studies,reports Studies and reports included.
#' @param quantitative Optional number of studies in the meta-analysis.
#' @return A ggplot. Counts that do not add up trigger a warning.
#' @references Page MJ et al. BMJ 2021;372:n71.
#' @examples
#' plot_prisma(databases = 1240, registers = 60, duplicates = 300, screened = 1000, excluded = 900,
#'             sought = 100, not_retrieved = 5, assessed = 95,
#'             reasons = c("Wrong population" = 40, "No comparator" = 30), studies = 25)
#' @export
plot_prisma <- function(databases, registers = 0, duplicates = 0, automation = 0, other_removed = 0, screened, excluded, sought, not_retrieved = 0, assessed, reasons = NULL, studies, reports = studies, quantitative = NULL) {
  f <- function(n) format(n, big.mark = ",", trim = TRUE); chk <- function(a, b, m) if (a != b) .warnf("PRISMA counts do not add up: %s (%s vs %s).", m, f(a), f(b)); chk(databases + registers - duplicates - automation - other_removed, screened, "identified minus removed should equal screened"); chk(screened - excluded, sought, "screened minus excluded should equal sought"); chk(sought - not_retrieved, assessed, "sought minus not retrieved should equal assessed"); if (length(reasons)) chk(assessed - sum(reasons), reports, "assessed minus excluded should equal included reports")
  rs <- if (length(reasons)) paste0("\n", paste0("  ", names(reasons), " (n = ", f(reasons), ")", collapse = "\n")) else ""; L <- list(c(0, sprintf("Records identified from:\n  Databases (n = %s)\n  Registers (n = %s)", f(databases), f(registers))), c(1, sprintf("Records removed before screening:\n  Duplicates (n = %s)\n  Marked ineligible by automation tools (n = %s)\n  Other reasons (n = %s)", f(duplicates), f(automation), f(other_removed))), c(0, sprintf("Records screened (n = %s)", f(screened))), c(1, sprintf("Records excluded (n = %s)", f(excluded))), c(0, sprintf("Reports sought for retrieval (n = %s)", f(sought))), c(1, sprintf("Reports not retrieved (n = %s)", f(not_retrieved))),
    c(0, sprintf("Reports assessed for eligibility (n = %s)", f(assessed))), c(1, paste0("Reports excluded:", if (nzchar(rs)) rs else sprintf(" (n = %s)", f(assessed - reports)))), c(0, paste0(sprintf("Studies included in review (n = %s)\nReports of included studies (n = %s)", f(studies), f(reports)), if (!is.null(quantitative)) sprintf("\nStudies in meta-analysis (n = %s)", f(quantitative)))))
  nl <- vapply(L, function(z) length(strsplit(z[2], "\n")[[1]]), 1L); rw <- c(1, 1, 2, 2, 3, 3, 4, 4, 5); h <- tapply(nl, rw, max) * .23 + .28; top <- -c(0, cumsum(h + .42))[1:5]; B <- data.frame(side = as.numeric(vapply(L, `[`, "", 1)), lab = vapply(L, `[`, "", 2), rw = rw); B$h <- nl * .23 + .28; B$xmin <- ifelse(B$side == 0, .55, 4.55); B$xmax <- B$xmin + ifelse(B$side == 0, 3.5, 3.9); B$mid <- top[rw] - h[rw] / 2; B$ymin <- B$mid - B$h / 2; B$ymax <- B$mid + B$h / 2; M <- B[B$side == 0, ]; S <- B[B$side == 1, ]; ar <- ggplot2::arrow(length = ggplot2::unit(.08, "inches"), type = "closed")
  st <- data.frame(ymin = c(B$ymin[1], min(B$ymin[B$rw == 4]), M$ymin[5]), ymax = c(max(B$ymax[1:2]), M$ymax[2], M$ymax[5]), lab = c("Identification", "Screening", "Included")); st$ymin[1] <- min(B$ymin[1:2]); bot <- min(B$ymin) - .1
  p <- ggplot2::ggplot() + ggplot2::geom_rect(data = st, .aes(xmin = 0, xmax = .3, ymin = ymin, ymax = ymax), fill = .col$light) + ggplot2::geom_text(data = st, .aes(x = .15, y = (ymin + ymax) / 2, label = lab), angle = 90, size = 3.2, fontface = "bold", colour = .col$ink) + ggplot2::geom_segment(data = data.frame(y = M$ymin[1:4], yend = M$ymax[2:5]), .aes(x = 2.3, xend = 2.3, y = y, yend = yend), arrow = ar, linewidth = .4) + ggplot2::geom_segment(data = S, .aes(x = 4.05, xend = xmin, y = mid, yend = mid), arrow = ar, linewidth = .4) + ggplot2::geom_rect(data = B, .aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = "white", colour = .col$ink, linewidth = .4) + ggplot2::geom_text(data = B, .aes(x = xmin + .12, y = mid, label = lab), hjust = 0, size = 3.15, lineheight = 1.05, colour = .col$ink)
  .size(p + ggplot2::scale_x_continuous(limits = c(-.05, 8.5), expand = c(0, 0)) + ggplot2::scale_y_continuous(limits = c(bot, max(B$ymax) + .1), expand = c(0, 0)) + ggplot2::theme_void() + ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA), plot.margin = ggplot2::margin(8, 8, 8, 8)), 8.4, max(B$ymax) - bot + .4)
}
utils::globalVariables(c("mid"))

#' Diagnostic accuracy figures
#'
#' `plot_sroc()` draws study estimates, the summary point with confidence and prediction regions, and the SROC curve.
#' `plot_fagan()` is a nomogram linking pre-test and post-test probability.
#'
#' @param x Result of [ma_dta()].
#' @param prior Pre-test probability.
#' @return A ggplot.
#' @examples
#' fit <- ma_dta(dvt, tp, fp, fn, tn, study)
#' plot_sroc(fit)
#' plot_fagan(fit, prior = 0.2)
#' plot_forest(fit)
#' @export
plot_sroc <- function(x) {
  .need_obj(x, "om_dta", "x")
  el <- function(S, c2) { t <- seq(0, 2 * pi, length.out = 200); z <- sweep(cbind(cos(t), sin(t)) %*% chol(S) * sqrt(c2), 2, x$mu, "+"); data.frame(x = stats::plogis(z[, 2]), y = stats::plogis(z[, 1])) }; c2 <- 2 * stats::qf(x$opt$level, 2, x$k - 2); d <- x$data; P <- data.frame(x = d$fp / (d$fp + d$tn), y = d$tp / (d$tp + d$fn), n = d$tp + d$fp + d$fn + d$tn); r <- range(P$x); g <- seq(max(.001, r[1]), max(r[2], .05), length.out = 200); lv <- c("Confidence region", "Prediction region"); E <- rbind(cbind(el(x$vcov, c2), what = lv[1]), cbind(el(x$vcov + x$Sigma, c2), what = lv[2]))
  .size(ggplot2::ggplot() + ggplot2::geom_point(data = P, .aes(x, y, size = n), shape = 21, fill = .col$light, colour = .col$blue, alpha = .8) + ggplot2::scale_size_area(max_size = 7, guide = "none") + ggplot2::geom_line(data = data.frame(x = g, y = stats::plogis(x$sroc(stats::qlogis(g)))), .aes(x, y), colour = .col$ink, linewidth = .8) + ggplot2::geom_path(data = E, .aes(x, y, linetype = what), colour = .col$orange, linewidth = .6) + ggplot2::scale_linetype_manual(values = stats::setNames(c("solid", "dashed"), lv), name = NULL) + ggplot2::annotate("point", x = 1 - x$spec[[1]], y = x$sens[[1]], size = 3.4, shape = 18, colour = .col$orange) +
    ggplot2::coord_equal(xlim = c(-.02, 1.02), ylim = c(-.02, 1.02), expand = FALSE) + ggplot2::labs(title = "Summary ROC", x = "1 - specificity", y = "Sensitivity", caption = sprintf("Diamond: summary point (sensitivity %.2f, specificity %.2f). AUC = %.2f.", x$sens[1], x$spec[1], x$auc)) + .thm() + ggplot2::theme(panel.border = ggplot2::element_rect(fill = NA, colour = .col$grey), plot.margin = ggplot2::margin(8, 18, 8, 8)), 6.2, 6.8)
}
#' @rdname plot_sroc
#' @export
plot_fagan <- function(x, prior = 0.5) {
  .need_obj(x, "om_dta", "x")
  if (prior <= 0 || prior >= 1) .stopf("'prior' must lie between 0 and 1."); lp <- stats::qlogis(prior); L <- c(x$lr_pos[[1]], x$lr_neg[[1]]); po <- stats::plogis(lp + log(L)); pr <- c(.002, .005, .01, .02, .05, .1, .2, .3, .4, .5, .6, .7, .8, .9, .95, .98, .99, .995, .998); lr <- c(1000, 500, 200, 100, 50, 20, 10, 5, 2, 1, .5, .2, .1, .05, .02, .01, .005, .002, .001); f <- function(p) .num(100 * p); m <- stats::qlogis(.9985)
  tk <- rbind(data.frame(x = 0, y = -stats::qlogis(pr), lab = f(pr), hj = 1.5, s = -1), data.frame(x = .5, y = log(lr) / 2, lab = .num(lr), hj = 1.5, s = -1), data.frame(x = 1, y = stats::qlogis(pr), lab = f(pr), hj = -.5, s = 1)); R <- data.frame(x = 0, y = -lp, xend = 1, yend = stats::qlogis(po), what = c("Positive test", "Negative test"))
  .size(ggplot2::ggplot() + ggplot2::annotate("segment", x = c(0, .5, 1), xend = c(0, .5, 1), y = c(-m, -3.6, -m), yend = c(m, 3.6, m), colour = .col$ink, linewidth = .4) + ggplot2::geom_segment(data = tk, .aes(x = x, xend = x + .015 * s, y = y, yend = y), linewidth = .35, colour = .col$ink) + ggplot2::geom_text(data = tk, .aes(x, y, label = lab, hjust = hj), size = 2.9, colour = .col$mute) + ggplot2::geom_segment(data = R, .aes(x = x, y = y, xend = xend, yend = yend, colour = what), linewidth = .9) + ggplot2::scale_colour_manual(values = c(`Positive test` = .col$blue, `Negative test` = .col$orange), name = NULL) +
    ggplot2::annotate("text", x = c(0, .5, 1), y = m + .7, label = c("Pre-test\nprobability (%)", "Likelihood\nratio", "Post-test\nprobability (%)"), size = 3.3, fontface = "bold", lineheight = .9) + ggplot2::scale_x_continuous(limits = c(-.2, 1.2)) + ggplot2::theme_void(11) + ggplot2::labs(title = "Fagan nomogram", caption = sprintf("Pre-test probability %.0f%%. Positive test (LR %.2f): %.0f%%. Negative test (LR %.2f): %.0f%%.", 100 * prior, L[1], 100 * po[1], L[2], 100 * po[2])) + ggplot2::theme(legend.position = "bottom", plot.title = ggplot2::element_text(face = "bold"), plot.caption = ggplot2::element_text(colour = .col$mute, hjust = 0), plot.background = ggplot2::element_rect(fill = "white", colour = NA), plot.margin = ggplot2::margin(8, 8, 8, 8)), 5.4, 7)
}
utils::globalVariables("s")
#' @rdname plot_forest
#' @export
plot_forest.om_dta <- function(x, title = "Sensitivity and specificity", ...) {
  d <- x$data; w <- function(a, n) { z <- 1.959964; p <- a / n; c0 <- (p + z^2 / (2 * n)) / (1 + z^2 / n); h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n); data.frame(est = p, lower = pmax(0, c0 - h), upper = pmin(1, c0 + h)) }; lv <- c("Sensitivity", "Specificity"); D <- rbind(cbind(study = d$study, w(d$tp, d$tp + d$fn), what = lv[1]), cbind(study = d$study, w(d$tn, d$tn + d$fp), what = lv[2])); s <- "Summary"; Z <- data.frame(study = s, est = c(x$sens[1], x$spec[1]), lower = c(x$sens[2], x$spec[2]), upper = c(x$sens[3], x$spec[3]), what = lv); D$study <- factor(D$study, c(s, rev(d$study))); Z$study <- factor(Z$study, levels(D$study)); A <- rbind(D, Z); A$txt <- .fmt_ci(A$est, A$lower, A$upper)
  .size(ggplot2::ggplot(D, .aes(est, study)) + ggplot2::geom_segment(.aes(x = lower, xend = upper, yend = study), colour = .col$ink, linewidth = .5) + ggplot2::geom_point(shape = 15, size = 2.2, colour = .col$blue) + ggplot2::geom_segment(data = Z, .aes(x = lower, xend = upper, yend = study), colour = .col$blue, linewidth = 1.4) + ggplot2::geom_point(data = Z, shape = 18, size = 4, colour = .col$blue) + ggplot2::geom_text(data = A, .aes(x = 1.04, label = txt), hjust = 0, size = 2.8, colour = .col$ink) + ggplot2::facet_wrap(~what) + ggplot2::scale_y_discrete(limits = levels(D$study)) + ggplot2::scale_x_continuous(limits = c(0, 1.72), breaks = c(0, .25, .5, .75, 1), labels = function(z) .num(z)) + ggplot2::labs(title = title, x = NULL, y = NULL, caption = "Studies: Wilson 95% intervals. Summary: bivariate model.") + .thm(10, "x"), 9.6, .23 * nrow(d) + 1.7)
}
