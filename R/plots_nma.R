# Figures for network meta-analysis -------------------------------------------------------------------------

.ylg <- function(x) if (nchar(x) > 24) paste(strwrap(x, 24), collapse = "\n") else x

#' Network plot
#'
#' @param x Network data, or a fit from [nma()] or [nma_bayes()].
#' @param node_size `"participants"` (if known), `"studies"` or `"equal"`.
#' @param edge_labels Print the number of studies on the edges?
#' @param multiarm Shade multi-arm studies?
#' @param start Angle of the first treatment in degrees.
#' @return A ggplot.
#' @examples
#' plot_network(nma_data(smoking, study, treatment, "OR", event = quit, n = n))
#' @export
plot_network <- function(x, node_size = c("participants", "studies", "equal"), edge_labels = TRUE, multiarm = FALSE, start = 90) {
  nd <- .nd(x); node_size <- match.arg(node_size); K <- length(nd$trts); a <- (start - 360 * (seq_len(K) - 1) / K) * pi / 180; N <- data.frame(lab = vapply(nd$trts, .ylg, ""), x = cos(a), y = sin(a), stringsAsFactors = FALSE); al <- do.call(rbind, lapply(nd$studies, function(s) data.frame(t = s$trts, n = s$n)))
  n <- vapply(nd$trts, function(t) sum(al$n[al$t == t]), 1); s <- vapply(nd$trts, function(t) sum(al$t == t), 1L); if (node_size == "participants" && anyNA(n)) node_size <- "studies"; N$size <- switch(node_size, participants = n, studies = s, equal = 1); N$hj <- ifelse(abs(N$x) < .2, .5, ifelse(N$x > 0, 0, 1)); N$vj <- ifelse(abs(N$x) < .2, ifelse(N$y > 0, 0, 1), .5); p <- .pairs(nd); u <- unique(p[c("treat1", "treat2")]); i <- match(u$treat1, nd$trts); j <- match(u$treat2, nd$trts)
  E <- data.frame(x = N$x[i], y = N$y[i], xend = N$x[j], yend = N$y[j], k = mapply(function(a, b) sum(p$treat1 == a & p$treat2 == b), u$treat1, u$treat2)); g <- ggplot2::ggplot()
  if (multiarm) { m <- Filter(function(s) length(s$trts) > 2, nd$studies); if (length(m)) { P <- do.call(rbind, lapply(seq_along(m), function(q) { v <- sort(match(m[[q]]$trts, nd$trts)); data.frame(x = N$x[v], y = N$y[v], g = q) })); g <- g + ggplot2::geom_polygon(data = P, .aes(x, y, group = g), fill = .col$light, alpha = min(.6, .9 / length(m) + .15)) } }
  g <- g + ggplot2::geom_segment(data = E, .aes(x, y, xend = xend, yend = yend, linewidth = k), colour = "#b5b5b5", lineend = "round") + ggplot2::scale_linewidth_continuous(range = if (max(E$k) == min(E$k)) c(1.2, 1.2) else c(.6, 6), guide = "none"); if (edge_labels) { f <- if (K <= 3) .5 else .42; E$lx <- E$x + f * (E$xend - E$x); E$ly <- E$y + f * (E$yend - E$y); la <- list(data = E, mapping = .aes(lx, ly, label = k), size = 3, colour = .col$ink, fill = "white", label.padding = ggplot2::unit(.12, "lines")); la[[if (utils::packageVersion("ggplot2") >= "4.0.0") "linewidth" else "label.size"]] <- 0; g <- g + do.call(ggplot2::geom_label, la) }
  mx <- if (K > 12) 11 else 15; if (node_size == "equal") mx <- 7; sc <- if (K > 12) 2.1 else 1.75; pos <- 1 + sqrt(N$size / max(N$size)) * mx / 25.4 / 2 / sc + .06; N$px <- N$x * pos; N$py <- N$y * pos; g <- g + ggplot2::geom_point(data = N, .aes(x, y, size = size), shape = 21, fill = .col$blue, colour = "white", stroke = 1.2) + ggplot2::scale_size_area(max_size = mx, guide = "none") + ggplot2::geom_text(data = N, .aes(px, py, label = lab, hjust = hj, vjust = vj), size = 3.6, lineheight = .9, colour = .col$ink)
  w <- 1.2 + .082 / sc * max(ifelse(abs(N$x) < .2, 0, .txtw(N$lab))); .size(g + ggplot2::coord_equal(xlim = c(-w, w), ylim = c(-1.4, 1.4), clip = "off") + ggplot2::theme_void(11) + ggplot2::labs(title = "Network of treatments", caption = sprintf("Edge width and number: studies per direct comparison.%s", switch(node_size, participants = " Node area: participants.", studies = " Node area: studies.", equal = ""))) + ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12), plot.caption = ggplot2::element_text(colour = .col$mute, size = 9, hjust = 0), plot.background = ggplot2::element_rect(fill = "white", colour = NA), plot.margin = ggplot2::margin(10, 10, 8, 10)), 2 * w * sc + .3, 2.8 * sc + .9)
}
utils::globalVariables(c("lx", "ly", "px", "py"))

.tile <- function(d, title, fill, lab_y = NULL, lab_x = NULL, cap = NULL) ggplot2::ggplot(d, .aes(x, y)) + ggplot2::geom_tile(.aes(fill = val), colour = "white", linewidth = .8) + fill + ggplot2::scale_x_discrete(position = "top", expand = c(0, 0)) + ggplot2::scale_y_discrete(expand = c(0, 0)) + ggplot2::labs(title = title, x = lab_x, y = lab_y, caption = cap) + .thm(10, "none") + ggplot2::theme(axis.text.x.top = ggplot2::element_text(angle = 40, hjust = 0, vjust = 0), legend.position = "right", plot.margin = ggplot2::margin(8, 12 + .over(d$x), 8, 8))
# Room (pt) needed on the right by slanted column labels that extend past the legend
.over <- function(x) max(0, 4 * max(.txtw(levels(factor(x)))) - 70)
.ink_on <- function(z) ifelse(z, "white", .col$ink)

#' League heat map
#'
#' @param fit A fit from [nma()] or [nma_bayes()].
#' @param model `"random"` or `"common"` (frequentist fits).
#' @param digits Decimal places.
#' @return A ggplot. Cells show row versus column; bold cells have an interval that excludes no effect.
#' @examples
#' plot_league(nma(nma_data(smoking, study, treatment, "OR", event = quit, n = n, better = "higher")))
#' @export
plot_league <- function(fit, model = "random", digits = 2) {
  .need_nma(fit); e <- .est(fit, model); o <- names(sort(.score(fit, model), decreasing = TRUE)); d <- expand.grid(y = o, x = o, stringsAsFactors = FALSE); i <- cbind(d$y, d$x); s <- if (fit$better == "lower") -1 else 1; d$val <- ifelse(d$x == d$y, NA, s * e$TE[i]); d$lab <- ifelse(d$x == d$y, d$x, sub(" \\(", "\n(", .fmt_ci(.b(e$TE[i], fit), .b(e$lower[i], fit), .b(e$upper[i], fit), digits))); sg <- e$lower[i] > 0 | e$upper[i] < 0; m <- max(abs(d$val), na.rm = TRUE); d$face <- ifelse(d$x == d$y | sg, "bold", "plain"); d$col <- .ink_on(!is.na(d$val) & abs(d$val) > .62 * m)
  d$lab[d$x == d$y] <- vapply(d$x[d$x == d$y], function(z) paste(strwrap(z, 14), collapse = "\n"), ""); d$x <- factor(d$x, o); d$y <- factor(d$y, rev(o)); K <- length(o)
  .size(.tile(d, paste0("League heat map: ", .meas(fit)$abbr, " (", .ci_word(fit), ")"), ggplot2::scale_fill_gradient2(low = .col$red, mid = .col$mid, high = .col$blue, limits = c(-m, m), na.value = "white", name = NULL, breaks = c(-m, 0, m) * .98, labels = c("Row worse", "Equal", "Row better")), cap = sprintf("Row versus column, %s. Bold: interval excludes no effect.", .model_lab(fit, model))) + ggplot2::geom_text(.aes(label = lab, fontface = face, colour = col), size = 2.7, lineheight = .95) + ggplot2::scale_colour_identity(), 1.25 * K + 2.6, .62 * K + 1.9)
}

#' Ranking figures
#'
#' @param fit A fit from [nma()] or [nma_bayes()]. `"rankogram"`, `"cumulative"` and `"heat"` need a Bayesian fit.
#' @param type `"bar"` (SUCRA or P-score), `"rankogram"`, `"cumulative"` or `"heat"` (rank probabilities).
#' @param fits For `plot_rank_heat()`, a named list of fits, one per outcome. For `plot_rank_scatter()`, a named list of exactly two.
#' @param model `"random"` or `"common"` (frequentist fits).
#' @return A ggplot.
#' @examples
#' nd <- nma_data(smoking, study, treatment, "OR", event = quit, n = n, better = "higher")
#' plot_ranks(nma(nd))
#' plot_rank_heat(list(`Random effects` = nma(nd), `Fixed tau` = nma(nd, method = "FE")))
#' @export
plot_ranks <- function(fit, type = c("bar", "rankogram", "cumulative", "heat"), model = "random") {
  .need_nma(fit); type <- match.arg(type); s <- sort(.score(fit, model), decreasing = TRUE); o <- names(s); K <- length(o); by <- .is_bayes(fit); nm <- if (by) "SUCRA" else "P-score"
  if (type == "bar") return(.size(ggplot2::ggplot(data.frame(y = factor(o, rev(o)), x = 100 * s), .aes(x, y)) + ggplot2::geom_col(width = .62, fill = .col$blue) + ggplot2::geom_text(.aes(label = sprintf("%.0f", x)), hjust = -.3, size = 3.3, colour = .col$ink) + ggplot2::scale_x_continuous(limits = c(0, 106), breaks = seq(0, 100, 25), expand = c(0, 0)) + ggplot2::labs(title = paste("Treatment ranking by", nm), x = paste0(nm, " (0 = worst, 100 = best)"), y = NULL) + .thm(11, "x"), 6.8, .32 * K + 1.5))
  if (!inherits(fit, "om_bnma")) .stopf("type = \"%s\" needs a fit from nma_bayes().", type); P <- if (type == "cumulative") fit$ranks$cum else fit$ranks$prob; d <- expand.grid(grp = o, rank = seq_len(K), stringsAsFactors = FALSE); d$prob <- P[cbind(d$grp, d$rank)]
  if (type == "heat") { d$val <- d$prob; d$y <- factor(d$grp, rev(o)); d$x <- factor(d$rank); d$col <- .ink_on(d$val > .5); return(.size(.tile(d, "Rank probabilities", ggplot2::scale_fill_gradientn(colours = .col$seq, limits = c(0, 1), name = "Probability"), lab_x = "Rank (1 = best)") + ggplot2::geom_text(.aes(label = sprintf("%.2f", val), colour = col), size = 2.9) + ggplot2::scale_colour_identity() + ggplot2::theme(axis.text.x.top = ggplot2::element_text(angle = 0, hjust = .5)), .55 * K + 4, .36 * K + 1.7)) }
  d$grp <- factor(d$grp, o, sprintf("%s\nSUCRA %.0f", o, 100 * s)); nc <- min(4, ceiling(sqrt(K))); p <- ggplot2::ggplot(d, .aes(rank, prob)); p <- p + if (type == "rankogram") ggplot2::geom_col(width = .7, fill = .col$blue) else list(ggplot2::geom_area(fill = .col$light), ggplot2::geom_line(colour = .col$blue, linewidth = .8))
  .size(p + ggplot2::facet_wrap(~grp, ncol = nc) + ggplot2::scale_x_continuous(breaks = if (K <= 10) seq_len(K) else .int_breaks(K)) + ggplot2::scale_y_continuous(limits = c(0, 1), breaks = c(0, .5, 1)) + ggplot2::labs(title = if (type == "rankogram") "Rankogram" else "Cumulative ranking curves", x = "Rank (1 = best)", y = if (type == "rankogram") "Probability" else "Cumulative probability") + .thm(10, "y"), 2.1 * nc + .8, 1.7 * ceiling(K / nc) + 1)
}
.need_fits <- function(fits) { if (.is_nma(fits) || !is.list(fits) || is.data.frame(fits)) .stopf("'fits' must be a named list of fits, e.g. list(Efficacy = fit1, Safety = fit2)."); for (f in fits) .need_nma(f, "fits"); invisible(TRUE) }
.int_breaks <- function(K) unique(round(pretty(c(1, K), 5)[pretty(c(1, K), 5) >= 1]))
#' @rdname plot_ranks
#' @export
plot_rank_heat <- function(fits, model = "random") {
  .need_fits(fits)
  if (is.null(names(fits)) || !all(nzchar(names(fits)))) .stopf("'fits' must be a named list."); S <- lapply(fits, .score, model = model); tr <- unique(unlist(lapply(S, names))); d <- expand.grid(y = tr, x = names(fits), stringsAsFactors = FALSE); d$val <- 100 * mapply(function(t, f) if (t %in% names(S[[f]])) S[[f]][[t]] else NA, d$y, d$x); o <- names(sort(tapply(d$val, d$y, mean, na.rm = TRUE))); d$y <- factor(d$y, o); d$x <- factor(d$x, names(fits)); d$lab <- ifelse(is.na(d$val), "-", sprintf("%.0f", d$val)); d$col <- .ink_on(!is.na(d$val) & d$val > 50)
  .size(.tile(d, "Ranking across outcomes", ggplot2::scale_fill_gradientn(colours = .col$seq, limits = c(0, 100), na.value = "#f2f2f2", name = "SUCRA or\nP-score"), cap = "Treatments are ordered by their mean score. A dash means the treatment was not studied.") + ggplot2::geom_text(.aes(label = lab, colour = col), size = 3.2) + ggplot2::scale_colour_identity(), 1.1 * length(fits) + 3.8, .36 * length(tr) + 2.2)
}
#' @rdname plot_ranks
#' @export
plot_rank_scatter <- function(fits, model = "random") {
  .need_fits(fits)
  if (length(fits) != 2 || is.null(names(fits))) .stopf("'fits' must be a named list of two fits."); a <- .score(fits[[1]], model); b <- .score(fits[[2]], model); t <- intersect(names(a), names(b)); d <- data.frame(x = 100 * a[t], y = 100 * b[t], lab = t)
  .size(ggplot2::ggplot(d, .aes(x, y)) + ggplot2::geom_vline(xintercept = 50, colour = .col$grey, linewidth = .3) + ggplot2::geom_hline(yintercept = 50, colour = .col$grey, linewidth = .3) + ggplot2::geom_point(size = 3, colour = .col$blue) + ggplot2::geom_text(.aes(label = lab), size = 3.2, vjust = -1, colour = .col$ink) + ggplot2::coord_equal(xlim = c(-5, 105), ylim = c(-5, 110)) + ggplot2::labs(title = "Ranking on two outcomes", x = paste(names(fits)[1], "(SUCRA or P-score)"), y = paste(names(fits)[2], "(SUCRA or P-score)"), caption = "Upper right: favourable on both outcomes.") + .thm(), 6.2, 6.4)
}

#' Inconsistency and contribution figures
#'
#' * `plot_netheat()`: net heat plot. Colour shows how much the inconsistency at the row design changes when the
#'   assumption of consistency is relaxed for the column design (blue: decreases, red: increases); grey squares show the
#'   contribution of the column design to the row estimate.
#' * `plot_contributions()`: contribution matrix as a heat map.
#' * `plot_direct_evidence()`: share of direct evidence per network estimate.
#' * `plot_rob_contributions()`: contribution of studies by risk of bias to each network estimate.
#' * `plot_devdev()`: residual deviance under the consistency and the unrelated-mean-effects model.
#'
#' @param fit A fit from [nma()].
#' @param model `"random"` or `"common"`.
#' @param x Result of [contributions()].
#' @param rob Vector of risk-of-bias judgements named by study, or the name of a study-level covariate.
#' @param consistency,ume Bayesian fits of the two models, or pass the result of [compare_models()] as `consistency`.
#' @return A ggplot.
#' @references Krahn U et al. BMC Med Res Methodol 2013;13:35.
#' @examples
#' nd <- nma_data(smoking, study, treatment, "OR", event = quit, n = n, better = "higher")
#' fit <- nma(nd)
#' plot_netheat(fit)
#' plot_contributions(contributions(fit))
#' plot_direct_evidence(contributions(fit))
#' @name network_figures
NULL
#' @rdname network_figures
#' @export
plot_netheat <- function(fit, model = "common") {
  .need_obj(fit, "om_nma"); model <- .model_arg(model); z <- .netheat(fit, if (model == "random") fit$tau2 else 0); if (nrow(z$Q) > length(fit$trts) - 1) NULL else .stopf("The network has no between-design inconsistency to display."); Q <- z$Q; ord <- if (nrow(Q) > 2) stats::hclust(stats::dist(Q))$order else seq_len(nrow(Q)); l <- rownames(Q)[ord]; d <- expand.grid(y = l, x = l, stringsAsFactors = FALSE); i <- cbind(d$y, d$x); d$val <- Q[i]; d$h <- pmin(1, abs(z$H[i])); m <- max(abs(d$val), 1e-9); d$x <- factor(d$x, l); d$y <- factor(d$y, rev(l)); n <- length(l)
  .size(.tile(d, "Net heat plot", ggplot2::scale_fill_gradient2(low = .col$red, mid = "#ffffff", high = .col$blue, limits = c(-m, m), name = "Change in\ninconsistency"), "Design (row)", "Detached design (column)", sprintf("Between-design Q = %.1f (%s effects). Blue: inconsistency falls when the column design is detached.\nGrey squares: contribution of the column design to the row estimate.", z$Q_inc, model)) + ggplot2::geom_tile(.aes(width = .9 * sqrt(h), height = .9 * sqrt(h)), fill = "#8c8c8c", alpha = .55) + ggplot2::theme(panel.border = ggplot2::element_rect(fill = NA, colour = .col$grey)), .42 * n + 4.6 + .over(d$x) / 72, .36 * n + 3.6)
}
#' @rdname network_figures
#' @export
plot_contributions <- function(x) {
  if (inherits(x, "om_nma")) x <- contributions(x); .need_obj(x, "om_contrib", "x"); M <- x$comparison; d <- expand.grid(y = rownames(M), x = colnames(M), stringsAsFactors = FALSE); d$val <- M[cbind(d$y, d$x)]; d$lab <- ifelse(d$val >= .5, sprintf("%.0f", d$val), ""); d$col <- .ink_on(d$val > 50); d$x <- factor(d$x, colnames(M)); d$y <- factor(d$y, rev(rownames(M))); .size(.tile(d, "Contribution of direct comparisons (%)", ggplot2::scale_fill_gradientn(colours = c("white", .col$seq), limits = c(0, 100), name = "%"), "Network estimate", "Direct comparison") + ggplot2::geom_text(.aes(label = lab, colour = col), size = 2.6) + ggplot2::scale_colour_identity() + ggplot2::theme(panel.border = ggplot2::element_rect(fill = NA, colour = .col$grid)), .42 * ncol(M) + 5.4 + .over(d$x) / 72, .2 * nrow(M) + 3)
}
#' @rdname network_figures
#' @export
plot_direct_evidence <- function(x) {
  if (inherits(x, "om_nma")) x <- contributions(x); .need_obj(x, "om_contrib", "x"); v <- pmin(pmax(x$direct, 0), 1); o <- names(sort(v)); d <- data.frame(y = factor(rep(o, 2), o), val = 100 * c(v[o], 1 - v[o]), grp = factor(rep(c("Direct", "Indirect"), each = length(o)), c("Indirect", "Direct"))); .size(ggplot2::ggplot(d, .aes(val, y, fill = grp)) + ggplot2::geom_col(width = .7, colour = "white", linewidth = .5) + ggplot2::scale_fill_manual(values = c(Direct = .col$blue, Indirect = .col$light), name = NULL, breaks = c("Direct", "Indirect")) + ggplot2::scale_x_continuous(expand = c(0, 0), limits = c(0, 100.01)) + ggplot2::labs(title = "Direct and indirect evidence", x = "Percentage of the network estimate", y = NULL) + .thm(10, "x"), 7.2, .2 * length(o) + 1.8)
}
.rob_col <- c(Low = "#0f9d58", `Some concerns` = "#f2b600", Unclear = "#f2b600", Moderate = "#f2b600", High = "#d93636", Serious = "#d93636", Critical = "#8c1c1c", `No information` = "#b5b5b5")
.rob_sym <- c(Low = "+", `Some concerns` = "-", Unclear = "?", Moderate = "-", High = "\u00d7", Serious = "\u00d7", Critical = "!", `No information` = "?")
.rob_fix <- function(v) { v <- trimws(as.character(v)); s <- names(.rob_col)[match(tolower(v), tolower(names(.rob_col)))]; ab <- c(l = "Low", s = "Some concerns", u = "Unclear", m = "Moderate", h = "High", c = "Critical", ni = "No information"); s <- ifelse(is.na(s), ab[tolower(v)], s); s[is.na(s)] <- "No information"; unname(s) }
.rob_scale <- function(v) { u <- names(.rob_col)[names(.rob_col) %in% v]; ggplot2::scale_fill_manual(values = .rob_col[u], limits = u, name = NULL) }
#' @rdname network_figures
#' @export
plot_rob_contributions <- function(x, rob) {
  if (inherits(x, "om_nma")) x <- contributions(x); .need_obj(x, "om_contrib", "x"); S <- x$study; r <- if (length(rob) == 1 && is.null(names(rob))) stats::setNames(x$fit$nd$cov[[rob]], names(x$fit$nd$studies)) else rob; r <- .rob_fix(r[colnames(S)]); u <- names(.rob_col)[names(.rob_col) %in% r]; d <- do.call(rbind, lapply(u, function(l) data.frame(y = rownames(S), val = rowSums(S[, r == l, drop = FALSE]), grp = l))); d$y <- factor(d$y, rev(rownames(S))); d$grp <- factor(d$grp, rev(u))
  .size(ggplot2::ggplot(d, .aes(val, y, fill = grp)) + ggplot2::geom_col(width = .72, colour = "white", linewidth = .4) + .rob_scale(u) + ggplot2::scale_x_continuous(expand = c(0, 0), limits = c(0, 100.01)) + ggplot2::labs(title = "Risk of bias of the contributing evidence", x = "Contribution (%)", y = NULL) + .thm(10, "x"), 7.2, .2 * nrow(S) + 1.9)
}
#' @rdname network_figures
#' @export
plot_devdev <- function(consistency, ume = NULL) {
  .need_obj(consistency, c("om_models", "om_bnma"), "consistency"); if (!inherits(consistency, "om_models")) .need_obj(ume, c("om_bume", "om_bnma"), "ume")
  if (inherits(consistency, "om_models")) { f <- consistency$fits; m <- if (f[["random consistency"]]$dic$DIC < f[["common consistency"]]$dic$DIC) "random" else "common"; ume <- f[[paste(m, "ume")]]; consistency <- f[[paste(m, "consistency")]] }; a <- consistency$dev; b <- ume$dev; d <- data.frame(x = a$dev, y = b$dev, lab = ifelse(is.na(a$treatment), a$study, paste0(a$study, ", ", a$treatment))); m <- max(d$x, d$y) * 1.08
  .size(ggplot2::ggplot(d, .aes(x, y)) + ggplot2::annotate("segment", x = 0, y = 0, xend = m, yend = m, linetype = "dashed", colour = .col$mute, linewidth = .4) + ggplot2::geom_point(size = 2.2, colour = .col$blue, alpha = .8) + .lab_out(d, abs(d$x - d$y) > max(.5, .25 * max(abs(d$x - d$y)) * 2)) + ggplot2::coord_equal(xlim = c(0, m), ylim = c(0, m)) + ggplot2::labs(title = "Dev-dev plot", x = "Posterior mean deviance, consistency model", y = "Posterior mean deviance, unrelated mean effects", caption = "Points below the diagonal fit better without the consistency assumption.") + .thm(), 6, 6.3)
}

#' Transitivity and covariate figures
#'
#' `plot_transitivity()` compares the distribution of a study-level covariate across direct comparisons.
#' `plot_nma_regression()` shows treatment effects over the range of the covariate of a network meta-regression.
#'
#' @param x Network data or a network fit.
#' @param covariate Name of a study-level covariate.
#' @param fit A fit from [nma()] or [nma_bayes()] with a covariate.
#' @return A ggplot.
#' @examples
#' nd <- nma_data(smoking, study, treatment, "OR", event = quit, n = n, better = "higher")
#' plot_transitivity(nd, "year")
#' plot_nma_regression(nma(nd, covariate = "year"))
#' @export
plot_transitivity <- function(x, covariate) {
  nd <- .nd(x); if (!covariate %in% names(nd$cov)) .stopf("'%s' is not a study-level covariate. Available: %s.", covariate, paste(names(nd$cov), collapse = ", ")); p <- .pairs(nd); v <- nd$cov[[covariate]][match(p$study, names(nd$studies))]; g <- paste(p$treat1, "vs", p$treat2); g <- factor(g, rev(unique(g))); tb <- table(g); levels(g) <- sprintf("%s (%d)", levels(g), as.integer(tb[levels(g)]))
  if (is.numeric(v)) { d <- data.frame(x = v, y = g); d <- d[!is.na(d$x), ]; q <- ggplot2::ggplot(d, .aes(x, y)) + ggplot2::geom_boxplot(outlier.shape = NA, fill = .col$light, colour = .col$mute, linewidth = .35, width = .6) + ggplot2::geom_point(position = ggplot2::position_jitter(height = .12, width = 0, seed = 1), size = 1.6, colour = .col$blue, alpha = .75) + ggplot2::labs(x = covariate, y = NULL) }
  else { d <- data.frame(y = g, grp = factor(v)); if (nlevels(d$grp) > 8) .stopf("'%s' has more than 8 categories.", covariate); q <- ggplot2::ggplot(d, .aes(y = y, fill = grp)) + ggplot2::geom_bar(position = "fill", width = .7, colour = "white", linewidth = .4) + ggplot2::scale_fill_manual(values = .col$cat, name = covariate) + ggplot2::scale_x_continuous(labels = function(z) paste0(100 * z, "%")) + ggplot2::labs(x = "Share of studies", y = NULL) }
  .size(q + ggplot2::ggtitle("Covariate distribution by comparison") + ggplot2::labs(caption = "Number of studies in parentheses.") + .thm(10, "x"), 7.2, .3 * nlevels(g) + 1.8)
}
#' @rdname plot_transitivity
#' @export
plot_nma_regression <- function(fit) {
  .need_nma(fit); if (is.null(fit$covariate)) .stopf("The fit has no covariate."); tr <- fit$trts[-1]; K <- length(tr); g <- seq(min(fit$cov_x), max(fit$cov_x), length.out = 60); by <- .is_bayes(fit); z <- stats::qnorm(1 - (1 - fit$opt$level) / 2); q <- (1 - fit$opt$level) / 2; nb <- if (by) colnames(fit$draws$beta) else as.character(fit$reg$term)
  one <- function(i) { j <- if (fit$interaction == "common") 1L else match(paste0("beta: ", tr[i]), nb); if (is.na(j)) return(NULL); if (by) { D <- outer(fit$draws$d[, i + 1], rep(1, 60)) + outer(fit$draws$beta[, j], g); s <- apply(D, 2, stats::quantile, c(.5, q, 1 - q)); data.frame(x = g, est = s[1, ], lower = s[2, ], upper = s[3, ]) } else { L <- matrix(0, 60, length(fit$reg_b)); L[, i] <- 1; L[, K + j] <- g; b <- drop(L %*% fit$reg_b); s <- sqrt(rowSums((L %*% fit$reg_vcov) * L)); data.frame(x = g, est = b, lower = b - z * s, upper = b + z * s) } }
  D <- do.call(rbind, lapply(seq_len(K), function(i) { d <- one(i); if (!is.null(d)) d$what <- tr[i]; d })); D$x <- D$x + fit$cov_center; D$what <- factor(D$what, tr); nc <- min(3, K); r <- .meas(fit)$scale == "log"; R <- data.frame(x = fit$cov_x + fit$cov_center)
  p <- ggplot2::ggplot(D, .aes(x, est)) + ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = .col$mute, linewidth = .35) + ggplot2::geom_ribbon(.aes(ymin = lower, ymax = upper), fill = .col$light, alpha = .8) + ggplot2::geom_line(colour = .col$blue, linewidth = .8) + ggplot2::geom_rug(data = R, .aes(x = x), inherit.aes = FALSE, sides = "b", colour = .col$mute, linewidth = .3) + ggplot2::facet_wrap(~what, ncol = nc); if (r) p <- p + ggplot2::scale_y_continuous(breaks = function(l) .breaks(l, TRUE), labels = function(b) .num(exp(b)))
  .size(p + ggplot2::labs(title = paste("Effects versus", fit$ref, "by", fit$covariate), x = fit$covariate, y = .sc_lab(fit$measure), caption = sprintf("Band: %s. Ticks: studies.", .ci_word(fit))) + .thm(10), 2.7 * nc + 1, 2.2 * ceiling(K / nc) + 1.1)
}
