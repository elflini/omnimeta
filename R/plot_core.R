# Plot foundations ---------------------------------------------------------------------------

.col <- list(ink = "#191919", mute = "#666666", grid = "#e6e6e6", blue = "#257de0", orange = "#f47230", aqua = "#00b894", grey = "#a6a6a6", light = "#cce3fd", red = "#ec4647", mid = "#efefef",
  cat = c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"), seq = c("#eaf3fe", "#9dc8f7", "#519ced", "#1b64be", "#0e3d7e"))

.thm <- function(base = 11, grid = "both") {
  g <- ggplot2::element_line(colour = .col$grid, linewidth = .3); n <- ggplot2::element_blank()
  ggplot2::theme_minimal(base_size = base) + ggplot2::theme(panel.grid.minor = n, panel.grid.major.x = if (grid %in% c("both", "x")) g else n, panel.grid.major.y = if (grid %in% c("both", "y")) g else n,
    axis.text = ggplot2::element_text(colour = .col$mute), axis.title = ggplot2::element_text(colour = .col$ink), plot.title = ggplot2::element_text(face = "bold", size = base + 1, colour = .col$ink), plot.subtitle = ggplot2::element_text(colour = .col$mute, size = base - 1),
    plot.caption = ggplot2::element_text(colour = .col$mute, size = base - 2, hjust = 0), plot.title.position = "plot", plot.caption.position = "plot", legend.position = "bottom", strip.text = ggplot2::element_text(face = "bold", hjust = 0, colour = .col$ink), plot.background = ggplot2::element_rect(fill = "white", colour = NA), plot.margin = ggplot2::margin(8, 12, 8, 8))
}
.size <- function(p, w, h) { attr(p, "om_size") <- c(width = unname(w), height = unname(h)); p }
.aes <- function(...) ggplot2::aes(...)
utils::globalVariables(c("x", "y", "xend", "yend", "lab", "est", "lower", "upper", "g", "w", "k", "n", "val", "grp", "hj", "vj", "face", "col", "se", "study", "treatment", "dev", "leverage", "I2", "lo", "hi", "size", "ymin", "ymax", "xmin", "xmax", "h", "rank", "prob", "id", "chain", "lag", "txt", "sh", "influential", "dens", "what", "level"))

.breaks <- function(lim, ratio, n = 6) {
  if (!ratio) { b <- pretty(lim, n); return(b[b >= lim[1] - 1e-9 & b <= lim[2] + 1e-9]) }
  for (m in list(c(1, 2, 5), c(1, 3), 1, "wide")) { e <- if (identical(m, "wide")) 10^(2 * (-10:10)) else as.vector(outer(m, 10^(-12:12))); b <- sort(unique(c(1, e))); b <- log(b); b <- b[b >= lim[1] - 1e-9 & b <= lim[2] + 1e-9]; if (length(b) <= n + 1) break }
  if (length(b) < 3) { b <- log(pretty(exp(lim), n)[pretty(exp(lim), n) > 0]); b <- b[b >= lim[1] - 1e-9 & b <= lim[2] + 1e-9] }
  b
}
.num <- function(v) vapply(v, function(z) format(signif(z, 3), scientific = FALSE, trim = TRUE, drop0trailing = TRUE), "")
.xscale <- function(fit_measure, lim = NULL, name = ggplot2::waiver(), expand = ggplot2::expansion(mult = .03)) {
  r <- .minfo(fit_measure)$scale == "log"
  if (r) ggplot2::scale_x_continuous(name = name, breaks = function(l) .breaks(l, TRUE), labels = function(b) .num(exp(b)), limits = lim, expand = expand) else ggplot2::scale_x_continuous(name = name, limits = lim, expand = expand)
}
.sc_lab <- function(measure) { m <- .minfo(measure); if (m$scale == "log") paste0(m$abbr, " (log scale)") else if (m$scale %in% c("logit", "asin", "ft", "tanh")) m$label else m$abbr }

#' Save a plot at its recommended size
#'
#' Every `plot_*()` function stores a width and height that suit its content, e.g. a forest plot grows with the number
#' of studies. `save_plot()` uses them unless told otherwise.
#'
#' @param p A plot from omnimeta, or any ggplot.
#' @param file Output file (`.png`, `.pdf`, `.svg`, `.tiff`, `.jpg`, ...).
#' @param width,height Size in inches.
#' @param dpi Resolution of bitmap formats.
#' @param ... Passed to [ggplot2::ggsave()].
#' @return The file path, invisibly.
#' @examples
#' es <- es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
#' p <- plot_forest(ma(es))
#' save_plot(p, tempfile(fileext = ".pdf"))
#' @export
save_plot <- function(p, file, width = NULL, height = NULL, dpi = 300, ...) {
  if (length(intersect(class(p), names(.makers)))) .stopf("'p' must be a plot, e.g. plot_forest(fit).")
  s <- attr(p, "om_size") %||% c(width = 7, height = 5); a <- list(filename = file, plot = p, width = width %||% s[["width"]], height = height %||% s[["height"]], dpi = dpi, bg = "white", limitsize = FALSE, ...)
  if (grepl("\\.pdf$", file, ignore.case = TRUE) && isTRUE(capabilities("cairo")) && is.null(a$device)) a$device <- grDevices::cairo_pdf
  do.call(ggplot2::ggsave, a); invisible(file)
}

# Shared forest engine. `d` holds one row per line: kind = study, diamond, pred, head or gap; est/lower/upper on the
# plotting scale (log for ratios). `left` and `right` are named lists of text columns; a column name is its heading.
.forest <- function(d, left, right, measure, natural = FALSE, xlim = NULL, favours = NULL, panel = 34, title = NULL, caption = NULL, null = NULL, axis_title = NULL) {
  N <- nrow(d); mi <- .minfo(measure); ratio <- mi$scale == "log" && !natural; null <- if (is.null(null)) { if (is.na(mi$null)) NA else mi$null } else null
  d$y <- rev(seq_len(N)); d$w[is.na(d$w)] <- 0.5
  if (is.null(xlim)) { v <- c(d$lower, d$upper, d$est, null); v <- v[is.finite(v)]; m <- d$est[is.finite(d$est)]; r <- range(v); core <- range(m, null, na.rm = TRUE); s <- max(diff(core), stats::median((d$upper - d$lower), na.rm = TRUE), 1e-6); xlim <- c(max(r[1], core[1] - 1.1 * s), min(r[2], core[2] + 1.1 * s)); if (diff(xlim) <= 0) xlim <- xlim + c(-1, 1); xlim <- xlim + c(-.03, .03) * diff(xlim) } else if (ratio) xlim <- log(xlim)
  cw <- function(cols) vapply(seq_along(cols), function(i) max(.txtw(c(strsplit(names(cols)[i], "\n")[[1]], cols[[i]])), 3) + 2.6, 1); wl <- cw(left); wr <- if (length(right)) cw(right) else numeric()
  # headings (rows of kind "head") may run across the left columns
  hw <- max(c(0, .txtw(left[[1]][d$kind == "head"]))); body <- d$kind != "head"; if (any(!body)) { w1 <- max(.txtw(c(strsplit(names(left)[1], "\n")[[1]], left[[1]][body])), 3) + 2.2; wl[1] <- max(w1, hw * 1.08 + 2.2 - sum(wl[-1])) }
  x0 <- sum(wl) + 1; x1 <- x0 + panel; X <- function(v) x0 + (v - xlim[1]) / diff(xlim) * panel; W <- x1 + 2 + sum(wr); hl <- max(1, lengths(strsplit(c(names(left), names(right)), "\n"))); fs <- 3.15
  txt <- list(); add <- function(x, y, lab, hj, face = "plain", col = .col$ink) txt[[length(txt) + 1]] <<- data.frame(x = x, y = y, lab = lab, hj = hj, face = face, col = col, stringsAsFactors = FALSE)
  fc <- ifelse(d$kind %in% c("diamond", "head"), "bold", "plain"); cum <- c(0, cumsum(wl)); top <- N + .95
  for (i in seq_along(left)) { r <- i > 1; add(if (r) cum[i + 1] - 1.4 else cum[i], d$y, left[[i]], if (r) 1 else 0, fc); add(if (r) cum[i + 1] - 1.4 else cum[i], top, names(left)[i], if (r) 1 else 0, "bold") }
  cr <- x1 + 2 + c(0, cumsum(wr)); for (i in seq_along(right)) { r <- i > 1; add(if (r) cr[i + 1] - 1 else cr[i], d$y, right[[i]], if (r) 1 else 0, fc); add(if (r) cr[i + 1] - 1 else cr[i], top, names(right)[i], if (r) 1 else 0, "bold") }
  T1 <- do.call(rbind, txt); T1 <- T1[!is.na(T1$lab) & nzchar(T1$lab), ]; T1$vj <- ifelse(T1$y == top, 0, .5); T1$y[T1$y == top] <- N + .72
  p <- ggplot2::ggplot() + ggplot2::theme_void(base_size = 11); bk <- .breaks(xlim, ratio); bl <- if (ratio) .num(exp(bk)) else .num(bk)
  p <- p + ggplot2::annotate("segment", x = 0, xend = W, y = N + .6, yend = N + .6, colour = .col$ink, linewidth = .35) + ggplot2::annotate("segment", x = X(bk), xend = X(bk), y = .5, yend = N + .5, colour = .col$grid, linewidth = .3)
  if (!is.na(null) && null >= xlim[1] && null <= xlim[2]) p <- p + ggplot2::annotate("segment", x = X(null), xend = X(null), y = .4, yend = N + .55, colour = .col$mute, linewidth = .4)
  s <- d[d$kind == "study" & is.finite(d$est), ]
  clip <- function(z) { z$lo <- pmax(z$lower, xlim[1]); z$hi <- pmin(z$upper, xlim[2]); z }; ar <- function(z, left) { q <- if (left) z[z$lower < xlim[1] - 1e-9, ] else z[z$upper > xlim[2] + 1e-9, ]; if (!nrow(q)) return(NULL); e <- X(if (left) xlim[1] else xlim[2]); ggplot2::annotate("segment", x = e + (if (left) .8 else -.8), xend = e, y = q$y, yend = q$y, colour = q$cl, linewidth = .5, arrow = ggplot2::arrow(length = ggplot2::unit(.07, "inches"), type = "closed")) }
  if (is.null(d$cl)) { d$cl <- .col$ink; s$cl <- .col$ink }
  if (nrow(s)) { s <- clip(s); in_ <- s$est >= xlim[1] & s$est <= xlim[2]; q <- s[s$lo < s$hi, ]; p <- p + ggplot2::annotate("segment", x = X(q$lo), xend = X(q$hi), y = q$y, yend = q$y, colour = q$cl, linewidth = .5) + ar(s, TRUE) + ar(s, FALSE)
    s <- s[in_, ]; sq <- if (max(s$w, 0) > 0) sqrt(s$w / max(s$w)) else rep(.6, nrow(s)); p <- p + ggplot2::annotate("point", x = X(s$est), y = s$y, size = 1.2 + 2.6 * sq, shape = 15, colour = ifelse(s$cl == .col$ink, .col$blue, s$cl)) }
  z <- d[d$kind == "diamond" & is.finite(d$est), ]; if (nrow(z)) { z <- clip(z); P <- do.call(rbind, lapply(seq_len(nrow(z)), function(i) data.frame(x = X(c(z$lo[i], min(max(z$est[i], xlim[1]), xlim[2]), z$hi[i], min(max(z$est[i], xlim[1]), xlim[2]))), y = z$y[i] + c(0, .3, 0, -.3), g = i))); p <- p + ggplot2::geom_polygon(data = P, .aes(x, y, group = g), fill = .col$blue, colour = .col$blue, linewidth = .3) }
  z <- d[d$kind == "pred" & is.finite(d$lower), ]; if (nrow(z)) { z <- clip(z); p <- p + ggplot2::annotate("rect", xmin = X(z$lo), xmax = X(z$hi), ymin = z$y - .13, ymax = z$y + .13, fill = .col$orange) }
  p <- p + ggplot2::annotate("segment", x = x0, xend = x1, y = .4, yend = .4, colour = .col$ink, linewidth = .35) + ggplot2::annotate("segment", x = X(bk), xend = X(bk), y = .4, yend = .25, colour = .col$ink, linewidth = .35) + ggplot2::annotate("text", x = X(bk), y = -.15, label = bl, size = fs * .92, colour = .col$mute) +
    ggplot2::annotate("text", x = (x0 + x1) / 2, y = -.95, label = axis_title %||% (if (natural) mi$abbr else .sc_lab(measure)), size = fs * .95, colour = .col$ink) + ggplot2::geom_text(data = T1, .aes(x, y, label = lab, hjust = hj, vjust = vj, fontface = face), size = fs, colour = .col$ink, lineheight = .9); bot <- -1.4
  if (!is.null(favours) && !is.na(null) && null > xlim[1] && null < xlim[2]) { al <- c(min(7, X(null) - x0), min(7, x1 - X(null))); p <- p + ggplot2::annotate("segment", x = X(null) + c(-.8, .8), xend = X(null) + c(-1, 1) * pmax(al, 2), y = -1.62, yend = -1.62, colour = .col$mute, linewidth = .4, arrow = ggplot2::arrow(length = ggplot2::unit(.06, "inches"), type = "closed")) + ggplot2::annotate("text", x = X(null) + c(-.8, .8), y = -2.2, label = favours, hjust = c(1, 0), size = fs * .92, colour = .col$mute); bot <- -2.65 }
  yt <- N + .72 + .75 * hl + .2; h <- .215 * (yt - bot) + (if (is.null(title)) 0 else .32) + .19 * length(strsplit(caption %||% "", "\n")[[1]]) + .2
  p <- p + ggplot2::scale_x_continuous(limits = c(-.5, W + .5), expand = c(0, 0)) + ggplot2::scale_y_continuous(limits = c(bot, yt), expand = c(0, 0)) + ggplot2::coord_cartesian(clip = "off") + ggplot2::labs(title = title, caption = caption) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12, margin = ggplot2::margin(b = 6)), plot.caption = ggplot2::element_text(size = 9, colour = .col$mute, hjust = 0, margin = ggplot2::margin(t = 6), lineheight = 1.15), plot.background = ggplot2::element_rect(fill = "white", colour = NA), plot.margin = ggplot2::margin(8, 10, 6, 10))
  attr(p, "om_xmap") <- c(x0, panel, xlim)
  .size(p, max(5, W * .0755 + .35), max(2.2, h))
}

.favours <- function(fit) { l <- fit$labels; if (fit$better == "lower") paste("Favours", l) else paste("Favours", rev(l)) }

#' Forest plots
#'
#' One function for every object with an effect and an interval: fits from [ma()], [ma_bayes()], [nma()] and [nma_bayes()],
#' leave-one-out and cumulative analyses, node-splitting, loops, component models and diagnostic accuracy.
#'
#' @param x Object to plot.
#' @param model For [ma()] fits, which summaries to draw: `"both"`, `"random"` or `"common"`. For [nma()] fits `"random"` or `"common"`.
#' @param reference For networks, the comparator. Use `"all"` for every pairwise comparison.
#' @param prediction Draw prediction intervals?
#' @param sort For pairwise fits, order studies by `"none"`, `"effect"`, `"weight"` or a column name.
#' @param raw Show the study-level summary data?
#' @param xlim Axis limits on the natural scale.
#' @param digits Decimal places.
#' @param favours Two labels below the axis (left, right); `NA` to omit.
#' @param title Plot title.
#' @param ... Passed between methods.
#' @return A ggplot. Save it with [save_plot()], which picks a suitable size.
#' @examples
#' es <- es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
#' plot_forest(ma(es), sort = "effect")
#' plot_forest(ma(es, subgroup = "allocation"))
#' plot_forest(leave_one_out(ma(es)))
#' nd <- nma_data(smoking, study, treatment, "OR", event = quit, n = n, better = "higher")
#' plot_forest(nma(nd), reference = "No contact")
#' @export
plot_forest <- function(x, ...) UseMethod("plot_forest")

#' @export
plot_forest.default <- function(x, ...) .stopf("plot_forest() needs a fitted model or the result of an analysis such as leave_one_out() or node_split()%s.",
  if (inherits(x, "om_es")) ". Fit the effect sizes with ma() first" else if (inherits(x, "om_nd")) ". Fit the network data with nma() first" else "")

.fr <- function(kind, est = NA, lower = NA, upper = NA, w = NA) data.frame(kind = kind, est = as.numeric(est), lower = as.numeric(lower), upper = as.numeric(upper), w = as.numeric(w), stringsAsFactors = FALSE)
.fav <- function(favours, fit) if (is.null(favours)) { if (is.na(.minfo(fit$measure)$null) || .minfo(fit$measure)$type == "cor") NULL else .favours(fit) } else if (anyNA(favours)) NULL else favours

#' @rdname plot_forest
#' @export
plot_forest.om_ma <- function(x, model = c("both", "random", "common"), prediction = TRUE, sort = "none", raw = TRUE, xlim = NULL, digits = 2, favours = NULL, title = NULL, ...) {
  model <- match.arg(model); if (!is.null(x$mods)) model <- "none"; .forest_ma(x, model, prediction, sort, raw, xlim, digits, favours, title)
}
#' @rdname plot_forest
#' @export
plot_forest.om_bma <- function(x, prediction = TRUE, sort = "none", raw = TRUE, xlim = NULL, digits = 2, favours = NULL, title = NULL, ...) .forest_ma(x, if (is.null(x$mods)) "bayes" else "none", prediction && x$model == "random", sort, raw, xlim, digits, favours, title)

.forest_ma <- function(x, model, prediction, sort, raw, xlim, digits, favours, title) {
  es <- x$es; me <- x$measure; k <- nrow(es); z <- stats::qnorm(1 - (1 - x$opt$level) / 2); by <- .is_bayes(x); nat <- .minfo(me)$scale != "log" && .minfo(me)$scale != "identity"; if (.is_single(me)) nat <- TRUE; n <- es$.n1
  tr <- function(v, n = NULL) if (nat) .bt(v, me, n) else v; cf <- function(e, l, u, n = NULL) .fmt_ci(.bt(e, me, n), .bt(l, me, n), .bt(u, me, n), digits)
  o <- if (identical(sort, "effect")) order(es$.yi) else if (identical(sort, "weight")) order(es$.sei) else if (sort %in% names(es)) order(es[[sort]]) else seq_len(k)
  ts <- if (raw) tab_studies(x, digits) else NULL; rc <- if (raw) { q <- ts[setdiff(names(ts)[-1], grep("CI\\)|CrI\\)|^Weight", names(ts), value = TRUE))]; class(q) <- "data.frame"; q <- lapply(q, as.character); names(q) <- sub("^(.*) (events/total|events/person-time|mean \\(SD\\)|N)$", "\\1\n\\2", names(q)); q } else list(); nc <- length(rc); hn <- if (nat && identical(me, "PFT")) .hm_n(x)
  rows <- list(); push <- function(f, lab, raws = rep("", nc), eff = "", w1 = "", w2 = "") rows[[length(rows) + 1]] <<- list(f = f, lab = lab, raw = raws, eff = eff, w1 = w1, w2 = w2)
  bm <- by && model == "bayes" && x$model == "random"; qs <- if (bm) apply(x$draws$theta, 2, stats::quantile, c(.5, (1 - x$opt$level) / 2, 1 - (1 - x$opt$level) / 2)); w <- if (by) 1 / es$.sei^2 / sum(1 / es$.sei^2) else if (model == "common") x$w_common else x$w_random
  st <- function(i, ind = "") push(.fr("study", tr(es$.yi[i], n[i]), tr(es$.yi[i] - z * es$.sei[i], n[i]), tr(es$.yi[i] + z * es$.sei[i], n[i]), w[i]), paste0(ind, es$.study[i]), vapply(rc, `[`, "", i), cf(es$.yi[i], es$.yi[i] - z * es$.sei[i], es$.yi[i] + z * es$.sei[i], n[i]), if (by) { if (bm) cf(qs[1, i], qs[2, i], qs[3, i], n[i]) else "" } else .fmt(100 * x$w_common[i], 1), if (by) "" else .fmt(100 * x$w_random[i], 1))
  summ <- function(f, pre = "", N = hn) { if (model %in% c("both", "common")) push(.fr("diamond", tr(f$common$est, N), tr(f$common$lower, N), tr(f$common$upper, N)), paste0(pre, "Common effect"), eff = cf(f$common$est, f$common$lower, f$common$upper, N))
    if (model %in% c("both", "random")) { push(.fr("diamond", tr(f$random$est, N), tr(f$random$lower, N), tr(f$random$upper, N)), paste0(pre, "Random effects"), eff = cf(f$random$est, f$random$lower, f$random$upper, N)); if (prediction && !anyNA(f$pred)) push(.fr("pred", NA, tr(f$pred[1], N), tr(f$pred[2], N)), paste0(pre, "Prediction interval"), eff = paste0("(", .fmt(.bt(f$pred[1], me, N), digits), " to ", .fmt(.bt(f$pred[2], me, N), digits), ")")) } }
  het <- function(f) if (f$df >= 1) sprintf("I\u00b2 = %.0f%%, tau\u00b2 = %s, p %s", 100 * f$I2, .fmt(f$tau2, 3), .ptx(f$pQ)) else ""
  if (!is.null(x$subgroup)) for (l in x$subgroup$levels) { f <- x$subgroup$fits[[l]]; push(.fr("head"), l); for (i in o[es$.subgroup[o] == l]) st(i, "  "); nn <- if (identical(me, "PFT")) 1 / mean(1 / n[es$.subgroup == l]) else NULL; if (f$k > 1) { summ(f, "  ", nn); push(.fr("note"), paste0("  ", het(f))) } else NULL; push(.fr("gap"), "") }
  else { for (i in o) st(i); if (model != "none") push(.fr("gap"), "") }
  if (!is.null(x$subgroup)) push(.fr("head"), "Overall")
  if (by && model == "bayes") { s <- x$summary; push(.fr("diamond", tr(s$est, hn), tr(s$lower, hn), tr(s$upper, hn)), paste("Pooled,", x$model, if (x$model == "common") "effect" else "effects"), eff = cf(s$est, s$lower, s$upper, hn)); if (prediction) push(.fr("pred", NA, tr(x$pred[1], hn), tr(x$pred[2], hn)), "Predictive interval", eff = paste0("(", .fmt(.bt(x$pred[1], me, hn), digits), " to ", .fmt(.bt(x$pred[2], me, hn), digits), ")")) } else if (model != "none") summ(x)
  g <- function(v) vapply(rows, `[[`, "", v); left <- c(list(Study = g("lab")), if (nc) lapply(stats::setNames(seq_len(nc), names(rc)), function(j) vapply(rows, function(r) r$raw[[j]], ""))); ab <- .minfo(me)$abbr
  right <- list(g("eff")); names(right) <- sprintf("%s (%g%% CI)", ab, 100 * x$opt$level); if (by) { if (bm) right[[sprintf("Shrunken\n(%g%% CrI)", 100 * x$opt$level)]] <- g("w1") } else { if (model %in% c("both", "common")) right[["Weight\ncommon"]] <- ifelse(nzchar(g("w1")), paste0(g("w1"), "%"), ""); if (model %in% c("both", "random", "none")) right[["Weight\nrandom"]] <- ifelse(nzchar(g("w2")), paste0(g("w2"), "%"), "") }
  cap <- if (by) c(sprintf("Pooled results are posterior medians with %g%% credible intervals%s.", 100 * x$opt$level, if (x$model == "random") sprintf("; tau = %s", .fmt_ci(x$tau$est, x$tau$lower, x$tau$upper)) else "")) else c(if (nzchar(het(x))) paste0("Heterogeneity: ", het(x), ". Random effects: ", .model_words(x), "."), if (!is.null(x$subgroup)) sprintf("Test for subgroup differences (random effects): Q = %.2f, df = %d, p %s.", x$subgroup$test_random[1], as.integer(x$subgroup$test_random[2]), .ptx(x$subgroup$test_random[3])))
  .forest(do.call(rbind, lapply(rows, `[[`, "f")), left, right, me, nat, if (is.null(xlim) || !nat) xlim else xlim, .fav(favours, x), title = title, caption = paste(cap, collapse = "\n"))
}

.forest_simple <- function(x, fit, lab, head, digits, xlim, favours, title, extra = list(), caption = NULL, vline = TRUE) {
  me <- fit$measure; nat <- .is_single(me) || !.minfo(me)$scale %in% c("log", "identity"); t <- function(v) if (nat) .b(v, fit) else v; d <- .fr("study", t(x$est), t(x$lower), t(x$upper), 1); left <- c(stats::setNames(list(lab), head), extra); right <- stats::setNames(list(.fmt_ci(.b(x$est, fit), .b(x$lower, fit), .b(x$upper, fit), digits)), paste0(.meas(fit)$abbr, " (", .ci_word(fit), ")")); .forest(d, left, right, me, nat, xlim, .fav(favours, fit), title = title, caption = caption)
}
#' @rdname plot_forest
#' @export
plot_forest.om_loo <- function(x, digits = 2, xlim = NULL, favours = NULL, title = "Leave-one-out analysis", ...) .forest_simple(x, attr(x, "fit"), x$label, "Random effects model", digits, xlim, favours, title, stats::setNames(list(ifelse(is.na(x$I2), "", sprintf("%.0f%%", 100 * x$I2))), "I\u00b2"))
#' @rdname plot_forest
#' @export
plot_forest.om_cum <- function(x, digits = 2, xlim = NULL, favours = NULL, title = "Cumulative meta-analysis", ...) .forest_simple(x, attr(x, "fit"), x$label, "Study added", digits, xlim, favours, title, list(Studies = as.character(x$k)))

.forest_nma <- function(x, model, reference, prediction, xlim, digits, favours, title) {
  e <- .est(x, model); s <- .score(x, model); o <- names(sort(s, decreasing = TRUE)); by <- .is_bayes(x); r <- reference %||% x$ref; me <- x$measure; prediction <- prediction && !is.null(e$pred_lower) && (!by || x$model == "random") && (by || model == "random")
  blocks <- if (identical(r, "all")) lapply(seq_len(length(o) - 1), function(j) list(r = rev(o)[j], t = o[seq_len(length(o) - j)])) else { if (!r %in% o) .stopf("Unknown treatment '%s'.", r); list(list(r = r, t = setdiff(o, r))) }
  D <- .direct(x$nd); nk <- function(a, b) { i <- (D$treat1 == a & D$treat2 == b) | (D$treat1 == b & D$treat2 == a); if (any(i)) as.character(D$k[i]) else "0" }; dl <- list(); lab <- eff <- k <- sc <- pr <- character()
  for (b in blocks) { if (length(blocks) > 1) { dl[[length(dl) + 1]] <- .fr("head"); lab <- c(lab, paste("versus", b$r)); eff <- c(eff, ""); k <- c(k, ""); sc <- c(sc, ""); pr <- c(pr, "") }
    for (t in b$t) { dl[[length(dl) + 1]] <- .fr("study", e$TE[t, b$r], e$lower[t, b$r], e$upper[t, b$r], 1); lab <- c(lab, paste0(if (length(blocks) > 1) "  ", t)); eff <- c(eff, .fmt_ci(.b(e$TE[t, b$r], x), .b(e$lower[t, b$r], x), .b(e$upper[t, b$r], x), digits)); k <- c(k, nk(t, b$r)); sc <- c(sc, .fmt(100 * s[t], 0)); pr <- c(pr, if (prediction) paste(.fmt(.b(e$pred_lower[t, b$r], x), digits), "to", .fmt(.b(e$pred_upper[t, b$r], x), digits)) else "") } }
  d <- do.call(rbind, dl); if (prediction) { i <- which(d$kind == "study"); P <- d[i, ]; pl <- pu <- numeric(); for (b in blocks) for (t in b$t) { pl <- c(pl, e$pred_lower[t, b$r]); pu <- c(pu, e$pred_upper[t, b$r]) } }
  ab <- .meas(x)$abbr; right <- list(eff); names(right) <- paste0(ab, " (", .ci_word(x), ")"); if (prediction) right[["Prediction\ninterval"]] <- pr; right[[if (by) "SUCRA" else "P-score"]] <- sc
  fv <- if (is.null(favours)) { if (length(blocks) > 1) c("Favours treatment", "Favours comparator") else c("Favours treatment", paste("Favours", r)) } else if (anyNA(favours)) NULL else favours; if (is.null(favours) && x$better == "higher") fv <- rev(fv)
  xl <- xlim; if (is.null(xl) && prediction) { v <- range(d$lower, d$upper, pl, pu, 0, na.rm = TRUE); xl <- if (.meas(x)$scale == "log") exp(v) else v }
  p <- .forest(d, list(Treatment = lab, `Direct\nstudies` = k), right, me, FALSE, xl, fv, title = title %||% (if (length(blocks) > 1) "All network comparisons" else paste("Treatment effects versus", r)), caption = sprintf("%s network meta-analysis, %s; tau = %s.%s", if (by) "Bayesian" else "Frequentist", .model_lab(x, model), .fmt(sqrt(if (!by && model == "common") 0 else x$tau2), 2), if (prediction) " Thin orange lines are prediction intervals." else ""))
  if (prediction) { # prediction intervals sit behind the confidence intervals
    sz <- attr(p, "om_size"); N <- nrow(d); yy <- rev(seq_len(N))[i]; X <- .forest_x(p); p <- p + ggplot2::annotate("segment", x = X(pl), xend = X(pu), y = yy - .26, yend = yy - .26, colour = .col$orange, linewidth = .5); p <- .size(p, sz[1], sz[2]) }
  p
}
#' @rdname plot_forest
#' @export
plot_forest.om_nma <- function(x, model = c("random", "common"), reference = NULL, prediction = TRUE, xlim = NULL, digits = 2, favours = NULL, title = NULL, ...) .forest_nma(x, match.arg(model), reference, prediction, xlim, digits, favours, title)
#' @rdname plot_forest
#' @export
plot_forest.om_bnma <- function(x, reference = NULL, prediction = TRUE, xlim = NULL, digits = 2, favours = NULL, title = NULL, ...) .forest_nma(x, "random", reference, prediction, xlim, digits, favours, title)

#' @rdname plot_forest
#' @export
plot_forest.om_split <- function(x, xlim = NULL, digits = 2, title = "Direct versus indirect evidence", ...) {
  me <- attr(x, "measure"); dl <- list(); lab <- eff <- pv <- k <- character(); for (i in seq_len(nrow(x))) { dl[[length(dl) + 1]] <- .fr("head"); lab <- c(lab, paste(x$treat1[i], "vs", x$treat2[i])); eff <- c(eff, ""); pv <- c(pv, .fmt_p(x$p[i])); k <- c(k, "")
    for (v in c("direct", "indirect", "network")) { q <- unlist(x[i, c(v, paste0(v, c("_lower", "_upper")))]); z <- .fr(if (v == "network") "diamond" else "study", q[1], q[2], q[3], 1); dl[[length(dl) + 1]] <- z; lab <- c(lab, paste0("  ", c(direct = "Direct", indirect = "Indirect", network = "Network")[[v]])); eff <- c(eff, .fmt_ci(.bt(q[1], me), .bt(q[2], me), .bt(q[3], me), digits)); pv <- c(pv, ""); k <- c(k, if (v == "direct") as.character(x$k[i]) else "") } }
  .forest(do.call(rbind, dl), list(Comparison = lab, Studies = k), stats::setNames(list(eff, pv), c(sprintf("%s (%g%% %s)", .minfo(me)$abbr, 100 * attr(x, "level"), if (attr(x, "bayes")) "CrI" else "CI"), "p")), me, FALSE, xlim, NULL, title = title, caption = "p tests the difference between direct and indirect evidence.")
}
#' @rdname plot_forest
#' @export
plot_forest.om_loops <- function(x, xlim = NULL, digits = 2, title = "Loop-specific inconsistency", ...) { if (!nrow(x)) .stopf("The network has no closed loops with independent evidence."); me <- attr(x, "measure"); r <- .minfo(me)$scale == "log"; g <- if (r) exp else identity; m2 <- if (r) "GENR" else "GEN"
  .forest(.fr("study", x$IF, x$lower, x$upper, 1), list(Loop = x$loop), stats::setNames(list(.fmt_ci(g(x$IF), g(x$lower), g(x$upper), digits), .fmt_p(x$p)), c(if (r) "Ratio of ratios (95% CI)" else "Difference (95% CI)", "p")), m2, FALSE, xlim, NULL, title = title, axis_title = if (r) "Ratio of direct to indirect estimate (log scale)" else "Absolute inconsistency factor") }
#' @rdname plot_forest
#' @export
plot_forest.om_cnma <- function(x, model = c("random", "common"), xlim = NULL, digits = 2, title = "Incremental component effects", ...) { r <- x[[match.arg(model)]]$comp; me <- x$measure; .forest(.fr("study", r$est, r$lower, r$upper, 1), list(Component = r$component), stats::setNames(list(.fmt_ci(.bt(r$est, me), .bt(r$lower, me), .bt(r$upper, me), digits), .fmt_p(r$p)), c(paste0("Incremental ", .minfo(me)$abbr, " (95% CI)"), "p")), me, FALSE, xlim, NULL, title = title, caption = sprintf("Additive model; inactive component: %s.", x$inactive)) }

# Map data values to the x coordinate of a finished forest plot
.forest_x <- function(p) { m <- attr(p, "om_xmap"); function(v) m[1] + (pmin(pmax(v, m[3]), m[4]) - m[3]) / (m[4] - m[3]) * m[2] }
