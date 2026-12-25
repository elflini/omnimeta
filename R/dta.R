# Diagnostic test accuracy ---------------------------------------------------------------------------

#' Meta-analysis of diagnostic test accuracy
#'
#' Bivariate random-effects model for logit sensitivity and logit false-positive rate (Reitsma et al. 2005),
#' fitted by REML or ML, with the implied hierarchical SROC curve.
#'
#' @param data Data frame with one 2x2 table per study.
#' @param tp,fp,fn,tn Cell counts.
#' @param study Study labels.
#' @param method `"REML"` or `"ML"`.
#' @param cc Continuity correction, added to all cells of all studies when any study has a zero cell.
#' @param level Confidence level.
#' @return Object of class `om_dta`.
#' @references Reitsma JB et al. J Clin Epidemiol 2005;58:982-990. Harbord RM et al. Biostatistics 2007;8:239-251.
#' @examples
#' ma_dta(dvt, tp = tp, fp = fp, fn = fn, tn = tn, study = study)
#' @export
ma_dta <- function(data, tp, fp, fn, tn, study = NULL, method = c("REML", "ML"), cc = 0.5, level = 0.95) {
  .need_level(level); method <- match.arg(method); env <- parent.frame(); mc <- match.call(); g <- function(n) .pick(mc[[n]], data, env)
  d <- data.frame(tp = as.numeric(g("tp")), fp = as.numeric(g("fp")), fn = as.numeric(g("fn")), tn = as.numeric(g("tn"))); d$study <- as.character(g("study") %||% paste("Study", seq_len(nrow(d)))); ok <- stats::complete.cases(d) & d$tp + d$fn > 0 & d$fp + d$tn > 0; note <- if (any(!ok)) sprintf("%d study(ies) with incomplete tables were removed.", sum(!ok)); d <- d[ok, ]; k <- nrow(d)
  if (k < 4) .stopf("The bivariate model needs at least 4 studies.")
  if (anyDuplicated(d$study)) d$study <- make.unique(d$study, sep = " #")
  a <- if (any(d[1:4] == 0)) cc else 0; if (a > 0) note <- c(note, sprintf("Continuity correction of %g added to all studies.", a)); x <- d[1:4] + a
  Y <- cbind(log(x$tp / x$fn), log(x$fp / x$tn)); V <- cbind(1 / x$tp + 1 / x$fn, 1 / x$fp + 1 / x$tn)
  par2 <- function(p) { L <- matrix(c(exp(p[1]), p[2], 0, exp(p[3])), 2); L %*% t(L) }
  ev <- function(p) { S <- par2(p); W <- lapply(seq_len(k), function(i) solve(S + diag(V[i, ]))); P <- Reduce(`+`, W); m <- solve(P, Reduce(`+`, lapply(seq_len(k), function(i) W[[i]] %*% Y[i, ]))); q <- sum(vapply(seq_len(k), function(i) { r <- Y[i, ] - m; drop(t(r) %*% W[[i]] %*% r) - log(det(W[[i]])) }, 1)); list(nll = .5 * (q + if (method == "REML") log(det(P)) else 0), m = drop(m), V = solve(P), S = S) }
  s <- pmax(apply(Y, 2, stats::var) - colMeans(V), .02); st <- list(c(log(sqrt(s[1])), 0, log(sqrt(s[2]))), c(log(.5), .1, log(.5)), c(log(.5), -.1, log(.5))); f <- function(p) { r <- tryCatch(ev(p)$nll, error = function(e) 1e8); if (is.finite(r)) r else 1e8 }
  o <- lapply(st, function(p) { z <- stats::optim(p, f, control = list(maxit = 2000, reltol = 1e-12)); stats::optim(z$par, f, method = "BFGS", control = list(maxit = 500, reltol = 1e-14)) }); o <- o[[which.min(vapply(o, `[[`, 1, "value"))]]; e <- ev(o$par); z <- stats::qnorm(1 - (1 - level) / 2)
  ci <- function(m, v) c(est = m, lower = m - z * sqrt(v), upper = m + z * sqrt(v)); sen <- stats::plogis(ci(e$m[1], e$V[1, 1])); spe <- stats::plogis(ci(-e$m[2], e$V[2, 2]))
  R <- .with_seed(1, matrix(stats::rnorm(2e5), ncol = 2) %*% chol(e$V)); R <- sweep(R, 2, e$m, "+"); se <- stats::plogis(R[, 1]); fpr <- stats::plogis(R[, 2]); q <- function(v) c(est = NA, .quant(v, c((1 - level) / 2, 1 - (1 - level) / 2))); pt <- stats::plogis(e$m)
  h <- function(p, v) { r <- q(v); r[1] <- p; names(r) <- c("est", "lower", "upper"); r }
  sr <- function(x) e$m[1] + e$S[1, 2] / e$S[2, 2] * (x - e$m[2]); gr <- seq(.001, .999, length.out = 999); hsroc <- function(f0) { b <- (e$S[2, 2] / e$S[1, 1])^.25; L <- b * e$m[1] + e$m[2] / b * -1; stats::plogis((L + stats::qlogis(f0) / b) / b) }
  auc <- function(v) sum(diff(gr) * (utils::head(v, -1) + v[-1]) / 2)
  structure(list(data = d, y = Y, v = V, k = k, mu = e$m, vcov = e$V, Sigma = e$S, rho = e$S[1, 2] / sqrt(e$S[1, 1] * e$S[2, 2]), sens = sen, spec = spe, lr_pos = h(pt[1] / pt[2], se / fpr), lr_neg = h((1 - pt[1]) / (1 - pt[2]), (1 - se) / (1 - fpr)), dor = h(exp(e$m[1] - e$m[2]), exp(R[, 1] - R[, 2])),
    sroc = sr, hsroc = hsroc, auc = auc(stats::plogis(sr(stats::qlogis(gr)))), auc_hsroc = auc(hsroc(gr)), method = method, logLik = -e$nll, notes = note, opt = list(level = level)), class = "om_dta")
}
#' @export
print.om_dta <- function(x, ...) { print(tab_dta(x)); invisible(x) }

#' Diagnostic accuracy table
#'
#' @param x Result of [ma_dta()].
#' @param prevalence Optional pre-test probabilities for which predictive values are added.
#' @return An `om_table`.
#' @examples
#' tab_dta(ma_dta(dvt, tp, fp, fn, tn, study), prevalence = c(0.1, 0.3))
#' @export
tab_dta <- function(x, prevalence = NULL) {
  .need_obj(x, "om_dta", "x"); if (!is.null(prevalence)) .need_risk(prevalence, "prevalence")
  f <- function(v, d = 2) .fmt_ci(v[1], v[2], v[3], d); r <- list(c("Sensitivity", f(x$sens, 3)), c("Specificity", f(x$spec, 3)), c("Positive likelihood ratio", f(x$lr_pos)), c("Negative likelihood ratio", f(x$lr_neg)), c("Diagnostic odds ratio", f(x$dor, 1)), c("AUC of the SROC curve", .fmt(x$auc, 3)), c("SD of logit sensitivity", .fmt(sqrt(x$Sigma[1, 1]), 3)), c("SD of logit false-positive rate", .fmt(sqrt(x$Sigma[2, 2]), 3)), c("Correlation", .fmt(x$rho, 3)))
  for (p in prevalence) { a <- x$sens[1]; b <- x$spec[1]; r[[length(r) + 1]] <- c(sprintf("PPV / NPV at prevalence %g", p), sprintf("%.3f / %.3f", a * p / (a * p + (1 - b) * (1 - p)), b * (1 - p) / (b * (1 - p) + (1 - a) * p))) }
  d <- as.data.frame(do.call(rbind, r)); names(d) <- c("Quantity", sprintf("Estimate (%g%% CI)", 100 * x$opt$level)); om_table(d, sprintf("Diagnostic accuracy, bivariate model (%s), %d studies", x$method, x$k), c("Intervals of the likelihood ratios and the diagnostic odds ratio are simulation-based.", x$notes))
}
