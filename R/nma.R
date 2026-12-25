# Frequentist network meta-analysis ----------------------------------------------------

# y = X b + u + e, Var(e) = S, Var(u) = tau2 * Sigma. After whitening S and rotating, both
# covariance matrices are diagonal: Var = 1 + tau2 * D.
.mm_prep <- function(y, S, Sig, X) {
  Li <- solve(t(chol(S))); e <- eigen(Li %*% Sig %*% t(Li), symmetric = TRUE)
  Tm <- t(e$vectors) %*% Li
  list(y = drop(Tm %*% y), X = Tm %*% X, D = pmax(e$values, 0), T = Tm)
}

.mm_fit <- function(m, tau2 = 0) {
  w <- 1 / (1 + tau2 * m$D); XtW <- t(m$X * w); A <- solve(XtW %*% m$X); b <- drop(A %*% (XtW %*% m$y))
  r <- m$y - drop(m$X %*% b)
  list(b = b, vcov = A, Q = sum(w * r^2), w = w)
}

.mm_tau2 <- function(m, method = "REML") {
  n <- length(m$y); p <- ncol(m$X); df <- n - p
  if (method == "FE" || df < 1) return(0)
  f0 <- .mm_fit(m)
  if (method == "DL") {
    tr <- sum(m$D) - sum(diag(f0$vcov %*% (t(m$X * m$D) %*% m$X)))
    return(max(0, (f0$Q - df) / tr))
  }
  ub <- 100 * max(f0$Q / df, 1) / stats::median(m$D)
  if (method == "PM") {
    q <- function(t) .mm_fit(m, t)$Q - df
    if (q(0) <= 0) return(0)
    while (q(ub) > 0) ub <- ub * 10
    return(stats::uniroot(q, c(0, ub), tol = 1e-12)$root)
  }
  nll <- function(t) { f <- .mm_fit(m, t); 0.5 * (sum(log(1 + t * m$D)) + f$Q - (if (method == "REML") as.numeric(determinant(f$vcov)$modulus) else 0)) }
  g <- c(0, exp(seq(log(ub) - 25, log(ub), length.out = 60))); v <- vapply(g, nll, 1); i <- which.min(v)
  o <- stats::optimize(nll, c(g[max(1, i - 1)], g[min(length(g), i + 1)]), tol = 1e-12)
  if (o$objective < v[1] - 1e-12) o$minimum else 0
}

.mm_tau2_ci <- function(m, level) {
  df <- length(m$y) - ncol(m$X); if (df < 1) return(c(NA_real_, NA_real_)); a <- (1 - level) / 2
  f <- function(tg) { q <- function(t) .mm_fit(m, t)$Q - tg; if (q(0) <= 0) return(0)
    ub <- 1; while (q(ub) > 0 && ub < 1e14) ub <- ub * 10; stats::uniroot(q, c(0, ub), tol = 1e-10)$root }
  c(f(stats::qchisq(1 - a, df)), f(stats::qchisq(a, df)))
}

# Design for contrasts against each study's first arm.
# spec: type = "consistency", "ume", "split" (pair = c(a, b), effect b vs a), "design";
#       C = component matrix; cov = list(x, type)
.nma_design <- function(nd, spec = list(type = "consistency")) {
  tr <- nd$trts; st <- nd$studies
  rows <- do.call(rbind, lapply(seq_along(st), function(i) { s <- st[[i]]
    data.frame(i = i, study = s$study, base = s$trts[1], trt = s$trts[-1], stringsAsFactors = FALSE) }))
  n <- nrow(rows); E <- diag(length(tr)); dimnames(E) <- list(tr, tr)
  X <- E[rows$trt, , drop = FALSE] - E[rows$base, , drop = FALSE]
  if (spec$type == "ume") {
    key <- paste(rows$trt, rows$base, sep = " vs "); u <- unique(key[order(match(rows$base, tr), match(rows$trt, tr))])
    X <- outer(key, u, "==") + 0; colnames(X) <- u
  } else if (spec$type == "design") {
    key <- paste0(.design_of(nd)[rows$i], " | ", rows$trt, " vs ", rows$base); u <- unique(key)
    X <- outer(key, u, "==") + 0; colnames(X) <- u
  } else if (!is.null(spec$C)) X <- X %*% spec$C[tr, , drop = FALSE]
  else X <- X[, -1, drop = FALSE]
  if (spec$type == "split") { # in studies with both treatments, shift their arms by -omega/2 and +omega/2
    both <- vapply(st, function(z) all(spec$pair %in% z$trts), TRUE)[rows$i]; h <- function(t) (t == spec$pair[2]) / 2 - (t == spec$pair[1]) / 2
    X <- cbind(X, .omega = both * (h(rows$trt) - h(rows$base)))
  }
  if (!is.null(spec$cov)) {
    x <- spec$cov$x[rows$i]; a <- (rows$trt != nd$ref) - (rows$base != nd$ref)
    if (spec$cov$type == "common") X <- cbind(X, `beta (vs reference)` = x * a)
    else { B <- (E[rows$trt, -1, drop = FALSE] - E[rows$base, -1, drop = FALSE]) * x; colnames(B) <- paste0("beta: ", tr[-1])
      keep <- apply(B, 2, function(z) any(z != 0)); X <- cbind(X, B[, keep, drop = FALSE]) }
  }
  rownames(X) <- NULL
  list(y = unlist(lapply(st, `[[`, "y"), use.names = FALSE), S = .blockdiag(lapply(st, `[[`, "S")),
       Sig = .blockdiag(lapply(st, function(s) { m <- length(s$trts) - 1; matrix(.5, m, m) + diag(.5, m) })),
       X = X, rows = rows, st = st)
}

.effects <- function(b, V, trts, level, dfr = Inf) {
  K <- length(trts); d <- c(0, b); W <- rbind(0, cbind(0, V)); dimnames(W) <- list(trts, trts); names(d) <- trts
  TE <- outer(d, d, "-"); v <- diag(W); se <- sqrt(pmax(outer(v, v, "+") - 2 * W, 0)); dimnames(TE) <- dimnames(se) <- list(trts, trts)
  cr <- if (is.finite(dfr)) stats::qt(1 - (1 - level) / 2, dfr) else stats::qnorm(1 - (1 - level) / 2)
  p <- if (is.finite(dfr)) 2 * stats::pt(-abs(TE / se), dfr) else 2 * stats::pnorm(-abs(TE / se))
  list(d = d, vcov = W, TE = TE, se = se, lower = TE - cr * se, upper = TE + cr * se, p = p, df = dfr)
}

#' Frequentist network meta-analysis
#'
#' Generalised least squares for the contrast-based model with full handling of multi-arm studies,
#' equivalent to the graph-theoretical approach. Common- and random-effects results are always both
#' returned.
#'
#' @param nd Network data from [nma_data()] or [nma_data_contrast()].
#' @param method Between-study variance estimator: `"REML"` (default), `"DL"`, `"ML"`, `"PM"` or `"FE"`.
#' @param ci `"z"` (default) or `"HK"`, which scales the covariance matrix by the generalised Q
#'   statistic (never below 1) and uses a t distribution.
#' @param pooling `"IV"`, or `"GLMM"` for the exact binomial or Poisson likelihood (OR, IRR; needs
#'   \pkg{lme4}), which avoids continuity corrections.
#' @param covariate Name of a study-level covariate for network meta-regression.
#' @param interaction `"common"` (one coefficient for all treatments versus the reference) or
#'   `"separate"`.
#' @param center Centre the covariate at its mean? Relative effects then apply at that mean.
#' @param level Confidence level.
#' @return Object of class `om_nma`.
#' @seealso [nma_bayes()], [nma_inconsistency()], [node_split()], [contributions()], [nma_components()].
#' @examples
#' nd <- nma_data(smoking, study, treatment, "OR", event = quit, n = n, better = "higher")
#' fit <- nma(nd)
#' fit
#' tab_league(fit)
#' @export
nma <- function(nd, method = "REML", ci = c("z", "HK"), pooling = c("IV", "GLMM"), covariate = NULL,
                interaction = c("common", "separate"), center = TRUE, level = 0.95) {
  .need_obj(nd, "om_nd", "nd"); .need_level(level)
  ci <- match.arg(ci); pooling <- match.arg(pooling); interaction <- match.arg(interaction)
  method <- match.arg(toupper(method), c("REML", "DL", "ML", "PM", "FE"))
  .check_connected(nd); note <- nd$notes
  cv <- .nma_cov(nd, covariate, interaction, center); nd <- cv$nd
  D <- .nma_design(nd, list(type = "consistency", cov = cv$cov))
  if (.rank(D$X) < ncol(D$X)) .stopf("The covariate effect is not estimable in this network. Try interaction = \"common\".")
  m <- .mm_prep(D$y, D$S, D$Sig, D$X); f0 <- .mm_fit(m); t2 <- .mm_tau2(m, method); f1 <- .mm_fit(m, t2)
  n <- length(D$y); df <- n - ncol(D$X); q <- length(nd$trts) - 1; j <- seq_len(q); dfr <- Inf
  V0 <- f0$vcov; V1 <- f1$vcov; b0 <- f0$b; b1 <- f1$b
  if (ci == "HK" && df >= 1) { V1 <- V1 * max(1, f1$Q / df); dfr <- df }
  if (pooling == "GLMM") {
    if (!nd$measure %in% c("OR", "IRR") || nd$level != "arm" || !is.null(covariate))
      .stopf("pooling = \"GLMM\" needs arm-level OR or IRR data and no covariate.")
    a <- nd$arms; L <- data.frame(study = factor(a$study), ev = a$event, arm = factor(seq_len(nrow(a))))
    if (nd$measure == "IRR") L$off <- log(a$time) else L$n <- a$n
    tn <- paste0("t", seq_len(q)); for (z in seq_len(q)) L[[tn[z]]] <- as.numeric(a$treat == nd$trts[z + 1])
    g <- .fit_glmm(L, tn, nd$measure == "IRR", TRUE)
    b0 <- unname(g$common$b); V0 <- unname(g$common$vcov); b1 <- unname(g$random$b); V1 <- unname(g$random$vcov); t2 <- g$tau2; dfr <- Inf; ci <- "z"
    note <- c(setdiff(note, grep("Continuity", note, value = TRUE)), "Relative effects and tau-squared come from the GLMM; Q, I-squared and inconsistency statistics use inverse-variance contrasts.")
  }
  i2 <- .i2(f0$Q, df, level)
  out <- list(nd = nd, trts = nd$trts, ref = nd$ref, measure = nd$measure, better = nd$better, call = match.call(),
    opt = list(method = method, ci = ci, pooling = pooling, level = level),
    common = .effects(b0[j], V0[j, j, drop = FALSE], nd$trts, level),
    random = .effects(b1[j], V1[j, j, drop = FALSE], nd$trts, level, dfr),
    tau2 = t2, tau2_ci = if (method == "FE") c(NA, NA) else .mm_tau2_ci(m, level),
    Q = f0$Q, df = df, pQ = if (df >= 1) stats::pchisq(f0$Q, df, lower.tail = FALSE) else NA_real_,
    I2 = i2$I2, I2_ci = c(i2$I2_lb, i2$I2_ub), k = length(nd$studies), notes = note)
  if (!is.null(covariate)) {
    i <- seq_len(ncol(D$X))[-j]; s <- sqrt(diag(V1)[i])
    out$reg <- cbind(term = colnames(D$X)[i], .test_row(b1[i], s, dfr, level)); out$covariate <- covariate
    out$cov_center <- cv$center; out$cov_x <- cv$cov$x; out$reg_vcov <- V1; out$reg_b <- b1; out$interaction <- interaction
  }
  # prediction interval, t distribution on the residual df of the network
  pdf <- max(1, df); s <- sqrt(out$random$se^2 + t2); cr <- stats::qt(1 - (1 - level) / 2, pdf)
  out$random$pred_lower <- out$random$TE - cr * s; out$random$pred_upper <- out$random$TE + cr * s
  diag(out$random$pred_lower) <- diag(out$random$pred_upper) <- 0
  structure(out, class = "om_nma")
}

.check_connected <- function(nd) if (length(unique(nd$subnets)) > 1)
  .stopf("%s Analyse one part with nma_subset(), or use nma_components() if the parts share components.",
         grep("disconnected", nd$notes, value = TRUE)[1] %||% "The network is disconnected.")

.nma_cov <- function(nd, covariate, type, center) {
  if (is.null(covariate)) return(list(nd = nd, cov = NULL, center = NA))
  if (!covariate %in% names(nd$cov)) .stopf("'%s' is not a study-level covariate. Available: %s.", covariate, paste(names(nd$cov), collapse = ", "))
  x <- nd$cov[[covariate]]; if (is.character(x) || is.factor(x)) {
    l <- sort(unique(as.character(x))); if (length(l) != 2) .stopf("Categorical covariates must have exactly 2 levels.")
    x <- as.numeric(as.character(x) == l[2])
  }
  x <- as.numeric(x)
  if (anyNA(x)) {
    nd <- .keep_studies(nd, names(nd$studies)[!is.na(x)]); nd$notes <- c(nd$notes, sprintf("%d study(ies) without '%s' were removed.", sum(is.na(x)), covariate)); x <- x[!is.na(x)]
    .check_connected(nd)
  }
  cen <- if (center) mean(x) else 0
  list(nd = nd, cov = list(x = x - cen, type = type), center = cen)
}

.keep_studies <- function(nd, ids) {
  nd$studies <- nd$studies[ids]; nd$cov <- nd$cov[ids, , drop = FALSE]; if (!is.null(nd$arms)) nd$arms <- nd$arms[nd$arms$study %in% ids, ]
  u <- unique(unlist(lapply(nd$studies, `[[`, "trts"))); nd$trts <- nd$trts[nd$trts %in% u]
  if (!nd$ref %in% u) nd$ref <- nd$trts[1]
  nd$studies <- lapply(nd$studies, .sort_study, trts = nd$trts)
  nd$subnets <- .components(nd); nd
}

.eff <- function(fit, model = "random") fit[[.model_arg(model)]]

#' @export
print.om_nma <- function(x, digits = 2, ...) {
  mi <- .minfo(x$measure)
  cat(sprintf("Frequentist network meta-analysis: %s\n%d studies, %d treatments\n\n", mi$label, x$k, length(x$trts)))
  f <- function(e) .fmt_ci(.bt(e$TE[-1, 1], x$measure), .bt(e$lower[-1, 1], x$measure), .bt(e$upper[-1, 1], x$measure), digits)
  d <- data.frame(Treatment = x$trts[-1], common = f(x$common), random = f(x$random), Pscore = .fmt(p_scores(x)[x$trts[-1]], 3))
  names(d)[2:4] <- c("Common effect", "Random effects", "P-score")
  cat(sprintf("%s versus %s (%g%% CI)\n", mi$abbr, x$ref, 100 * x$opt$level)); print(d, row.names = FALSE, right = FALSE)
  cat(sprintf("\nHeterogeneity/inconsistency: tau2 = %s (%s), I2 = %s%%, Q = %s (df = %d, p %s)\n", .fmt(x$tau2, 4), if (x$opt$pooling == "GLMM") "GLMM, ML" else x$opt$method,
              .fmt(100 * x$I2, 1), .fmt(x$Q, 2), x$df, .ptx(x$pQ)))
  if (!is.null(x$reg)) { cat(sprintf("\nMeta-regression on '%s' (centred at %s)\n", x$covariate, .fmt(x$cov_center, 2)))
    print(data.frame(term = x$reg$term, est = .fmt(x$reg$est, 4), lower = .fmt(x$reg$lower, 4), upper = .fmt(x$reg$upper, 4), p = .fmt_p(x$reg$p)), row.names = FALSE, right = FALSE) }
  for (s in x$notes) cat("Note:", s, "\n")
  invisible(x)
}

#' P-scores
#'
#' Frequentist analogue of SUCRA (Rücker and Schwarzer 2015).
#'
#' @param fit A fit from [nma()].
#' @param model `"random"` or `"common"`.
#' @return Named numeric vector between 0 (worst) and 1 (best).
#' @examples
#' nd <- nma_data(smoking, study, treatment, "OR", event = quit, n = n, better = "higher")
#' p_scores(nma(nd))
#' @export
p_scores <- function(fit, model = "random") {
  .need_obj(fit, "om_nma")
  e <- .eff(fit, model); z <- e$TE / e$se; if (fit$better == "lower") z <- -z; diag(z) <- NA
  P <- if (is.finite(e$df)) stats::pt(z, e$df) else stats::pnorm(z)
  rowMeans(P, na.rm = TRUE)
}

# Direct evidence -----------------------------------------------------------------------

.direct <- function(nd, tau2 = 0, level = 0.95) {
  p <- .pairs(nd); key <- paste(p$treat1, p$treat2, sep = "\r"); z <- stats::qnorm(1 - (1 - level) / 2)
  o <- order(match(p$treat2, nd$trts), match(p$treat1, nd$trts))
  do.call(rbind, lapply(unique(key[o]), function(u) {
    q <- p[key == u, ]; w <- 1 / (q$se^2 + tau2); b <- sum(w * q$te) / sum(w); s <- 1 / sqrt(sum(w)); k <- nrow(q)
    w0 <- 1 / q$se^2; b0 <- sum(w0 * q$te) / sum(w0); Q <- sum(w0 * (q$te - b0)^2)
    data.frame(treat1 = q$treat1[1], treat2 = q$treat2[1], k = k, n = sum(q$n1 + q$n2), te = b, se = s, lower = b - z * s, upper = b + z * s,
      p = 2 * stats::pnorm(-abs(b / s)), te_common = b0, se_common = 1 / sqrt(sum(w0)), Q = Q, I2 = if (k > 1) .i2(Q, k - 1)$I2 else NA_real_,
      tau2 = if (k > 1) .tau2_est(q$te, q$se^2, matrix(1, k, 1), "REML") else NA_real_, stringsAsFactors = FALSE)
  }))
}

#' Direct pairwise estimates in a network
#'
#' @param fit A fit from [nma()].
#' @param model `"random"` uses the network between-study variance; `"common"` uses zero.
#' @return Data frame with one row per direct comparison: number of studies and patients, pooled direct
#'   effect on the analysis scale, and comparison-specific heterogeneity.
#' @examples
#' nd <- nma_data(smoking, study, treatment, "OR", event = quit, n = n, better = "higher")
#' direct_evidence(nma(nd))
#' @export
direct_evidence <- function(fit, model = "random") {
  .need_obj(fit, "om_nma"); model <- .model_arg(model)
  .direct(fit$nd, if (model == "random") fit$tau2 else 0, fit$opt$level)
}

# Inconsistency ----------------------------------------------------------------------------

#' Global tests of heterogeneity and inconsistency
#'
#' Decomposes Cochran's Q into within-design heterogeneity and between-design inconsistency, and
#' tests the full design-by-treatment interaction model under common and random effects.
#'
#' @param fit A fit from [nma()].
#' @return Object of class `om_incons` with elements `decomp` (overall decomposition), `designs`
#'   (within-design Q), `dbt` (design-by-treatment test with random effects) and `detach` (between-design
#'   Q after detaching each design).
#' @references Higgins JPT et al. Res Synth Methods 2012;3:98-110. Krahn U et al. BMC Med Res Methodol 2013;13:35.
#' @examples
#' nd <- nma_data(smoking, study, treatment, "OR", event = quit, n = n, better = "higher")
#' nma_inconsistency(nma(nd))
#' @export
nma_inconsistency <- function(fit) {
  .need_obj(fit, "om_nma")
  nd <- fit$nd; des <- .design_of(nd)
  Dc <- .nma_design(nd); Dd <- .nma_design(nd, list(type = "design"))
  mc <- .mm_prep(Dc$y, Dc$S, Dc$Sig, Dc$X); md <- .mm_prep(Dd$y, Dd$S, Dd$Sig, Dd$X); fc <- .mm_fit(mc); fd <- .mm_fit(md)
  n <- length(Dc$y); dft <- n - ncol(Dc$X); dfh <- n - ncol(Dd$X); dfi <- dft - dfh; Qi <- fc$Q - fd$Q
  pv <- function(q, d) if (d > 0) stats::pchisq(max(q, 0), d, lower.tail = FALSE) else NA_real_
  dec <- data.frame(Source = c("Total", "Within designs (heterogeneity)", "Between designs (inconsistency)"),
    Q = c(fc$Q, if (dfh > 0) fd$Q else 0, if (dfi > 0) Qi else 0), df = c(dft, dfh, dfi), p = c(pv(fc$Q, dft), pv(fd$Q, dfh), pv(Qi, dfi)))
  w <- do.call(rbind, lapply(unique(des), function(u) {
    i <- which(Dc$rows$study %in% names(des)[des == u]); X <- Dd$X[i, , drop = FALSE]; X <- X[, colSums(X) > 0, drop = FALSE]
    d <- length(i) - ncol(X); q <- if (d > 0) .mm_fit(.mm_prep(Dd$y[i], Dd$S[i, i, drop = FALSE], Dd$Sig[i, i, drop = FALSE], X))$Q else 0
    data.frame(Design = u, Studies = sum(des == u), Q = q, df = d, p = pv(q, d))
  }))
  # random effects: tau2 from the design-by-treatment model, Wald test of the interaction
  tw <- if (dfh > 0) .mm_tau2(md, "DL") else 0; twr <- if (dfh > 0) .mm_tau2(md, "REML") else 0
  wald <- function(t2) { f <- .mm_fit(md, t2); r <- .mm_fit(mc, t2)$Q - f$Q; c(Q = r, df = dfi, p = pv(r, dfi)) }
  dbt <- rbind(cbind(data.frame(Model = "Random effects, DL", tau2_within = tw), t(wald(tw))),
               cbind(data.frame(Model = "Random effects, REML", tau2_within = twr), t(wald(twr))))
  det_ <- NULL
  if (dfi > 0) det_ <- do.call(rbind, lapply(unique(des), function(u) {
    X <- .detach(Dc, des, u); r <- .rank(X); X <- X[, qr(X, tol = 1e-9)$pivot[seq_len(r)], drop = FALSE]
    q <- .mm_fit(.mm_prep(Dc$y, Dc$S, Dc$Sig, X))$Q - fd$Q; d <- n - r - dfh
    if (d == dfi) return(NULL)   # detaching this design does not touch any loop
    data.frame(Design = u, Q = max(0, q), df = d, p = pv(q, d))
  }))
  structure(list(decomp = dec, designs = w, dbt = dbt, detach = det_, fit = fit), class = "om_incons")
}
.detach <- function(Dc, des, u) {
  i <- Dc$rows$study %in% names(des)[des == u]; k <- unique(Dc$rows$trt[i]); Z <- outer(Dc$rows$trt, k, "==") * i
  X <- Dc$X; X[i, ] <- 0; cbind(X, Z)
}

#' @export
print.om_incons <- function(x, ...) {
  print(om_table(x$decomp, "Decomposition of Cochran's Q (common effect)"), digits = 2); cat("\n")
  print(om_table(x$dbt, "Design-by-treatment interaction (random effects)"), digits = 3); invisible(x)
}

# A pair can be split if it stays connected after removing every study that contains both treatments.
.splittable <- function(nd) {
  p <- .pairs(nd); u <- unique(p[c("treat1", "treat2")]); u <- u[order(match(u$treat2, nd$trts), match(u$treat1, nd$trts)), ]
  ok <- vapply(seq_len(nrow(u)), function(i) { x <- nd; pr <- c(u$treat1[i], u$treat2[i]); x$studies <- Filter(function(z) !all(pr %in% z$trts), nd$studies); cm <- .components(x); cm[[pr[1]]] == cm[[pr[2]]] }, TRUE)
  cbind(u, ok = ok)
}

#' Node-splitting: direct versus indirect evidence
#'
#' For every comparison with both direct and indirect evidence, estimates the two sources separately and
#' tests their difference. Works for frequentist and Bayesian fits. In the frequentist case `tau2` is
#' re-estimated in every split model.
#'
#' In a multi-arm study that contains both treatments, the inconsistency is divided equally between the two
#' arms (the symmetric side-splitting of White 2015), so results do not depend on the reference treatment. Other
#' software assigns it to one arm and can give slightly different values in networks with multi-arm studies.
#' A comparison is split only if it stays connected after removing all studies that contain both treatments.
#'
#' @param fit A fit from [nma()] or [nma_bayes()].
#' @param comparisons Optional subset, as a list of `c(treat1, treat2)` pairs.
#' @param model `"random"` or `"common"` (frequentist fits only; Bayesian fits use their own model).
#' @param ... Passed on to the sampler for Bayesian fits (e.g. `n_iter`).
#' @return Object of class `om_split`: one row per comparison with direct, indirect and network
#'   estimates on the analysis scale, their difference and its p-value.
#' @references Dias S et al. Stat Med 2010;29:932-944. White IR. Stata J 2015;15:951-985.
#'   van Valkenhoef G et al. Res Synth Methods 2016;7:80-93.
#' @examples
#' nd <- nma_data(smoking, study, treatment, "OR", event = quit, n = n, better = "higher")
#' node_split(nma(nd))
#' @export
node_split <- function(fit, comparisons = NULL, model = "random", ...) UseMethod("node_split")

#' @export
node_split.default <- function(fit, comparisons = NULL, model = "random", ...) .need_obj(fit, c("om_nma", "om_bnma"))

.split_pairs <- function(nd, comparisons) {
  s <- .splittable(nd)
  if (!is.null(comparisons)) {
    k <- function(a, b) paste(pmin(a, b), pmax(a, b), sep = "\r"); s <- s[k(s$treat1, s$treat2) %in% vapply(comparisons, function(z) k(z[1], z[2]), ""), ]
  }
  s <- s[s$ok, ]; if (!nrow(s)) .stopf("No comparison has both direct and independent indirect evidence, so there is nothing to split."); s
}

#' @export
node_split.om_nma <- function(fit, comparisons = NULL, model = "random", ...) {
  nd <- fit$nd; s <- .split_pairs(nd, comparisons); z <- stats::qnorm(1 - (1 - fit$opt$level) / 2); e <- .eff(fit, model); np <- .pairs(nd)
  r <- do.call(rbind, lapply(seq_len(nrow(s)), function(i) {
    a <- s$treat2[i]; b <- s$treat1[i]; D <- .nma_design(nd, list(type = "split", pair = c(a, b))); m <- .mm_prep(D$y, D$S, D$Sig, D$X)
    t2 <- if (model == "common") 0 else .mm_tau2(m, fit$opt$method); f <- .mm_fit(m, t2); q <- ncol(D$X)
    ci <- stats::setNames(numeric(q), colnames(D$X)); if (b != nd$ref) ci[b] <- 1
    if (a != nd$ref) ci[a] <- ci[a] - 1
    df_ <- as.numeric(seq_len(q) == q); cd <- ci + df_; est <- function(cc) c(sum(cc * f$b), sqrt(drop(t(cc) %*% f$vcov %*% cc)))
    d <- est(cd); ind <- est(ci); di <- est(df_)
    data.frame(treat1 = b, treat2 = a, k = sum(np$treat1 == b & np$treat2 == a), direct = d[1], direct_lower = d[1] - z * d[2], direct_upper = d[1] + z * d[2],
      indirect = ind[1], indirect_lower = ind[1] - z * ind[2], indirect_upper = ind[1] + z * ind[2], network = e$TE[b, a], network_lower = e$lower[b, a], network_upper = e$upper[b, a],
      diff = di[1], diff_lower = di[1] - z * di[2], diff_upper = di[1] + z * di[2], p = 2 * stats::pnorm(-abs(di[1] / di[2])), tau2 = t2)
  }))
  structure(r, class = c("om_split", "data.frame"), measure = nd$measure, bayes = FALSE, level = fit$opt$level, ref = nd$ref)
}

#' Loop-specific inconsistency
#'
#' Bucher-type inconsistency factors for all closed triangles and chordless quadrilaterals.
#'
#' @param fit A fit from [nma()].
#' @param model `"random"` uses the network between-study variance; `"common"` uses zero.
#' @return Data frame of class `om_loops` with the inconsistency factor (absolute difference on the
#'   analysis scale), its confidence interval truncated at zero, and the p-value.
#' @details Loops formed only by one and the same set of multi-arm studies are consistent by definition
#'   and are left out. Covariances between comparisons from the same multi-arm study are ignored, as in the
#'   usual loop-specific approach.
#' @examples
#' nd <- nma_data(smoking, study, treatment, "OR", event = quit, n = n, better = "higher")
#' loop_inconsistency(nma(nd))
#' @export
loop_inconsistency <- function(fit, model = "random") {
  .need_obj(fit, "om_nma"); model <- .model_arg(model)
  nd <- fit$nd; d <- .direct(nd, if (model == "random") fit$tau2 else 0); tr <- nd$trts; K <- length(tr)
  A <- TE <- V <- matrix(NA_real_, K, K, dimnames = list(tr, tr))
  for (i in seq_len(nrow(d))) { a <- d$treat1[i]; b <- d$treat2[i]; TE[a, b] <- d$te[i]; TE[b, a] <- -d$te[i]; V[a, b] <- V[b, a] <- d$se[i]^2 }
  E <- !is.na(TE); p <- .pairs(nd); ps <- function(a, b) p$study[(p$treat1 == a & p$treat2 == b) | (p$treat1 == b & p$treat2 == a)]
  loops <- list()
  if (K >= 3) for (z in utils::combn(tr, 3, simplify = FALSE)) if (E[z[1], z[2]] && E[z[2], z[3]] && E[z[1], z[3]]) loops[[length(loops) + 1]] <- z
  if (K >= 4) for (z in utils::combn(tr, 4, simplify = FALSE)) for (o in list(c(1, 2, 3, 4), c(1, 2, 4, 3), c(1, 3, 2, 4))) {
    y <- z[o]; if (E[y[1], y[2]] && E[y[2], y[3]] && E[y[3], y[4]] && E[y[4], y[1]] && !E[y[1], y[3]] && !E[y[2], y[4]]) loops[[length(loops) + 1]] <- y }
  loops <- Filter(function(y) { n <- length(y); ss <- lapply(seq_len(n), function(i) sort(ps(y[i], y[i %% n + 1])))
    !(length(unique(ss)) == 1L) }, loops)
  if (!length(loops)) return(structure(data.frame(loop = character(), IF = numeric(), se = numeric(), lower = numeric(), upper = numeric(), p = numeric()), class = c("om_loops", "data.frame"), measure = nd$measure))
  r <- do.call(rbind, lapply(loops, function(y) { n <- length(y); nx <- y[seq_len(n) %% n + 1]; s <- sum(TE[cbind(y, nx)]); v <- sqrt(sum(V[cbind(y, nx)]))
    data.frame(loop = paste(y, collapse = " - "), IF = abs(s), se = v, lower = max(0, abs(s) - 1.959964 * v), upper = abs(s) + 1.959964 * v, p = 2 * stats::pnorm(-abs(s / v))) }))
  structure(r[order(-r$IF), ], class = c("om_loops", "data.frame"), measure = nd$measure)
}

# Hat matrix, contributions -------------------------------------------------------------------

# Conductance of every edge within one study: minus the off-diagonal of the study Laplacian.
.study_edges <- function(s, tau2) {
  m <- length(s$trts); W <- solve(s$S + tau2 * (matrix(.5, m - 1, m - 1) + diag(.5, m - 1))); C <- cbind(-1, diag(m - 1)); L <- t(C) %*% W %*% C
  cb <- utils::combn(m, 2)
  data.frame(study = s$study, a = s$trts[cb[1, ]], b = s$trts[cb[2, ]], w = -L[t(cb)], stringsAsFactors = FALSE)
}

.hat <- function(nd, tau2) {
  e <- do.call(rbind, lapply(nd$studies, .study_edges, tau2 = tau2)); key <- paste(e$a, e$b, sep = "\r"); u <- unique(key[order(match(e$a, nd$trts), match(e$b, nd$trts))])
  w <- vapply(u, function(k) sum(e$w[key == k]), 1); ab <- do.call(rbind, strsplit(u, "\r", fixed = TRUE)); K <- length(nd$trts)
  B <- matrix(0, length(u), K, dimnames = list(NULL, nd$trts)); B[cbind(seq_along(u), match(ab[, 2], nd$trts))] <- 1; B[cbind(seq_along(u), match(ab[, 1], nd$trts))] <- -1
  Lp <- .ginv(t(B) %*% (B * w)); cb <- utils::combn(K, 2); R <- matrix(0, ncol(cb), K); R[cbind(seq_len(ncol(cb)), cb[2, ])] <- 1; R[cbind(seq_len(ncol(cb)), cb[1, ])] <- -1
  H <- R %*% Lp %*% t(B * w); nm <- function(a, b) paste(b, a, sep = " vs ")
  dimnames(H) <- list(nm(nd$trts[cb[1, ]], nd$trts[cb[2, ]]), nm(ab[, 1], ab[, 2]))
  list(H = H, edges = data.frame(a = ab[, 1], b = ab[, 2], w = unname(w)), study_edges = cbind(e, edge = match(key, u)), pairs = data.frame(a = nd$trts[cb[1, ]], b = nd$trts[cb[2, ]]))
}

# Turn one row of the hat matrix (a unit flow from a to b) into percentage contributions.
.flow_contrib <- function(h, from, to, a, b, nodes, method) {
  h[abs(h) < 1e-9] <- 0; u <- ifelse(h > 0, from, to); v <- ifelse(h > 0, to, from); f <- abs(h); n <- length(nodes); out <- numeric(length(h))
  if (method == "shortestpath") {
    repeat {
      # breadth-first search along remaining flow
      prev <- stats::setNames(rep(NA_integer_, n), nodes); seen <- a; fr <- a
      while (length(fr) && !b %in% seen) { nxt <- character(); for (z in fr) for (i in which(u == z & f > 1e-9)) if (!v[i] %in% seen) { seen <- c(seen, v[i]); prev[v[i]] <- i; nxt <- c(nxt, v[i]) }
        fr <- nxt }
      if (!b %in% seen) break
      path <- integer(); z <- b; while (z != a) { i <- prev[[z]]; path <- c(path, i); z <- u[i] }
      phi <- min(f[path]); out[path] <- out[path] + phi / length(path); f[path] <- f[path] - phi
    }
  } else {
    # random walk: every path weighted by its probability, shared equally over its edges
    tot <- vapply(nodes, function(z) sum(f[u == z]), 1); P <- ifelse(tot[u] > 0, f / tot[u], 0); act <- which(f > 0)
    Fm <- Bm <- matrix(0, n, n, dimnames = list(NULL, nodes)); Fm[1, a] <- 1; Bm[1, b] <- 1
    for (l in 2:n) for (i in act) { Fm[l, v[i]] <- Fm[l, v[i]] + Fm[l - 1, u[i]] * P[i]; Bm[l, u[i]] <- Bm[l, u[i]] + Bm[l - 1, v[i]] * P[i] }
    len <- outer(seq_len(n) - 1, seq_len(n) - 1, "+") + 1
    for (i in act) out[i] <- sum(outer(Fm[, u[i]], Bm[, v[i]]) * P[i] / len)
  }
  out
}

#' Contribution of direct comparisons and studies
#'
#' Percentage contribution of each direct comparison, and of each study, to every network estimate.
#' This is the matrix needed for CINeMA-type certainty assessments.
#'
#' @param fit A fit from [nma()].
#' @param model `"random"` or `"common"`.
#' @param method `"shortestpath"` (Papakonstantinou et al. 2018) or `"randomwalk"` (Davies et al. 2022).
#' @return Object of class `om_contrib` with matrices `comparison` (network estimates by direct
#'   comparisons), `study` (network estimates by studies), the hat matrix `H` and `direct`, the
#'   proportion of direct evidence.
#' @references Papakonstantinou T et al. F1000Research 2018;7:610. Davies AL et al. Stat Med 2022;41:2091-2114.
#' @examples
#' nd <- nma_data(smoking, study, treatment, "OR", event = quit, n = n, better = "higher")
#' round(contributions(nma(nd))$comparison, 1)
#' @export
contributions <- function(fit, model = "random", method = c("shortestpath", "randomwalk")) {
  .need_obj(fit, "om_nma"); model <- .model_arg(model); method <- match.arg(method); nd <- fit$nd; h <- .hat(nd, if (model == "random") fit$tau2 else 0); H <- h$H
  M <- t(vapply(seq_len(nrow(H)), function(i) .flow_contrib(H[i, ], h$edges$a, h$edges$b, h$pairs$a[i], h$pairs$b[i], nd$trts, method), numeric(ncol(H))))
  if (ncol(H) == 1) M <- t(M)
  dimnames(M) <- dimnames(H); M <- 100 * M / rowSums(M); se <- h$study_edges; se$share <- pmax(se$w, 0) / stats::ave(pmax(se$w, 0), se$edge, FUN = sum)
  ids <- names(nd$studies); S <- matrix(0, nrow(M), length(ids), dimnames = list(rownames(M), ids))
  for (i in seq_len(nrow(se))) S[, se$study[i]] <- S[, se$study[i]] + M[, se$edge[i]] * se$share[i]
  dp <- vapply(rownames(H), function(z) if (z %in% colnames(H)) H[z, z] else 0, 1)
  structure(list(comparison = M, study = S, H = H, direct = dp, method = method, model = model, fit = fit), class = "om_contrib")
}

#' @export
print.om_contrib <- function(x, ...) { cat(sprintf("Contribution matrix (%%), %s effects, %s method\n", x$model, x$method)); print(round(x$comparison, 1)); invisible(x) }

# Net heat (Krahn et al. 2013)
.netheat <- function(fit, tau2 = 0) {
  nd <- fit$nd; des <- .design_of(nd); u <- unique(des)
  # design-level estimates
  ds <- lapply(u, function(d) { s <- nd$studies[names(des)[des == d]]; m <- length(s[[1]]$trts) - 1; B <- matrix(.5, m, m) + diag(.5, m)
    W <- lapply(s, function(z) solve(z$S + tau2 * B)); V <- solve(Reduce(`+`, W)); list(y = drop(V %*% Reduce(`+`, Map(function(w, z) w %*% z$y, W, s))), S = V, trts = s[[1]]$trts, study = d, n = NA) }); names(ds) <- u
  n2 <- nd; n2$studies <- ds; D <- .nma_design(n2); y <- D$y; V <- D$S; W <- solve(V); X <- D$X; lab <- paste(D$rows$trt, D$rows$base, sep = " vs ")
  fitX <- function(X) { r <- .rank(X); X <- X[, qr(X, tol = 1e-9)$pivot[seq_len(r)], drop = FALSE]; H <- X %*% solve(t(X) %*% W %*% X, t(X) %*% W); list(H = H, r = y - drop(H %*% y)) }
  f <- fitX(X); R <- chol(W); q <- function(r) { z <- drop(R %*% r); z^2 }
  # Q contributions summed within designs for multi-arm blocks, shown on their diagonal
  qc <- q(f$r); dn <- stats::setNames(u, u); n <- length(y)
  Qd <- vapply(u, function(d) { Xd <- .detach(D, dn, d); q(fitX(Xd)$r) }, numeric(n)); Qd <- matrix(Qd, n)
  Z <- qc - Qd[, match(D$rows$study, u), drop = FALSE]
  ma <- lengths(lapply(ds, `[[`, "trts"))[D$rows$study] > 2; full <- ifelse(ma, paste0(lab, " [", D$rows$study, "]"), lab)
  dimnames(Z) <- dimnames(f$H) <- list(full, full); list(Q = Z, H = f$H, Q_inc = sum(qc))
}

#' Leave-one-out sensitivity analysis for networks
#'
#' @param fit A fit from [nma()].
#' @return Data frame of class `om_nma_loo` with the random-effects estimates versus the reference, tau-squared
#'   and I-squared after removing each study. Studies whose removal disconnects the network are listed in
#'   attribute `"skipped"`.
#' @examples
#' nd <- nma_data(smoking, study, treatment, "OR", event = quit, n = n, better = "higher")
#' head(nma_leave_one_out(nma(nd)))
#' @export
nma_leave_one_out <- function(fit) {
  .need_obj(fit, "om_nma")
  nd <- fit$nd; out <- list(); skip <- character()
  for (s in names(nd$studies)) {
    x <- .keep_studies(nd, setdiff(names(nd$studies), s))
    if (length(x$trts) < length(nd$trts) || length(unique(x$subnets)) > 1) { skip <- c(skip, s); next }
    f <- nma(x, method = fit$opt$method, ci = fit$opt$ci, level = fit$opt$level); e <- f$random
    out[[s]] <- data.frame(omitted = s, treatment = nd$trts[-1], est = e$TE[-1, 1], lower = e$lower[-1, 1], upper = e$upper[-1, 1], tau2 = f$tau2, I2 = f$I2, row.names = NULL)
  }
  if (!length(out)) .stopf("No study can be left out without losing a treatment or disconnecting the network.")
  structure(do.call(rbind, out), class = c("om_nma_loo", "data.frame"), skipped = skip, fit = fit)
}

#' Component network meta-analysis
#'
#' Additive model in which the effect of a combination such as `"A+B"` is the sum of its component
#' effects. Can also link disconnected networks that share components.
#'
#' @param nd Network data whose treatment labels are combinations joined by `sep`.
#' @param inactive Label of the inactive component (e.g. placebo), whose effect is zero.
#' @param sep Separator between components.
#' @param method Between-study variance estimator.
#' @param level Confidence level.
#' @return Object of class `om_cnma` with incremental component effects, additive-model estimates for each
#'   treatment, and a test of additivity against the standard network model.
#' @references Rücker G et al. Biom J 2020;62:808-821.
#' @examples
#' nd <- nma_data(depression, study, treatment, "OR", event = responders, n = n,
#'                reference = "UC", better = "higher")
#' nma_components(nd, inactive = "Placebo")
#' @export
nma_components <- function(nd, inactive = nd$ref, sep = "+", method = "REML", level = 0.95) {
  .need_obj(nd, "om_nd", "nd"); .need_level(level); method <- match.arg(toupper(method), c("REML", "DL", "ML", "PM", "FE"))
  cs <- lapply(strsplit(nd$trts, sep, fixed = TRUE), trimws); comp <- setdiff(unique(unlist(cs)), inactive)
  C <- t(vapply(cs, function(z) as.numeric(comp %in% z), numeric(length(comp)))); if (length(comp) == 1) C <- t(C)
  dimnames(C) <- list(nd$trts, comp)
  D <- .nma_design(nd, list(type = "consistency", C = C)); r <- .rank(D$X)
  if (r < ncol(D$X)) .stopf("Not all component effects can be estimated separately (rank %d of %d). Some components always occur together.", r, ncol(D$X))
  m <- .mm_prep(D$y, D$S, D$Sig, D$X); t2 <- .mm_tau2(m, method); f0 <- .mm_fit(m); f1 <- .mm_fit(m, t2); df <- length(D$y) - ncol(D$X)
  add <- NULL
  if (length(unique(nd$subnets)) == 1) { g <- .nma_design(nd); mg <- .mm_prep(g$y, g$S, g$Sig, g$X); q <- .mm_fit(mg)$Q; dd <- ncol(g$X) - ncol(D$X)
    if (dd > 0) add <- c(Q = f0$Q - q, df = dd, p = stats::pchisq(max(0, f0$Q - q), dd, lower.tail = FALSE)) }
  one <- function(f) list(comp = cbind(component = comp, .test_row(f$b, sqrt(diag(f$vcov)), Inf, level)),
    trt = { L <- sweep(C, 2, C[nd$ref, ]); s <- sqrt(rowSums((L %*% f$vcov) * L)); x <- .test_row(drop(L %*% f$b), s, Inf, level); x <- cbind(treatment = nd$trts, x); x[x$treatment != nd$ref, ] })
  structure(list(nd = nd, C = C, inactive = inactive, common = one(f0), random = one(f1), tau2 = t2, Q = f0$Q, df = df, pQ = stats::pchisq(f0$Q, df, lower.tail = FALSE),
    additivity = add, measure = nd$measure, opt = list(method = method, level = level)), class = "om_cnma")
}

#' @export
print.om_cnma <- function(x, ...) {
  me <- x$measure; f <- function(r) .fmt_ci(.bt(r$est, me), .bt(r$lower, me), .bt(r$upper, me)); r <- x$random$comp
  cat(sprintf("Additive component network meta-analysis: %s\nIncremental component effects (random effects)\n", .minfo(me)$label))
  print(data.frame(Component = r$component, Estimate = f(r), p = .fmt_p(r$p)), row.names = FALSE, right = FALSE)
  cat(sprintf("tau2 = %s; Q = %s (df = %d, p %s)\n", .fmt(x$tau2, 4), .fmt(x$Q, 2), x$df, .ptx(x$pQ)))
  if (!is.null(x$additivity)) cat(sprintf("Test of additivity: Q = %s, df = %d, p %s\n", .fmt(x$additivity[1], 2), as.integer(x$additivity[2]), .ptx(x$additivity[3])))
  invisible(x)
}
