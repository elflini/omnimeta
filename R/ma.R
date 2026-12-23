# Frequentist pairwise meta-analysis ------------------------------------------------

.wls <- function(y, v, X, tau2 = 0) {
  w <- 1 / (v + tau2)
  XtW <- t(X * w); A <- solve(XtW %*% X)
  b <- drop(A %*% (XtW %*% y)); names(b) <- colnames(X)
  r <- drop(y - X %*% b)
  list(b = b, vcov = A, resid = r, Q = sum(w * r^2), w = w)
}

.tau2_methods <- c("REML", "DL", "ML", "PM", "EB", "SJ", "HE", "HS", "FE")

.tau2_est <- function(y, v, X, method = "REML") {
  k <- length(y); p <- ncol(X)
  if (method == "FE" || k <= p) return(0)
  P <- function(t2) { w <- 1 / (v + t2); A <- solve(t(X * w) %*% X); diag(w, k) - (X * w) %*% A %*% t(X * w) }
  ub <- max(100 * stats::var(y), 10 * max(v), 1e-8)
  if (method %in% c("ML", "REML")) {
    nll <- function(t2) {
      f <- .wls(y, v, X, t2)
      0.5 * (sum(log(v + t2)) + f$Q + if (method == "REML")
        as.numeric(determinant(t(X * f$w) %*% X)$modulus) else 0)
    }
    # search on a grid first: the profile likelihood can have several modes
    g <- c(0, exp(seq(log(ub) - 25, log(ub), length.out = 60)))
    n <- vapply(g, nll, 1); i <- which.min(n)
    o <- stats::optimize(nll, c(g[max(1, i - 1)], g[min(length(g), i + 1)]), tol = 1e-10 * max(1, g[i]) + 1e-12)
    return(if (o$objective < n[1] - 1e-12) o$minimum else 0)
  }
  if (method %in% c("PM", "EB")) {
    q <- function(t2) .wls(y, v, X, t2)$Q - (k - p)
    if (q(0) <= 0) return(0)
    while (q(ub) > 0) ub <- ub * 10
    return(stats::uniroot(q, c(0, ub), tol = 1e-12)$root)
  }
  if (method == "DL") {
    f <- .wls(y, v, X); w <- 1 / v
    trP <- sum(w) - sum(diag(f$vcov %*% (t(X * w^2) %*% X)))
    return(max(0, (f$Q - (k - p)) / trP))
  }
  if (method == "HE") {
    H <- X %*% solve(crossprod(X), t(X)); PO <- diag(k) - H
    return(max(0, (drop(t(y) %*% PO %*% y) - sum(diag(PO) * v)) / (k - p)))
  }
  if (method == "SJ") {
    t0 <- stats::var(y) * (k - 1) / k
    if (t0 == 0) return(0)
    return(t0 * drop(t(y) %*% P(t0) %*% y) / (k - p))
  }
  if (method == "HS") { f <- .wls(y, v, X); return(max(0, (f$Q - k) / sum(1 / v))) }
  .stopf("Unknown tau-squared method '%s'.", method)
}

.tau2_ci <- function(y, v, X, level = 0.95) {
  k <- length(y); p <- ncol(X); df <- k - p
  if (df < 1) return(c(NA_real_, NA_real_))
  a <- (1 - level) / 2
  q <- function(t2) .wls(y, v, X, t2)$Q
  f <- function(target) {
    if (q(0) <= target) return(0)
    ub <- max(100 * stats::var(y), 10 * max(v), 1e-8)
    while (q(ub) > target && ub < 1e12) ub <- ub * 10
    stats::uniroot(function(t) q(t) - target, c(0, ub), tol = 1e-10)$root
  }
  c(f(stats::qchisq(1 - a, df)), f(stats::qchisq(a, df)))
}

# Higgins & Thompson intervals for H and I2
.i2 <- function(Q, df, level = 0.95) {
  if (df < 1) return(list(I2 = NA_real_, I2_lb = NA_real_, I2_ub = NA_real_, H = NA_real_))
  H <- sqrt(Q / df); k <- df + 1; z <- stats::qnorm(1 - (1 - level) / 2)
  se <- if (Q > k) 0.5 * (log(Q) - log(df)) / (sqrt(2 * Q) - sqrt(2 * k - 3)) else
    if (k > 2) sqrt(1 / (2 * (k - 2)) * (1 - 1 / (3 * (k - 2)^2))) else NA_real_
  lh <- log(max(H, 1)); lo <- exp(lh - z * se); hi <- exp(lh + z * se)
  g <- function(h) max(0, (h^2 - 1) / h^2)
  list(I2 = max(0, (Q - df) / Q), I2_lb = if (is.na(se)) NA_real_ else g(max(1, lo)),
       I2_ub = if (is.na(se)) NA_real_ else g(max(1, hi)), H = max(1, H))
}

.test_row <- function(b, se, df = Inf, level = 0.95, null = 0) {
  crit <- if (is.finite(df)) stats::qt(1 - (1 - level) / 2, df) else stats::qnorm(1 - (1 - level) / 2)
  st <- (b - (if (is.na(null)) 0 else null)) / se
  p <- if (is.finite(df)) 2 * stats::pt(-abs(st), df) else 2 * stats::pnorm(-abs(st))
  if (is.na(null)) p <- rep(NA_real_, length(b))
  data.frame(est = b, se = se, lower = b - crit * se, upper = b + crit * se, stat = st, df = df, p = p)
}

.raw_arms <- function(es, type) {
  need <- switch(type, binary = c(".e1", ".n1", ".e2", ".n2"), rate = c(".e1", ".t1", ".e2", ".t2"))
  if (is.null(need) || !all(need %in% names(es))) return(NULL)
  stats::setNames(as.data.frame(es)[need], sub("^\\.", "", need))
}

.pool_mh <- function(d, measure) {
  if (measure %in% c("IRR")) {
    T_ <- d$t1 + d$t2; R <- sum(d$e1 * d$t2 / T_); S <- sum(d$e2 * d$t1 / T_)
    return(c(log(R / S), sqrt(sum((d$e1 + d$e2) * d$t1 * d$t2 / T_^2) / (R * S))))
  }
  a <- d$e1; b <- d$n1 - a; cc <- d$e2; dd <- d$n2 - cc; N <- d$n1 + d$n2
  if (measure == "OR") {
    R <- a * dd / N; S <- b * cc / N; P <- (a + dd) / N; Q <- (b + cc) / N
    return(c(log(sum(R) / sum(S)), sqrt(sum(P * R) / (2 * sum(R)^2) +
      sum(P * S + Q * R) / (2 * sum(R) * sum(S)) + sum(Q * S) / (2 * sum(S)^2))))
  }
  if (measure == "RR") {
    R <- a * d$n2 / N; S <- cc * d$n1 / N
    return(c(log(sum(R) / sum(S)),
             sqrt(sum((d$n1 * d$n2 * (a + cc) - a * cc * N) / N^2) / (sum(R) * sum(S)))))
  }
  if (measure == "RD") {
    w <- d$n1 * d$n2 / N; est <- sum(a * d$n2 / N - cc * d$n1 / N) / sum(w)
    # Sato, Greenland & Robins (1989)
    P <- (d$n1^2 * cc - d$n2^2 * a + d$n1 * d$n2 * (d$n2 - d$n1) / 2) / N^2
    Q <- (a * (d$n2 - cc) / N + cc * (d$n1 - a) / N) / 2
    return(c(est, sqrt((est * sum(P) + sum(Q)) / sum(w)^2)))
  }
  .stopf("Mantel-Haenszel pooling is available for OR, RR, RD and IRR.")
}

.pool_glmm <- function(d, measure, random = TRUE) {
  rate <- "t1" %in% names(d); k <- nrow(d)
  L <- data.frame(study = factor(rep(seq_len(k), 2)), trt = rep(c(1, 0), each = k), ev = c(d$e1, d$e2))
  L$arm <- factor(seq_len(2 * k))
  if (rate) L$off <- log(c(d$t1, d$t2)) else L$n <- c(d$n1, d$n2)
  .fit_glmm(L, "trt", rate, random)
}

# Random effects are arm deviations centred within studies: u - mean(u), u ~ N(0, tau^2 / 2). Contrasts then
# have variance tau^2 and correlation 0.5, and, unlike with uncentred arm effects, the fixed study
# intercepts do not absorb part of tau^2 under maximum likelihood.
.fit_glmm <- function(L, terms, rate, random) {
  ns <- length(unique(L$study))
  fam <- if (rate) stats::poisson() else stats::binomial()
  rhs <- paste(c(if (ns > 1) "0 + study" else "1", terms), collapse = " + ")
  lhs <- if (rate) "ev" else "cbind(ev, n - ev)"
  off <- if (rate) " + offset(off)" else ""
  g <- suppressWarnings(stats::glm(stats::as.formula(paste(lhs, "~", rhs, off)), family = fam, data = L))
  i <- match(terms, names(stats::coef(g)))
  out <- list(common = list(b = stats::coef(g)[i], vcov = stats::vcov(g)[i, i, drop = FALSE]), tau2 = NA_real_,
              Q = stats::deviance(g), df = stats::df.residual(g))
  if (random) {
    .need("lme4", "for generalised linear mixed models (pooling = \"GLMM\")"); .need("Matrix", "for generalised linear mixed models")
    ct <- lme4::glmerControl(optimizer = "bobyqa", check.nobs.vs.nlev = "ignore", check.nobs.vs.nRE = "ignore",
                             check.nobs.vs.rankZ = "ignore", optCtrl = list(maxfun = 1e5))
    lf <- lme4::glFormula(stats::as.formula(paste(lhs, "~", rhs, off, "+ (1 | arm)")), data = L, family = fam, control = ct)
    s <- as.integer(factor(L$study)); same <- outer(s, s, "=="); Z <- diag(nrow(L)) - same / rowSums(same)
    lf$reTrms$Zt <- methods::as(methods::as(Matrix::Matrix(Z, sparse = TRUE), "generalMatrix"), "CsparseMatrix")
    GHrule <- lme4::GHrule  # looked up by the deviance function in this frame
    m <- suppressMessages(suppressWarnings({
      df <- do.call(lme4::mkGlmerDevfun, c(lf, list(control = ct))); o <- lme4::optimizeGlmer(df, optimizer = "bobyqa")
      df <- lme4::updateGlmerDevfun(df, lf$reTrms); o <- lme4::optimizeGlmer(df, optimizer = "bobyqa", stage = 2)
      lme4::mkMerMod(environment(df), o, lf$reTrms, fr = lf$fr)
    }))
    j <- match(terms, names(lme4::fixef(m)))
    out$tau2 <- 2 * as.numeric(lme4::VarCorr(m)$arm[1, 1])
    V <- as.matrix(suppressWarnings(stats::vcov(m, use.hessian = FALSE)))
    out$random <- list(b = lme4::fixef(m)[j], vcov = V[j, j, drop = FALSE])
  }
  out
}

#' Frequentist meta-analysis
#'
#' Fits common-effect and random-effects models, optionally with subgroups or study-level
#' covariates (meta-regression).
#'
#' @param es Effect sizes from [es_calc()].
#' @param method Estimator of the between-study variance: `"REML"` (default), `"DL"`, `"ML"`,
#'   `"PM"`, `"EB"`, `"SJ"`, `"HE"`, `"HS"`, or `"FE"` to force zero.
#' @param ci Interval for the random-effects estimate: `"HK"` (Hartung-Knapp, default) or `"z"`.
#' @param hk_adhoc With `ci = "HK"`, never let the standard error fall below the classical one?
#' @param pooling `"IV"` (inverse variance), `"MH"` (Mantel-Haenszel), `"Peto"`, or `"GLMM"` (exact
#'   binomial or Poisson likelihood; needs \pkg{lme4}). `"MH"` and `"Peto"` change the
#'   common-effect estimate only. `"GLMM"` changes both and uses z intervals.
#' @param mods One-sided formula with moderators, e.g. `~ year + dose`.
#' @param subgroup Column name or vector defining subgroups.
#' @param tau_common With `subgroup`, assume the same between-study variance in all subgroups?
#' @param level Confidence level.
#' @param pred_df Degrees of freedom of the prediction interval: `"k-1"` (default) or `"k-2"`.
#' @param labels Names of the two groups, experimental first. Used in tables and plots.
#' @param better Is a `"lower"` or `"higher"` value of the outcome favourable? Used in plot labels.
#' @return An object of class `om_ma`. Pass it to the `tab_*()` and `plot_*()` functions, or to
#'   [all_tables()], [all_plots()] and [om_report()].
#' @seealso [ma_bayes()] for the Bayesian counterpart.
#' @examples
#' es <- es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
#' fit <- ma(es)
#' fit
#' ma(es, mods = ~ latitude)
#' ma(es, subgroup = "allocation")
#' @export
ma <- function(es, method = "REML", ci = c("HK", "z"), hk_adhoc = FALSE,
               pooling = c("IV", "MH", "Peto", "GLMM"), mods = NULL, subgroup = NULL,
               tau_common = FALSE, level = 0.95, pred_df = c("k-1", "k-2"),
               labels = c("Experimental", "Control"), better = c("lower", "higher")) {
  if (!inherits(es, "om_es")) .stopf("'es' must come from es_calc().")
  ci <- match.arg(ci); pooling <- match.arg(pooling); pred_df <- match.arg(pred_df); better <- match.arg(better)
  method <- match.arg(toupper(method), .tau2_methods)
  if (!is.null(mods) && !is.null(subgroup)) .stopf("Use either 'mods' or 'subgroup', not both.")
  measure <- attr(es, "measure"); mi <- .minfo(measure)
  if (!nrow(es)) .stopf("No usable studies.")
  cl <- match.call()
  opt <- list(method = method, ci = ci, hk_adhoc = hk_adhoc, pooling = pooling, level = level,
              pred_df = pred_df, tau_common = tau_common)
  if (!is.null(subgroup)) {
    g <- if (length(subgroup) == 1L && is.character(subgroup) && subgroup %in% names(es)) es[[subgroup]] else subgroup
    if (length(g) != nrow(es)) .stopf("'subgroup' must be a column name or have one value per study (%d).", nrow(es))
    if (anyNA(g)) .stopf("'subgroup' contains missing values.")
    es$.subgroup <- as.character(g)
  }
  fit <- .ma_fit(es, opt, mods)
  fit <- c(fit, list(es = es, measure = measure, opt = opt, call = cl, labels = labels, better = better,
                     mods = mods, notes = c(attr(es, "notes"), fit$notes)))
  class(fit) <- "om_ma"
  if (!is.null(subgroup)) fit$subgroup <- .subgroup_fit(fit)
  fit
}

.ma_fit <- function(es, opt, mods = NULL, tau2_fixed = NULL) {
  y <- es$.yi; v <- es$.sei^2; k <- length(y); measure <- attr(es, "measure"); mi <- .minfo(measure)
  note <- NULL
  if (is.null(mods)) X <- matrix(1, k, 1, dimnames = list(NULL, "(Intercept)")) else {
    mf <- stats::model.frame(mods, as.data.frame(es), na.action = stats::na.pass)
    if (anyNA(mf)) .stopf("Moderators contain missing values. Remove those studies first.")
    X <- stats::model.matrix(mods, mf)
    if (.rank(X) < ncol(X)) .stopf("Moderators are collinear or too many for %d studies.", k)
    if (k <= ncol(X)) .stopf("Meta-regression needs more studies (%d) than coefficients (%d).", k, ncol(X))
    if (opt$pooling != "IV") .stopf("Meta-regression uses inverse-variance pooling. Set pooling = \"IV\".")
  }
  p <- ncol(X); df <- k - p
  fc <- .wls(y, v, X)
  t2 <- tau2_fixed %||% .tau2_est(y, v, X, opt$method)
  fr <- .wls(y, v, X, t2)
  common <- .test_row(fc$b, sqrt(diag(fc$vcov)), Inf, opt$level, mi$null)
  V <- fr$vcov; rdf <- Inf; hk_s2 <- NA_real_
  if (opt$ci == "HK" && df >= 1) {
    hk_s2 <- fr$Q / df
    V <- V * (if (opt$hk_adhoc) max(1, hk_s2) else hk_s2); rdf <- df
  }
  random <- .test_row(fr$b, sqrt(diag(V)), rdf, opt$level, mi$null)
  if (opt$ci == "HK" && is.null(mods) && df >= 1 && !opt$hk_adhoc && opt$pooling != "GLMM") {
    z <- stats::qnorm(1 - (1 - opt$level) / 2) * sqrt(fr$vcov[1, 1])
    if (random$upper - random$lower < 2 * z * (1 - 1e-6))
      note <- "The Hartung-Knapp interval is narrower than the classical interval. Consider hk_adhoc = TRUE or ci = \"z\"."
  }
  Q <- fc$Q; wc <- fc$w; pool_c <- "IV"
  if (opt$pooling %in% c("MH", "Peto")) {
    d <- .raw_arms(es, mi$type)
    if (is.null(d)) .stopf("pooling = \"%s\" needs event counts per arm.", opt$pooling)
    if (opt$pooling == "Peto") {
      if (!measure %in% c("OR", "PETO")) .stopf("Peto pooling is available for OR or PETO only.")
      N <- d$n1 + d$n2; m <- d$e1 + d$e2; V0 <- d$n1 * d$n2 * m * (N - m) / (N^2 * (N - 1)); O <- d$e1 - m * d$n1 / N
      r <- c(sum(O) / sum(V0), 1 / sqrt(sum(V0))); wc <- V0; Q <- sum(O^2 / V0) - sum(O)^2 / sum(V0)
    } else {
      r <- .pool_mh(d, measure)
      wc <- switch(measure, OR = (d$n1 - d$e1) * d$e2 / (d$n1 + d$n2), RR = d$e2 * d$n1 / (d$n1 + d$n2),
                   RD = d$n1 * d$n2 / (d$n1 + d$n2), IRR = d$e2 * d$t1 / (d$t1 + d$t2))
      Q <- sum((y - r[1])^2 / v)
    }
    common <- .test_row(r[1], r[2], Inf, opt$level, mi$null); pool_c <- opt$pooling
  } else if (opt$pooling == "GLMM") {
    d <- .raw_arms(es, mi$type)
    if (is.null(d) || !measure %in% c("OR", "IRR")) .stopf("pooling = \"GLMM\" is available for OR and IRR with arm-level counts.")
    g <- .pool_glmm(d, measure)
    common <- .test_row(unname(g$common$b), sqrt(g$common$vcov[1, 1]), Inf, opt$level, mi$null)
    random <- .test_row(unname(g$random$b), sqrt(g$random$vcov[1, 1]), Inf, opt$level, mi$null)
    t2 <- g$tau2; V <- g$random$vcov; pool_c <- "GLMM"
    fr$w <- 1 / (v + t2)
    note <- "GLMM: study weights are approximate inverse-variance weights."
  }
  pi_ <- c(NA_real_, NA_real_)
  if (is.null(mods) && k >= 3) {
    pdf <- if (opt$pred_df == "k-1") k - 1 else k - 2
    pi_ <- random$est + c(-1, 1) * stats::qt(1 - (1 - opt$level) / 2, pdf) * sqrt(t2 + random$se^2)
  }
  rownames(common) <- rownames(random) <- colnames(X)
  i2 <- .i2(Q, df, opt$level)
  out <- list(k = k, X = X, common = common, random = random, vcov_common = fc$vcov, vcov = V, tau2 = t2,
    tau2_ci = if (opt$method == "FE") c(NA, NA) else .tau2_ci(y, v, X, opt$level), Q = Q, df = df,
    pQ = if (df >= 1) stats::pchisq(Q, df, lower.tail = FALSE) else NA_real_,
    I2 = i2$I2, I2_ci = c(i2$I2_lb, i2$I2_ub), H = i2$H, pred = pi_,
    w_common = wc / sum(wc), w_random = fr$w / sum(fr$w), hk_s2 = hk_s2, pool_common = pool_c, notes = note)
  if (!is.null(mods)) {
    j <- if ("(Intercept)" %in% colnames(X)) seq_len(p)[-1] else seq_len(p)
    if (length(j)) {
      b <- fr$b[j]; QM <- drop(t(b) %*% solve(V[j, j, drop = FALSE], b)); m <- length(j)
      t20 <- .tau2_est(y, v, X[, setdiff(seq_len(p), j)[1], drop = FALSE], opt$method)
      if (!"(Intercept)" %in% colnames(X)) t20 <- .tau2_est(y, v, matrix(1, k, 1), opt$method)
      out$QM <- if (is.finite(rdf)) QM / m else QM
      out$QM_df <- c(m, rdf)
      out$pQM <- if (is.finite(rdf)) stats::pf(QM / m, m, rdf, lower.tail = FALSE) else stats::pchisq(QM, m, lower.tail = FALSE)
      out$R2 <- if (t20 > 0) max(0, (t20 - t2) / t20) else NA_real_
      out$tau2_null <- t20
    }
  }
  out
}

.subgroup_fit <- function(fit) {
  es <- fit$es; g <- es$.subgroup; lev <- unique(g); opt <- fit$opt; t2 <- NULL
  if (opt$tau_common) {
    X <- stats::model.matrix(~ 0 + factor(g, lev))
    t2 <- if (nrow(es) > length(lev)) .tau2_est(es$.yi, es$.sei^2, X, opt$method) else 0
  }
  fits <- lapply(lev, function(l) .ma_fit(es[g == l, ], opt, tau2_fixed = t2)); names(fits) <- lev
  tst <- function(which) {
    b <- vapply(fits, function(f) f[[which]]$est, 1); s <- vapply(fits, function(f) f[[which]]$se, 1)
    w <- 1 / s^2; Q <- sum(w * (b - sum(w * b) / sum(w))^2); df <- length(b) - 1
    c(Q = Q, df = df, p = stats::pchisq(Q, df, lower.tail = FALSE))
  }
  list(levels = lev, fits = fits, test_common = tst("common"), test_random = tst("random"))
}

.model_words <- function(fit) {
  o <- fit$opt
  paste0(if (o$pooling == "GLMM") "GLMM (ML)" else paste0("inverse variance, tau\u00b2 by ", o$method),
         if (o$ci == "HK" && o$pooling != "GLMM") ", Hartung-Knapp CI" else "")
}

#' @export
print.om_ma <- function(x, digits = 2, ...) {
  mi <- .minfo(x$measure); n <- .hm_n(x)
  f <- function(r) .fmt_ci(.bt(r$est, x$measure, n), .bt(r$lower, x$measure, n), .bt(r$upper, x$measure, n), digits)
  cat(sprintf("Frequentist meta-analysis: %s, %d studies\n\n", mi$label, x$k))
  if (is.null(x$mods)) {
    d <- data.frame(Model = c("Common effect", "Random effects"), Estimate = c(f(x$common), f(x$random)),
                    p = .fmt_p(c(x$common$p, x$random$p)))
    names(d)[2] <- sprintf("%s (%g%% CI)", mi$abbr, 100 * x$opt$level)
    print(d, row.names = FALSE, right = FALSE)
    if (!anyNA(x$pred)) cat(sprintf("%g%% prediction interval: %s to %s\n", 100 * x$opt$level,
      .fmt(.bt(x$pred[1], x$measure, n), digits), .fmt(.bt(x$pred[2], x$measure, n), digits)))
  } else {
    r <- x$random; cat("Mixed-effects meta-regression (coefficients on the analysis scale)\n")
    print(data.frame(term = rownames(r), est = .fmt(r$est, 4), se = .fmt(r$se, 4), lower = .fmt(r$lower, 4),
                     upper = .fmt(r$upper, 4), p = .fmt_p(r$p)), row.names = FALSE, right = FALSE)
    if (!is.null(x$pQM)) cat(sprintf("Test of moderators: p %s; R2 = %s\n", .ptx(x$pQM),
      if (is.na(x$R2)) "not estimable" else paste0(.fmt(100 * x$R2, 1), "%")))
  }
  cat(sprintf("\nHeterogeneity: tau2 = %s, I2 = %s%%, Q = %s (df = %d, p %s)\n", .fmt(x$tau2, 4),
              .fmt(100 * x$I2, 1), .fmt(x$Q, 2), x$df, .ptx(x$pQ)))
  cat("Random effects: ", .model_words(x), "\n", sep = "")
  if (!is.null(x$subgroup)) {
    cat("\nSubgroups (random effects)\n")
    s <- x$subgroup
    print(data.frame(Subgroup = s$levels, k = vapply(s$fits, `[[`, 1L, "k"),
                     Estimate = vapply(s$fits, function(z) f(z$random), "")), row.names = FALSE, right = FALSE)
    cat(sprintf("Test for subgroup differences: Q = %s, df = %d, p %s\n", .fmt(s$test_random[1], 2),
                as.integer(s$test_random[2]), .ptx(s$test_random[3])))
  }
  for (s in x$notes) cat("Note:", s, "\n")
  invisible(x)
}

# Harmonic mean sample size, only needed by the Freeman-Tukey back-transformation
.hm_n <- function(fit) if (identical(fit$measure, "PFT")) 1 / mean(1 / fit$es$.n1) else NULL

#' @export
coef.om_ma <- function(object, model = c("random", "common"), ...) {
  r <- object[[match.arg(model)]]; stats::setNames(r$est, rownames(r))
}

#' Predicted effects from a meta-regression
#'
#' @param object A fit from [ma()] with moderators.
#' @param newdata Data frame of moderator values.
#' @param transform Back-transform to the natural scale?
#' @param ... Unused.
#' @return Data frame with estimates, confidence limits and prediction limits.
#' @examples
#' es <- es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
#' predict(ma(es, mods = ~ latitude), data.frame(latitude = c(15, 30, 45)))
#' @export
predict.om_ma <- function(object, newdata, transform = TRUE, ...) {
  if (is.null(object$mods)) .stopf("predict() needs a fit with moderators.")
  mf0 <- stats::model.frame(object$mods, as.data.frame(object$es))
  mf <- stats::model.frame(stats::terms(mf0), newdata, xlev = stats::.getXlevels(stats::terms(mf0), mf0))
  X <- stats::model.matrix(stats::terms(mf0), mf)
  b <- drop(X %*% object$random$est); se <- sqrt(rowSums((X %*% object$vcov) * X)); df <- object$random$df[1]
  crit <- if (is.finite(df)) stats::qt(1 - (1 - object$opt$level) / 2, df) else stats::qnorm(1 - (1 - object$opt$level) / 2)
  f <- if (transform) function(z) .bt(z, object$measure, .hm_n(object)) else identity
  s2 <- sqrt(se^2 + object$tau2)
  data.frame(newdata, est = f(b), lower = f(b - crit * se), upper = f(b + crit * se),
             pred_lower = f(b - crit * s2), pred_upper = f(b + crit * s2))
}
