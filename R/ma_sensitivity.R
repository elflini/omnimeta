# Sensitivity analyses, small-study effects and influence -------------------------

.need_ma <- function(fit) if (!inherits(fit, "om_ma")) .stopf("'fit' must come from ma().")
.plain_only <- function(fit) if (!is.null(fit$mods)) .stopf("This function needs a fit without moderators.")

.refit <- function(fit, es) {
  r <- .ma_fit(es, fit$opt, fit$mods); r$es <- es; r$measure <- fit$measure; r
}

#' Leave-one-out and cumulative meta-analysis
#'
#' @param fit A fit from [ma()] without moderators.
#' @param order For `cumulative()`, a column name or vector giving the order in which studies are
#'   added (e.g. publication year). Defaults to the order in the data.
#' @param decreasing Sort in decreasing order?
#' @return A data frame of class `om_loo` or `om_cum` with one row per refit.
#' @examples
#' es <- es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
#' fit <- ma(es)
#' leave_one_out(fit)
#' cumulative(fit, order = "year")
#' @export
leave_one_out <- function(fit) {
  .need_ma(fit); .plain_only(fit)
  if (fit$k < 3) .stopf("Leave-one-out needs at least 3 studies.")
  .refit_rows(fit, lapply(seq_len(fit$k), function(i) seq_len(fit$k)[-i]),
              paste("Omitting", fit$es$.study), "om_loo")
}

#' @rdname leave_one_out
#' @export
cumulative <- function(fit, order = NULL, decreasing = FALSE) {
  .need_ma(fit); .plain_only(fit)
  o <- if (is.null(order)) seq_len(fit$k) else {
    v <- if (length(order) == 1L && order %in% names(fit$es)) fit$es[[order]] else order
    if (length(v) != fit$k) .stopf("'order' must be a column name or have one value per study.")
    base::order(v, decreasing = decreasing)
  }
  .refit_rows(fit, lapply(seq_along(o), function(i) o[seq_len(i)]), paste("+", fit$es$.study[o]), "om_cum")
}

.refit_rows <- function(fit, idx, label, cls) {
  r <- do.call(rbind, lapply(idx, function(i) {
    f <- .refit(fit, fit$es[i, ])
    data.frame(k = f$k, est = f$random$est, lower = f$random$lower, upper = f$random$upper, p = f$random$p,
      est_common = f$common$est, lower_common = f$common$lower, upper_common = f$common$upper,
      tau2 = f$tau2, I2 = f$I2, Q = f$Q, pQ = f$pQ)
  }))
  structure(cbind(label = label, r), class = c(cls, "data.frame"), fit = fit)
}

#' Influence diagnostics
#'
#' Computes externally standardised residuals, DFFITS, Cook's distances, covariance ratios,
#' leave-one-out tau-squared and Q, hat values and weights for the random-effects model.
#'
#' @param fit A fit from [ma()].
#' @return A data frame of class `om_infl`. The logical column `influential` flags studies that
#'   exceed the thresholds of Viechtbauer and Cheung (2010).
#' @references Viechtbauer W, Cheung MWL. Res Synth Methods 2010;1:112-125.
#' @examples
#' es <- es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
#' influence_ma(ma(es))
#' @export
influence_ma <- function(fit) {
  .need_ma(fit)
  y <- fit$es$.yi; v <- fit$es$.sei^2; X <- fit$X; k <- fit$k; p <- ncol(X); m <- fit$opt$method
  if (k <= p + 1) .stopf("Too few studies for influence diagnostics.")
  f0 <- .wls(y, v, X, fit$tau2); H <- diag(X %*% f0$vcov %*% t(X * f0$w))
  hk <- fit$opt$ci == "HK"; s0 <- if (hk) f0$Q / (k - p) else 1
  r <- do.call(rbind, lapply(seq_len(k), function(i) {
    Xi <- X[-i, , drop = FALSE]
    if (.rank(Xi) < p) return(data.frame(rstudent = NA, dffits = NA, cook = NA, cov_ratio = NA, tau2_del = NA, Q_del = NA))
    t2 <- .tau2_est(y[-i], v[-i], Xi, m); f <- .wls(y[-i], v[-i], Xi, t2)
    x <- X[i, ]; pr <- sum(x * f$b); vp <- drop(t(x) %*% f$vcov %*% x)
    s1 <- if (hk) f$Q / (k - 1 - p) else 1
    db <- f0$b - f$b
    fi <- .wls(y, v, X, t2)
    data.frame(rstudent = (y[i] - pr) / sqrt(v[i] + t2 + vp),
      dffits = (sum(x * f0$b) - pr) / sqrt(s0 * drop(t(x) %*% fi$vcov %*% x)),
      cook = drop(t(db) %*% solve(f0$vcov * s0, db)),
      cov_ratio = det(f$vcov * s1) / det(f0$vcov * s0), tau2_del = t2, Q_del = .wls(y[-i], v[-i], Xi)$Q)
  }))
  r$hat <- H; r$weight <- 100 * fit$w_random
  r$influential <- (abs(r$dffits) > 3 * sqrt(p / (k - p))) | (stats::pchisq(r$cook, p) > .5) | (r$hat > 3 * p / k)
  structure(cbind(study = fit$es$.study, r), class = c("om_infl", "data.frame"), fit = fit)
}

#' All-subsets heterogeneity analysis (GOSH)
#'
#' Refits the common-effect model to every subset of studies, or to a random sample of subsets
#' when there are more than `max_subsets`.
#'
#' @param fit A fit from [ma()] without moderators.
#' @param max_subsets Maximum number of subsets.
#' @param seed Random seed for sampling subsets.
#' @return Data frame of class `om_gosh` with `k`, `est`, `I2` and a logical matrix of membership
#'   as attribute `"incl"`.
#' @references Olkin I et al. Res Synth Methods 2012;3:214-223.
#' @examples
#' es <- es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
#' head(gosh_ma(ma(es), max_subsets = 500))
#' @export
gosh_ma <- function(fit, max_subsets = 20000, seed = 1) {
  .need_ma(fit); .plain_only(fit)
  k <- fit$k; if (k < 3) .stopf("GOSH needs at least 3 studies.")
  y <- fit$es$.yi; w <- 1 / fit$es$.sei^2
  if (2^k - k - 1 <= max_subsets) {
    M <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), k)))
  } else M <- .with_seed(seed, matrix(stats::runif(max_subsets * k) < .5, max_subsets, k))
  M <- unique(M[rowSums(M) >= 2, , drop = FALSE]); dimnames(M) <- list(NULL, fit$es$.study)
  sw <- drop(M %*% w); b <- drop(M %*% (w * y)) / sw
  Q <- pmax(0, drop(M %*% (w * y^2)) - sw * b^2); n <- rowSums(M)
  structure(data.frame(k = n, est = b, I2 = ifelse(Q > 0, pmax(0, (Q - (n - 1)) / Q), 0)),
            incl = M, fit = fit, class = c("om_gosh", "data.frame"))
}

#' Tests for small-study effects
#'
#' Runs every test that suits the data: Egger's regression, Begg and Mazumdar's rank correlation,
#' Thompson and Sharp's random-effects regression, and for binary outcomes the Harbord, Peters,
#' Macaskill and Deeks tests.
#'
#' @param fit A fit from [ma()] without moderators.
#' @return An `om_table` with one row per test.
#' @details These tests have little power with fewer than 10 studies; a note says so in that case.
#' @examples
#' es <- es_calc(bcg, "OR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
#' bias_tests(ma(es))
#' @export
bias_tests <- function(fit) {
  .need_ma(fit); .plain_only(fit)
  y <- fit$es$.yi; s <- fit$es$.sei; k <- fit$k
  if (k < 3) .stopf("Small-study tests need at least 3 studies.")
  lmt <- function(resp, x, w, name, what, coef = 2) {
    f <- summary(stats::lm(resp ~ x, weights = w)); z <- f$coefficients
    if (nrow(z) < 2) return(NULL)
    data.frame(Test = name, Predictor = what, Estimate = z[coef, 1], SE = z[coef, 2], Statistic = z[coef, 3],
               df = f$df[2], p = z[coef, 4])
  }
  out <- list(lmt(y, s, 1 / s^2, "Egger", "standard error"))
  out[[2]] <- {
    X <- cbind(1, s); t2 <- .tau2_est(y, s^2, X, "REML"); f <- .wls(y, s^2, X, t2)
    b <- f$b[2]; e <- sqrt(f$vcov[2, 2])
    data.frame(Test = "Thompson-Sharp (random effects)", Predictor = "standard error", Estimate = b, SE = e,
               Statistic = b / e, df = k - 2, p = 2 * stats::pt(-abs(b / e), k - 2))
  }
  w <- 1 / s^2; mu <- sum(w * y) / sum(w); vs <- s^2 - 1 / sum(w)
  bg <- suppressWarnings(stats::cor.test((y - mu) / sqrt(vs), s^2, method = "kendall", exact = k < 50))
  out[[3]] <- data.frame(Test = "Begg-Mazumdar", Predictor = "variance", Estimate = unname(bg$estimate), SE = NA,
                         Statistic = unname(bg$statistic), df = NA, p = bg$p.value)
  d <- .raw_arms(fit$es, .minfo(fit$measure)$type)
  if (!is.null(d) && fit$measure %in% c("OR", "PETO", "RR")) {
    N <- d$n1 + d$n2; m <- d$e1 + d$e2; V <- d$n1 * d$n2 * m * (N - m) / (N^2 * (N - 1)); Z <- d$e1 - m * d$n1 / N
    if (fit$measure %in% c("OR", "PETO"))
      out[[length(out) + 1]] <- lmt(Z / V, 1 / sqrt(V), V, "Harbord", "1 / sqrt(score variance)")
    wp <- 1 / (1 / m + 1 / (N - m))
    out[[length(out) + 1]] <- lmt(y, 1 / N, wp, "Peters", "1 / sample size")
    out[[length(out) + 1]] <- lmt(y, N, wp, "Macaskill (pooled)", "sample size")
    ess <- 4 * d$n1 * d$n2 / N
    if (fit$measure == "OR") out[[length(out) + 1]] <- lmt(y, 1 / sqrt(ess), ess, "Deeks", "1 / sqrt(effective sample size)")
  }
  om_table(do.call(rbind, out), "Tests for small-study effects",
    c(if (k < 10) sprintf("Only %d studies: these tests have low power and are not recommended with fewer than 10.", k),
      "Estimates are regression slopes, or Kendall's tau for Begg-Mazumdar."))
}

#' Trim-and-fill
#'
#' Duval and Tweedie's method with the L0 or R0 estimator.
#'
#' @param fit A fit from [ma()] without moderators.
#' @param side Side on which studies are thought to be missing: `"auto"` (from the Egger slope),
#'   `"left"` or `"right"`.
#' @param estimator `"L0"` or `"R0"`.
#' @return Object of class `om_trimfill` with the number of imputed studies (`k0`), the adjusted
#'   fit and the filled data.
#' @examples
#' es <- es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
#' trim_fill(ma(es))
#' @export
trim_fill <- function(fit, side = c("auto", "left", "right"), estimator = c("L0", "R0")) {
  .need_ma(fit); .plain_only(fit); side <- match.arg(side); estimator <- match.arg(estimator)
  y <- fit$es$.yi; s <- fit$es$.sei; k <- length(y); m <- fit$opt$method
  if (k < 3) .stopf("Trim-and-fill needs at least 3 studies.")
  if (side == "auto") {
    X <- cbind(1, s); sl <- if (.rank(X) == 2) .wls(y, s^2, X, .tau2_est(y, s^2, X, m))$b[2] else 0
    side <- if (sl < 0) "right" else "left"
  }
  yy <- if (side == "right") -y else y
  o <- order(yy); yy <- yy[o]; ss <- s[o]; k0 <- 0; it <- 0; one <- function(n) matrix(1, n, 1)
  repeat {
    it <- it + 1; i <- seq_len(k - k0)
    b <- .wls(yy[i], ss[i]^2, one(length(i)), .tau2_est(yy[i], ss[i]^2, one(length(i)), m))$b
    d <- yy - b; rk <- rank(abs(d), ties.method = "first"); sr <- sign(d) * rk
    new <- if (estimator == "R0") k - max(c(0, -sr[sr < 0])) - 1 else
      (4 * sum(sr[sr > 0]) - k * (k + 1)) / (2 * k - 1)
    new <- min(max(0, round(new)), k - 2)
    if (new == k0 || it > 100) break
    k0 <- new
  }
  es <- fit$es; add <- NULL
  if (k0 > 0) {
    j <- (k - k0 + 1):k
    add <- as.data.frame(es)[o[j], , drop = FALSE]
    fy <- 2 * b - yy[j]; add$.yi <- if (side == "right") -fy else fy
    add$.study <- paste("Filled:", add$.study)
    raw <- intersect(names(add), c(".e1", ".n1", ".e2", ".n2", ".t1", ".t2")); add[raw] <- NA
    full <- rbind(as.data.frame(es), add)
    es <- structure(full, measure = attr(es, "measure"), class = class(fit$es))
  }
  opt <- fit$opt; opt$pooling <- "IV"
  adj <- .ma_fit(es, opt)
  structure(list(k0 = k0, side = side, estimator = estimator, adjusted = adj, original = fit, es = es,
                 filled = add), class = "om_trimfill")
}

#' @export
print.om_trimfill <- function(x, ...) {
  me <- x$original$measure; f <- function(r) .fmt_ci(.bt(r$est, me), .bt(r$lower, me), .bt(r$upper, me))
  cat(sprintf("Trim-and-fill (%s): %d study(ies) imputed on the %s\n", x$estimator, x$k0, x$side))
  cat("Original random effects:", f(x$original$random), "\nAdjusted random effects:", f(x$adjusted$random), "\n")
  invisible(x)
}

#' Fail-safe numbers
#'
#' @param fit A fit from [ma()] without moderators.
#' @param alpha Significance level.
#' @param trivial Effect regarded as trivial for Orwin's method, on the analysis scale. Defaults
#'   to half the observed common effect.
#' @return An `om_table` with Rosenthal's, Orwin's and Rosenberg's fail-safe N.
#' @examples
#' es <- es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
#' failsafe_n(ma(es))
#' @export
failsafe_n <- function(fit, alpha = 0.05, trivial = NULL) {
  .need_ma(fit); .plain_only(fit)
  y <- fit$es$.yi; s <- fit$es$.sei; k <- fit$k; w <- 1 / s^2
  z <- y / s; za <- stats::qnorm(1 - alpha)
  ros <- max(0, ceiling(sum(z)^2 / za^2 - k))
  m <- mean(y); tr <- trivial %||% (m / 2)
  orw <- if (tr == 0 || sign(tr) != sign(m)) NA else max(0, ceiling(k * (m - tr) / tr))
  b <- sum(w * y) / sum(w); zc <- stats::qnorm(1 - alpha / 2); n <- 0
  rsb <- max(0, ceiling((k / sum(w)) * ((sum(w * y) / zc)^2 - sum(w))))
  om_table(data.frame(Method = c("Rosenthal", "Orwin", "Rosenberg"),
    `Fail-safe N` = c(ros, orw, rsb),
    Target = c(sprintf("combined one-sided p = %g", alpha), sprintf("unweighted mean effect = %.3f", tr),
               sprintf("common-effect two-sided p = %g", alpha)), check.names = FALSE), "Fail-safe N")
}

#' PET-PEESE regression adjustment
#'
#' Reports the precision-effect test (PET), the precision-effect estimate with standard error
#' (PEESE) and the conditional estimator, which uses PEESE when the PET intercept is significant
#' at one-sided 5%.
#'
#' @param fit A fit from [ma()] without moderators.
#' @return An `om_table` on the analysis scale with a back-transformed column.
#' @examples
#' es <- es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
#' pet_peese(ma(es))
#' @export
pet_peese <- function(fit) {
  .need_ma(fit); .plain_only(fit); y <- fit$es$.yi; s <- fit$es$.sei
  if (fit$k < 4) .stopf("PET-PEESE needs at least 4 studies.")
  g <- function(x, nm) {
    f <- summary(stats::lm(y ~ x, weights = 1 / s^2)); z <- f$coefficients; cr <- stats::qt(.975, f$df[2])
    data.frame(Method = nm, Estimate = z[1, 1], SE = z[1, 2], Lower = z[1, 1] - cr * z[1, 2],
               Upper = z[1, 1] + cr * z[1, 2], p = z[1, 4])
  }
  a <- g(s, "PET (effect at SE = 0)"); b <- g(s^2, "PEESE (effect at SE = 0)")
  sel <- if (a$p < .10) b else a; sel$Method <- paste0("Conditional (", sub(" .*", "", sel$Method), ")")
  r <- rbind(a, b, sel)
  r[[paste0(.minfo(fit$measure)$abbr, " (95% CI)")]] <- .fmt_ci(.bt(r$Estimate, fit$measure), .bt(r$Lower, fit$measure), .bt(r$Upper, fit$measure))
  om_table(r, "PET-PEESE")
}

#' Step-function selection model
#'
#' Fits the Vevea-Hedges weight-function model by maximum likelihood. The default with a single
#' cut point at one-sided p = 0.025 is the three-parameter selection model (3PSM).
#'
#' @param fit A fit from [ma()] without moderators.
#' @param steps One-sided p-value cut points.
#' @param direction Direction of effects favoured by selection: `"auto"` uses the sign of the pooled
#'   estimate.
#' @return Object of class `om_selmodel` with adjusted estimate, tau-squared, relative selection
#'   weights and the likelihood-ratio test of no selection.
#' @references Vevea JL, Hedges LV. Psychometrika 1995;60:419-435.
#' @examples
#' es <- es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
#' selection_model(ma(es))
#' @export
selection_model <- function(fit, steps = 0.025, direction = c("auto", "greater", "less")) {
  .need_ma(fit); .plain_only(fit); direction <- match.arg(direction)
  if (direction == "auto") direction <- if (fit$random$est < 0) "less" else "greater"
  sg <- if (direction == "less") -1 else 1
  y <- sg * fit$es$.yi; s <- fit$es$.sei; k <- length(y)
  steps <- sort(unique(steps)); J <- length(steps) + 1
  p <- stats::pnorm(y / s, lower.tail = FALSE); grp <- findInterval(p, steps, left.open = TRUE) + 1
  n_int <- tabulate(grp, J)
  zc <- stats::qnorm(steps, lower.tail = FALSE)
  nll <- function(par, sel = TRUE) {
    mu <- par[1]; t2 <- exp(par[2]); w <- c(1, if (sel) exp(par[-(1:2)]) else rep(1, J - 1))
    sd <- sqrt(s^2 + t2)
    cum <- vapply(zc, function(z) stats::pnorm((z * s - mu) / sd, lower.tail = FALSE), numeric(k))
    cum <- matrix(cum, k); pr <- cbind(cum, 1) - cbind(0, cum)
    A <- drop(pr %*% w)
    r <- -sum(stats::dnorm(y, mu, sd, log = TRUE) + log(w[grp]) - log(A))
    if (is.finite(r)) r else 1e10
  }
  t0 <- log(max(.tau2_est(y, s^2, matrix(1, k, 1), "ML"), 1e-4)); m0 <- sg * fit$random$est
  n0 <- stats::optim(c(m0, t0), nll, sel = FALSE, method = "BFGS", control = list(maxit = 500, reltol = 1e-12))
  if (any(n_int == 0)) {
    note <- sprintf("Interval(s) without studies: %s. Selection weights are not estimable; use other 'steps'.",
                    paste(which(n_int == 0), collapse = ", "))
    warning(note, call. = FALSE)
    return(structure(list(ok = FALSE, note = note, n_int = n_int, steps = steps, fit = fit), class = "om_selmodel"))
  }
  st <- lapply(c(0, -1, 1), function(a) tryCatch(stats::optim(c(m0, t0, rep(a, J - 1)), nll, method = "BFGS",
    hessian = TRUE, control = list(maxit = 1000, reltol = 1e-12)), error = function(e) NULL))
  st <- Filter(Negate(is.null), st); o <- st[[which.min(vapply(st, `[[`, 1, "value"))]]
  keep <- c(TRUE, exp(o$par[2]) > 1e-6, rep(TRUE, J - 1))
  V <- tryCatch(solve(o$hessian[keep, keep]), error = function(e) matrix(NA, sum(keep), sum(keep)))
  se <- sqrt(pmax(diag(V), 0)); mu <- o$par[1]
  lr <- max(0, 2 * (n0$value - o$value))
  structure(list(ok = TRUE, est = sg * mu, se = se[1], lower = sg * mu - 1.959964 * se[1], upper = sg * mu + 1.959964 * se[1],
    p = 2 * stats::pnorm(-abs(mu / se[1])), tau2 = exp(o$par[2]), weights = c(1, exp(o$par[-(1:2)])), steps = steps,
    n_int = n_int, LRT = lr, LRT_df = J - 1, LRT_p = stats::pchisq(lr, J - 1, lower.tail = FALSE),
    direction = direction, fit = fit), class = "om_selmodel")
}

#' @export
print.om_selmodel <- function(x, ...) {
  if (!x$ok) { cat("Selection model not estimable.", x$note, "\n"); return(invisible(x)) }
  me <- x$fit$measure
  cat(sprintf("Selection model (steps: %s)\nAdjusted %s: %s\n", paste(x$steps, collapse = ", "), .minfo(me)$abbr,
              .fmt_ci(.bt(x$est, me), .bt(x$lower, me), .bt(x$upper, me))))
  cat("Relative selection weights:", paste(.fmt(x$weights, 2), collapse = ", "), "\n")
  cat(sprintf("Likelihood-ratio test of no selection: chi2 = %.2f, df = %d, p %s\n", x$LRT, x$LRT_df, .ptx(x$LRT_p)))
  invisible(x)
}

#' LFK index of the Doi plot
#'
#' @param fit A fit from [ma()] without moderators.
#' @return Single number. Absolute values above 1 suggest minor and above 2 major asymmetry.
#' @references Furuya-Kanamori L et al. Int J Evid Based Healthc 2018;16:195-203.
#' @examples
#' es <- es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
#' lfk_index(ma(es))
#' @export
lfk_index <- function(fit) { .need_ma(fit); .plain_only(fit); .doi(fit)$lfk }

.doi <- function(fit) {
  o <- order(fit$es$.yi); y <- fit$es$.yi[o]; w <- 1 / fit$es$.sei[o]^2
  N <- 100 * w / min(w)                       # relative weights, smallest study = 100
  z <- stats::qnorm((cumsum(N) - N / 2 - 0.5) / sum(N))
  d <- y - y[which.min(abs(z))]               # distance from the apex
  lfk <- 5 / (2 * length(y)) * sum(z + diff(range(z)) / diff(range(d)) * d)
  zz <- numeric(length(y)); zz[o] <- z
  list(z = zz, lfk = lfk)
}

#' Compare tau-squared estimators, intervals and pooling methods
#'
#' Refits the same data under each estimator so that the sensitivity of the conclusions can be
#' reported in one table.
#'
#' @param fit A fit from [ma()] without moderators.
#' @return An `om_table`.
#' @examples
#' es <- es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
#' compare_methods(ma(es))
#' @export
compare_methods <- function(fit) {
  .need_ma(fit); .plain_only(fit); me <- fit$measure; n <- .hm_n(fit); rows <- list()
  f <- function(r) .fmt_ci(.bt(r$est, me, n), .bt(r$lower, me, n), .bt(r$upper, me, n))
  add <- function(m, i, r, t2) rows[[length(rows) + 1]] <<- data.frame(Model = m, Interval = i, Estimate = f(r),
    p = r$p, tau2 = t2)
  opt <- fit$opt; opt$pooling <- "IV"
  cm <- .ma_fit(fit$es, utils::modifyList(opt, list(method = "FE", ci = "z")))
  add("Common effect, inverse variance", "z", cm$common, NA)
  mi <- .minfo(me); d <- .raw_arms(fit$es, mi$type)
  if (!is.null(d) && me %in% c("OR", "RR", "RD", "IRR")) add("Common effect, Mantel-Haenszel", "z", .ma_fit(fit$es, utils::modifyList(opt, list(pooling = "MH")))$common, NA)
  if (!is.null(d) && me == "OR") add("Common effect, Peto", "z", .ma_fit(fit$es, utils::modifyList(opt, list(pooling = "Peto")))$common, NA)
  for (m in setdiff(.tau2_methods, c("FE", "EB"))) for (i in c("z", "HK")) {
    r <- .ma_fit(fit$es, utils::modifyList(opt, list(method = m, ci = i, hk_adhoc = FALSE)))
    add(paste("Random effects,", m), i, r$random, r$tau2)
  }
  if (!is.null(d) && me %in% c("OR", "IRR") && requireNamespace("lme4", quietly = TRUE)) {
    r <- tryCatch(.ma_fit(fit$es, utils::modifyList(opt, list(pooling = "GLMM"))), error = function(e) NULL)
    if (!is.null(r)) add("Random effects, GLMM", "z", r$random, r$tau2)
  }
  out <- do.call(rbind, rows); names(out)[3] <- paste0(mi$abbr, " (", 100 * fit$opt$level, "% CI)")
  om_table(out, "Sensitivity to estimation method", "HK = Hartung-Knapp interval; z = normal-theory interval.")
}
