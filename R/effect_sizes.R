#' Calculate study effect sizes for every supported outcome type
#'
#' Converts study summary data into effect estimates and standard errors on the
#' analysis scale (for example log odds ratios). The result feeds [ma()] and
#' [ma_bayes()].
#'
#' Which arguments are needed depends on the outcome:
#'
#' * **Binary** (`OR`, `RR`, `RD`, `PETO`, `ASD`): `e1`, `n1`, `e2`, `n2`.
#' * **Continuous** (`MD`, `SMD`, `SMDD`, `SMDG`, `ROM`, `VR`, `CVR`): `m1`, `sd1`, `n1`,
#'   `m2`, `sd2`, `n2`.
#' * **Person-time** (`IRR`, `IRD`): `e1`, `t1`, `e2`, `t2`.
#' * **Time-to-event** (`HR`): any one of `te` + `se`; `est` + `lower` + `upper`;
#'   `est` + `pval`; `oe` + `v` (log-rank O-E and variance); or `pval` + `e1` + `e2` +
#'   `direction`. Rows may use different routes.
#' * **Generic** (`GEN`, `GENR`, `RMSTD`): `te` + `se`, or `est` + `lower` + `upper`.
#' * **Single-arm proportion** (`PLO`, `PLN`, `PRAW`, `PAS`, `PFT`): `e1`, `n1`.
#' * **Single-arm mean** (`MEAN`, `MLN`): `m1`, `sd1`, `n1`.
#' * **Single-arm rate** (`RATE`, `RATER`): `e1`, `t1`.
#' * **Correlation** (`ZCOR`, `COR`): `r`, `n1`.
#'
#' Group 1 is the experimental group and group 2 the comparator, so ratios are
#' group 1 / group 2 and differences group 1 - group 2.
#'
#' @param data Data frame holding the variables.
#' @param measure Effect measure, see [om_measures()].
#' @param study Study labels.
#' @param e1,n1,e2,n2 Events and sample sizes.
#' @param m1,sd1,m2,sd2 Means and standard deviations.
#' @param t1,t2 Person-time at risk.
#' @param r Correlation coefficient.
#' @param te,se Effect and standard error **on the analysis scale** (log scale for ratios).
#' @param est,lower,upper Effect and confidence limits **on the natural scale** (e.g. HR, not log HR).
#' @param pval Two-sided p-value.
#' @param oe,v Observed minus expected events and its variance.
#' @param direction For the p-value route: `-1` if group 1 did better (HR < 1), `1` otherwise.
#' @param ci_level Confidence level of `lower` and `upper`.
#' @param cc Continuity correction added to all cells of studies with a zero cell
#'   (`OR`, `RR`, `IRR` and log/logit single-arm measures).
#' @param keep_double_zero Keep studies with no events (or only events) in both arms for `OR` and
#'   `RR`? The default `FALSE` drops them because they carry no information on a ratio.
#' @return A data frame of class `om_es`: the original data plus `.study`, `.yi`, `.sei` and the
#'   raw summary columns.
#' @examples
#' es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
#'
#' # hazard ratios reported with confidence intervals
#' d <- data.frame(id = c("A", "B"), hr = c(0.8, 0.7), lo = c(0.6, 0.5), hi = c(1.07, 0.98))
#' es_calc(d, "HR", study = id, est = hr, lower = lo, upper = hi)
#' @export
es_calc <- function(data = NULL, measure, study = NULL,
                    e1 = NULL, n1 = NULL, e2 = NULL, n2 = NULL,
                    m1 = NULL, sd1 = NULL, m2 = NULL, sd2 = NULL,
                    t1 = NULL, t2 = NULL, r = NULL,
                    te = NULL, se = NULL, est = NULL, lower = NULL, upper = NULL,
                    pval = NULL, oe = NULL, v = NULL, direction = NULL,
                    ci_level = 0.95, cc = 0.5, keep_double_zero = FALSE) {
  .need_level(ci_level, "ci_level"); measure <- toupper(measure); mi <- .minfo(measure)
  env <- parent.frame(); mc <- match.call()
  a <- list()
  for (nm in c("study", "e1", "n1", "e2", "n2", "m1", "sd1", "m2", "sd2", "t1", "t2", "r",
               "te", "se", "est", "lower", "upper", "pval", "oe", "v", "direction"))
    a[[nm]] <- .pick(mc[[nm]], data, env)
  req <- function(...) for (nm in c(...)) if (is.null(a[[nm]]))
    .stopf("Measure %s needs argument '%s'.", measure, nm)
  k <- max(lengths(a))
  bad <- names(a)[!lengths(a) %in% c(1L, k)]
  if (length(bad)) .stopf("Argument '%s' has a different length from the other arguments.", bad[1])
  a <- lapply(a, function(z) if (length(z) == 1L) rep(z, k) else z)
  num <- setdiff(names(a), "study")
  a[num] <- lapply(num, function(nm) {
    z <- suppressWarnings(as.numeric(a[[nm]]))
    if (any(is.na(z) & !is.na(a[[nm]]))) .stopf("Argument '%s' must be numeric.", nm)
    z
  })
  note <- character()
  te_ <- se_ <- rep(NA_real_, k); drop <- rep(FALSE, k)

  if (mi$type == "binary") {
    req("e1", "n1", "e2", "n2")
    if (any(a$e1 > a$n1 | a$e2 > a$n2 | a$e1 < 0 | a$e2 < 0, na.rm = TRUE))
      .stopf("Event counts must lie between 0 and the sample size.")
    A <- a$e1; B <- a$n1 - a$e1; C <- a$e2; D <- a$n2 - a$e2
    dz <- (A == 0 & C == 0) | (B == 0 & D == 0)
    if (measure %in% c("OR", "RR", "PETO") && !keep_double_zero && any(dz, na.rm = TRUE)) {
      drop <- dz & !is.na(dz)
      note <- c(note, sprintf("%d study(ies) with no events, or only events, in both arms were excluded from the %s analysis.",
                              sum(drop), measure))
    }
    z <- (A == 0 | B == 0 | C == 0 | D == 0) & measure %in% c("OR", "RR")
    z[is.na(z)] <- FALSE
    if (any(z & !drop)) note <- c(note, sprintf("Continuity correction of %g applied to %d study(ies) with a zero cell.", cc, sum(z & !drop)))
    ad <- ifelse(z, cc, 0)
    A <- A + ad; B <- B + ad; C <- C + ad; D <- D + ad; N1 <- A + B; N2 <- C + D
    p1 <- A / N1; p2 <- C / N2
    r_ <- switch(measure,
      OR = list(log(A * D / (B * C)), sqrt(1 / A + 1 / B + 1 / C + 1 / D)),
      RR = list(log(p1 / p2), sqrt(1 / A - 1 / N1 + 1 / C - 1 / N2)),
      RD = {
        # a zero cell would give zero variance; the correction enters the variance only
        z2 <- (A == 0 | B == 0 | C == 0 | D == 0); z2[is.na(z2)] <- FALSE; h <- ifelse(z2, cc, 0)
        q1 <- (A + h) / (N1 + 2 * h); q2 <- (C + h) / (N2 + 2 * h)
        list(p1 - p2, sqrt(q1 * (1 - q1) / (N1 + 2 * h) + q2 * (1 - q2) / (N2 + 2 * h)))
      },
      PETO = {
        N <- N1 + N2; E <- (A + C) * N1 / N
        V <- N1 * N2 * (A + C) * (B + D) / (N^2 * (N - 1))
        list((A - E) / V, 1 / sqrt(V))
      },
      ASD = list(asin(sqrt(p1)) - asin(sqrt(p2)), sqrt(1 / (4 * N1) + 1 / (4 * N2))))
    te_ <- r_[[1]]; se_ <- r_[[2]]
  } else if (mi$type == "continuous") {
    req("m1", "sd1", "n1", "m2", "sd2", "n2")
    if (any(c(a$sd1, a$sd2) <= 0, na.rm = TRUE)) .stopf("Standard deviations must be positive.")
    r_ <- with(a, {
      df <- n1 + n2 - 2; sp <- sqrt(((n1 - 1) * sd1^2 + (n2 - 1) * sd2^2) / df)
      J <- .hedges_j(df); d <- (m1 - m2) / sp
      switch(measure,
        MD = list(m1 - m2, sqrt(sd1^2 / n1 + sd2^2 / n2)),
        SMD = { g <- J * d; list(g, sqrt(1 / n1 + 1 / n2 + g^2 / (2 * (n1 + n2)))) },
        SMDD = list(d, sqrt(1 / n1 + 1 / n2 + d^2 / (2 * (n1 + n2)))),
        SMDG = { dg <- (m1 - m2) / sd2 * .hedges_j(n2 - 1)
                 list(dg, sqrt(sd1^2 / sd2^2 / (n1 - 1) + 1 / (n2 - 1) + dg^2 / (2 * (n2 - 1)))) },
        ROM = {
          if (any(m1 <= 0 | m2 <= 0, na.rm = TRUE)) .stopf("ROM needs positive means.")
          list(log(m1 / m2), sqrt(sd1^2 / (n1 * m1^2) + sd2^2 / (n2 * m2^2)))
        },
        VR = list(log(sd1 / sd2) + 1 / (2 * (n1 - 1)) - 1 / (2 * (n2 - 1)),
                  sqrt(1 / (2 * (n1 - 1)) + 1 / (2 * (n2 - 1)))),
        CVR = {
          if (any(m1 <= 0 | m2 <= 0, na.rm = TRUE)) .stopf("CVR needs positive means.")
          list(log((sd1 / m1) / (sd2 / m2)) + 1 / (2 * (n1 - 1)) - 1 / (2 * (n2 - 1)),
               sqrt(1 / (2 * (n1 - 1)) + sd1^2 / (n1 * m1^2) + 1 / (2 * (n2 - 1)) + sd2^2 / (n2 * m2^2)))
        })
    })
    te_ <- r_[[1]]; se_ <- r_[[2]]
  } else if (mi$type == "rate") {
    req("e1", "t1", "e2", "t2")
    A <- a$e1; C <- a$e2
    if (measure == "IRR") {
      dz <- A == 0 & C == 0
      if (!keep_double_zero && any(dz, na.rm = TRUE)) {
        drop <- dz & !is.na(dz)
        note <- c(note, sprintf("%d study(ies) without events were excluded from the IRR analysis.", sum(drop)))
      }
      z <- A == 0 | C == 0; z[is.na(z)] <- FALSE
      if (any(z & !drop)) note <- c(note, sprintf("Continuity correction of %g applied to %d study(ies) with a zero cell.", cc, sum(z & !drop)))
      A <- A + ifelse(z, cc, 0); C <- C + ifelse(z, cc, 0)
      te_ <- log((A / a$t1) / (C / a$t2)); se_ <- sqrt(1 / A + 1 / C)
    } else {
      h1 <- ifelse(A == 0, cc, 0); h2 <- ifelse(C == 0, cc, 0)
      te_ <- A / a$t1 - C / a$t2; se_ <- sqrt((A + h1) / a$t1^2 + (C + h2) / a$t2^2)
    }
  } else if (mi$type %in% c("survival", "generic")) {
    x <- .es_generic(a, k, mi$scale == "log", ci_level)
    te_ <- x$te; se_ <- x$se
  } else if (mi$type == "prop") {
    req("e1", "n1")
    if (any(a$e1 > a$n1 | a$e1 < 0, na.rm = TRUE)) .stopf("Event counts must lie between 0 and the sample size.")
    x <- a$e1; n <- a$n1
    z <- (x == 0 | x == n) & measure %in% c("PLO", "PLN", "PRAW"); z[is.na(z)] <- FALSE
    if (any(z)) note <- c(note, sprintf("Continuity correction of %g applied to %d study(ies) with 0%% or 100%% events.", cc, sum(z)))
    xx <- x + ifelse(z, cc, 0); nn <- n + ifelse(z, 2 * cc, 0); p <- xx / nn
    r_ <- switch(measure,
      PLO = list(stats::qlogis(p), sqrt(1 / xx + 1 / (nn - xx))),
      PLN = list(log(p), sqrt(1 / xx - 1 / nn)),
      PRAW = list(ifelse(z, x / n, p), sqrt(p * (1 - p) / nn)),
      PAS = list(asin(sqrt(x / n)), sqrt(1 / (4 * n))),
      PFT = list(0.5 * (asin(sqrt(x / (n + 1))) + asin(sqrt((x + 1) / (n + 1)))), sqrt(1 / (4 * n + 2))))
    te_ <- r_[[1]]; se_ <- r_[[2]]
  } else if (mi$type == "mean") {
    req("m1", "sd1", "n1")
    if (measure == "MEAN") { te_ <- a$m1; se_ <- a$sd1 / sqrt(a$n1) }
    else {
      if (any(a$m1 <= 0, na.rm = TRUE)) .stopf("MLN needs positive means.")
      te_ <- log(a$m1); se_ <- a$sd1 / (sqrt(a$n1) * a$m1)
    }
  } else if (mi$type == "rate1") {
    req("e1", "t1")
    z <- a$e1 == 0; z[is.na(z)] <- FALSE; x <- a$e1 + ifelse(z, cc, 0)
    if (measure == "RATE") { te_ <- log(x / a$t1); se_ <- 1 / sqrt(x) }
    else { te_ <- a$e1 / a$t1; se_ <- sqrt(x) / a$t1 }
  } else if (mi$type == "cor") {
    req("r", "n1")
    if (any(abs(a$r) >= 1, na.rm = TRUE)) .stopf("Correlations must lie strictly between -1 and 1.")
    if (measure == "ZCOR") { te_ <- atanh(a$r); se_ <- 1 / sqrt(a$n1 - 3) }
    else { te_ <- a$r; se_ <- (1 - a$r^2) / sqrt(a$n1 - 1) }
  }
  st <- a$study %||% paste("Study", seq_len(k))
  out <- if (is.data.frame(data) && nrow(data) == k) as.data.frame(data) else
    data.frame(row.names = seq_len(k))
  raw <- a[setdiff(intersect(names(a), c("e1", "n1", "e2", "n2", "m1", "sd1", "m2", "sd2", "t1", "t2", "r")), "")]
  for (nm in names(raw)) out[[paste0(".", nm)]] <- raw[[nm]]
  out$.study <- as.character(st); out$.yi <- te_; out$.sei <- se_
  miss <- !drop & (!is.finite(te_) | !is.finite(se_) | se_ <= 0)
  if (any(miss)) {
    note <- c(note, sprintf("%d study(ies) without a usable estimate were excluded: %s.", sum(miss),
                            paste(st[miss], collapse = ", ")))
    warning(note[length(note)], call. = FALSE)
  }
  excluded <- st[drop | miss]
  out <- out[!(drop | miss), , drop = FALSE]
  if (anyDuplicated(out$.study)) out$.study <- make.unique(out$.study, sep = " #")
  rownames(out) <- NULL
  structure(out, measure = measure, notes = note, excluded = excluded, cc = cc,
            class = c("om_es", "data.frame"))
}

.hedges_j <- function(m) ifelse(m <= 1, NA_real_, exp(lgamma(m / 2) - log(sqrt(m / 2)) - lgamma((m - 1) / 2)))

.es_generic <- function(a, k, log_scale, level) {
  te <- se <- rep(NA_real_, k); z <- stats::qnorm(1 - (1 - level) / 2)
  f <- if (log_scale) log else identity
  g <- function(nm) a[[nm]] %||% rep(NA_real_, k)
  if (log_scale && any(c(g("est"), g("lower"), g("upper")) <= 0, na.rm = TRUE))
    .stopf("'est', 'lower' and 'upper' must be positive ratios on the natural scale; use 'te' and 'se' for log values.")
  fill <- function(t, s) { i <- is.na(te) | is.na(se); ok <- i & is.finite(t) & is.finite(s) & s > 0
    te[ok] <<- t[ok]; se[ok] <<- s[ok] }
  fill(g("te"), g("se"))
  lo <- f(g("lower")); hi <- f(g("upper"))
  if (any(lo >= hi, na.rm = TRUE)) .stopf("'lower' must be smaller than 'upper'.")
  e <- if (is.null(a$est)) (lo + hi) / 2 else ifelse(is.na(a$est), (lo + hi) / 2, f(g("est")))
  fill(e, (hi - lo) / (2 * z))
  fill(g("oe") / g("v"), 1 / sqrt(g("v")))
  zp <- stats::qnorm(1 - g("pval") / 2)
  fill(f(g("est")), abs(f(g("est"))) / zp)
  V <- g("e1") * g("e2") / (g("e1") + g("e2"))
  fill(sign(g("direction")) * zp / sqrt(V), 1 / sqrt(V))
  if (all(is.na(te))) .stopf("Supply te + se, est + lower + upper, est + pval, oe + v, or pval + e1 + e2 + direction.")
  list(te = te, se = se)
}

#' @export
print.om_es <- function(x, n = 20, ...) {
  me <- attr(x, "measure"); mi <- .minfo(me)
  cat(sprintf("Effect sizes: %s (%s), %d studies\n", mi$label, me, nrow(x)))
  z <- stats::qnorm(.975); nn <- x$.n1
  d <- data.frame(study = x$.study, yi = .fmt(x$.yi, 3), sei = .fmt(x$.sei, 3),
    est = .fmt_ci(.bt(x$.yi, me, nn), .bt(x$.yi - z * x$.sei, me, nn), .bt(x$.yi + z * x$.sei, me, nn)))
  names(d)[4] <- paste0(mi$abbr, " (95% CI)")
  print(utils::head(d, n), row.names = FALSE, right = FALSE)
  if (nrow(d) > n) cat("...", nrow(d) - n, "more\n")
  for (s in attr(x, "notes")) cat("Note:", s, "\n")
  invisible(x)
}

#' @export
`[.om_es` <- function(x, i, j, ...) {
  a <- attributes(x)[c("measure", "notes", "excluded", "cc")]
  y <- NextMethod()
  if (is.data.frame(y) && all(c(".yi", ".sei") %in% names(y))) {
    for (nm in names(a)) attr(y, nm) <- a[[nm]]
  } else if (is.data.frame(y)) class(y) <- "data.frame"
  y
}

# Conversions --------------------------------------------------------------------

#' Estimate mean and SD from medians, quartiles and ranges
#'
#' Uses the mean estimators of Luo et al. (2018) and the SD estimators of Wan et al. (2014).
#' Supply the range, the quartiles, or both; `median` and `n` are always needed.
#'
#' @param median,q1,q3,min,max Reported order statistics.
#' @param n Sample size.
#' @return Data frame with columns `mean` and `sd`.
#' @references Luo D et al. Stat Methods Med Res 2018;27:1785-1805.
#'   Wan X et al. BMC Med Res Methodol 2014;14:135.
#' @examples
#' mean_sd_from_quantiles(median = 10, q1 = 8, q3 = 13, n = 60)
#' @export
mean_sd_from_quantiles <- function(median, n, q1 = NA, q3 = NA, min = NA, max = NA) {
  d <- data.frame(m = median, n = n, q1 = q1, q3 = q3, a = min, b = max)
  iq <- !is.na(d$q1) & !is.na(d$q3); rg <- !is.na(d$a) & !is.na(d$b)
  zr <- stats::qnorm((d$n - .375) / (d$n + .25)); zq <- stats::qnorm((.75 * d$n - .125) / (d$n + .25))
  mid <- (d$a + d$b) / 2; miq <- (d$q1 + d$q3) / 2
  w1 <- 4 / (4 + d$n^.75); w2 <- .7 + .39 / d$n
  v1 <- 2.2 / (2.2 + d$n^.75); v2 <- .7 - .72 / d$n^.55
  mean <- ifelse(iq & rg, v1 * mid + v2 * miq + (1 - v1 - v2) * d$m,
          ifelse(iq, w2 * miq + (1 - w2) * d$m, ifelse(rg, w1 * mid + (1 - w1) * d$m, NA)))
  sd <- ifelse(iq & rg, (d$b - d$a) / (4 * zr) + (d$q3 - d$q1) / (4 * zq),
        ifelse(iq, (d$q3 - d$q1) / (2 * zq), ifelse(rg, (d$b - d$a) / (2 * zr), NA)))
  data.frame(mean = mean, sd = sd)
}

#' Standard deviation from other statistics
#'
#' `sd_from_se()` and `sd_from_ci()` recover the SD of one group. `sd_change()` gives the SD of
#' change from baseline under an assumed correlation. `combine_groups()` merges subgroups of one
#' study into a single group (Cochrane Handbook, section 6.5.2.10).
#'
#' @param se Standard error of the mean.
#' @param n Sample size (a vector with one value per group for `combine_groups()`).
#' @param lower,upper Confidence limits of the mean.
#' @param level Confidence level.
#' @param sd_base,sd_final SDs at baseline and follow-up.
#' @param r Correlation between baseline and follow-up.
#' @param mean,sd Group means and SDs.
#' @return A numeric vector, or for `combine_groups()` a one-row data frame with `n`, `mean`, `sd`.
#' @examples
#' sd_from_se(0.5, 40)
#' sd_from_ci(4.1, 5.9, 40)
#' sd_change(10, 11, r = 0.5)
#' combine_groups(n = c(20, 30), mean = c(5, 6), sd = c(2, 2.5))
#' @name sd_conversions
NULL
#' @rdname sd_conversions
#' @export
sd_from_se <- function(se, n) se * sqrt(n)
#' @rdname sd_conversions
#' @export
sd_from_ci <- function(lower, upper, n, level = 0.95) {
  .need_level(level)
  sqrt(n) * (upper - lower) / (2 * stats::qt(1 - (1 - level) / 2, n - 1))
}
#' @rdname sd_conversions
#' @export
sd_change <- function(sd_base, sd_final, r = 0.5)
  sqrt(sd_base^2 + sd_final^2 - 2 * r * sd_base * sd_final)
#' @rdname sd_conversions
#' @export
combine_groups <- function(n, mean, sd) {
  N <- sum(n); M <- sum(n * mean) / N
  data.frame(n = N, mean = M, sd = sqrt((sum((n - 1) * sd^2) + sum(n * (mean - M)^2)) / (N - 1)))
}

#' Convert between effect measures
#'
#' `or_to_rr()` and `rr_to_or()` need the comparator risk. `smd_to_logor()` and `logor_to_smd()`
#' use the logistic approximation (factor pi / sqrt(3)). `hr_to_rr()` assumes proportional
#' hazards at the time point where the comparator risk applies.
#'
#' @param or,rr,hr Effect on the natural scale.
#' @param p0 Risk in the comparator group.
#' @param smd,logor,se Effect and standard error to convert.
#' @return A numeric vector, or a data frame with `est` and `se` when `se` is supplied.
#' @examples
#' or_to_rr(0.5, p0 = 0.3)
#' smd_to_logor(-0.4, 0.1)
#' @name measure_conversions
NULL
#' @rdname measure_conversions
#' @export
or_to_rr <- function(or, p0) { .need_risk(p0); or / (1 - p0 + p0 * or) }
#' @rdname measure_conversions
#' @export
rr_to_or <- function(rr, p0) {
  .need_risk(p0); r <- rr * (1 - p0) / (1 - rr * p0)
  if (any(bad <- !is.na(r) & rr * p0 >= 1)) { r[bad] <- NaN; .warnf("NaN returned where 'rr' times 'p0' is 1 or more: no odds ratio corresponds to that risk.") }
  r
}
#' @rdname measure_conversions
#' @export
hr_to_rr <- function(hr, p0) { .need_risk(p0); (1 - (1 - p0)^hr) / p0 }
#' @rdname measure_conversions
#' @export
smd_to_logor <- function(smd, se = NULL) {
  k <- pi / sqrt(3); if (is.null(se)) smd * k else data.frame(est = smd * k, se = se * k)
}
#' @rdname measure_conversions
#' @export
logor_to_smd <- function(logor, se = NULL) {
  k <- sqrt(3) / pi; if (is.null(se)) logor * k else data.frame(est = logor * k, se = se * k)
}

#' Hazard ratios from individual or reconstructed patient data
#'
#' Fits a Cox model within each study and returns log hazard ratios with standard errors, ready for
#' [es_calc()] or [nma_data_contrast()]. Suitable for pseudo individual patient data digitised from
#' Kaplan-Meier curves.
#'
#' @param data Data frame with one row per patient.
#' @param time,status Follow-up time and event indicator (1 = event).
#' @param group Treatment group.
#' @param study Study labels. Omit for a single study.
#' @param reference Comparator group. Defaults to the first group in alphabetical order.
#' @return Data frame with `study`, `treat1`, `treat2` (comparator), `te`, `se`, `hr`, `lower`,
#'   `upper`, events per arm and the p-value of the proportional hazards test (`p_ph`). Studies with
#'   more than two arms give one row per pair.
#' @examples
#' if (requireNamespace("survival", quietly = TRUE)) {
#'   d <- survival::lung
#'   hr_from_ipd(d, time = time, status = status - 1, group = sex)
#' }
#' @export
hr_from_ipd <- function(data, time, status, group, study = NULL, reference = NULL) {
  .need("survival", "to fit Cox models")
  env <- parent.frame(); mc <- match.call()
  d <- data.frame(time = .pick(mc$time, data, env), status = as.numeric(.pick(mc$status, data, env)),
                  group = as.character(.pick(mc$group, data, env)), stringsAsFactors = FALSE)
  st <- .pick(mc$study, data, env); d$study <- as.character(st %||% "Study 1")
  d <- d[stats::complete.cases(d), ]
  if (!all(d$status %in% 0:1)) .stopf("'status' must be 0/1.")
  res <- list()
  for (s in unique(d$study)) {
    x <- d[d$study == s, ]; g <- sort(unique(x$group))
    if (!is.null(reference) && reference %in% g) g <- c(reference, setdiff(g, reference))
    if (length(g) < 2) next
    for (i in 1:(length(g) - 1)) for (j in (i + 1):length(g)) {
      y <- x[x$group %in% g[c(i, j)], ]; y$tr <- as.numeric(y$group == g[j])
      f <- survival::coxph(survival::Surv(time, status) ~ tr, data = y)
      ph <- tryCatch(survival::cox.zph(f)$table[1, "p"], error = function(e) NA_real_)
      b <- unname(stats::coef(f)); s_ <- sqrt(stats::vcov(f)[1, 1])
      res[[length(res) + 1]] <- data.frame(study = s, treat1 = g[j], treat2 = g[i], te = b, se = s_,
        hr = exp(b), lower = exp(b - 1.959964 * s_), upper = exp(b + 1.959964 * s_),
        events1 = sum(y$status[y$tr == 1]), events2 = sum(y$status[y$tr == 0]), p_ph = ph)
    }
  }
  do.call(rbind, res)
}
