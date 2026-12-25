# Network data ---------------------------------------------------------------------

#' Prepare arm-level data for network meta-analysis
#'
#' One row per study arm. Contrasts within a study, including the covariances induced by
#' multi-arm studies, are derived automatically.
#'
#' * `OR`, `RR`, `RD`, `ASD`: `event`, `n`.
#' * `HR` from arm-level data: `event`, `n` (complementary log-log link; all arms of a study need the
#'   same follow-up). Reported hazard ratios go into [nma_data_contrast()] instead.
#' * `MD`, `SMD`, `ROM`: `mean`, `sd`, `n`. `SMD` uses the SD pooled over all arms of a study.
#' * `IRR`, `IRD`: `event`, `time`.
#'
#' @param data Data frame, one row per arm.
#' @param study,treat Study and treatment labels.
#' @param measure Effect measure.
#' @param event,n,mean,sd,time Arm-level summaries.
#' @param reference Reference treatment. Defaults to the most frequently studied one.
#' @param better Is a `"lower"` or a `"higher"` outcome value favourable? Drives the rankings.
#' @param cc Continuity correction for inverse-variance analyses.
#' @return Object of class `om_nd`. Columns of `data` that are constant within studies are kept as
#'   study-level covariates for meta-regression and transitivity plots.
#' @examples
#' nd <- nma_data(smoking, study = study, treat = treatment, measure = "OR",
#'                event = quit, n = n, better = "higher")
#' nd
#' @export
nma_data <- function(data, study, treat, measure, event = NULL, n = NULL, mean = NULL, sd = NULL,
                     time = NULL, reference = NULL, better = c("lower", "higher"), cc = 0.5) {
  better <- match.arg(better); measure <- toupper(measure); mi <- .minfo(measure)
  env <- parent.frame(); mc <- match.call()
  g <- function(nm) .pick(mc[[nm]], data, env)
  A <- list(study = as.character(g("study")), treat = trimws(as.character(g("treat"))))
  need <- switch(measure, OR = , RR = , RD = , ASD = , HR = c("event", "n"), MD = , SMD = , ROM = c("mean", "sd", "n"),
                 IRR = , IRD = c("event", "time"),
                 .stopf("Measure %s is not available for arm-level networks. Use nma_data_contrast().", measure))
  for (nm in need) {
    A[[nm]] <- g(nm)
    if (is.null(A[[nm]])) .stopf("Measure %s needs argument '%s'.", measure, nm)
    A[[nm]] <- as.numeric(A[[nm]])
  }
  A <- as.data.frame(A, stringsAsFactors = FALSE)
  note <- character(); src <- as.data.frame(data)
  ok <- stats::complete.cases(A)
  if (any(!ok)) { note <- c(note, sprintf("%d arm(s) with missing data were removed.", sum(!ok))); A <- A[ok, ]; src <- src[ok, , drop = FALSE] }
  if ("event" %in% need && "n" %in% need && any(A$event < 0 | A$event > A$n)) .stopf("Event counts must lie between 0 and n.")
  if ("sd" %in% need && any(A$sd <= 0)) .stopf("Standard deviations must be positive.")
  if (measure == "ROM" && any(A$mean <= 0)) .stopf("ROM needs positive means.")
  # merge duplicated treatments within a study
  key <- paste(A$study, A$treat, sep = "\r")
  if (anyDuplicated(key)) {
    note <- c(note, sprintf("Arms with the same treatment within a study were combined in: %s.",
                            paste(unique(A$study[duplicated(key)]), collapse = ", ")))
    first <- !duplicated(key); src <- src[first, , drop = FALSE]
    A <- do.call(rbind, lapply(unique(key), function(k) {
      z <- A[key == k, ]
      if (nrow(z) == 1) return(z)
      if ("mean" %in% need) { m <- combine_groups(z$n, z$mean, z$sd); z[1, c("n", "mean", "sd")] <- m }
      else z[1, need] <- colSums(z[need])
      z[1, ]
    }))
  }
  na <- table(A$study); one <- names(na)[na < 2]
  if (length(one)) { note <- c(note, sprintf("Single-arm studies were removed: %s.", paste(one, collapse = ", ")))
    i <- !A$study %in% one; A <- A[i, ]; src <- src[i, , drop = FALSE] }
  if (!nrow(A)) .stopf("No study with at least two treatments.")
  .build_nd(A, src, measure, reference, better, note, "arm", cc)
}

.build_nd <- function(A, src, measure, reference, better, note, level, cc, pairs = NULL) {
  tr <- if (level == "arm") A$treat else c(pairs$treat1, pairs$treat2)
  tab <- sort(table(tr), decreasing = TRUE)
  if (is.null(reference)) reference <- names(tab)[1]
  if (!reference %in% names(tab)) .stopf("Reference '%s' is not among the treatments: %s.", reference, paste(sort(names(tab)), collapse = ", "))
  trts <- c(reference, setdiff(sort(names(tab)), reference))
  ids <- unique(if (level == "arm") A$study else pairs$study)
  studies <- list(); drop <- character(); ncc <- 0
  for (s in ids) {
    st <- if (level == "arm") {
      a <- A[A$study == s, ]; a <- a[order(match(a$treat, trts)), ]
      .arm_contrasts(a, measure, cc)
    } else .pair_contrasts(pairs[pairs$study == s, ], trts)
    if (is.null(st)) { drop <- c(drop, s); next }
    ncc <- ncc + isTRUE(st$cc); st$study <- s; studies[[s]] <- st
  }
  if (length(drop)) note <- c(note, sprintf("Excluded from the %s network because there were no events, or only events, in all arms: %s.",
                                            measure, paste(drop, collapse = ", ")))
  if (ncc) note <- c(note, sprintf("Continuity correction of %g applied to %d study(ies) with a zero cell (inverse-variance analyses only).", cc, ncc))
  used <- unique(unlist(lapply(studies, `[[`, "trts"))); trts <- trts[trts %in% used]
  if (!reference %in% trts) reference <- trts[1]
  sid <- if (level == "arm") A$study else pairs$study
  cv <- src[, vapply(src, function(z) all(tapply(as.character(z), sid, function(w) length(unique(w)) == 1L)), TRUE), drop = FALSE]
  cv <- cv[match(names(studies), sid), , drop = FALSE]; rownames(cv) <- names(studies)
  nd <- structure(list(studies = studies, arms = if (level == "arm") A[A$study %in% names(studies), ] else NULL,
    trts = trts, ref = reference, measure = measure, better = better, level = level, cov = cv, notes = note, cc = cc),
    class = "om_nd")
  nd$subnets <- .components(nd)
  if (length(unique(nd$subnets)) > 1)
    nd$notes <- c(nd$notes, paste0("The network is disconnected. Sub-networks: ",
      paste(tapply(names(nd$subnets), nd$subnets, function(z) paste0("{", paste(z, collapse = ", "), "}")), collapse = "; "), "."))
  nd
}

.arm_contrasts <- function(a, measure, cc) {
  k <- nrow(a); flag <- FALSE
  if (measure %in% c("OR", "RR", "RD", "ASD", "HR")) {
    x <- a$event; n <- a$n
    if (measure %in% c("OR", "RR", "HR") && (all(x == 0) || all(x == n))) return(NULL)
    if (measure %in% c("OR", "RR", "HR") && any(x == 0 | x == n)) { x <- x + cc; n <- n + 2 * cc; flag <- TRUE }
    p <- x / n; pv <- if (measure == "RD") { h <- ifelse(x == 0 | x == n, cc, 0); (x + h) / (n + 2 * h) } else p
    th <- switch(measure, OR = stats::qlogis(p), RR = log(p), RD = p, ASD = asin(sqrt(p)), HR = log(-log(1 - p)))
    v <- switch(measure, OR = 1 / x + 1 / (n - x), RR = 1 / x - 1 / n, RD = pv * (1 - pv) / n, ASD = 1 / (4 * n),
                HR = p / ((1 - p) * n * log(1 - p)^2))
  } else if (measure %in% c("IRR", "IRD")) {
    x <- a$event; if (measure == "IRR" && all(x == 0)) return(NULL)
    if (measure == "IRR" && any(x == 0)) { x <- x + cc; flag <- TRUE }
    th <- if (measure == "IRR") log(x / a$time) else x / a$time
    v <- if (measure == "IRR") 1 / x else pmax(x, cc) / a$time^2
  } else if (measure == "MD") { th <- a$mean; v <- a$sd^2 / a$n }
  else if (measure == "ROM") { th <- log(a$mean); v <- a$sd^2 / (a$n * a$mean^2) }
  else {
    N <- sum(a$n); df <- N - k; sp <- sqrt(sum((a$n - 1) * a$sd^2) / df)
    y <- (a$mean[-1] - a$mean[1]) / sp * .hedges_j(df)
    S <- 1 / a$n[1] + outer(y, y) / (2 * N); diag(S) <- diag(S) + 1 / a$n[-1]
    return(list(trts = a$treat, y = y, S = S, cc = FALSE, n = a$n))
  }
  list(trts = a$treat, y = th[-1] - th[1], S = v[1] + diag(v[-1], k - 1), cc = flag, n = a$n %||% rep(NA, k), arm_v = v)
}

#' Prepare contrast-level data for network meta-analysis
#'
#' Use this for reported relative effects such as hazard ratios. One row per comparison. For
#' multi-arm studies supply either all pairwise comparisons (preferred, as this determines the
#' covariances) or the comparisons against one common arm together with `se_ref`.
#'
#' @param data Data frame, one row per comparison.
#' @param study,treat1,treat2 Study and treatment labels. Effects are `treat1` versus `treat2`.
#' @param measure Effect measure, e.g. `"HR"`.
#' @param te,se Effect and standard error on the analysis scale (log scale for ratios).
#' @param est,lower,upper Effect and confidence limits on the natural scale.
#' @param se_ref For multi-arm studies reported against a common arm: the standard error of the mean
#'   (or log hazard) in that arm.
#' @param n1,n2 Optional sample sizes, used in descriptive tables and the network plot.
#' @param ci_level Confidence level of `lower` and `upper`.
#' @inheritParams nma_data
#' @return Object of class `om_nd`.
#' @examples
#' nd <- nma_data_contrast(hr_network, study = study, treat1 = treat1, treat2 = treat2,
#'                         measure = "HR", est = hr, lower = lower, upper = upper,
#'                         reference = "Chemo")
#' nd
#' @export
nma_data_contrast <- function(data, study, treat1, treat2, measure, te = NULL, se = NULL, est = NULL,
                              lower = NULL, upper = NULL, se_ref = NULL, n1 = NULL, n2 = NULL,
                              reference = NULL, better = c("lower", "higher"), ci_level = 0.95) {
  .need_level(ci_level, "ci_level"); better <- match.arg(better); measure <- toupper(measure); mi <- .minfo(measure)
  if (is.na(mi$null)) .stopf("Measure %s is a single-arm measure.", measure)
  env <- parent.frame(); mc <- match.call(); g <- function(nm) .pick(mc[[nm]], data, env)
  a <- list(); for (nm in c("te", "se", "est", "lower", "upper")) { z <- g(nm); if (!is.null(z)) a[[nm]] <- as.numeric(z) }
  P <- data.frame(study = as.character(g("study")), treat1 = trimws(as.character(g("treat1"))),
                  treat2 = trimws(as.character(g("treat2"))), stringsAsFactors = FALSE)
  e <- .es_generic(a, nrow(P), mi$scale == "log", ci_level)
  P$te <- e$te; P$se <- e$se; P$se_ref <- as.numeric(g("se_ref") %||% NA_real_)
  P$n1 <- as.numeric(g("n1") %||% NA_real_); P$n2 <- as.numeric(g("n2") %||% NA_real_)
  note <- character(); src <- as.data.frame(data)
  ok <- is.finite(P$te) & is.finite(P$se) & P$se > 0 & P$treat1 != P$treat2
  if (any(!ok)) { note <- c(note, sprintf("%d comparison(s) without a usable estimate were removed.", sum(!ok))); P <- P[ok, ]; src <- src[ok, , drop = FALSE] }
  .build_nd(NULL, src, measure, reference, better, note, "contrast", NA, P)
}

.pair_contrasts <- function(p, trts) {
  tr <- trts[trts %in% c(p$treat1, p$treat2)]; m <- length(tr); s <- p$study[1]
  if (anyDuplicated(apply(p[c("treat1", "treat2")], 1, function(z) paste(sort(z), collapse = "\r"))))
    .stopf("Study '%s' reports the same comparison more than once.", s)
  V <- Y <- matrix(NA_real_, m, m, dimnames = list(tr, tr)); diag(V) <- diag(Y) <- 0; n <- stats::setNames(rep(NA_real_, m), tr)
  for (i in seq_len(nrow(p))) {
    a <- p$treat1[i]; b <- p$treat2[i]; Y[a, b] <- p$te[i]; Y[b, a] <- -p$te[i]; V[a, b] <- V[b, a] <- p$se[i]^2
    if (!is.na(p$n1[i])) n[a] <- p$n1[i]
    if (!is.na(p$n2[i])) n[b] <- p$n2[i]
  }
  if (m == 2) return(list(trts = tr, y = Y[2, 1], S = matrix(V[1, 2]), cc = FALSE, n = unname(n)))
  if (anyNA(V)) {
    full <- which(rowSums(is.na(V)) == 0)
    sr <- unique(stats::na.omit(p$se_ref))
    if (!length(full)) .stopf("Study '%s' has %d arms. Give all pairwise comparisons, or all comparisons against one common arm.", s, m)
    b <- full[1]
    if (length(sr) != 1L) {
      .warnf("Study '%s' has %d arms but not all pairwise comparisons, and 'se_ref' is missing. The common-arm variance was set to half the smallest contrast variance.", s, m)
      sr <- sqrt(min(V[b, -b]) / 2)
    }
    if (sr^2 >= min(V[b, -b])) .stopf("Study '%s': 'se_ref' must be smaller than every contrast standard error.", s)
    for (i in seq_len(m)[-b]) for (j in seq_len(m)[-b]) if (i != j) {
      V[i, j] <- V[b, i] + V[b, j] - 2 * sr^2; Y[i, j] <- Y[i, b] - Y[j, b]
    }
  } else {
    inc <- max(abs(outer(Y[, 1], Y[, 1], "-") - Y))
    if (inc > 0.1 * sqrt(max(V))) .warnf("Study '%s': the reported pairwise effects do not add up exactly (largest gap %.3f on the analysis scale). Contrasts against '%s' were used.", s, inc, tr[1])
  }
  i <- seq_len(m)[-1]
  S <- outer(V[1, i], V[1, i], "+") / 2 - V[i, i, drop = FALSE] / 2; diag(S) <- V[1, i]
  if (min(eigen(S, TRUE, TRUE)$values) <= 0) .stopf("Study '%s': the standard errors of the multi-arm comparisons are not compatible with each other.", s)
  list(trts = tr, y = unname(Y[i, 1]), S = unname(S), cc = FALSE, n = unname(n))
}

#' Reshape wide network data to one row per arm
#'
#' @param data Data frame with one row per study.
#' @param study Name of the study column.
#' @param treat Names of the treatment columns, one per arm.
#' @param ... Named character vectors of arm-level columns, in the same order as `treat`.
#' @param keep Names of study-level columns to keep.
#' @return Long data frame with columns `study`, `treat` and one per element of `...`.
#' @examples
#' w <- data.frame(id = 1:2, t1 = c("A", "A"), t2 = c("B", "C"), r1 = c(3, 5), r2 = c(6, 4),
#'                 n1 = c(50, 60), n2 = c(52, 61))
#' arms_from_wide(w, "id", c("t1", "t2"), event = c("r1", "r2"), n = c("n1", "n2"))
#' @export
arms_from_wide <- function(data, study, treat, ..., keep = NULL) {
  v <- list(...); data <- as.data.frame(data)
  out <- do.call(rbind, lapply(seq_along(treat), function(i) {
    d <- data.frame(study = data[[study]], treat = as.character(data[[treat[i]]]), stringsAsFactors = FALSE)
    for (nm in names(v)) d[[nm]] <- data[[v[[nm]][i]]]
    cbind(d, data[keep])
  }))
  out <- out[!is.na(out$treat) & nzchar(out$treat), ]
  out <- out[order(match(out$study, data[[study]])), ]; rownames(out) <- NULL; out
}

.components <- function(nd) {
  comp <- stats::setNames(seq_along(nd$trts), nd$trts)
  for (s in nd$studies) comp[comp %in% comp[s$trts]] <- min(comp[s$trts])
  # repeat until stable: one pass merges because every member of a component is relabelled
  stats::setNames(match(comp, unique(comp)), nd$trts)
}

#' Select part of a network
#'
#' @param nd Network data.
#' @param studies Studies to keep, as labels or a logical expression over the study-level covariates.
#' @param treatments Treatments to keep. Arms with other treatments are dropped.
#' @param reference New reference treatment.
#' @return Object of class `om_nd`.
#' @examples
#' nd <- nma_data(smoking, study, treatment, "OR", event = quit, n = n, better = "higher")
#' nma_subset(nd, treatments = c("No contact", "Self-help", "Group"))
#' @export
nma_subset <- function(nd, studies = NULL, treatments = NULL, reference = NULL) {
  .need_obj(nd, "om_nd", "nd"); e <- substitute(studies); keep <- names(nd$studies)
  if (!is.null(e)) {
    v <- eval(e, nd$cov, parent.frame())
    keep <- if (is.logical(v)) keep[v & !is.na(v)] else intersect(keep, as.character(v))
  }
  st <- nd$studies[keep]
  if (!is.null(treatments)) st <- Filter(Negate(is.null), lapply(st, function(s) {
    i <- which(s$trts %in% treatments); if (length(i) < 2) return(NULL)
    s <- .rebase(s, s$trts[i[1]]); j <- which(s$trts %in% treatments)
    list(trts = s$trts[j], y = s$y[j[-1] - 1], S = s$S[j[-1] - 1, j[-1] - 1, drop = FALSE], cc = s$cc, n = s$n[j], study = s$study)
  }))
  if (!length(st)) .stopf("No studies left.")
  used <- unique(unlist(lapply(st, `[[`, "trts"))); ref <- reference %||% (if (nd$ref %in% used) nd$ref else used[1])
  if (!ref %in% used) .stopf("Reference '%s' is not in the selected network.", ref)
  nd$trts <- c(ref, setdiff(nd$trts[nd$trts %in% used], ref)); nd$ref <- ref
  nd$studies <- lapply(st, function(s) .sort_study(s, nd$trts)); nd$cov <- nd$cov[names(st), , drop = FALSE]
  if (!is.null(nd$arms)) nd$arms <- nd$arms[nd$arms$study %in% names(st) & nd$arms$treat %in% nd$trts, ]
  nd$subnets <- .components(nd); nd$notes <- setdiff(nd$notes, grep("disconnected", nd$notes, value = TRUE)); nd
}

# Change the baseline arm of one study (y and S are contrasts against trts[1]).
.rebase <- function(s, base) {
  b <- match(base, s$trts); if (b == 1L) return(s)
  m <- length(s$trts); C <- rbind(0, diag(m - 1)); o <- c(b, seq_len(m)[-b])
  M <- C[o, , drop = FALSE]; M <- M[-1, , drop = FALSE] - rep(1, m - 1) %*% M[1, , drop = FALSE]
  s$y <- drop(M %*% s$y); s$S <- M %*% s$S %*% t(M); s$trts <- s$trts[o]; s$n <- s$n[o]; s
}

.sort_study <- function(s, trts) {
  first <- trts[trts %in% s$trts][1]; s <- .rebase(s, first)
  o <- order(match(s$trts, trts)); if (is.unsorted(o)) { j <- o[-1] - 1; s$y <- s$y[j]; s$S <- s$S[j, j, drop = FALSE]; s$trts <- s$trts[o]; s$n <- s$n[o] }
  s
}

# All pairwise contrasts, one row per study and pair (treat1 vs treat2).
.pairs <- function(nd) {
  do.call(rbind, lapply(nd$studies, function(s) {
    m <- length(s$trts); th <- c(0, s$y); V <- rbind(0, cbind(0, s$S)); cb <- utils::combn(m, 2)
    data.frame(study = s$study, treat1 = s$trts[cb[2, ]], treat2 = s$trts[cb[1, ]], te = th[cb[2, ]] - th[cb[1, ]],
      se = sqrt(V[cbind(cb[1, ], cb[1, ])] + V[cbind(cb[2, ], cb[2, ])] - 2 * V[t(cb)]),
      n1 = s$n[cb[2, ]], n2 = s$n[cb[1, ]], arms = m, stringsAsFactors = FALSE)
  }))
}

.design_of <- function(nd) vapply(nd$studies, function(s) paste(nd$trts[nd$trts %in% s$trts], collapse = " : "), "")

#' @export
print.om_nd <- function(x, ...) {
  p <- .pairs(x); m <- vapply(x$studies, function(s) length(s$trts), 1L)
  cat(sprintf("Network data: %s\n%d studies (%d multi-arm), %d treatments, %d direct comparisons, reference '%s'\n",
    .minfo(x$measure)$label, length(x$studies), sum(m > 2), length(x$trts),
    nrow(unique(p[c("treat1", "treat2")])), x$ref))
  cat("Favourable direction: ", x$better, " values\n", sep = "")
  for (s in x$notes) cat("Note:", s, "\n")
  invisible(x)
}
