# Internal helpers -----------------------------------------------------------

`%||%` <- function(a, b) if (is.null(a)) b else a

.stopf <- function(...) stop(sprintf(...), call. = FALSE)
.warnf <- function(...) warning(sprintf(...), call. = FALSE)

# Which function returns an object of each class; used to say what was expected and what was given.
.makers <- c(om_es = "es_calc()", om_nd = "nma_data() or nma_data_contrast()", om_ma = "ma()", om_bma = "ma_bayes()",
  om_nma = "nma()", om_bnma = "nma_bayes()", om_bume = "nma_bayes(type = \"ume\")", om_cnma = "nma_components()", om_dta = "ma_dta()",
  om_loo = "leave_one_out()", om_cum = "cumulative()", om_infl = "influence_ma()", om_gosh = "gosh_ma()", om_trimfill = "trim_fill()",
  om_selmodel = "selection_model()", om_incons = "nma_inconsistency()", om_split = "node_split()", om_loops = "loop_inconsistency()",
  om_contrib = "contributions()", om_nma_loo = "nma_leave_one_out()", om_models = "compare_models()", om_bf = "bayes_factors()",
  om_prior = "tau_prior() or turner_prior()")

.need_obj <- function(x, cls, arg = "fit") {
  if (inherits(x, cls)) return(invisible(TRUE))
  got <- intersect(class(x), names(.makers))
  .stopf("'%s' must come from %s%s.", arg, paste(.makers[cls], collapse = " or "),
    if (length(got)) paste0(", not from ", .makers[[got[1]]]) else if (is.data.frame(x)) ", not a plain data frame" else "")
}

.need_level <- function(x, arg = "level") if (!is.numeric(x) || length(x) != 1 || is.na(x) || x <= 0 || x >= 1) .stopf("'%s' must be a number between 0 and 1, e.g. 0.95.", arg)
.need_risk <- function(x, arg = "p0") if (!is.numeric(x) || any(x < 0 | x > 1, na.rm = TRUE)) .stopf("'%s' must be a risk between 0 and 1.", arg)
.need_prior <- function(x, arg = "prior_tau") if (!is.null(x)) .need_obj(x, "om_prior", arg)
.model_arg <- function(model) {
  m <- if (is.character(model) && length(model) == 1) pmatch(model, c("random", "common")) else NA
  if (is.na(m)) .stopf("'model' must be \"random\" or \"common\"."); c("random", "common")[m]
}

# Evaluate a captured argument first inside `data`, then in the calling frame.
.pick <- function(expr, data, env) {
  if (is.null(expr) || identical(expr, quote(expr = ))) return(NULL)
  v <- eval(expr, data, env)
  if (is.character(v) && length(v) == 1L && !is.null(data) && v %in% names(data) &&
      nrow(data) != 1L) v <- data[[v]]
  if (is.factor(v)) v <- as.character(v)
  v
}

.need <- function(pkg, why) {
  if (!requireNamespace(pkg, quietly = TRUE))
    .stopf("Package '%s' is required %s. Install it with install.packages(\"%s\").", pkg, why, pkg)
  invisible(TRUE)
}

.blockdiag <- function(lst) {
  n <- sum(vapply(lst, nrow, 1L)); m <- sum(vapply(lst, ncol, 1L))
  out <- matrix(0, n, m); r <- 0L; cc <- 0L
  for (b in lst) {
    if (nrow(b) && ncol(b)) out[r + seq_len(nrow(b)), cc + seq_len(ncol(b))] <- b
    r <- r + nrow(b); cc <- cc + ncol(b)
  }
  out
}

.ginv <- function(A, tol = 1e-10) {
  e <- eigen((A + t(A)) / 2, symmetric = TRUE)
  keep <- abs(e$values) > tol * max(abs(e$values), 1e-300)
  if (!any(keep)) return(A * 0)
  V <- e$vectors[, keep, drop = FALSE]
  out <- V %*% (t(V) / e$values[keep])
  dimnames(out) <- dimnames(A)
  out
}

.rank <- function(X) if (!length(X)) 0L else qr(X, tol = 1e-9)$rank

.fmt <- function(x, digits = 2) {
  out <- formatC(x, format = "f", digits = digits, big.mark = "")
  out[is.na(x)] <- ""
  big <- !is.na(x) & is.finite(x) & abs(x) >= 1e5
  out[big] <- formatC(x[big], format = "g", digits = 3)
  z <- grepl("^-0\\.?0*$", out); out[z] <- sub("^-", "", out[z])
  out
}

.fmt_p <- function(p, digits = 3) {
  lim <- 10^(-digits)
  ifelse(is.na(p), "", ifelse(p < lim, paste0("<", formatC(lim, format = "f", digits = digits)),
                              formatC(p, format = "f", digits = digits)))
}

# "= 0.012" or "< 0.001", for running text
.ptx <- function(p) { x <- .fmt_p(p); ifelse(grepl("^<", x), sub("<", "< ", x), paste("=", x)) }

.fmt_ci <- function(est, lo, hi, digits = 2, sep = " to ") {
  out <- paste0(.fmt(est, digits), " (", .fmt(lo, digits), sep, .fmt(hi, digits), ")")
  out[is.na(est)] <- ""
  out
}

.txtw <- function(x) {
  x <- as.character(x); x[is.na(x)] <- ""
  vapply(strsplit(x, "\n", fixed = TRUE), function(s) if (length(s)) max(nchar(s, "width")) else 0L, 1)
}

.quant <- function(x, p) stats::quantile(x, p, names = FALSE, na.rm = TRUE)

.with_seed <- function(seed, expr) {
  if (!is.null(seed)) {
    old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      get(".Random.seed", envir = globalenv()) else NULL
    on.exit(if (is.null(old)) {
      if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
        rm(".Random.seed", envir = globalenv())
    } else assign(".Random.seed", old, envir = globalenv()))
    set.seed(seed)
  }
  force(expr)
}

# Tables ----------------------------------------------------------------------

#' Create an omnimeta table
#'
#' All `tab_*()` functions return an `om_table`: a plain data frame carrying a
#' title and footnotes, so it can be processed with ordinary R code, printed, or
#' exported with [save_tables()].
#'
#' @param x A data frame.
#' @param title Table title.
#' @param notes Character vector of footnotes.
#' @return A data frame of class `om_table`.
#' @examples
#' om_table(data.frame(a = 1:2), title = "Example", notes = "A note.")
#' @export
om_table <- function(x, title = "", notes = NULL) {
  x <- as.data.frame(x, stringsAsFactors = FALSE, check.names = FALSE)
  rownames(x) <- NULL
  attr(x, "title") <- title
  attr(x, "notes") <- notes
  class(x) <- unique(c("om_table", "data.frame"))
  x
}

#' @export
print.om_table <- function(x, digits = 3, max_rows = 60, ...) {
  if (nzchar(attr(x, "title") %||% "")) cat(attr(x, "title"), "\n", sep = "")
  y <- .plain_table(x, digits)
  n <- nrow(y)
  if (n > max_rows) y <- y[seq_len(max_rows), , drop = FALSE]
  print.data.frame(y, row.names = FALSE, right = FALSE)
  if (n > max_rows) cat("... ", n - max_rows, " more rows\n", sep = "")
  for (z in attr(x, "notes")) cat("Note: ", z, "\n", sep = "")
  invisible(x)
}

#' @export
`[.om_table` <- function(x, ...) {
  y <- NextMethod()
  if (is.data.frame(y)) {
    attr(y, "title") <- attr(x, "title"); attr(y, "notes") <- attr(x, "notes")
  }
  y
}

# Character version of a table, with p-values and numbers formatted.
.plain_table <- function(x, digits = 3) {
  y <- as.data.frame(lapply(seq_along(x), function(j) {
    v <- x[[j]]; nm <- names(x)[j]
    if (is.numeric(v)) {
      if (grepl("^(p|p[-_. ].*|.*[Pp][-_. ]?value)$", nm)) .fmt_p(v, 3)
      else if (all(is.na(v) | abs(v - round(v)) < 1e-9)) ifelse(is.na(v), "", format(round(v), trim = TRUE, scientific = FALSE))
      else .fmt(v, digits)
    } else { v <- as.character(v); v[is.na(v)] <- ""; v }
  }), stringsAsFactors = FALSE)
  names(y) <- names(x)
  y
}
