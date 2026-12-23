# Registry of effect measures --------------------------------------------------

.measure_table <- function() {
  m <- function(code, label, type, scale, null = 0, abbr = code)
    data.frame(measure = code, label = label, type = type, scale = scale, null = null,
               abbr = abbr, stringsAsFactors = FALSE)
  rbind(
    m("OR",    "Odds ratio", "binary", "log"),
    m("RR",    "Risk ratio", "binary", "log"),
    m("RD",    "Risk difference", "binary", "identity"),
    m("PETO",  "Peto odds ratio", "binary", "log", abbr = "Peto OR"),
    m("ASD",   "Arcsine difference", "binary", "identity"),
    m("HR",    "Hazard ratio", "survival", "log"),
    m("RMSTD", "Restricted mean survival time difference", "generic", "identity", abbr = "RMST diff."),
    m("MD",    "Mean difference", "continuous", "identity"),
    m("SMD",   "Standardised mean difference (Hedges' g)", "continuous", "identity"),
    m("SMDD",  "Standardised mean difference (Cohen's d)", "continuous", "identity", abbr = "SMD (d)"),
    m("SMDG",  "Standardised mean difference (Glass' delta)", "continuous", "identity", abbr = "SMD (Glass)"),
    m("ROM",   "Ratio of means", "continuous", "log"),
    m("VR",    "Variability ratio", "continuous", "log"),
    m("CVR",   "Coefficient of variation ratio", "continuous", "log"),
    m("IRR",   "Incidence rate ratio", "rate", "log"),
    m("IRD",   "Incidence rate difference", "rate", "identity"),
    m("GEN",   "Effect estimate", "generic", "identity", abbr = "Effect"),
    m("GENR",  "Ratio estimate", "generic", "log", abbr = "Ratio"),
    m("PLO",   "Proportion (logit)", "prop", "logit", NA, "Proportion"),
    m("PLN",   "Proportion (log)", "prop", "log", NA, "Proportion"),
    m("PRAW",  "Proportion (untransformed)", "prop", "identity", NA, "Proportion"),
    m("PAS",   "Proportion (arcsine square root)", "prop", "asin", NA, "Proportion"),
    m("PFT",   "Proportion (Freeman-Tukey double arcsine)", "prop", "ft", NA, "Proportion"),
    m("MEAN",  "Mean", "mean", "identity", NA, "Mean"),
    m("MLN",   "Mean (log)", "mean", "log", NA, "Mean"),
    m("RATE",  "Incidence rate (log)", "rate1", "log", NA, "Rate"),
    m("RATER", "Incidence rate (untransformed)", "rate1", "identity", NA, "Rate"),
    m("ZCOR",  "Correlation (Fisher z)", "cor", "tanh", 0, "Correlation"),
    m("COR",   "Correlation (untransformed)", "cor", "identity", 0, "Correlation"))
}

#' List the supported effect measures
#'
#' @param type Optional filter: `"binary"`, `"continuous"`, `"rate"`, `"survival"`,
#'   `"generic"`, `"prop"`, `"mean"`, `"rate1"` or `"cor"`.
#' @return An `om_table` with the measure codes, their labels, the outcome type
#'   and the scale on which they are pooled.
#' @examples
#' om_measures()
#' om_measures("binary")
#' @export
om_measures <- function(type = NULL) {
  x <- .measure_table()
  if (!is.null(type)) x <- x[x$type %in% type, ]
  om_table(x[, c("measure", "label", "type", "scale")], "Supported effect measures")
}

.minfo <- function(measure) {
  tb <- .measure_table()
  i <- match(toupper(measure), tb$measure)
  if (is.na(i)) .stopf("Unknown measure '%s'. See om_measures().", measure)
  as.list(tb[i, ])
}

.is_ratio <- function(measure) { m <- .minfo(measure); m$scale == "log" && !is.na(m$null) }
.is_single <- function(measure) .minfo(measure)$type %in% c("prop", "mean", "rate1", "cor")

# Back-transform from the analysis scale to the reporting scale.
.bt <- function(x, measure, n = NULL) {
  switch(.minfo(measure)$scale,
    log = exp(x), logit = stats::plogis(x), tanh = tanh(x),
    asin = sin(pmin(pmax(x, 0), pi / 2))^2,
    ft = {
      n <- n %||% 1e6
      z <- 2 * x
      zmin <- asin(sqrt(0 / (n + 1))) + asin(sqrt(1 / (n + 1)))
      zmax <- asin(sqrt(n / (n + 1))) + asin(sqrt(1))
      z <- pmin(pmax(z, zmin), zmax)
      p <- 0.5 * (1 - sign(cos(z)) * sqrt(pmax(0, 1 - (sin(z) + (sin(z) - 1 / sin(z)) / n)^2)))
      p[z <= zmin + 1e-12] <- 0; p[z >= zmax - 1e-12] <- 1
      p
    },
    x)
}
