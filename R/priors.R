#' Priors for the between-study standard deviation
#'
#' @param dist One of `"halfnormal"`, `"halfcauchy"`, `"halft"`, `"uniform"`, `"exponential"`,
#'   `"lognormal"` (on tau-squared) or `"invgamma"` (on tau-squared).
#' @param scale Scale of the half-normal, half-Cauchy or half-t; upper limit of the uniform; mean of the
#'   exponential.
#' @param df Degrees of freedom of the half-t.
#' @param meanlog,sdlog Parameters of the log-normal prior on tau-squared.
#' @param shape,rate Parameters of the inverse-gamma prior on tau-squared.
#' @return Object of class `om_prior`.
#' @examples
#' tau_prior("halfnormal", 0.5)
#' tau_prior("lognormal", meanlog = -2.56, sdlog = 1.74)
#' @seealso [turner_prior()] for empirical priors on the log odds ratio scale.
#' @export
tau_prior <- function(dist = c("halfnormal", "halfcauchy", "halft", "uniform", "exponential", "lognormal", "invgamma"),
                      scale = 1, df = 4, meanlog = NULL, sdlog = NULL, shape = NULL, rate = NULL) {
  dist <- match.arg(dist)
  if (dist %in% c("halfnormal", "halfcauchy", "halft", "uniform", "exponential") && !(scale > 0)) .stopf("'scale' must be positive.")
  if (dist == "lognormal" && (is.null(meanlog) || is.null(sdlog))) .stopf("The log-normal prior needs 'meanlog' and 'sdlog'.")
  if (dist == "invgamma" && (is.null(shape) || is.null(rate))) .stopf("The inverse-gamma prior needs 'shape' and 'rate'.")
  ld <- switch(dist,
    halfnormal = function(t) log(2) + stats::dnorm(t, 0, scale, log = TRUE),
    halfcauchy = function(t) log(2) + stats::dcauchy(t, 0, scale, log = TRUE),
    halft = function(t) log(2) + stats::dt(t / scale, df, log = TRUE) - log(scale),
    uniform = function(t) ifelse(t <= scale, -log(scale), -Inf),
    exponential = function(t) stats::dexp(t, 1 / scale, log = TRUE),
    lognormal = function(t) stats::dlnorm(t^2, meanlog, sdlog, log = TRUE) + log(2 * t),
    invgamma = function(t) shape * log(rate) - lgamma(shape) - (shape + 1) * log(t^2) - rate / t^2 + log(2 * t))
  lab <- switch(dist, halfnormal = sprintf("half-normal(%g)", scale), halfcauchy = sprintf("half-Cauchy(%g)", scale), halft = sprintf("half-t(%g, %g)", df, scale),
    uniform = sprintf("uniform(0, %g)", scale), exponential = sprintf("exponential(mean %g)", scale),
    lognormal = sprintf("log-normal(%g, %g\u00b2) on tau\u00b2", meanlog, sdlog), invgamma = sprintf("inverse-gamma(%g, %g) on tau\u00b2", shape, rate))
  # JAGS syntax; the last element says whether the prior is on tau or tau2
  jags <- switch(dist, halfnormal = c(sprintf("dnorm(0, %.8g)T(0,)", 1 / scale^2), "tau"), halfcauchy = c(sprintf("dt(0, %.8g, 1)T(0,)", 1 / scale^2), "tau"),
    halft = c(sprintf("dt(0, %.8g, %g)T(0,)", 1 / scale^2, df), "tau"), uniform = c(sprintf("dunif(0, %g)", scale), "tau"), exponential = c(sprintf("dexp(%.8g)", 1 / scale), "tau"),
    lognormal = c(sprintf("dlnorm(%g, %.8g)", meanlog, 1 / sdlog^2), "tau2"), invgamma = c(sprintf("dgamma(%g, %g)", shape, rate), "prec"))
  structure(list(dist = dist, logd = ld, label = lab, jags = jags), class = "om_prior")
}

#' @export
print.om_prior <- function(x, ...) { cat("Prior for tau:", x$label, "\n"); invisible(x) }

.turner <- local({
  out <- c("mortality", "obstetric", "cause-specific mortality/morbidity", "resource use", "surgical/device success", "withdrawals", "structure-related",
           "physical health", "adverse events", "infection/new disease", "signs/symptoms", "pain", "quality of life", "mental health", "biological markers", "subjective (various)")
  cmp <- c("pharma-control", "pharma-pharma", "nonpharma-control", "nonpharma-pharma", "nonpharma-nonpharma")
  mu <- -matrix(c(3.95, 3.52, 3.71, 2.34, 2.14, 2.99, 2.71, 2.29, 1.87, 2.49, 2.06, 1.83, 2.54, 2.12, 1.77, 2.70,
                  4.18, 3.75, 3.95, 2.58, 2.37, 3.23, 2.94, 2.53, 2.10, 2.73, 2.29, 2.06, 2.78, 2.35, 2.00, 2.93,
                  4.17, 3.74, 3.93, 2.56, 2.36, 3.21, 2.93, 2.51, 2.10, 2.71, 2.28, 2.05, 2.77, 2.34, 1.99, 2.92,
                  2.92, 2.49, 2.68, 1.31, 1.11, 1.96, 1.67, 1.26, 0.84, 1.46, 1.03, 0.80, 1.51, 1.09, 0.74, 1.67,
                  3.50, 3.08, 3.27, 1.90, 1.69, 2.55, 2.26, 1.85, 1.43, 2.05, 1.61, 1.38, 2.10, 1.67, 1.33, 2.26), 16, dimnames = list(out, cmp))
  sigma <- matrix(c(1.34, 1.74, 1.74, 1.74, 1.74, 1.74, 1.74, 1.53, 1.52, 1.52, 1.51, 1.52, 1.54, 1.53, 1.52, 1.52,
                    1.41, 1.79, 1.79, 1.79, 1.79, 1.79, 1.79, 1.58, 1.58, 1.58, 1.58, 1.58, 1.60, 1.60, 1.58, 1.58,
                    1.55, 1.91, 1.91, 1.91, 1.91, 1.91, 1.92, 1.72, 1.71, 1.71, 1.71, 1.71, 1.73, 1.72, 1.71, 1.71,
                    1.02, 1.50, 1.51, 1.50, 1.50, 1.51, 1.51, 1.25, 1.24, 1.24, 1.24, 1.25, 1.27, 1.27, 1.24, 1.25,
                    1.26, 1.68, 1.68, 1.68, 1.68, 1.68, 1.68, 1.46, 1.45, 1.45, 1.45, 1.45, 1.47, 1.47, 1.45, 1.45), 16, dimnames = list(out, cmp))
  list(mu = mu, sigma = sigma)
})

#' Empirical heterogeneity priors for log odds ratios
#'
#' Log-normal priors for tau-squared from Table IV of Turner et al. (2012), derived from Cochrane
#' meta-analyses of binary outcomes. Only meaningful on the log odds ratio scale.
#'
#' @param outcome `"any"` for the general prior, or one of `"mortality"`, `"obstetric"`,
#'   `"cause-specific mortality/morbidity"`, `"resource use"`, `"surgical/device success"`, `"withdrawals"`,
#'   `"structure-related"`, `"physical health"`, `"adverse events"`, `"infection/new disease"`, `"signs/symptoms"`,
#'   `"pain"`, `"quality of life"`, `"mental health"`, `"biological markers"`, `"subjective (various)"`.
#' @param comparison `"pharma-control"`, `"pharma-pharma"`, `"nonpharma-control"`, `"nonpharma-pharma"` or
#'   `"nonpharma-nonpharma"`. Ignored for `outcome = "any"`.
#' @return Object of class `om_prior`.
#' @references Turner RM et al. Int J Epidemiol 2012;41:818-827.
#' @examples
#' turner_prior("mortality", "pharma-control")
#' @export
turner_prior <- function(outcome = "any", comparison = "pharma-control") {
  if (outcome == "any") return(tau_prior("lognormal", meanlog = -2.56, sdlog = 1.74))
  outcome <- match.arg(outcome, rownames(.turner$mu)); comparison <- match.arg(comparison, colnames(.turner$mu))
  tau_prior("lognormal", meanlog = .turner$mu[outcome, comparison], sdlog = .turner$sigma[outcome, comparison])
}
