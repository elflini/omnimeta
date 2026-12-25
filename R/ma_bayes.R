# Bayesian pairwise meta-analysis ----------------------------------------------------------

.default_scale <- function(y, measure) {
  if (.minfo(measure)$scale %in% c("log", "logit", "tanh", "asin", "ft") || measure %in% c("SMD", "SMDD", "SMDG", "RD", "ASD", "COR", "PRAW")) 1 else max(abs(y), stats::sd(y), na.rm = TRUE)
}

#' Bayesian meta-analysis
#'
#' No external sampler is needed. With a normal likelihood the posterior is computed on a grid for the
#' between-study standard deviation and sampled exactly. With the exact binomial or Poisson likelihood a
#' built-in Hamiltonian Monte Carlo sampler is used. JAGS is available as an alternative.
#'
#' @param es Effect sizes from [es_calc()].
#' @param model `"random"` or `"common"`.
#' @param likelihood `"auto"` uses the exact likelihood for `OR`, `IRR`, `PLO` and `RATE` when counts are
#'   available and the normal likelihood otherwise. `"exact"` (also available for `RR`) and
#'   `"normal"` force the choice.
#' @param prior_mu `c(mean, sd)` of the normal prior for the pooled effect on the analysis scale. The default is
#'   mean 0 and SD 10 for ratio and standardised measures, and 15 times the largest observed effect
#'   otherwise.
#' @param prior_tau Prior from [tau_prior()] or [turner_prior()]. The default is half-normal with scale 1 for ratio
#'   and standardised measures, and the largest observed effect otherwise.
#' @param mods One-sided formula with moderators.
#' @param engine `"auto"`, or `"jags"` (needs \pkg{rjags}; not for meta-regression).
#' @param chains,n_iter,n_warmup Sampler settings for the exact likelihood. The normal likelihood draws
#'   `chains * n_iter` independent samples.
#' @param level Credible level.
#' @param seed Random seed.
#' @param labels,better As in [ma()].
#' @return Object of class `om_bma` with posterior `draws`, summaries and DIC.
#' @examples
#' es <- es_calc(bcg, "OR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
#' ma_bayes(es, likelihood = "normal", prior_tau = tau_prior("halfnormal", 0.5))
#' @export
ma_bayes <- function(es, model = c("random", "common"), likelihood = c("auto", "normal", "exact"), prior_mu = NULL, prior_tau = NULL, mods = NULL,
                     engine = c("auto", "jags"), chains = 4, n_iter = 2500, n_warmup = 1000, level = 0.95, seed = 1,
                     labels = c("Experimental", "Control"), better = c("lower", "higher")) {
  .need_obj(es, "om_es", "es"); .need_level(level); .need_prior(prior_tau)
  model <- match.arg(model); likelihood <- match.arg(likelihood); engine <- match.arg(engine); better <- match.arg(better)
  me <- attr(es, "measure"); mi <- .minfo(me); y <- es$.yi; k <- length(y); if (!k) .stopf("No usable studies.")
  sc <- .default_scale(y, me); prior_mu <- prior_mu %||% c(0, if (sc == 1) 10 else 15 * sc); prior_tau <- prior_tau %||% tau_prior("halfnormal", signif(sc, 2))
  if (length(prior_mu) != 2 || prior_mu[2] <= 0) .stopf("'prior_mu' must be c(mean, sd) with sd > 0.")
  X <- matrix(1, k, 1, dimnames = list(NULL, "(Intercept)")); b_sd <- prior_mu[2]
  if (!is.null(mods)) { X <- stats::model.matrix(mods, stats::model.frame(mods, as.data.frame(es), na.action = stats::na.fail)); if (.rank(X) < ncol(X)) .stopf("Moderators are collinear.")
    if (!"(Intercept)" %in% colnames(X)) .stopf("Keep the intercept in 'mods'.")
    b_sd <- c(prior_mu[2], prior_mu[2] / pmax(apply(X[, -1, drop = FALSE], 2, stats::sd), 1e-8)); cen <- colMeans(X[, -1, drop = FALSE]) }
  d <- .raw_arms(es, mi$type); if (is.null(d) && me == "PLO") d <- data.frame(e1 = es$.e1, n1 = es$.n1)
  if (is.null(d) && me == "RATE") d <- data.frame(e1 = es$.e1, t1 = es$.t1)
  can <- !is.null(d) && !anyNA(d) && me %in% c("OR", "RR", "IRR", "PLO", "RATE")
  exact <- likelihood == "exact" || (likelihood == "auto" && can && me %in% c("OR", "IRR", "PLO", "RATE"))
  if (exact && !can) .stopf("The exact likelihood needs counts and one of OR, RR, IRR, PLO, RATE.")
  re <- model == "random"
  if (engine == "jags") { if (!is.null(mods)) .stopf("Meta-regression is not available with engine = \"jags\"."); r <- .with_seed(seed, .jags_ma(es, d, me, exact, re, prior_mu, prior_tau, chains, n_iter, n_warmup, seed)) }
  else if (!exact) {
    r <- .with_seed(seed, .bayes_exact(y, diag(es$.sei^2, k), diag(k), X, b_sd, c(prior_mu[1], rep(0, ncol(X) - 1)), if (re) prior_tau, chains * n_iter)); th <- r$theta
  } else {
    single <- !"e2" %in% names(d); fam <- switch(me, OR = , PLO = "logit", RR = "log", IRR = , RATE = "poisson"); dn <- if (fam == "poisson") "t" else "n"
    Xc <- X; if (!is.null(mods)) Xc[, -1] <- sweep(X[, -1, drop = FALSE], 2, cen)
    if (single) { XX <- Xc; Lr <- if (re) diag(k); x <- d$e1; n <- d[[paste0(dn, 1)]]; sdv <- b_sd; j <- seq_len(ncol(X)) }
    else { I <- diag(k); XX <- cbind(rbind(I, I), rbind(Xc * 0, Xc)); Lr <- if (re) rbind(0 * I, I); x <- c(d$e2, d$e1); n <- c(d[[paste0(dn, 2)]], d[[paste0(dn, 1)]]); sdv <- c(rep(10, k), b_sd); j <- k + seq_len(ncol(X)) }
    init <- if (fam == "log") { if (single) c(log((sum(x) + .5) / (sum(n) + 1)), rep(0, ncol(X) - 1)) else c(log((d$e1 + d$e2 + .5) / (d$n1 + d$n2 + 1)), rep(0, ncol(X))) }
    colnames(XX) <- c(if (!single) paste0("mu", seq_len(k)), colnames(X)); mm <- rep(0, ncol(XX)); mm[j[1]] <- prior_mu[1]
    r <- .with_seed(seed, .bayes_hmc(x, n, XX, Lr, fam, sdv, if (re) prior_tau, mm, chains, n_iter, n_warmup, init, tau0 = if (re) .tau_guess(y, diag(es$.sei^2, k), diag(k), X, b_sd, prior_tau) else 0))
    B <- r$b[, j, drop = FALSE]; if (!single) { r$dev <- r$dev[, seq_len(k)] + r$dev[, k + seq_len(k)]; r$dev_at_mean <- r$dev_at_mean[seq_len(k)] + r$dev_at_mean[k + seq_len(k)] }
    th <- B %*% t(Xc) + (if (re) r$u * r$tau else 0)
    if (!is.null(mods)) B[, 1] <- B[, 1] - drop(B[, -1, drop = FALSE] %*% cen)
    r$b <- B; r$theta <- th; r$nd2 <- if (single) k else 2 * k
  }
  colnames(r$theta) <- es$.study; mu <- r$b[, 1]
  dic <- .dic(r); if (!is.null(r$nd2)) dic$n_data <- r$nd2
  pred <- if (re && is.null(mods)) .with_seed(if (is.null(seed)) NULL else seed + 1, mu + r$tau * stats::rnorm(length(mu)))
  out <- list(es = es, measure = me, model = model, likelihood = if (exact) "exact" else "normal", engine = r$engine, k = k, X = X, mods = mods, prior_mu = prior_mu, prior_tau = prior_tau, b_sd = b_sd,
    draws = list(b = r$b, tau = r$tau, theta = r$theta, pred = pred), chains = r$chains, summary = .dsum(mu, level), tau = .dsum(r$tau, level), tau2 = stats::median(r$tau)^2,
    pred = if (!is.null(pred)) unlist(.dsum(pred, level)[c("lower", "upper")], use.names = FALSE) else c(NA_real_, NA_real_), coefs = do.call(rbind, lapply(seq_len(ncol(r$b)), function(i) cbind(term = colnames(r$b)[i], .dsum(r$b[, i], level)))),
    dic = dic, dev = data.frame(study = es$.study, dev = colMeans(r$dev), leverage = colMeans(r$dev) - r$dev_at_mean), lml = r$lml, grid = r$grid, divergent = r$divergent %||% 0,
    opt = list(level = level, chains = chains, n_iter = n_iter, n_warmup = n_warmup, seed = seed, likelihood = likelihood, engine = engine), labels = labels, better = better, notes = attr(es, "notes"), call = match.call())
  out$p_less <- if (is.na(mi$null)) NA_real_ else mean(mu < mi$null)
  if (exact) out$notes <- setdiff(out$notes, grep("Continuity", out$notes, value = TRUE))
  .warn_conv(structure(out, class = "om_bma"))
}

.warn_conv <- function(fit) {
  if (!is.null(fit$chains)) {
    d <- .diag_table(fit); bad <- d$Rhat > 1.01 | d$ESS < 400; bad[is.na(bad)] <- FALSE
    if (any(bad)) .warnf("Sampling may not have converged for: %s. Increase 'n_iter' and 'n_warmup'.", paste(utils::head(d$Parameter[bad], 5), collapse = ", "))
    if (fit$divergent > 0.001 * nrow(fit$draws[[1]])) .warnf("%d divergent transitions. Results may be biased; try a longer warm-up or a more informative prior for tau.", fit$divergent)
  }
  fit
}

.par_draws <- function(fit) {
  if (inherits(fit, "om_bma")) { B <- fit$draws$b; colnames(B)[1] <- if (is.null(fit$mods)) "mu" else "(Intercept)"; if (fit$model == "random") cbind(B, tau = fit$draws$tau) else B }
  else { B <- fit$draws$d[, -1, drop = FALSE]; colnames(B) <- paste0("d[", fit$trts[-1], "]"); if (!is.null(fit$draws$beta)) B <- cbind(B, fit$draws$beta); if (fit$model == "random") cbind(B, tau = fit$draws$tau) else B }
}
.diag_table <- function(fit) { P <- .par_draws(fit); r <- apply(P, 2, .rhat_ess, chains = fit$chains)
  data.frame(Parameter = colnames(P), Mean = colMeans(P), SD = apply(P, 2, stats::sd), MCSE = apply(P, 2, stats::sd) / sqrt(r["ess", ]), Rhat = r["rhat", ], ESS = round(r["ess", ]), row.names = NULL) }

#' @export
print.om_bma <- function(x, digits = 2, ...) {
  mi <- .minfo(x$measure); b <- function(z) .bt(z, x$measure, .hm_n(x)); s <- x$summary
  cat(sprintf("Bayesian meta-analysis (%s effects): %s, %d studies\nLikelihood: %s; engine: %s; %d draws\n", x$model, mi$label, x$k, x$likelihood, .engine_name(x), nrow(x$draws$b)))
  cat(sprintf("Priors: mu ~ normal(%g, %g\u00b2)%s\n\n", x$prior_mu[1], x$prior_mu[2], if (x$model == "random") paste0("; tau ~ ", x$prior_tau$label) else ""))
  if (is.null(x$mods)) {
    cat(sprintf("%s: %s, posterior median (%g%% CrI)\n", mi$abbr, .fmt_ci(b(s$est), b(s$lower), b(s$upper), digits), 100 * x$opt$level))
    if (x$model == "random") cat(sprintf("Predictive interval: %s to %s\n", .fmt(b(x$pred[1]), digits), .fmt(b(x$pred[2]), digits)))
    if (!is.na(x$p_less)) cat(sprintf("P(%s < %g) = %s\n", mi$abbr, b(mi$null), .fmt(x$p_less, 3)))
  } else print(data.frame(term = x$coefs$term, est = .fmt(x$coefs$est, 4), lower = .fmt(x$coefs$lower, 4), upper = .fmt(x$coefs$upper, 4)), row.names = FALSE, right = FALSE)
  if (x$model == "random") cat(sprintf("tau: %s\n", .fmt_ci(x$tau$est, x$tau$lower, x$tau$upper, 3)))
  cat(sprintf("DIC = %.1f (Dbar = %.1f, pD = %.1f, data points = %d)\n", x$dic$DIC, x$dic$Dbar, x$dic$pD, as.integer(x$dic$n_data)))
  for (z in x$notes) cat("Note:", z, "\n")
  invisible(x)
}
.engine_name <- function(x) switch(x$engine, exact = "exact grid sampling", hmc = sprintf("Hamiltonian Monte Carlo, %d chains", x$chains), jags = sprintf("JAGS, %d chains", x$chains))

#' Bayes factors for a pairwise meta-analysis
#'
#' Compares four models (effect absent or present, heterogeneity absent or present) under the normal
#' likelihood and reports inclusion Bayes factors and a model-averaged estimate.
#'
#' Bayes factors depend strongly on the prior for the effect. The wide default of [ma_bayes()] is not suitable
#' here, so a separate prior is used.
#'
#' @param es Effect sizes from [es_calc()].
#' @param prior_mu_sd SD of the zero-centred normal prior for the effect under the alternative. The default is
#'   1 for ratio and standardised measures and the SD of the observed effects otherwise.
#' @param prior_tau Prior for tau.
#' @return Object of class `om_bf`: a list with the table of models, the Bayes factors for an effect and for
#'   heterogeneity, and the model-averaged effect (conditional on an effect being present).
#' @examples
#' es <- es_calc(bcg, "OR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
#' bayes_factors(es)
#' @export
bayes_factors <- function(es, prior_mu_sd = NULL, prior_tau = tau_prior("halfnormal", 0.5)) {
  .need_obj(es, "om_es", "es"); .need_prior(prior_tau); me <- attr(es, "measure"); if (is.na(.minfo(me)$null)) .stopf("Bayes factors need a comparative measure or a correlation.")
  y <- es$.yi; k <- length(y); if (is.null(prior_mu_sd)) prior_mu_sd <- if (.default_scale(y, me) == 1) 1 else stats::sd(y)
  X <- matrix(1, k, 1); S <- diag(es$.sei^2, k); run <- function(sd, pr) .with_seed(1, .bayes_exact(y, S, diag(k), X, sd, 0, pr, 4000))
  m <- list(run(1e-6, NULL), run(prior_mu_sd, NULL), run(1e-6, prior_tau), run(prior_mu_sd, prior_tau)); l <- vapply(m, `[[`, 1, "lml"); p <- exp(l - max(l)); p <- p / sum(p)
  tb <- data.frame(Model = c("Common, no effect", "Common, effect", "Random, no effect", "Random, effect"), `Prior prob.` = .25, `Log marginal likelihood` = l, `Posterior prob.` = p, check.names = FALSE)
  w <- p[c(2, 4)] / sum(p[c(2, 4)]); n2 <- round(4000 * w[1]); mu <- c(m[[2]]$b[seq_len(n2), 1], m[[4]]$b[seq_len(4000 - n2), 1])
  structure(list(table = om_table(tb, "Bayesian model comparison", sprintf("Effect prior: normal(0, %.3g\u00b2); heterogeneity prior: %s.", prior_mu_sd, prior_tau$label)),
    BF_effect = (p[2] + p[4]) / (p[1] + p[3]), BF_heterogeneity = (p[3] + p[4]) / (p[1] + p[2]), averaged = .dsum(mu), measure = me), class = "om_bf")
}
#' @export
print.om_bf <- function(x, ...) {
  print(x$table); g <- function(b) format(signif(b, 3), big.mark = ","); a <- x$averaged
  cat(sprintf("Inclusion BF for an effect: %s\nInclusion BF for heterogeneity: %s\nModel-averaged %s given an effect: %s\n", g(x$BF_effect), g(x$BF_heterogeneity), .minfo(x$measure)$abbr, .fmt_ci(.bt(a$est, x$measure), .bt(a$lower, x$measure), .bt(a$upper, x$measure)))); invisible(x)
}

#' Prior sensitivity analysis
#'
#' Refits a Bayesian model under several priors for the between-study standard deviation.
#'
#' @param fit A random-effects fit from [ma_bayes()] or [nma_bayes()].
#' @param priors Named or unnamed list of priors from [tau_prior()]. A default set spans vague and
#'   informative choices.
#' @return An `om_table`.
#' @examples
#' es <- es_calc(bcg, "OR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
#' prior_sensitivity(ma_bayes(es, likelihood = "normal"))
#' @export
prior_sensitivity <- function(fit, priors = NULL) {
  .need_obj(fit, c("om_bma", "om_bnma")); if (fit$model != "random") .stopf("prior_sensitivity() needs a random-effects fit.")
  me <- fit$measure; sc <- if (inherits(fit, "om_bma")) .default_scale(fit$es$.yi, me) else .default_scale(unlist(lapply(fit$nd$studies, `[[`, "y")), me); sc <- signif(sc, 2)
  priors <- priors %||% c(list(tau_prior("halfnormal", .5 * sc), tau_prior("halfnormal", sc), tau_prior("halfcauchy", .5 * sc), tau_prior("uniform", 5 * sc)), if (me == "OR") list(turner_prior("any")))
  if (inherits(priors, "om_prior")) priors <- list(priors)
  rows <- lapply(priors, function(p) {
    .need_prior(p, "priors")
    if (inherits(fit, "om_bma")) { o <- fit$opt; f <- ma_bayes(fit$es, "random", fit$likelihood, fit$prior_mu, p, fit$mods, o$engine, o$chains, o$n_iter, o$n_warmup, o$level, o$seed)
      r <- data.frame(Prior = p$label, est = .fmt_ci(.bt(f$summary$est, me), .bt(f$summary$lower, me), .bt(f$summary$upper, me)), pred = paste(.fmt(.bt(f$pred[1], me)), "to", .fmt(.bt(f$pred[2], me)))); names(r)[2:3] <- c(paste0(.minfo(me)$abbr, " (CrI)"), "Predictive interval") }
    else { f <- .refit_bnma(fit, prior_tau = p); e <- f$est; r <- data.frame(Prior = p$label, t(.fmt_ci(.bt(e$TE[-1, 1], me), .bt(e$lower[-1, 1], me), .bt(e$upper[-1, 1], me)))); names(r)[-1] <- paste(fit$trts[-1], "vs", fit$ref) }
    cbind(r, `tau (CrI)` = .fmt_ci(f$tau$est, f$tau$lower, f$tau$upper), DIC = f$dic$DIC)
  })
  om_table(do.call(rbind, rows), "Sensitivity to the heterogeneity prior")
}
