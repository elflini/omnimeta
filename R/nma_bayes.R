# Bayesian network meta-analysis -------------------------------------------------------------

.arm_design <- function(nd, D) {
  key <- paste(nd$arms$study, nd$arms$treat, sep = "\r"); ns <- length(D$st); p <- ncol(D$X); m <- vapply(D$st, function(s) length(s$trts), 1L); N <- sum(m)
  si <- rep(seq_len(ns), m); first <- !duplicated(si); tr <- unlist(lapply(D$st, `[[`, "trts"), use.names = FALSE)
  A <- nd$arms[match(paste(names(D$st)[si], tr, sep = "\r"), key), ]; XX <- matrix(0, N, ns + p); XX[cbind(seq_len(N), si)] <- 1; XX[!first, ns + seq_len(p)] <- D$X
  L <- matrix(0, N, N - ns); L[!first, ] <- .blockdiag(lapply(m - 1, function(q) t(chol(matrix(.5, q, q) + diag(.5, q))))); colnames(XX) <- c(paste0("mu", seq_len(ns)), colnames(D$X))
  list(arms = A, X = XX, L = L, study = si, first = first, ns = ns)
}

#' Bayesian network meta-analysis
#'
#' Contrast-based consistency or unrelated-mean-effects model. No external sampler is needed: normal
#' likelihoods are sampled exactly, binomial and Poisson likelihoods with a built-in Hamiltonian Monte
#' Carlo sampler. JAGS can be used instead.
#'
#' @param nd Network data.
#' @param model `"random"` or `"common"`.
#' @param type `"consistency"` or `"ume"` (unrelated mean effects, the inconsistency model of NICE DSU TSD 4).
#' @param likelihood `"auto"` uses the arm-level binomial likelihood for `OR`, `RR` and `HR` (logit, log and complementary
#'   log-log link) and the Poisson likelihood for `IRR` when arm-level counts are available, and the normal
#'   likelihood otherwise. `"normal"` forces the contrast-level normal likelihood.
#' @param prior_d `c(mean, sd)` of the normal priors for the relative effects against the reference.
#' @param prior_tau Prior from [tau_prior()] or [turner_prior()].
#' @param prior_mu_sd Prior SD of the study baselines (arm-level likelihoods).
#' @param prior_beta_sd Prior SD of regression coefficients per SD of the covariate.
#' @param covariate,interaction,center Network meta-regression, as in [nma()].
#' @param engine `"auto"` or `"jags"` (needs \pkg{rjags}; no covariates).
#' @param chains,n_iter,n_warmup,level,seed Sampler settings, as in [ma_bayes()].
#' @return Object of class `om_bnma` with posterior `draws` (matrix `d` of effects versus the reference, and `tau`),
#'   league estimates in `est`, rank probabilities in `ranks`, and `dic`.
#' @examples
#' nd <- nma_data_contrast(hr_network, study, treat1, treat2, "HR", est = hr, lower = lower,
#'                         upper = upper, reference = "Chemo")
#' fit <- nma_bayes(nd)
#' fit
#' tab_ranks(fit)
#' @export
nma_bayes <- function(nd, model = c("random", "common"), type = c("consistency", "ume"), likelihood = c("auto", "normal"), prior_d = NULL, prior_tau = NULL, prior_mu_sd = 10, prior_beta_sd = NULL,
                      covariate = NULL, interaction = c("common", "separate"), center = TRUE, engine = c("auto", "jags"), chains = 4, n_iter = 2500, n_warmup = 1000, level = 0.95, seed = 1) {
  .need_obj(nd, "om_nd", "nd"); .need_level(level); .need_prior(prior_tau)
  model <- match.arg(model); type <- match.arg(type); likelihood <- match.arg(likelihood); interaction <- match.arg(interaction); engine <- match.arg(engine)
  args <- list(model = model, type = type, likelihood = likelihood, prior_d = prior_d, prior_tau = prior_tau, prior_mu_sd = prior_mu_sd, prior_beta_sd = prior_beta_sd, covariate = covariate, interaction = interaction, center = center, engine = engine, chains = chains, n_iter = n_iter, n_warmup = n_warmup, level = level, seed = seed)
  if (type == "consistency") .check_connected(nd)
  cv <- .nma_cov(nd, covariate, interaction, center); nd0 <- nd; nd <- cv$nd
  if (!is.null(covariate) && type == "ume") .stopf("Covariates are available for the consistency model only.")
  r <- .bnma_run(nd, list(type = type, cov = cv$cov), args); me <- nd$measure; K <- length(nd$trts)
  out <- list(nd = nd, nd_input = nd0, trts = nd$trts, ref = nd$ref, measure = me, better = nd$better, model = model, type = type, likelihood = r$lik, engine = r$engine, chains = r$chains, args = args, k = length(nd$studies),
    prior_d = r$prior_d, prior_tau = r$prior_tau, tau = .dsum(r$tau, level), tau2 = stats::median(r$tau)^2, dic = .dic(r), dev = r$dev_table, divergent = r$divergent %||% 0, notes = nd$notes, opt = list(level = level), call = match.call())
  if (r$lik != "normal") out$notes <- setdiff(out$notes, grep("Continuity", out$notes, value = TRUE))
  if (type == "ume") { out$draws <- list(d = cbind(0, r$b), tau = r$tau); out$ume <- cbind(comparison = colnames(r$b), do.call(rbind, lapply(seq_len(ncol(r$b)), function(j) .dsum(r$b[, j], level)))); class(out) <- "om_bume"
    return(out) }
  d <- cbind(0, r$b[, seq_len(K - 1), drop = FALSE]); colnames(d) <- nd$trts; out$draws <- list(d = d, tau = r$tau)
  if (!is.null(covariate)) { B <- r$b[, K:ncol(r$b), drop = FALSE]; out$draws$beta <- B; out$reg <- cbind(term = colnames(B), do.call(rbind, lapply(seq_len(ncol(B)), function(j) .dsum(B[, j], level)))); out$covariate <- covariate; out$cov_center <- cv$center; out$cov_x <- cv$cov$x; out$interaction <- interaction }
  out$est <- .league_draws(d, r$tau, level, seed); out$ranks <- .rank_draws(d, nd$better); .warn_conv(structure(out, class = "om_bnma"))
}

.refit_bnma <- function(fit, ...) { a <- utils::modifyList(fit$args, list(...)); do.call(nma_bayes, c(list(nd = fit$nd_input), a)) }

.bnma_run <- function(nd, spec, a) {
  me <- nd$measure; D <- .nma_design(nd, spec); if (.rank(D$X) < ncol(D$X) && !is.null(spec$cov)) .stopf("The covariate effect is not estimable. Try interaction = \"common\".")
  re <- a$model == "random"; sc <- .default_scale(D$y, me); pd <- a$prior_d %||% c(0, if (sc == 1) 10 else 15 * sc); pt <- a$prior_tau %||% tau_prior("halfnormal", signif(sc, 2)); p <- ncol(D$X)
  b_sd <- rep(pd[2], p); b_m <- rep(pd[1], p)
  if (!is.null(spec$cov)) { i <- length(nd$trts):p; b_sd[i] <- (a$prior_beta_sd %||% pd[2]) / max(stats::sd(spec$cov$x), 1e-8); b_m[i] <- 0 }
  exact <- a$likelihood == "auto" && nd$level == "arm" && me %in% c("OR", "RR", "HR", "IRR"); grp <- D$rows$study
  if (a$engine == "jags") { if (!is.null(spec$cov) || spec$type == "split") .stopf("engine = \"jags\" supports the consistency and unrelated-mean-effects models only."); r <- .with_seed(a$seed, .jags_nma(nd, D, exact, re, pd, pt, a)); r$lik <- if (exact) "exact" else "normal" }
  else if (!exact) { r <- .with_seed(a$seed, .bayes_exact(D$y, D$S, D$Sig, D$X, b_sd, b_m, if (re) pt, a$chains * a$n_iter, grp)); r$lik <- "normal" }
  else {
    Z <- .arm_design(nd, D); fam <- switch(me, OR = "logit", RR = "log", HR = "cloglog", IRR = "poisson"); x <- Z$arms$event; n <- if (me == "IRR") Z$arms$time else Z$arms$n
    pool <- rowsum(cbind(x, n), Z$study); init <- c(switch(fam, log = log((pool[, 1] + .5) / (pool[, 2] + 1)), rep(-1, Z$ns)), rep(0, p))
    t0 <- if (re) .with_seed(a$seed, .tau_guess(D$y, D$S, D$Sig, D$X, b_sd, pt)) else 0
    r <- .with_seed(a$seed, .bayes_hmc(x, n, Z$X, if (re) Z$L, fam, c(rep(a$prior_mu_sd, Z$ns), b_sd), if (re) pt, c(rep(0, Z$ns), b_m), a$chains, a$n_iter, a$n_warmup, init, t0)); r$mu <- r$b[, seq_len(Z$ns), drop = FALSE]; r$b <- r$b[, -seq_len(Z$ns), drop = FALSE]; r$lik <- "exact"
    r$dev_table <- data.frame(study = names(D$st)[Z$study], treatment = Z$arms$treat, dev = colMeans(r$dev), leverage = colMeans(r$dev) - r$dev_at_mean, stringsAsFactors = FALSE)
  }
  if (is.null(r$dev_table)) r$dev_table <- data.frame(study = unique(grp), treatment = NA_character_, dev = colMeans(r$dev), leverage = colMeans(r$dev) - r$dev_at_mean, n = r$n_data, stringsAsFactors = FALSE)
  r$prior_d <- pd; r$prior_tau <- pt; r
}

.league_draws <- function(d, tau, level, seed = 1) {
  K <- ncol(d); a <- (1 - level) / 2; nm <- colnames(d); M <- matrix(0, K, K, dimnames = list(nm, nm)); o <- list(TE = M, se = M, lower = M, upper = M, p = M, pred_lower = M, pred_upper = M); z <- .with_seed((seed %||% 1) + 7, stats::rnorm(nrow(d)))
  for (i in seq_len(K)) for (j in seq_len(K)) if (i != j) { v <- d[, i] - d[, j]; q <- .quant(v, c(.5, a, 1 - a)); qp <- .quant(v + tau * z, c(a, 1 - a)); o$TE[i, j] <- q[1]; o$lower[i, j] <- q[2]; o$upper[i, j] <- q[3]; o$se[i, j] <- stats::sd(v); o$p[i, j] <- mean(v < 0); o$pred_lower[i, j] <- qp[1]; o$pred_upper[i, j] <- qp[2] }
  o$d <- o$TE[, 1]; o
}

.rank_draws <- function(d, better) {
  R <- t(apply(if (better == "lower") d else -d, 1, rank, ties.method = "random")); K <- ncol(d); P <- vapply(seq_len(K), function(r) colMeans(R == r), numeric(K)); dimnames(P) <- list(colnames(d), seq_len(K))
  cu <- t(apply(P, 1, cumsum)); q <- t(apply(R, 2, stats::quantile, c(.5, .025, .975), type = 1)); list(prob = P, cum = cu, sucra = rowSums(cu[, -K, drop = FALSE]) / (K - 1), mean = colMeans(R), median = q[, 1], lower = q[, 2], upper = q[, 3])
}

#' @export
print.om_bnma <- function(x, digits = 2, ...) {
  mi <- .minfo(x$measure); e <- x$est
  cat(sprintf("Bayesian network meta-analysis (%s effects, consistency): %s\n%d studies, %d treatments; likelihood: %s; engine: %s; %d draws\n", x$model, mi$label, x$k, length(x$trts), x$likelihood, .engine_name(x), nrow(x$draws$d)))
  cat(sprintf("Priors: d ~ normal(%g, %g\u00b2)%s\n\n", x$prior_d[1], x$prior_d[2], if (x$model == "random") paste0("; tau ~ ", x$prior_tau$label) else "")); cat(sprintf("%s versus %s, posterior median (%g%% CrI)\n", mi$abbr, x$ref, 100 * x$opt$level))
  print(data.frame(Treatment = x$trts[-1], Estimate = .fmt_ci(.bt(e$TE[-1, 1], x$measure), .bt(e$lower[-1, 1], x$measure), .bt(e$upper[-1, 1], x$measure), digits), SUCRA = .fmt(x$ranks$sucra[-1], 3)), row.names = FALSE, right = FALSE)
  if (x$model == "random") cat(sprintf("\ntau: %s\n", .fmt_ci(x$tau$est, x$tau$lower, x$tau$upper, 3)))
  if (!is.null(x$reg)) { cat(sprintf("Meta-regression on '%s' (centred at %s)\n", x$covariate, .fmt(x$cov_center, 2))); print(data.frame(term = x$reg$term, est = .fmt(x$reg$est, 4), lower = .fmt(x$reg$lower, 4), upper = .fmt(x$reg$upper, 4)), row.names = FALSE, right = FALSE) }
  cat(sprintf("DIC = %.1f (Dbar = %.1f, pD = %.1f, data points = %d)\n", x$dic$DIC, x$dic$Dbar, x$dic$pD, as.integer(x$dic$n_data))); for (z in x$notes) cat("Note:", z, "\n"); invisible(x)
}
#' @export
print.om_bume <- function(x, ...) { cat("Unrelated mean effects model (", x$model, " effects)\n", sep = ""); me <- x$measure
  print(data.frame(Comparison = x$ume$comparison, Estimate = .fmt_ci(.bt(x$ume$est, me), .bt(x$ume$lower, me), .bt(x$ume$upper, me))), row.names = FALSE, right = FALSE); cat(sprintf("DIC = %.1f (Dbar = %.1f, pD = %.1f)\n", x$dic$DIC, x$dic$Dbar, x$dic$pD)); invisible(x) }

#' @export
node_split.om_bnma <- function(fit, comparisons = NULL, model = NULL, ...) {
  nd <- fit$nd; s <- .split_pairs(nd, comparisons); a <- utils::modifyList(fit$args, c(list(engine = "auto"), list(...))); lv <- fit$opt$level; e <- fit$est; np <- .pairs(nd)
  r <- do.call(rbind, lapply(seq_len(nrow(s)), function(i) {
    x <- s$treat2[i]; y <- s$treat1[i]; r <- .bnma_run(nd, list(type = "split", pair = c(x, y)), a); g <- function(t) if (t == nd$ref) 0 else r$b[, t]; ind <- g(y) - g(x); d <- r$b[, ".omega"]; dr <- ind + d; D <- .dsum(dr, lv); I <- .dsum(ind, lv); W <- .dsum(d, lv)
    data.frame(treat1 = y, treat2 = x, k = sum(np$treat1 == y & np$treat2 == x), direct = D$est, direct_lower = D$lower, direct_upper = D$upper, indirect = I$est, indirect_lower = I$lower, indirect_upper = I$upper, network = e$TE[y, x], network_lower = e$lower[y, x], network_upper = e$upper[y, x],
      diff = W$est, diff_lower = W$lower, diff_upper = W$upper, p = 2 * min(mean(d > 0), mean(d < 0)), tau2 = stats::median(r$tau)^2)
  }))
  structure(r, class = c("om_split", "data.frame"), measure = nd$measure, bayes = TRUE, level = lv, ref = nd$ref)
}

#' @export
print.om_split <- function(x, ...) { print(tab_node_split(x)); invisible(x) }

#' Compare Bayesian network models
#'
#' Fits common- and random-effects versions of the consistency and unrelated-mean-effects models and
#' compares them by DIC.
#'
#' @param nd Network data.
#' @param ... Arguments passed to [nma_bayes()].
#' @return Object of class `om_models`: a list with the four `fits` and an `om_table` named `table`.
#' @examples
#' nd <- nma_data_contrast(hr_network, study, treat1, treat2, "HR", est = hr, lower = lower,
#'                         upper = upper, reference = "Chemo")
#' compare_models(nd)
#' @export
compare_models <- function(nd, ...) {
  .need_obj(nd, "om_nd", "nd")
  g <- expand.grid(model = c("common", "random"), type = c("consistency", "ume"), stringsAsFactors = FALSE)
  fits <- lapply(seq_len(4), function(i) nma_bayes(nd, model = g$model[i], type = g$type[i], ...)); names(fits) <- paste(g$model, g$type)
  tb <- data.frame(Model = ifelse(g$type == "ume", "Unrelated mean effects", "Consistency"), Effects = g$model, Dbar = vapply(fits, function(f) f$dic$Dbar, 1), pD = vapply(fits, function(f) f$dic$pD, 1), DIC = vapply(fits, function(f) f$dic$DIC, 1),
    `Data points` = vapply(fits, function(f) f$dic$n_data, 1), `tau (CrI)` = ifelse(g$model == "random", vapply(fits, function(f) .fmt_ci(f$tau$est, f$tau$lower, f$tau$upper), ""), ""), check.names = FALSE)
  structure(list(fits = fits, table = om_table(tb, "Model fit", "A lower DIC is better; differences below about 3-5 are not meaningful. Dbar close to the number of data points indicates adequate fit.")), class = "om_models")
}
#' @export
print.om_models <- function(x, ...) { print(x$table, digits = 1); invisible(x) }

# JAGS ------------------------------------------------------------------------------------------

#' JAGS code of the network model
#'
#' Returns the model code and data used by `nma_bayes(engine = "jags")`, for reporting in an appendix or
#' running elsewhere.
#'
#' @inheritParams nma_bayes
#' @return List with `code` (character string) and `data`.
#' @examples
#' nd <- nma_data(smoking, study, treatment, "OR", event = quit, n = n, better = "higher")
#' cat(jags_code(nd)$code)
#' @export
jags_code <- function(nd, model = c("random", "common"), type = c("consistency", "ume"), likelihood = c("auto", "normal"), prior_d = NULL, prior_tau = NULL, prior_mu_sd = 10) {
  .need_obj(nd, "om_nd", "nd"); .need_prior(prior_tau); model <- match.arg(model); type <- match.arg(type); likelihood <- match.arg(likelihood); D <- .nma_design(nd, list(type = type)); sc <- .default_scale(D$y, nd$measure)
  .jags_nma_model(nd, D, likelihood == "auto" && nd$level == "arm" && nd$measure %in% c("OR", "RR", "HR", "IRR"), model == "random", prior_d %||% c(0, if (sc == 1) 10 else 15 * sc), prior_tau %||% tau_prior("halfnormal", signif(sc, 2)), prior_mu_sd)
}

.jags_tau <- function(pt) switch(pt$jags[2], tau = sprintf("  tau ~ %s\n  prec <- pow(tau, -2)\n", pt$jags[1]), tau2 = sprintf("  tau2 ~ %s\n  tau <- sqrt(tau2)\n  prec <- 1 / tau2\n", pt$jags[1]), prec = sprintf("  prec ~ %s\n  tau <- 1 / sqrt(prec)\n", pt$jags[1]))

.jags_nma_model <- function(nd, D, exact, re, pd, pt, mu_sd) {
  st <- D$st; ns <- length(st); na <- vapply(st, function(s) length(s$trts), 1L); mx <- max(na); tr <- nd$trts; ume <- !identical(colnames(D$X), tr[-1])
  tm <- t(vapply(st, function(s) c(match(s$trts, tr), rep(NA, mx - length(s$trts))), numeric(mx))); K <- length(tr)
  md <- if (ume) "d[t[i,1], t[i,k]]" else "d[t[i,k]] - d[t[i,1]]"
  pri <- if (ume) sprintf("  for (c in 1:(nt-1)) {\n    for (k in (c+1):nt) {\n      d[c,k] ~ dnorm(%g, %.8g)\n    }\n  }\n", pd[1], 1 / pd[2]^2) else sprintf("  d[1] <- 0\n  for (k in 2:nt) {\n    d[k] ~ dnorm(%g, %.8g)\n  }\n", pd[1], 1 / pd[2]^2)
  dat <- list(ns = ns, nt = K, na = unname(na), t = unname(tm)); rand <- if (re) sprintf("    w[i,1] <- 0\n    delta[i,1] <- 0\n    for (k in 2:na[i]) {\n      delta[i,k] ~ dnorm(md[i,k], precd[i,k])\n      md[i,k] <- %s + sw[i,k]\n      precd[i,k] <- prec * 2 * (k - 1) / k\n      w[i,k] <- delta[i,k] - (%s)\n      sw[i,k] <- sum(w[i,1:(k-1)]) / (k - 1)\n    }\n", md, md) else sprintf("    delta[i,1] <- 0\n    for (k in 2:na[i]) {\n      delta[i,k] <- %s\n    }\n", md)
  if (exact) {
    link <- switch(nd$measure, OR = "logit(p[i,k]) <- mu[i] + delta[i,k]", RR = "log(p[i,k]) <- min(mu[i] + delta[i,k], -1.0E-6)", HR = "cloglog(p[i,k]) <- mu[i] + delta[i,k]", IRR = "log(lambda[i,k]) <- mu[i] + delta[i,k]")
    arms <- nd$arms; key <- paste(arms$study, arms$treat, sep = "\r"); g <- function(v) unname(t(vapply(st, function(s) c(arms[[v]][match(paste(s$study, s$trts, sep = "\r"), key)], rep(NA, mx - length(s$trts))), numeric(mx))))
    dat$r <- g("event"); lik <- if (nd$measure == "IRR") { dat$E <- g("time"); sprintf("      %s\n      r[i,k] ~ dpois(theta[i,k])\n      theta[i,k] <- lambda[i,k] * E[i,k]\n      dev[i,k] <- 2 * ((theta[i,k] - r[i,k]) + r[i,k] * (log(max(r[i,k], 1.0E-10)) - log(theta[i,k])))\n", link) }
    else { dat$n <- g("n"); sprintf("      %s\n      r[i,k] ~ dbin(p[i,k], n[i,k])\n      theta[i,k] <- p[i,k] * n[i,k]\n      dev[i,k] <- 2 * (r[i,k] * (log(max(r[i,k], 1.0E-10)) - log(theta[i,k])) + (n[i,k] - r[i,k]) * (log(max(n[i,k] - r[i,k], 1.0E-10)) - log(n[i,k] - theta[i,k])))\n", link) }
    body <- sprintf("  for (i in 1:ns) {\n    mu[i] ~ dnorm(0, %.8g)\n%s    for (k in 1:na[i]) {\n%s    }\n  }\n", 1 / mu_sd^2, rand, lik)
  } else {
    dat$y <- unname(t(vapply(st, function(s) c(NA, s$y, rep(NA, mx - 1 - length(s$y))), numeric(mx)))); Om <- array(NA_real_, c(ns, mx, mx)); for (i in seq_len(ns)) Om[i, 2:na[i], 2:na[i]] <- solve(st[[i]]$S); dat$Omega <- Om
    # two-arm studies use a univariate normal, multi-arm studies a multivariate normal
    dat$ns2 <- NULL; two <- which(na == 2); mul <- which(na > 2); dat$i2 <- two; dat$im <- mul; dat$n2 <- length(two); dat$nm <- length(mul)
    body <- paste0(sprintf("  for (i in 1:ns) {\n%s  }\n", rand), if (length(two)) "  for (j in 1:n2) {\n    y[i2[j],2] ~ dnorm(delta[i2[j],2], Omega[i2[j],2,2])\n  }\n", if (length(mul)) "  for (j in 1:nm) {\n    y[im[j],2:na[im[j]]] ~ dmnorm(delta[im[j],2:na[im[j]]], Omega[im[j],2:na[im[j]],2:na[im[j]]])\n  }\n")
    if (!length(two)) dat$i2 <- dat$n2 <- NULL
    if (!length(mul)) dat$im <- dat$nm <- NULL
  }
  list(code = paste0("model {\n", body, pri, if (re) .jags_tau(pt), "}\n"), data = dat, exact = exact, ume = ume)
}

.jags_go <- function(code, data, vars, chains, n_iter, n_warmup, seed, start = list()) {
  .need("rjags", "for engine = \"jags\" (JAGS itself must be installed too)")
  # explicit starting values: JAGS defaults can leave chains stuck at tau near 0 or outside the support of the log link
  t0 <- c(.3, .6, .2, .9); tn <- if (grepl("tau2 ~", code)) "tau2" else if (grepl("prec ~", code)) "prec" else if (grepl("tau ~", code)) "tau"
  ini <- lapply(seq_len(chains), function(j) { t <- t0[(j - 1) %% 4 + 1] * (start$.scale %||% 1); z <- start[setdiff(names(start), ".scale")]; if (!is.null(tn)) z[[tn]] <- switch(tn, tau = t, tau2 = t^2, prec = 1 / t^2)
    c(z, list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = (seed %||% sample.int(1e6, 1)) + j)) }); con <- textConnection(code); on.exit(close(con))
  m <- rjags::jags.model(con, data, ini, chains, n.adapt = n_warmup, quiet = TRUE); stats::update(m, n_warmup, progress.bar = "none"); thin <- 2
  s <- rjags::coda.samples(m, vars, n_iter * thin, thin = thin, progress.bar = "none"); do.call(rbind, lapply(s, as.matrix))
}

.jags_nma <- function(nd, D, exact, re, pd, pt, a) {
  m <- .jags_nma_model(nd, D, exact, re, pd, pt, a$prior_mu_sd); S <- .jags_go(m$code, m$data, c("d", if (re) "tau", "delta", if (exact) c("theta", "dev")), a$chains, a$n_iter, a$n_warmup, a$seed,
    list(.scale = .default_scale(D$y, nd$measure), mu = if (exact) .jags_mu0(nd, D$st))); tr <- nd$trts; st <- D$st
  if (m$ume) { pr <- strsplit(colnames(D$X), " vs ", fixed = TRUE); b <- S[, vapply(pr, function(z) sprintf("d[%d,%d]", match(z[2], tr), match(z[1], tr)), ""), drop = FALSE] } else b <- S[, sprintf("d[%d]", 2:length(tr)), drop = FALSE]
  colnames(b) <- colnames(D$X); tau <- if (re) S[, "tau"] else rep(0, nrow(S)); r <- list(b = b, tau = tau, chains = a$chains, engine = "jags"); ij <- do.call(rbind, lapply(seq_along(st), function(i) cbind(i, seq_along(st[[i]]$trts)))); lab <- function(v, z = ij) sprintf("%s[%d,%d]", v, z[, 1], z[, 2])
  if (exact) { A <- nd$arms; tn <- unlist(lapply(st, `[[`, "trts"), use.names = FALSE); A <- A[match(paste(names(st)[ij[, 1]], tn, sep = "\r"), paste(A$study, A$treat, sep = "\r")), ]; r$dev <- S[, lab("dev")]; r$dev_at_mean <- .dev_resid(A$event, if (nd$measure == "IRR") A$time else A$n, colMeans(S[, lab("theta")]), if (nd$measure == "IRR") "poisson" else "binomial")
    r$dev_table <- data.frame(study = names(st)[ij[, 1]], treatment = tn, dev = colMeans(r$dev), leverage = colMeans(r$dev) - r$dev_at_mean) }
  else { th <- S[, lab("delta", ij[ij[, 2] > 1, , drop = FALSE]), drop = FALSE]; Li <- forwardsolve(t(chol(D$S)), diag(nrow(D$S))); W <- sweep(-th, 2, D$y, "+") %*% t(Li); g <- D$rows$study; r$dev <- t(rowsum(t(W^2), g, reorder = FALSE)); r$dev_at_mean <- drop(rowsum(drop(Li %*% (D$y - colMeans(th)))^2, g, reorder = FALSE)); r$n_data <- as.numeric(table(factor(g, unique(g)))) }
  r
}

.jags_mu0 <- function(nd, st) vapply(st, function(s) { a <- nd$arms[nd$arms$study == s$study, ]; r <- (sum(a$event) + .5) / (sum(if (nd$measure == "IRR") a$time else a$n) + 1)
  switch(nd$measure, OR = stats::qlogis(r), HR = log(-log(1 - r)), log(r)) }, 1, USE.NAMES = FALSE)

.jags_ma <- function(es, d, me, exact, re, pm, pt, chains, n_iter, n_warmup, seed) {
  k <- nrow(es); del <- if (re) "    theta[i] ~ dnorm(mu, prec)\n" else "    theta[i] <- mu\n"; single <- exact && !"e2" %in% names(d); rate <- me %in% c("IRR", "RATE"); lk <- switch(me, OR = , PLO = "logit", RR = , PLN = "log", "log")
  if (!exact) { lik <- "    y[i] ~ dnorm(theta[i], w[i])\n"; dat <- list(k = k, y = es$.yi, w = 1 / es$.sei^2) }
  else { dat <- c(list(k = k), as.list(d)); one <- function(j, eta) if (rate) sprintf("    log(l%d[i]) <- %s\n    e%d[i] ~ dpois(m%d[i])\n    m%d[i] <- l%d[i] * t%d[i]\n", j, eta, j, j, j, j, j) else sprintf("    %s(p%d[i]) <- %s\n    e%d[i] ~ dbin(p%d[i], n%d[i])\n    m%d[i] <- p%d[i] * n%d[i]\n", lk, j, if (lk == "log") sprintf("min(%s, -1.0E-6)", eta) else eta, j, j, j, j, j, j)
    lik <- if (single) one(1, "theta[i]") else paste0("    b[i] ~ dnorm(0, 0.01)\n", one(2, "b[i]"), one(1, "b[i] + theta[i]")) }
  code <- paste0("model {\n  for (i in 1:k) {\n", del, lik, "  }\n", sprintf("  mu ~ dnorm(%g, %.8g)\n", pm[1], 1 / pm[2]^2), if (re) .jags_tau(pt), "}\n")
  S <- .jags_go(code, dat, c("mu", "theta", if (re) "tau", if (exact) c("m1", if (!single) "m2")), chains, n_iter, n_warmup, seed, list(.scale = .default_scale(es$.yi, me), mu = if (single) { r <- (sum(d$e1) + .5) / (sum(d[[2]]) + 1); if (lk == "logit") stats::qlogis(r) else log(r) } else 0,
    b = if (exact && !single) { r <- (d$e1 + d$e2 + .5) / (d[[2]] + d[[4]] + 1); if (lk == "logit") stats::qlogis(r) else log(r) })); g <- function(v) S[, sprintf("%s[%d]", v, seq_len(k)), drop = FALSE]; th <- g("theta"); r <- list(b = cbind(`(Intercept)` = S[, "mu"]), tau = if (re) S[, "tau"] else rep(0, nrow(S)), theta = th, chains = chains, engine = "jags")
  if (!exact) { r$dev <- sweep(sweep(-th, 2, es$.yi, "+"), 2, es$.sei, "/")^2; r$dev_at_mean <- ((es$.yi - colMeans(th)) / es$.sei)^2; r$n_data <- rep(1, k) }
  else { ty <- if (rate) "poisson" else "binomial"; f <- function(j) { x <- d[[paste0("e", j)]]; n <- d[[paste0(if (rate) "t" else "n", j)]]; M <- g(paste0("m", j)); E <- function(v) matrix(rep(v, each = nrow(M)), nrow(M)); list(.dev_resid(E(x), E(n), M, ty), .dev_resid(x, n, colMeans(M), ty)) }
    a <- f(1); r$dev <- a[[1]]; r$dev_at_mean <- a[[2]]; if (!single) { b <- f(2); r$dev <- r$dev + b[[1]]; r$dev_at_mean <- r$dev_at_mean + b[[2]] }; r$n_data <- rep(1, k); r$nd2 <- if (single) k else 2 * k }
  r
}
