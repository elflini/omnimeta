# Bayesian computation ------------------------------------------------------------------
#
# Normal likelihood: the posterior is p(tau | y) on a one-dimensional grid times a multivariate normal
# for the regression coefficients given tau. Draws are therefore independent and exact up to the grid.
#
# Binomial and Poisson likelihoods: Hamiltonian Monte Carlo for eta = X b + tau L u, u ~ N(0, 1), with a
# dense mass matrix and a parameterisation of tau chosen from the data. All chains advance together as matrix columns.

.bayes_exact <- function(y, S, Sig, X, b_sd, b_mean = 0, prior = NULL, n = 10000, grp = NULL) {
  p <- ncol(X); b_sd <- rep_len(b_sd, p); b_mean <- rep_len(b_mean, p); P0 <- 1 / b_sd^2
  L <- t(chol(S)); Li <- forwardsolve(L, diag(nrow(S))); e <- eigen(Li %*% Sig %*% t(Li), symmetric = TRUE)
  U <- e$vectors; D <- pmax(e$values, 0); ys <- drop(t(U) %*% (Li %*% y)); Xs <- t(U) %*% (Li %*% X)
  cst <- -0.5 * (length(y) * log(2 * pi) + 2 * sum(log(diag(L)))) + 0.5 * sum(log(P0))
  cond <- function(t2) {
    w <- 1 / (1 + t2 * D); A <- t(Xs * w) %*% Xs; diag(A) <- diag(A) + P0; R <- chol(A); h <- drop(t(Xs) %*% (w * ys)) + P0 * b_mean
    z <- backsolve(R, h, transpose = TRUE)
    list(R = R, m = backsolve(R, z), lml = cst + 0.5 * sum(log(w)) - sum(log(diag(R))) - 0.5 * (sum(w * ys^2) + sum(P0 * b_mean^2) - sum(z^2)))
  }
  if (is.null(prior)) {
    c0 <- cond(0); B <- t(c0$m + backsolve(c0$R, matrix(stats::rnorm(p * n), p))); tau <- rep(0, n); lml <- c0$lml; rs <- t(ys - Xs %*% t(B)); grid <- NULL
  } else {
    s <- stats::median(1 / sqrt(D[D > 0])); lt <- seq(log(s) - 14, log(s) + 14, length.out = 400)
    f <- function(l) vapply(l, function(v) { t <- exp(v); a <- prior$logd(t); if (is.finite(a)) a + v + cond(t^2)$lml else -Inf }, 1)
    lp <- f(lt); ok <- which(lp > max(lp) - 25); lt <- seq(lt[max(1, min(ok) - 1)], lt[min(400, max(ok) + 1)], length.out = 800); lp <- f(lt)
    q <- exp(lp - max(lp)); h <- diff(lt); inc <- h * (utils::head(q, -1) + q[-1]) / 2; cdf <- c(0, cumsum(inc)); lml <- log(sum(inc)) + max(lp); cdf <- cdf / cdf[length(cdf)]
    keep <- !duplicated(cdf); inv <- function(u) exp(stats::approx(cdf[keep], lt[keep], u, rule = 2)$y)
    nb <- min(400, n); u <- (seq_len(n) - stats::runif(n)) / n; tau <- inv(u); bin <- pmin(nb, floor(u * nb) + 1); tb <- inv((seq_len(nb) - .5) / nb)
    B <- matrix(0, n, p); rs <- matrix(0, n, length(y))
    for (j in seq_len(nb)) { i <- which(bin == j); if (!length(i)) next
      cj <- cond(tb[j]^2); bb <- cj$m + backsolve(cj$R, matrix(stats::rnorm(p * length(i)), p)); B[i, ] <- t(bb)
      sh <- tb[j]^2 * D / (1 + tb[j]^2 * D); r <- ys - Xs %*% bb                      # rotated study-level random effects
      rs[i, ] <- t(r - sh * r - sqrt(sh) * stats::rnorm(length(r))) }
    grid <- data.frame(tau = exp(lt), density = q / sum(inc) / exp(lt))
    o <- sample.int(n); B <- B[o, , drop = FALSE]; tau <- tau[o]; rs <- rs[o, , drop = FALSE]
  }
  # rs = whitened, rotated residual y - theta; back to the original scale
  res <- rs %*% t(L %*% U); theta <- sweep(-res, 2, y, "+"); wr <- rs %*% t(U); grp <- grp %||% seq_along(y)
  dev <- t(rowsum(t(wr^2), grp, reorder = FALSE)); rb <- drop(Li %*% (y - colMeans(theta)))
  colnames(B) <- colnames(X)
  list(b = B, tau = tau, theta = theta, dev = dev, dev_at_mean = drop(rowsum(rb^2, grp, reorder = FALSE)), n_data = as.numeric(table(factor(grp, unique(grp)))),
       lml = lml, grid = grid, chains = NULL, engine = "exact")
}

.families <- list(
  logit = list(ll = function(e, x, n) x * e - n * (pmax(e, 0) + log1p(exp(-abs(e)))), gr = function(e, x, n) x - n * stats::plogis(e),
    w = function(e, n) { p <- stats::plogis(e); n * p * (1 - p) }, mean = function(e, n) n * stats::plogis(e), type = "binomial"),
  log = list(ll = function(e, x, n) { r <- x * e + (n - x) * log(pmax(-expm1(e), 1e-300)); r[e >= 0] <- -Inf; r },
    gr = function(e, x, n) { p <- exp(pmin(e, -1e-9)); x - (n - x) * p / (1 - p) }, w = function(e, n) { p <- pmin(exp(e), .95); n * p / (1 - p) }, mean = function(e, n) n * exp(e), type = "binomial"),
  cloglog = list(ll = function(e, x, n) { l <- exp(e); x * log(pmax(-expm1(-l), 1e-300)) - (n - x) * l },
    gr = function(e, x, n) { l <- exp(pmin(e, 700)); r <- ifelse(l > 1e-8, l * exp(-l) / -expm1(-l), 1); x * r - (n - x) * l },
    w = function(e, n) { l <- exp(e); p <- -expm1(-l); n * l^2 * (1 - p) / p }, mean = function(e, n) -n * expm1(-exp(e)), type = "binomial"),
  poisson = list(ll = function(e, x, n) x * e - n * exp(e), gr = function(e, x, n) x - n * exp(e), w = function(e, n) n * exp(e), mean = function(e, n) n * exp(e), type = "poisson"))

.dev_resid <- function(x, n, mu, type) {
  t1 <- ifelse(x > 0, x * log(x / mu), 0)
  if (type == "poisson") 2 * (t1 - (x - mu)) else 2 * (t1 + ifelse(n > x, (n - x) * log((n - x) / (n - mu)), 0))
}

# x: events, n: denominators or person-time; X fixed effects; Lr random-effect loadings (NULL = none)
.bayes_hmc <- function(x, n, X, Lr, family, b_sd, prior = NULL, b_mean = 0, chains = 4, n_iter = 2000, n_warmup = 1000, init_b = NULL, tau0 = c(0.3, 0.1), target = 0.85) {
  fam <- .families[[family]]; p <- ncol(X); r <- if (is.null(Lr)) 0L else ncol(Lr); re <- r > 0; d <- p + r + re; C <- chains
  b_sd <- rep_len(b_sd, p); b_mean <- rep_len(b_mean, p); P0 <- 1 / b_sd^2; ib <- seq_len(p); iu <- p + seq_len(r); X0 <- X
  dlp <- function(t) { h <- 1e-5 * t; v <- (prior$logd(t + h) - prior$logd(t - h)) / (2 * h); ifelse(is.finite(v), v, 0) }
  lg <- function(q) {
    b <- q[ib, , drop = FALSE]; eta <- X %*% b
    if (re && fold) { sx <- q[d, ]; tau <- abs(sx); v <- q[iu, , drop = FALSE]; Lu <- Lr %*% v; eta <- eta + Lu * rep(sx, each = nrow(X)) }
    else if (re) { lt <- q[d, ]; tau <- exp(lt); v <- q[iu, , drop = FALSE]; sv <- exp(tcrossprod(1 - cen, lt)) * v; eta <- eta + Lr %*% sv }
    ll <- fam$ll(eta, x, n); g <- fam$gr(eta, x, n); g[!is.finite(g)] <- 0
    lp <- colSums(ll) - 0.5 * colSums((b - b_mean)^2 * P0); G <- matrix(0, d, C); G[ib, ] <- crossprod(X, g) - (b - b_mean) * P0
    if (re && fold) { lp <- lp - 0.5 * colSums(v^2) + prior$logd(tau); G[iu, ] <- crossprod(Lr, g) * rep(sx, each = r) - v; G[d, ] <- colSums(g * Lu) + sign(sx) * dlp(pmax(tau, 1e-8)) }
    else if (re) { pv <- exp(-2 * tcrossprod(cen, lt)); Lg <- crossprod(Lr, g); v2 <- v^2 * pv
      lp <- lp - 0.5 * colSums(v2) - sum(cen) * lt + prior$logd(tau) + lt
      G[iu, ] <- exp(tcrossprod(1 - cen, lt)) * Lg - v * pv; G[d, ] <- colSums((1 - cen) * sv * Lg) + colSums(cen * v2) - sum(cen) + tau * dlp(tau) + 1 }
    lp[!is.finite(lp)] <- -Inf; list(lp = lp, G = G, eta = eta)
  }
  # starting point: penalised IRLS for b, then a Laplace-type covariance as mass matrix
  b <- init_b %||% rep(0, p)
  if (family != "log") for (it in 1:30) { e <- drop(X %*% b); W <- pmax(fam$w(e, n), 1e-6); A <- crossprod(X * sqrt(W)); diag(A) <- diag(A) + P0
    st <- solve(A, drop(crossprod(X, fam$gr(e, x, n))) - (b - b_mean) * P0); b <- b + st * min(1, 2 / max(abs(st), 1e-9)); if (max(abs(st)) < 1e-6) break }
  W <- pmax(fam$w(drop(X %*% b), n), 1e-6); cen <- numeric(0); tlo <- tau0[length(tau0)]; tau0 <- tau0[1]
  # If tau may be close to 0, sample x with tau = |x|: the density is smooth at 0 and has no funnel. Otherwise
  # sample log(tau) with partial centring, v = u * tau^c, c near 1 where the data inform a random effect well.
  fold <- re && tlo < 0.3 * tau0 && !prior$dist %in% c("lognormal", "invgamma")
  if (fold) target <- max(target, 0.95)
  if (re) {
    XW <- X * W; XX <- crossprod(X, XW); diag(XX) <- diag(XX) + P0; LX <- crossprod(Lr, XW); inf <- tau0^2 * pmax(colSums(Lr^2 * W) - rowSums((LX %*% solve(XX)) * LX), 0); cen <- if (fold) numeric(r) else inf / (1 + inf) }
  Z <- if (re) cbind(X, sweep(Lr, 2, tau0^(1 - cen), "*")) else X; A <- crossprod(Z * sqrt(W)); diag(A) <- diag(A) + c(P0, tau0^(-2 * cen))
  M <- t(chol(solve(A))); if (re) M <- .blockdiag(list(M, matrix(if (fold) 0.4 * tau0 else 0.5))); q0 <- c(b, rep(0, r), if (re) (if (fold) tau0 else log(tau0)))
  z <- matrix(0, d, C); for (j in seq_len(C)) for (tr in 1:200) { z[, j] <- stats::rnorm(d) * (if (tr < 100) 1 else 0.05); if (is.finite(lg(q0 + M %*% z)$lp[j])) break }
  f <- function(z) { o <- lg(q0 + M %*% z); o$G <- crossprod(M, o$G); o }
  cur <- f(z); total <- n_warmup + n_iter; eps <- 0.3; mu_ <- log(10 * eps); leb <- 0; hb <- 0; t0 <- 10; m <- 0; ndiv <- 0; acc <- 0
  Q <- array(0, c(n_iter, C, d)); E <- array(0, c(n_iter, C, nrow(X))); w1 <- floor(n_warmup * .35); w2 <- floor(n_warmup * .75); keep <- NULL
  buf <- array(0, c(n_warmup, C, d))
  for (it in seq_len(total)) {
    pm <- matrix(stats::rnorm(d * C), d, C); H0 <- cur$lp - 0.5 * colSums(pm^2); zz <- z; o <- cur; nl <- max(1, min(40, ceiling(stats::runif(1, .4, 1.4) * 1.57 / eps))); pp <- pm + 0.5 * eps * o$G
    for (l in seq_len(nl)) { zz <- zz + eps * pp; o <- f(zz); pp <- pp + (if (l < nl) eps else 0.5 * eps) * o$G }
    dH <- o$lp - 0.5 * colSums(pp^2) - H0; dH[!is.finite(dH)] <- -Inf; a <- pmin(1, exp(dH)); ac <- stats::runif(C) < a
    if (any(ac)) { z[, ac] <- zz[, ac]; cur$lp[ac] <- o$lp[ac]; cur$G[, ac] <- o$G[, ac]; cur$eta[, ac] <- o$eta[, ac] }
    if (it <= n_warmup) {
      m <- m + 1; ah <- mean(a); hb <- (1 - 1 / (m + t0)) * hb + (target - ah) / (m + t0); le <- mu_ - sqrt(m) / 0.05 * hb; leb <- m^-0.75 * le + (1 - m^-0.75) * leb; eps <- min(2, max(1e-4, exp(le)))
      buf[it, , ] <- t(q0 + M %*% z)
      if (it %in% c(w1, w2)) {
        s <- buf[seq(if (it == w1) floor(w1 / 2) else w1 + 1, it), , , drop = FALSE]; s <- matrix(s, ncol = d); V <- stats::cov(s); k <- nrow(s) / 5; V <- V * k / (k + d) + diag(diag(V), d) * d / (k + d)
        q <- q0 + M %*% z; q0 <- colMeans(s); M <- t(chol(V + diag(1e-10 * mean(diag(V)), d))); z <- forwardsolve(M, q - q0); cur <- f(z); eps <- 0.3; mu_ <- log(10 * eps); leb <- 0; hb <- 0; m <- 0 }
      if (it == n_warmup) eps <- exp(leb)
    } else { i <- it - n_warmup; Q[i, , ] <- t(q0 + M %*% z); E[i, , ] <- t(cur$eta); ndiv <- ndiv + sum(dH < -1000); acc <- acc + mean(a) }
  }
  qm <- matrix(Q, ncol = d); eta <- matrix(E, ncol = nrow(X)); nN <- rep(n, each = nrow(eta)); xN <- rep(x, each = nrow(eta))
  mu <- fam$mean(eta, matrix(nN, nrow(eta))); dev <- .dev_resid(matrix(xN, nrow(eta)), matrix(nN, nrow(eta)), mu, fam$type)
  B <- qm[, ib, drop = FALSE]; colnames(B) <- colnames(X); tau <- if (re) (if (fold) abs(qm[, d]) else exp(qm[, d])) else rep(0, nrow(B))
  list(b = B, tau = tau, u = if (re) (if (fold) qm[, iu, drop = FALSE] * sign(qm[, d]) else qm[, iu, drop = FALSE] * exp(-tcrossprod(qm[, d], cen))), eta = eta, dev = dev, dev_at_mean = .dev_resid(x, n, colMeans(mu), fam$type), fitted = colMeans(mu),
       chains = C, engine = "hmc", divergent = ndiv, accept = acc / n_iter, eps = eps)
}

# Posterior median and lower 2.5% point of tau under the normal approximation, to tune the sampler
.tau_guess <- function(y, S, Sig, X, b_sd, prior) {
  t <- tryCatch(.bayes_exact(y, S, Sig, X, b_sd, 0, prior, 400)$tau, error = function(e) 0.3)
  pmax(.quant(t, c(.5, .025)), c(.02, .001))
}

# Convergence diagnostics: split R-hat and effective sample size
.rhat_ess <- function(v, chains) {
  if (is.null(chains) || stats::var(v) == 0) return(c(rhat = NA_real_, ess = length(v)))
  m <- matrix(v, ncol = chains); h <- floor(nrow(m) / 2); s <- cbind(m[seq_len(h), , drop = FALSE], m[h + seq_len(h), , drop = FALSE]); n <- h; k <- ncol(s)
  W <- mean(apply(s, 2, stats::var)); Bn <- stats::var(colMeans(s)); vp <- (n - 1) / n * W + Bn
  ac <- vapply(seq_len(k), function(j) stats::acf(s[, j], lag.max = min(n - 1, 500), plot = FALSE, type = "covariance", demean = TRUE)$acf[, 1, 1], numeric(min(n - 1, 500) + 1))
  rho <- 1 - (W - rowMeans(ac) * n / (n - 1)) / vp; rho[1] <- 1; L <- length(rho); np <- floor(L / 2); pr <- rho[2 * seq_len(np) - 1] + rho[2 * seq_len(np)]
  cut <- which(pr < 0)[1]; if (!is.na(cut)) pr <- pr[seq_len(cut - 1)]; tau <- max(-1 + 2 * sum(cummin(pr)), 1 / log10(n * k))
  c(rhat = sqrt(vp / W), ess = min(n * k / tau, n * k * log10(n * k)))
}

.dic <- function(r) { tot <- rowSums(r$dev); Db <- mean(tot); pD <- Db - sum(r$dev_at_mean); list(Dbar = Db, pD = pD, DIC = Db + pD, n_data = if (r$engine == "exact") sum(r$n_data) else ncol(r$dev)) }

.dsum <- function(v, level = .95) { a <- (1 - level) / 2; q <- .quant(v, c(.5, a, 1 - a)); data.frame(est = q[1], lower = q[2], upper = q[3], mean = mean(v), sd = stats::sd(v)) }
