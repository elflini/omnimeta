#' Everything at once
#'
#' `all_tables()` and `all_plots()` produce every table and figure that applies to a fit. Items that cannot be computed for
#' the data at hand (e.g. node-splitting without closed loops) are skipped, and the reasons are stored in attribute `"skipped"`.
#' `om_report()` writes them to one self-contained HTML file.
#'
#' @param fit A fit from [ma()], [ma_bayes()], [nma()], [nma_bayes()], [nma_components()] or [ma_dta()].
#' @param node_split Include node-splitting for Bayesian networks? It refits the model once per comparison.
#' @param compare For Bayesian networks, also fit the common-effect and unrelated-mean-effects models?
#' @param rob Optional risk-of-bias data frame, see [plot_rob_traffic()].
#' @param folder If given, every figure is also saved there in the format `device`.
#' @param device File extension of saved figures.
#' @return Named lists; `om_report()` returns the file path invisibly.
#' @examples
#' nd <- nma_data(smoking, study, treatment, "OR", event = quit, n = n, better = "higher")
#' fit <- nma(nd)
#' names(all_tables(fit))
#' names(all_plots(fit))
#' @export
all_tables <- function(fit, node_split = TRUE, compare = TRUE) {
  L <- list(); K <- character(); a <- function(nm, e) { r <- tryCatch(suppressWarnings(e), error = function(x) conditionMessage(x)); if (is.character(r)) K[[nm]] <<- r else L[[nm]] <<- r }
  if (inherits(fit, "om_dta")) { a("accuracy", tab_dta(fit, c(.1, .3, .5))) }
  else if (inherits(fit, "om_cnma")) { a("network", tab_network(fit)); a("components", tab_components(fit)) }
  else if (inherits(fit, "om_ma")) { a("summary", tab_summary(fit)); a("studies", tab_studies(fit)); if (!is.null(fit$subgroup)) a("subgroup", tab_subgroup(fit)); a("influence", tab_influence(fit))
    if (is.null(fit$mods)) { a("methods", compare_methods(fit)); a("leave_one_out", tab_refits(leave_one_out(fit))); a("cumulative", tab_refits(cumulative(fit))); if (!.is_single(fit$measure)) { a("bias_tests", bias_tests(fit)); a("bias_adjusted", tab_bias_adjusted(fit)); a("failsafe", failsafe_n(fit)) }; a("absolute", tab_absolute(fit)) } }
  else if (inherits(fit, "om_bma")) { a("summary", tab_summary(fit)); a("studies", tab_studies(fit)); a("fit", tab_fit(fit)); a("deviance", tab_deviance(fit)); a("diagnostics", tab_diagnostics(fit)); if (fit$model == "random") a("priors", prior_sensitivity(fit)); if (is.null(fit$mods)) a("absolute", tab_absolute(fit)) }
  else if (.is_nma(fit)) { by <- .is_bayes(fit); a("network", tab_network(fit)); a("treatments", tab_treatments(fit)); a("designs", tab_designs(fit)); a("comparisons", tab_comparisons(fit)); a("reference", tab_reference(fit)); a("league", tab_league(fit)); a("ranks", tab_ranks(fit)); a("findings", tab_sof(fit)); a("absolute", tab_absolute(fit)); if (!is.null(fit$covariate)) a("regression", tab_metareg(fit))
    if (by) { a("rank_probabilities", tab_rank_probs(fit)); a("fit", tab_fit(fit)); a("deviance", tab_deviance(fit)); a("diagnostics", tab_diagnostics(fit)); if (fit$model == "random") a("priors", prior_sensitivity(fit)); if (compare && is.null(fit$covariate)) a("models", { x <- fit$args; do.call(compare_models, c(list(nd = fit$nd_input), x[setdiff(names(x), c("model", "type", "covariate", "interaction", "center"))]))$table }) }
    else { a("inconsistency", tab_inconsistency(fit)); a("detached_designs", om_table(nma_inconsistency(fit)$detach %||% stop("The network has no between-design inconsistency."), "Between-design Q after detaching each design")); a("loops", tab_loops(loop_inconsistency(fit))); a("contributions", tab_contributions(contributions(fit))); a("study_contributions", tab_contributions(contributions(fit), "study")); a("leave_one_out", tab_nma_loo(nma_leave_one_out(fit))) }
    if (is.null(fit$covariate) && (!by || node_split)) a("node_split", tab_node_split(node_split(fit))) }
  else .stopf("all_tables() does not know objects of class '%s'.", class(fit)[1])
  structure(L, skipped = K)
}

#' @rdname all_tables
#' @export
all_plots <- function(fit, node_split = TRUE, compare = TRUE, rob = NULL, folder = NULL, device = "png") {
  L <- list(); K <- character(); a <- function(nm, e) { r <- tryCatch(suppressWarnings(e), error = function(x) conditionMessage(x)); if (is.character(r)) K[[nm]] <<- r else L[[nm]] <<- r }
  if (inherits(fit, "om_dta")) { a("forest", plot_forest(fit)); a("sroc", plot_sroc(fit)); a("fagan", plot_fagan(fit)) }
  else if (inherits(fit, "om_cnma")) { a("network", plot_network(fit)); a("components", plot_forest(fit)) }
  else if (inherits(fit, "om_ma")) { a("forest", plot_forest(fit)); a("influence", plot_influence(fit)); a("qq", plot_qq(fit)); a("tau2_profile", plot_tau2(fit)); if (!is.null(fit$mods)) a("bubble", plot_bubble(fit))
    else { a("leave_one_out", plot_forest(leave_one_out(fit))); a("cumulative", plot_forest(cumulative(fit))); a("funnel", plot_funnel(fit)); if (!.is_single(fit$measure)) { a("trim_fill", plot_funnel(trim_fill(fit))); a("doi", plot_doi(fit)) }; a("radial", plot_radial(fit)); if (.minfo(fit$measure)$type == "binary") a("labbe", plot_labbe(fit)); a("baujat", plot_baujat(fit)); a("gosh", plot_gosh(fit)); a("drapery", plot_drapery(fit)) } }
  else if (inherits(fit, "om_bma")) { a("forest", plot_forest(fit)); a("posterior", plot_posterior(fit)); if (is.null(fit$mods)) a("funnel", plot_funnel(fit)); a("trace", plot_trace(fit)); a("autocorrelation", plot_acf(fit)); a("leverage", plot_leverage(fit)) }
  else if (.is_nma(fit)) { by <- .is_bayes(fit); a("network", plot_network(fit)); a("forest", plot_forest(fit)); if (length(fit$trts) <= 12) { a("forest_all", plot_forest(fit, reference = "all")); a("league", plot_league(fit)) }; a("ranking", plot_ranks(fit)); a("funnel", plot_funnel(fit)); if (!is.null(fit$covariate)) { a("regression", plot_nma_regression(fit)); a("transitivity", plot_transitivity(fit, fit$covariate)) }
    if (by) { for (t in c("rankogram", "cumulative", "heat")) a(paste0("ranking_", t), plot_ranks(fit, t)); a("posterior", plot_posterior(fit)); a("trace", plot_trace(fit)); a("autocorrelation", plot_acf(fit)); a("leverage", plot_leverage(fit)); if (compare && fit$type == "consistency" && is.null(fit$covariate)) a("dev_dev", plot_devdev(fit, .refit_bnma(fit, type = "ume"))) }
    else { cb <- tryCatch(contributions(fit), error = function(e) NULL); a("net_heat", plot_netheat(fit)); a("loops", plot_forest(loop_inconsistency(fit))); a("contributions", plot_contributions(cb)); a("direct_evidence", plot_direct_evidence(cb)); if (!is.null(rob)) a("rob_contributions", plot_rob_contributions(cb, stats::setNames(rob[[ncol(rob)]], rob[[1]]))) }
    if (is.null(fit$covariate) && (!by || node_split)) a("node_split", plot_forest(node_split(fit))) }
  else .stopf("all_plots() does not know objects of class '%s'.", class(fit)[1])
  if (!is.null(rob)) { a("rob_traffic", plot_rob_traffic(rob)); a("rob_summary", plot_rob_summary(rob)) }
  if (!is.null(folder)) { dir.create(folder, showWarnings = FALSE, recursive = TRUE); for (i in seq_along(L)) save_plot(L[[i]], file.path(folder, sprintf("%02d_%s.%s", i, names(L)[i], device))) }
  structure(L, skipped = K)
}

.b64 <- function(f) { r <- readBin(f, "raw", file.info(f)$size); n <- length(r); pad <- (3 - n %% 3) %% 3; x <- as.integer(c(r, raw(pad))); m <- matrix(x, 3); al <- c(LETTERS, letters, 0:9, "+", "/"); v <- m[1, ] * 65536L + m[2, ] * 256L + m[3, ]; o <- rbind(v %/% 262144L, (v %/% 4096L) %% 64L, (v %/% 64L) %% 64L, v %% 64L); s <- al[o + 1L]; if (pad) s[(length(s) - pad + 1):length(s)] <- "="; paste(s, collapse = "") }

#' @rdname all_tables
#' @param file Output HTML file.
#' @param title Report title.
#' @param dpi Resolution of the embedded figures.
#' @export
om_report <- function(fit, file = "omnimeta-report.html", title = NULL, node_split = TRUE, compare = TRUE, rob = NULL, dpi = 144) {
  if (!grepl("\\.html?$", file, ignore.case = TRUE)) .stopf("'file' must end in .html.")
  T1 <- all_tables(fit, node_split, compare); P <- all_plots(fit, node_split, compare, rob); tmp <- tempfile(fileext = ".png"); on.exit(unlink(tmp)); title <- title %||% paste0(if (.is_bayes(fit)) "Bayesian " else "", if (.is_nma(fit) || inherits(fit, "om_cnma")) "network meta-analysis" else if (inherits(fit, "om_dta")) "diagnostic accuracy meta-analysis" else "meta-analysis", if (!is.null(fit$measure)) paste0(": ", .minfo(fit$measure)$label)); title <- paste0(toupper(substr(title, 1, 1)), substring(title, 2))
  fg <- vapply(seq_along(P), function(i) { save_plot(P[[i]], tmp, dpi = dpi); s <- attr(P[[i]], "om_size") %||% c(7, 5); nm <- gsub("_", " ", names(P)[i]); sprintf("<figure id=\"f%d\"><figcaption>Figure %d. %s</figcaption><img alt=\"%s\" width=\"%d\" src=\"data:image/png;base64,%s\"></figure>", i, i, paste0(toupper(substr(nm, 1, 1)), substring(nm, 2)), nm, as.integer(round(96 * s[[1]])), .b64(tmp)) }, "")
  tb <- vapply(seq_along(T1), function(i) { t <- T1[[i]]; attr(t, "title") <- sprintf("Table %d. %s", i, attr(t, "title")); .html_table(t) }, ""); sk <- c(attr(T1, "skipped"), attr(P, "skipped")); sk <- sk[!duplicated(names(sk))]; md <- paste(utils::capture.output(print(fit)), collapse = "\n"); jc <- if (inherits(fit, "om_bnma") && is.null(fit$covariate)) tryCatch(jags_code(fit$nd, fit$model, "consistency", fit$args$likelihood, fit$args$prior_d, fit$prior_tau, fit$args$prior_mu_sd)$code, error = function(e) NULL)
  h <- c("<!DOCTYPE html><html lang=\"en\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width,initial-scale=1\"><title>", .html_esc(title), "</title><style>", .css, "</style></head><body><h1>", .html_esc(title), "</h1><p class=\"mt\">omnimeta ", as.character(utils::packageVersion("omnimeta")), ", ", R.version.string, ", ", format(Sys.Date()), "</p><nav><a href=\"#model\">Model</a><a href=\"#tables\">Tables</a><a href=\"#figures\">Figures</a></nav><h2 id=\"model\">Model</h2><pre>", .html_esc(md), "</pre><h2 id=\"tables\">Tables</h2>", tb, "<h2 id=\"figures\">Figures</h2>", fg, if (!is.null(jc)) c("<h2>JAGS code of the equivalent model</h2><pre>", .html_esc(jc), "</pre>"), if (length(sk)) c("<h2>Not applicable to these data</h2><ul>", sprintf("<li>%s: %s</li>", .html_esc(gsub("_", " ", names(sk))), .html_esc(unlist(sk))), "</ul>"), "</body></html>")
  writeLines(enc2utf8(paste(h, collapse = "")), file, useBytes = TRUE); invisible(file)
}

#' Open a manual
#'
#' Opens one of the manuals that come with the package. The function manual (in Korean) lists every function on one page, with search,
#' arguments, examples and their output. It works without an internet connection.
#'
#' @param which `"functions"` (all functions), `"ma"` (pairwise meta-analysis), `"nma"` (network meta-analysis) or `"overview"`.
#' @param browse Open the manual in the web browser?
#' @return The path of the HTML file, invisibly.
#' @examples
#' om_manual(browse = FALSE)
#' if (interactive()) om_manual()
#' @export
om_manual <- function(which = c("functions", "ma", "nma", "overview"), browse = TRUE) {
  which <- match.arg(which)
  f <- if (which == "functions") system.file("manual", "omnimeta-functions.html", package = "omnimeta")
    else system.file("doc", c(ma = "omnimeta-ma.html", nma = "omnimeta-nma.html", overview = "omnimeta.html")[[which]], package = "omnimeta")
  if (!nzchar(f)) .stopf("This manual is not part of the installed package. Read it at https://elflini.github.io/omnimeta/.")
  if (browse) utils::browseURL(paste0("file://", if (.Platform$OS.type == "windows") "/", utils::URLencode(normalizePath(f, "/")))); invisible(f)
}
