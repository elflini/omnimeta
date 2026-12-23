#' omnimeta: frequentist and Bayesian (network) meta-analysis in one interface
#'
#' The workflow has three steps.
#'
#' 1. **Data**: [es_calc()] for pairwise data, [nma_data()] or [nma_data_contrast()] for networks.
#' 2. **Model**: [ma()] or [ma_bayes()]; [nma()] or [nma_bayes()]; [nma_components()]; [ma_dta()].
#' 3. **Output**: `tab_*()` and `plot_*()` functions, [all_tables()], [all_plots()], [om_report()], [save_tables()] and [save_plot()].
#'
#' @keywords internal
"_PACKAGE"
