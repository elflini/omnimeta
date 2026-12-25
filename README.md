# omnimeta

**Unified Frequentist and Bayesian Meta-Analysis and Network Meta-Analysis**

Jin Hyun Nam (Bio-Health Big Data Lab)

omnimeta is an R package for pairwise and network meta-analysis in both the frequentist and the Bayesian framework. The same data object goes into either approach, and the same functions return publication-ready tables and figures. Bayesian models run without JAGS or Stan.

It handles binary, continuous, time-to-event, person-time, single-arm, correlation and diagnostic accuracy data, and covers the workflow from effect sizes to summary-of-findings tables.

> 메타분석과 네트워크메타분석을 빈도주의·베이지안 방식으로 모두 수행하고, 논문에 필요한 표와 그림을 한 번에 만들 수 있는 R 패키지입니다. [한국어 안내](https://elflini.github.io/omnimeta/README.ko.html)

## Installation

omnimeta needs R 4.1 or later. It contains no compiled code, so Rtools is not required.

### Windows (R 4.4 or later)

```r
install.packages("ggplot2")
install.packages("https://elflini.github.io/omnimeta/downloads/omnimeta_0.1.3.zip",
                 repos = NULL, type = "win.binary")
```

If you downloaded the .zip file, do not unzip it. Run `install.packages(file.choose(), repos = NULL, type = "win.binary")` and select it.

### macOS, Linux and older R versions

```r
install.packages("ggplot2")
install.packages("https://elflini.github.io/omnimeta/downloads/omnimeta_0.1.3.tar.gz",
                 repos = NULL, type = "source")
```

### From GitHub

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("elflini/omnimeta")
```

### Optional packages

Only needed for Word and Excel export, GLMMs, Cox models and the JAGS engine:

```r
install.packages(c("flextable", "officer", "openxlsx", "lme4", "survival", "rjags"))
```

## Getting started

```r
library(omnimeta)

# Pairwise meta-analysis
es  <- es_calc(bcg, "RR", study = study, e1 = tb_vac, n1 = n_vac, e2 = tb_ctl, n2 = n_ctl)
fit <- ma(es)                 # frequentist
bay <- ma_bayes(es)           # Bayesian
plot_forest(fit)

# Network meta-analysis
nd  <- nma_data(smoking, study, treatment, "OR", event = quit, n = n,
                reference = "No contact", better = "higher")
net <- nma(nd)                # frequentist
bnt <- nma_bayes(nd)          # Bayesian
plot_network(nd)
tab_league(net, bnt)

# Every applicable table and figure in one HTML file
om_report(net, "report.html")
```

![Forest plot of the BCG vaccine trials](man/figures/README-forest.png)

![Network of smoking cessation trials](man/figures/README-network.png)

## Manuals and example reports

| Document | Language |
| --- | --- |
| [**Function manual**: all functions on one page, with search, examples and output](https://elflini.github.io/omnimeta/manual/omnimeta-functions.html) | Korean |
| [Pairwise meta-analysis manual](https://elflini.github.io/omnimeta/manual/omnimeta-ma.html) | Korean |
| [Network meta-analysis manual](https://elflini.github.io/omnimeta/manual/omnimeta-nma.html) | Korean |
| [Quick guide](https://elflini.github.io/omnimeta/manual/omnimeta.html) | Korean |
| Example reports, meta-analysis: [frequentist](https://elflini.github.io/omnimeta/examples/meta-analysis.html), [Bayesian](https://elflini.github.io/omnimeta/examples/meta-analysis-bayesian.html) | English |
| Example reports, network meta-analysis: [frequentist](https://elflini.github.io/omnimeta/examples/network.html), [Bayesian](https://elflini.github.io/omnimeta/examples/network-bayesian.html) | English |

In R, `om_manual()` opens the function manual without an internet connection. The other manuals are available as `vignette("omnimeta-ma")`, `vignette("omnimeta-nma")` and `vignette("omnimeta")`.

## Supported outcomes

| Outcome | Measures |
| --- | --- |
| Binary | OR, RR, RD, Peto OR, arcsine difference |
| Continuous | MD, SMD (Hedges, Cohen, Glass), ratio of means, variability ratios |
| Time-to-event | HR from confidence intervals, p-values, log-rank O-E and V, or patient-level data |
| Person-time | Rate ratio, rate difference |
| Single-arm | Proportions, means, incidence rates |
| Correlation | Fisher z, raw correlation |
| Diagnostic accuracy | Bivariate model with SROC curve |
| Generic | Any estimate with a standard error or confidence interval |

## Analysis modules

| Module | Main features |
| --- | --- |
| Pairwise, frequentist | Inverse variance, Mantel–Haenszel, Peto, GLMM; eight between-study variance estimators; Hartung–Knapp and prediction intervals |
| Pairwise, Bayesian | Exact or normal likelihood, empirical heterogeneity priors, Bayes factors, prior sensitivity |
| Subgroups and sensitivity | Subgroup analysis, meta-regression, leave-one-out, cumulative, influence diagnostics, GOSH |
| Small-study effects | Contour-enhanced funnel plot, Egger, Begg, Harbord, Peters and other tests, trim-and-fill, PET-PEESE, selection model |
| Network, frequentist | Generalised least squares with multi-arm trials, GLMM, league tables, P-scores, meta-regression |
| Network, Bayesian | Consistency and unrelated mean effects models, DIC, SUCRA, rankograms, JAGS code export |
| Inconsistency | Design-by-treatment interaction, node-splitting, loops, net heat plot |
| Evidence contribution | Contribution matrices, risk-of-bias contributions, summary of findings |
| Component network | Additive models for combination treatments |
| Reporting | PRISMA flow diagram, risk-of-bias plots, export to Word, Excel, HTML, LaTeX and CSV |

## Validation

All computations are implemented in omnimeta itself and were compared with metafor, meta, netmeta, gemtc, mada and JAGS. Comparison tests are in [`tests/testthat`](https://github.com/elflini/omnimeta/tree/main/tests/testthat).

In networks with multi-arm trials, node-splitting results can differ slightly from netmeta and gemtc. omnimeta divides the inconsistency equally between the two arms, so its results do not depend on the reference treatment.

## Limitations

- Certainty of evidence (GRADE, CINeMA) is a judgement and is not rated automatically.
- Not available yet: multilevel and multivariate models, dose-response models, baseline-risk regression, the Copas model, and survival networks without proportional hazards.
- `hr_network` and `rob_example` are simulated data. The other example data are published data sets taken from the metadat package.

## Citation

```r
citation("omnimeta")
```

## License

GPL (>= 3). See [LICENSE.md](https://github.com/elflini/omnimeta/blob/main/LICENSE.md).
