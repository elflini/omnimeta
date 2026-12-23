#' BCG vaccine against tuberculosis
#'
#' Thirteen trials (Colditz et al. 1994), taken from `dat.bcg` in package metadat.
#' @format Data frame with `study`, `year`, `tb_vac` and `n_vac` (cases and size, vaccinated), `tb_ctl` and `n_ctl` (control),
#'   `latitude` and `allocation`.
"bcg"
#' Length of hospital stay after stroke
#'
#' Nine studies of specialist inpatient care (Normand 1999), from `dat.normand1999` in package metadat.
#' @format Data frame with `study` and sample size, mean and SD in days for specialist (1) and routine care (2).
"stroke_los"
#' Warfarin for stroke prevention in atrial fibrillation
#'
#' Six trials (Hart et al. 1999), from `dat.hart1999` in package metadat.
#' @format Data frame with `study`, `year`, strokes and person-years for warfarin (`e1`, `t1`) and control (`e2`, `t2`), and `prevention`.
"warfarin"
#' Hyperdynamic therapy for cerebral vasospasm
#'
#' Improvement in 14 uncontrolled studies (Pritz and Zhou 1997), from `dat.pritz1997` in package metadat.
#' @format Data frame with `study`, `events` and `n`.
"vasospasm"
#' Conscientiousness and medication adherence
#'
#' Sixteen correlations (Molloy et al. 2014), from `dat.molloy2014` in package metadat.
#' @format Data frame with `study`, `n`, `r`, `design`, `age` and `quality`.
"adherence"
#' Smoking cessation network
#'
#' Twenty-four trials of four interventions (Hasselblad 1998), from `dat.hasselblad1998` in package metadat.
#' @format Data frame, one row per arm: `study`, `treatment`, `quit`, `n`, `year`.
"smoking"
#' Glucose-lowering drugs network
#'
#' Change in HbA1c in 26 trials of ten treatments (Senn et al. 2013), from `dat.senn2013` in package metadat.
#' @format Data frame, one row per arm: `study`, `treatment`, `n`, `mean`, `sd`.
"diabetes"
#' Treatments for depression in primary care
#'
#' Response in 93 trials of 22 treatments, some of them combinations (Linde et al. 2016), from `dat.linde2016` in package metadat.
#' @format Data frame, one row per arm: `study`, `treatment` (combinations joined by `+`), `responders`, `n`, `year`.
"depression"
#' Venous ultrasonography for deep vein thrombosis
#'
#' Diagnostic accuracy studies (Kearon et al. 1998), from `dat.kearon1998` in package metadat; incomplete studies removed.
#' @format Data frame with `study`, `year`, `patients`, `tp`, `fn`, `fp`, `tn`.
"dvt"
#' Simulated network of hazard ratios
#'
#' **Simulated data**, not real trials: 16 two-arm trials and one three-arm trial of five treatments.
#' @format Data frame, one row per comparison: `study`, `treat1`, `treat2`, `hr`, `lower`, `upper`, `n1`, `n2`, `median_age`, `year`.
"hr_network"
#' Simulated risk-of-bias judgements
#'
#' **Randomly generated** judgements attached to the studies in [bcg] to illustrate the figures. They say nothing about the real trials.
#' @format Data frame with `study`, `D1` to `D5` and `Overall`.
"rob_example"
