# omnimeta 0.1.3

* New function manual (in Korean) with every function on one page: `om_manual()`.
* A misspelled `model`, e.g. `model = "Random"`, is now an error in `direct_evidence()`, `loop_inconsistency()`,
  `contributions()` and `plot_netheat()`. Before, these functions silently returned common-effect results.
* Functions now check that they receive the right kind of object and say which function creates it.
  `direct_evidence()`, `loop_inconsistency()`, `contributions()` and `nma_inconsistency()` no longer accept fits other
  than those from `nma()`.
* Confidence levels must lie between 0 and 1 (`level = 95` is an error), and `prior_tau` must come from `tau_prior()` or
  `turner_prior()`.
* `or_to_rr()`, `rr_to_or()` and `hr_to_rr()` check the comparator risk. `rr_to_or()` returns `NaN` with a warning, not a
  negative odds ratio, when `rr * p0` is 1 or more.
* `prior_sensitivity()` also accepts a single prior.
* Results of correctly specified analyses are unchanged.

# omnimeta 0.1.2

* New manual for network meta-analysis: `vignette("omnimeta-nma")`, with example input files.
* Node-splitting now divides the inconsistency of multi-arm studies equally between both arms. Before, results in
  networks with multi-arm studies depended on the choice of reference treatment.

# omnimeta 0.1.1

* New manual for conventional pairwise meta-analysis: `vignette("omnimeta-ma")`.
* Example input files in `system.file("extdata", package = "omnimeta")`.
* `ma()` now reports when a Hartung-Knapp interval is narrower than the classical interval.

# omnimeta 0.1.0

* First version.
