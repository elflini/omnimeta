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
