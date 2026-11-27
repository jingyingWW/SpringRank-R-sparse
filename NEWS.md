# springrank 0.3.2

* The example scripts are no longer stored in the repository; the README
  shows the workflow directly.
* The example scripts save every result they compute (`springrank_results.rds`
  and `springrank_reference_results.rds`).

# springrank 0.3.1

* The example saves its results with `saveRDS()`.
* `standalone/springrank_functions.R` is no longer stored in the repository;
  generate it with `Rscript tools/build_standalone.R`.
* Shorter, uniform comments in both example scripts.

# springrank 0.3.0

* `springrank_moves()` accepts a flow matrix (rows = origin, columns =
  destination) as its only data argument, so the direction convention is
  applied for you; base and sparse matrices work.
* `sr_test()` also returns `up_share`, the share of edge weight (moves) going
  up the ranking, and `up_share_null`, the same share in each randomised
  network: an interpretable effect size with its correct baseline.
* `out_weight` and `in_weight` (hires and departures) now exclude self-loops,
  e.g. stayers on the diagonal of a flow matrix. Ranks are unaffected.
* The example is split into `examples/springrank_example.R` (the empirical
  workflow, starting from a flow matrix) and `examples/springrank_reference.R`
  (beta, rescaling, bootstrap, alpha, direction, Python compatibility).

# springrank 0.2.0

* New `standalone/springrank_functions.R`: all functions in one file that can
  be `source()`d without installing the package (generated from `R/` by
  `tools/build_standalone.R`, checked by `validation/check_standalone.R`).
* New worked example `examples/springrank_example.R` for employer-to-employer
  moves from a person-year panel.
* `sr_beta()` gains `compat = "python"`, which reproduces the Python package's
  β_L and β_a exactly. The default (`"paper"`) is unchanged.
* `validation/compare_python.R` now compares ranks, β_L, β_a, rescaled ranks
  and predictions on 18 cases and reports PASS/FAIL.
* Bug fixes:
  - `sr_bootstrap()` with `alpha = 0`: nodes that lose all their edges in a
    replicate no longer contribute their (arbitrary) starting value; they are
    left out of that replicate. A warning recommends `alpha > 0`. The result
    gains a column `n_rep`.
  - `sr_predict()` and `sr_rescale()` no longer copy β's attributes onto their
    result.
  - Node ids of class `integer64` (bit64) are converted correctly.
* `springrank()` gains `check_connected`; `sr_test()` and `sr_bootstrap()` skip
  the connectivity check in each replicate, which saves time on large data.

# springrank 0.1.0

* First public release.
* Sparse SpringRank fit (`springrank()`, `springrank_edgelist()`,
  `springrank_moves()`) with a Jacobi-preconditioned conjugate-gradient solver
  and an optional sparse direct solver.
* Post-estimation: `sr_beta()`, `sr_predict()`, `sr_rescale()`,
  `sr_violations()`, `sr_energy()`, `sr_test()`, `sr_bootstrap()`,
  `sr_generate()`.
* Ported from the Python package
  [LarremoreLab/SpringRank](https://github.com/LarremoreLab/SpringRank)
  (v0.0.10); see the README for intentional differences.
* Fixed before release: numeric node ids such as 100000 were turned into
  "1e+05" and long ids could merge; `sr_test()` accepted non-integer weights;
  `sr_beta()` returned the cap instead of 0 when all ranks were tied.
