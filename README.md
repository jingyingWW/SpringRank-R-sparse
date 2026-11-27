# SpringRank-R-sparse

R package `springrank`: a sparse, scalable R implementation of **SpringRank** (De Bacco, Larremore & Moore, 2018) for ranking the nodes of large directed, weighted networks — for example worker moves between employers in full-population register data.

It is a port of the Python package [LarremoreLab/SpringRank](https://github.com/LarremoreLab/SpringRank). An R script also exists in the authors' reference repository [cdebacco/SpringRank](https://github.com/cdebacco/SpringRank), but it fills the matrix diagonals in loops and builds dense N×N matrices when `alpha = 0`, which does not scale to hundreds of thousands of nodes. This package keeps everything sparse.

This is an **unofficial** port. It is not affiliated with or endorsed by the original authors; see [Credits](#credits).

## Two ways to use it

**As an R package** (recommended where you can install packages):

```r
# install.packages("remotes")
remotes::install_github("jingyingWW/SpringRank-R-sparse")
library(springrank)
```

**Without installing anything**, e.g. on a secure server for register data: generate a single file with all functions, from the repository folder,

```bash
Rscript tools/build_standalone.R
```

then copy the resulting `standalone/springrank_functions.R` to the server and

```r
source("springrank_functions.R")
```

It contains exactly the package code, so it is not stored in the repository; regenerate it after changing `R/`. `validation/check_standalone.R` verifies that it gives identical results.

Either way the only dependency is `Matrix`, which ships with R. `igraph` is optional (warns about disconnected networks when `alpha = 0`); `bit64` is needed only if node ids are of class `integer64`, as `data.table::fread()` produces for long ids.

## Getting started

[`examples/springrank_example.R`](examples/springrank_example.R) is the empirical workflow on a simulated employer-to-employer flow matrix. It covers the results you would report:

- **Is there a hierarchy, and how strong?** The share of moves going to a higher-ranked employer, compared with the share expected if move directions were random, with the significance test's p-value. The random baseline is well above 50%, because the ranking is fitted to the same moves.
- **How well does the ranking predict moves?** Prediction accuracy (σ_a).
- **Does the ranking mean anything?** Its correlation with an outside measure such as wages.
- **Where do moves go up?** The share of upward moves by the origin employer's position.

[`examples/springrank_reference.R`](examples/springrank_reference.R) covers the technical details: β and probabilities for pairs of employers, rescaled ranks, bootstrap standard errors, the choice of `alpha`, the direction convention, and Python-compatible results. Both run in a few seconds.

The short version:

```r
# Worker moves between employers (one row per move, or aggregated with n)
moves <- data.frame(origin      = c("P", "P", "M", "M", "C"),
                    destination = c("M", "C", "C", "P", "M"),
                    n           = c(6, 1, 5, 2, 1))

# Revealed preference: the destination ranks above the origin
fit <- springrank_moves(moves$origin, moves$destination, moves$n, alpha = 0.5)
fit
as.data.frame(fit)        # node, rank, out_weight (moves in), in_weight (moves out)

sr_beta(fit)              # steepness of the hierarchy (beta_L)
sr_violations(fit)        # share of moves going down the hierarchy
sr_predict(fit, "P", "C") # P(a move between P and C goes from C to P, i.e. P "wins")
sr_rescale(fit, 0.75)     # 1 unit = 75% chance of winning a move
sr_test(fit, n_null = 1000)          # is the network significantly hierarchical?
sr_bootstrap(fit, R = 200)           # standard errors per employer
```

For a training/placement logic (origin employers rank above the employers they send people to, as in academic hiring), use `higher = "origin"`. Reversing the convention simply flips the sign of the ranks, so which end is "top" must be justified substantively (e.g. validated against external measures).

General networks: `springrank(A, alpha)` takes an adjacency matrix where `A[i, j]` counts observations of `i` above `j`; `springrank_edgelist(from, to, weight)` takes an edge list.

## Functions, and what is added to the Python package

| Function | Purpose | Python package |
|---|---|---|
| `springrank()` | Ranks from an adjacency matrix (sparse CG solver, or `method = "direct"`) | `SpringRank.fit()` |
| `sr_beta()` | Inverse temperature: `"global"` (β_L, max. conditional likelihood) or `"local"` (β_a, max. accuracy σ_a) | `get_beta()` |
| `sr_predict()` | Probability that an edge between two nodes points one way | `predict()` |
| `sr_rescale()` | Ranks rescaled so 1 unit = a chosen win probability | `get_rescaled_ranks()` |
| `springrank_edgelist()` | Ranks from an edge list (`from` above `to`), any id type | added |
| `springrank_moves()` | Ranks from moves, given as origin/destination vectors or as a flow matrix (rows = origin, columns = destination), with explicit direction convention | added |
| `sr_violations()` | Edge weight against the ranking | added |
| `sr_energy()`, `sr_test()` | SpringRank energy; permutation test for hierarchy (in the paper, not in the Python package), with the share of moves going up and its random-direction baseline | added |
| `sr_bootstrap()` | Poisson-bootstrap standard errors per node (new; not in the paper) | added |
| `sr_generate()` | Simulate from the SpringRank generative model (in the paper; small N) | added |

Also added: `print()` and `as.data.frame()` methods, the diagnostics σ_a and log-likelihood per edge returned with every β, a warning when `alpha = 0` is used on a disconnected network, and a sparse implementation throughout (the Python check for a perfect hierarchy builds a dense N×N matrix).

## Choosing `alpha`

- `alpha = 0`: unregularized; ranks are mean-centred and only comparable within one weakly connected component.
- `alpha > 0`: every node is tied to 0 by a weak spring. Gives a unique solution for any network and shrinks nodes with few edges towards 0 — recommended for sparse data, and needed for the bootstrap. Report results for a few values.

## Validation and Python compatibility

`validation/compare_python.R` runs both packages on the same networks and compares everything the Python package computes: ranks, β_L, β_a, rescaled ranks and predictions. Against Python SpringRank 0.0.10, on 18 cases (six kinds of network from 3 to 3,000 nodes, including weighted networks with self-loops, random directions and an acyclic network; `alpha` 0, 0.1 and 1), all agree within the tolerances (ranks and predictions to < 1e-7, β_L to < 1e-9, β_a to < 1e-5). Run it yourself with

```bash
SPRINGRANK_PYTHON=python3 Rscript validation/compare_python.R
```

The Python code departs from the paper in two places. By default this package follows the paper; `sr_beta(fit, compat = "python")` (also accepted by `sr_predict()` and `sr_rescale()`) reproduces the Python results exactly:

- **β_a (local):** σ_a (Eq. 12 in the paper) counts every pair of nodes equally. The Python code visits only stored edges, so pairs with moves in both directions count twice. The two can differ a lot on sparse data (e.g. 14 in Python vs. the cap of 20 following the paper). β_a is often very large or at the cap on sparse data; use β_L as the steepness measure.
- **β_L at the boundary:** if the root of the estimating equation is below 0.01, Python returns the cap of 20; this package returns the root (0 at the lowest). This did not occur in any test case, because ranks fitted to the same data are rarely that flat; otherwise β_L agrees.

Independently of Python, the unit tests check the solvers against a dense solve, and β_L, σ_a and the energy against the paper's formulas evaluated on dense matrices.

## Performance

On simulated mobility networks with skewed employer sizes, on an Apple M3 laptop with R 4.2 (`validation/benchmark.R`):

| Employers | Moves | Build + fit | β_L | Violations |
|---|---|---|---|---|
| 100,000 | 1 million | 1.6 s | 1.5 s | 0.1 s |
| 500,000 | 10 million | 13 s | 15 s | 0.7 s |

Most of the fit time is building the matrix from the edge list; the CG solve takes about 20 iterations. Each `sr_test()` / `sr_bootstrap()` replicate costs about one fit.

## Data

This repository contains **code only**. No data are included, and none should be committed. Examples use simulated networks.

## Citation

If you use this package, please cite the original method:

> De Bacco, C., Larremore, D. B., & Moore, C. (2018). A physical model for efficient ranking in networks. *Science Advances*, 4(7), eaar8260. https://doi.org/10.1126/sciadv.aar8260

## Credits

SpringRank was developed by **Caterina De Bacco, Daniel B. Larremore and Cristopher Moore**. All credit for the method belongs to them.

This R package follows two upstream implementations:

- [LarremoreLab/SpringRank](https://github.com/LarremoreLab/SpringRank), the sparse Python package. Code by Dan Larremore, K. Hunter Wapman, Apara Venkateswaran and Ben Aoki-Sherwood.
- [cdebacco/SpringRank](https://github.com/cdebacco/SpringRank), the authors' reference implementations (Python, MATLAB, R, SAS/IML).

The R port is by Jingying Wang. It was written with the assistance of an AI coding assistant (Anthropic's Claude), working from the upstream code and the paper, and is checked by the unit tests in `tests/` and the comparison script in `validation/`. Errors in this port are not the original authors' responsibility; please report them in this repository's issue tracker, not upstream.

## License

Copyright (C) 2026 Jingying Wang.

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version. It is distributed without any warranty. See `LICENSE.md`.

The upstream repositories both carry MIT license files (Copyright (c) 2024 Daniel B Larremore; Copyright (c) 2017 cdebacco), reproduced verbatim in `inst/COPYRIGHTS`. The Python package's metadata additionally declares `GPL-3.0-or-later`; GPL-3-or-later was chosen here because it is compatible with both.
