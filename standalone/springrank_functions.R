# =============================================================================
# springrank 0.3.0 -- standalone functions (all package code in one file)
# =============================================================================
#
# Usage, without installing the package:
#   source("springrank_functions.R")
#   fit <- springrank_moves(origin, destination, alpha = 1)
#
# Requires only the 'Matrix' package (>= 1.5-0), which ships with R.
# 'igraph' (optional) is used to warn about disconnected networks when
# alpha = 0; 'bit64' is needed only if node ids are of class integer64.
# The documentation of each function is in the comments above it.
#
# SpringRank: C. De Bacco, D. B. Larremore and C. Moore (2018), A physical
# model for efficient ranking in networks. Science Advances 4(7), eaar8260,
# https://doi.org/10.1126/sciadv.aar8260 -- please cite this paper.
# This R code is an unofficial port of the Python package
# https://github.com/LarremoreLab/SpringRank (Larremore, Wapman, Venkateswaran,
# Aoki-Sherwood), not affiliated with or endorsed by its authors.
#
# Copyright (C) 2026 Jingying Wang. GPL (>= 3); see LICENSE.md and
# inst/COPYRIGHTS at https://github.com/jingyingWW/SpringRank-R-sparse
#
# GENERATED FILE -- do not edit; change R/ and run tools/build_standalone.R.
# =============================================================================

local({
  if (!requireNamespace("Matrix", quietly = TRUE))
    stop("springrank_functions.R needs the 'Matrix' package.", call. = FALSE)
  if (utils::packageVersion("Matrix") < "1.5.0")
    stop("springrank_functions.R needs Matrix >= 1.5-0 (installed: ",
         as.character(utils::packageVersion("Matrix")), ").", call. = FALSE)
})


###############################################################################
# ---- from R/springrank.R 
###############################################################################

#' Fit SpringRank to a directed network
#'
#' Computes SpringRank scores (De Bacco, Larremore & Moore 2018) by solving the
#' sparse linear system
#' \deqn{[D^{out} + D^{in} - (A + A^T) + \alpha I] s = (D^{out} - D^{in}) 1.}
#' An edge \eqn{i \to j} with weight \eqn{A_{ij}} is evidence that node
#' \eqn{i} ranks *above* node \eqn{j}. Only observed edges enter the system, so
#' the many zero cells of a sparse network cost nothing.
#'
#' @param A A square adjacency matrix: a base `matrix` or any sparse matrix from
#'   the \pkg{Matrix} package. `A[i, j]` is the (non-negative) weight of edges
#'   from `i` to `j`, i.e. the number of times `i` was observed above `j`.
#' @param alpha Regularization strength (`>= 0`). With `alpha = 0` the ranks
#'   are only defined up to a constant and are mean-centred (as in the Python
#'   package); this requires a weakly connected network. With `alpha > 0` each
#'   node is tied to zero by a spring of stiffness `alpha`, giving a unique
#'   solution and shrinking nodes with few edges towards zero.
#' @param method `"cg"` (default) uses a Jacobi-preconditioned conjugate
#'   gradient solver, which scales to millions of nodes. `"direct"` uses a
#'   sparse factorization, which is exact but may run out of memory on very
#'   large networks.
#' @param tol Relative residual tolerance for `"cg"`.
#' @param maxit Maximum number of `"cg"` iterations.
#' @param x0 Optional starting vector for `"cg"` (e.g. ranks from an earlier
#'   fit).
#' @param check_connected With `alpha = 0`, warn if the network has several
#'   weakly connected components (needs \pkg{igraph}; skipped otherwise).
#'
#' @return An object of class `"springrank"`: a list with `ranks` (named
#'   numeric vector), `alpha`, the sparse adjacency matrix `A`, `out_weight`
#'   and `in_weight` (weighted out-/in-degree, excluding self-loops), and
#'   solver diagnostics.
#'
#' @references De Bacco, C., Larremore, D. B., & Moore, C. (2018). A physical
#'   model for efficient ranking in networks. *Science Advances*, 4(7),
#'   eaar8260.
#' @examples
#' A <- matrix(c(0, 3, 1,
#'               0, 0, 2,
#'               0, 1, 0), 3, byrow = TRUE,
#'             dimnames = list(c("a", "b", "c"), c("a", "b", "c")))
#' fit <- springrank(A, alpha = 0)
#' fit$ranks
springrank <- function(A, alpha = 0, method = c("cg", "direct"),
                       tol = 1e-10, maxit = 10000L, x0 = NULL,
                       check_connected = TRUE) {
  method <- match.arg(method)
  A <- .sr_as_sparse(A)
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha < 0)
    stop("`alpha` must be a single non-negative number.")
  N <- nrow(A)

  kout <- Matrix::rowSums(A)
  kin <- Matrix::colSums(A)
  b <- kout - kin
  L <- .sr_operator(A, kout, kin, alpha)

  if (alpha == 0 && check_connected) .sr_check_connected(A)

  if (method == "cg") {
    d <- kout + kin + alpha
    minv <- ifelse(d > 0, 1 / d, 1)
    if (is.null(x0)) x0 <- numeric(N)
    if (length(x0) != N) stop("`x0` must have length nrow(A).")
    sol <- .sr_pcg(L, b, x0, minv, tol, maxit)
    if (!sol$converged)
      warning(sprintf("CG did not converge in %d iterations (relative residual %.2e).",
                      sol$iter, sol$relres))
    s <- sol$x
    diag_info <- sol[c("iter", "converged", "relres")]
  } else {
    s <- .sr_direct(L, b, alpha)
    diag_info <- list(iter = NA_integer_, converged = TRUE,
                      relres = sqrt(sum((b - as.vector(L %*% s))^2)) / max(sqrt(sum(b^2)), 1e-300))
  }

  if (alpha == 0) s <- s - mean(s)
  names(s) <- .sr_names(A)

  structure(list(ranks = s, alpha = alpha, A = A,
                 out_weight = stats::setNames(kout - Matrix::diag(A), names(s)),
                 in_weight = stats::setNames(kin - Matrix::diag(A), names(s)),
                 method = method, iterations = diag_info$iter,
                 converged = diag_info$converged, relres = diag_info$relres),
            class = "springrank")
}

#' Fit SpringRank from an edge list
#'
#' Convenience wrapper around [springrank()] for data stored as an edge list.
#' Repeated `(from, to)` rows are summed.
#'
#' @param from,to Vectors of node identifiers (any type coercible to
#'   character). An edge `from -> to` means `from` ranks above `to`.
#' @param weight Edge weights (counts); recycled to the length of `from`.
#' @param nodes Optional vector of all node identifiers, to include nodes that
#'   have no edges (they get rank 0 when `alpha > 0`).
#' @param ... Passed to [springrank()] (e.g. `alpha`, `method`).
#' @return A `"springrank"` object.
#' @examples
#' fit <- springrank_edgelist(from = c("a", "a", "b"), to = c("b", "c", "c"),
#'                            alpha = 0.1)
#' fit$ranks
springrank_edgelist <- function(from, to, weight = 1, nodes = NULL, ...) {
  A <- .sr_edgelist_matrix(from, to, weight, nodes)
  springrank(A, ...)
}

#' Fit SpringRank to worker moves between employers
#'
#' Builds the SpringRank network from job-to-job moves. By default a move
#' from `origin` to `destination` is read as revealed preference: the
#' destination ranks above the origin (edge `destination -> origin`). Set
#' `higher = "origin"` for a placement/training logic in which origin
#' employers rank above the employers they send workers to (as in
#' academic hiring networks).
#'
#' The moves can be given in two forms:
#' * as vectors `origin` and `destination` (one row per move, or per
#'   aggregated origin-destination cell with counts `n`);
#' * as a square flow matrix passed as `origin` alone, with **rows = origin
#'   and columns = destination**: `flows[i, j]` is the number of moves from
#'   employer `i` to employer `j`. A base `matrix` or a sparse matrix from
#'   \pkg{Matrix}; row and column names (identical, in the same order) are
#'   used as employer ids. The diagonal (stayers) is ignored by SpringRank.
#'
#' @param origin,destination Employer identifiers of each move (or of each
#'   aggregated origin-destination cell). Alternatively `origin` is a flow
#'   matrix (rows = origin, columns = destination) and `destination` is
#'   omitted.
#' @param n Number of moves in each row (default 1, one row per move). Not
#'   used with a flow matrix.
#' @param higher Which side of a move is treated as higher-ranked:
#'   `"destination"` (default) or `"origin"`.
#' @param nodes Optional vector of all employer identifiers. Not used with a
#'   flow matrix.
#' @param ... Passed to [springrank()] (e.g. `alpha`).
#' @return A `"springrank"` object. `out_weight` is then the number of moves
#'   *into* an employer (hires from other employers) when
#'   `higher = "destination"`, and `in_weight` the number of moves out.
#' @examples
#' moves <- data.frame(origin = c("P", "P", "M", "M", "C"),
#'                     destination = c("M", "C", "C", "P", "M"),
#'                     n = c(6, 1, 5, 2, 1))
#' fit <- springrank_moves(moves$origin, moves$destination, moves$n, alpha = 0.5)
#' sort(fit$ranks, decreasing = TRUE)
#'
#' # the same moves as a flow matrix: rows = origin, columns = destination
#' flows <- matrix(0, 3, 3, dimnames = list(c("C", "M", "P"), c("C", "M", "P")))
#' flows["P", "M"] <- 6; flows["P", "C"] <- 1; flows["M", "C"] <- 5
#' flows["M", "P"] <- 2; flows["C", "M"] <- 1
#' sort(springrank_moves(flows, alpha = 0.5)$ranks, decreasing = TRUE)
springrank_moves <- function(origin, destination, n = 1,
                             higher = c("destination", "origin"),
                             nodes = NULL, ...) {
  higher <- match.arg(higher)
  if (missing(destination)) {
    # flow matrix: rows = origin, columns = destination
    if (is.null(dim(origin)) || is.data.frame(origin))
      stop("Give `origin` and `destination` vectors, or a flow matrix (rows = origin, ",
           "columns = destination) as `origin` alone.", call. = FALSE)
    rn <- rownames(origin); cn <- colnames(origin)
    if (!is.null(rn) && !is.null(cn) && !identical(rn, cn))
      stop("Row and column names of the flow matrix must be the same employers in the ",
           "same order.", call. = FALSE)
    if (is.null(rn) && !is.null(cn)) rownames(origin) <- cn
    if (!is.null(rn) && is.null(cn)) colnames(origin) <- rn
    A <- .sr_as_sparse(origin)                    # A[o, d] = moves o -> d
    if (higher == "destination") A <- Matrix::t(A) # edge d -> o: destination above
    fit <- springrank(A, ...)
  } else if (higher == "destination") {
    fit <- springrank_edgelist(destination, origin, n, nodes, ...)
  } else {
    fit <- springrank_edgelist(origin, destination, n, nodes, ...)
  }
  fit$higher <- higher
  fit
}

print.springrank <- function(x, n = 5L, ...) {
  A <- x$A
  M <- sum(A@x) - sum(Matrix::diag(A))
  cat("SpringRank fit\n")
  cat(sprintf("  nodes: %s   edges (weighted, excl. self-loops): %s   alpha: %g\n",
              format(nrow(A), big.mark = ","), format(M, big.mark = ","), x$alpha))
  if (!is.null(x$higher))
    cat(sprintf("  moves read as: %s ranks higher\n", x$higher))
  if (identical(x$method, "cg"))
    cat(sprintf("  solver: cg, %d iterations, converged = %s (rel. residual %.1e)\n",
                x$iterations, x$converged, x$relres))
  else cat("  solver: direct\n")
  o <- order(x$ranks, decreasing = TRUE)
  k <- min(n, length(o))
  cat(sprintf("  top %d:\n", k))
  print(round(x$ranks[o[seq_len(k)]], 3))
  invisible(x)
}

as.data.frame.springrank <- function(x, row.names = NULL, optional = FALSE, ...) {
  out <- data.frame(node = names(x$ranks), rank = unname(x$ranks),
                    out_weight = unname(x$out_weight),
                    in_weight = unname(x$in_weight),
                    stringsAsFactors = FALSE)
  out[order(out$rank, decreasing = TRUE), , drop = FALSE]
}

###############################################################################
# ---- from R/beta.R 
###############################################################################

#' Inverse temperature (steepness) of a SpringRank hierarchy
#'
#' Estimates \eqn{\beta}, which controls how strictly edges follow the ranks:
#' the probability that an edge between \eqn{i} and \eqn{j} points
#' \eqn{i \to j} is \eqn{P_{ij} = 1 / (1 + e^{-2\beta(s_i - s_j)})}.
#' Larger \eqn{\beta} means a steeper hierarchy.
#'
#' * `type = "global"` returns \eqn{\hat\beta_L}, the maximizer of the
#'   conditional log-likelihood (root of Eq. S39 in De Bacco et al. 2018).
#'   The estimating equation is monotone in \eqn{\beta}, so the root is found
#'   on `[0, max_beta]`; if it lies at 0 the function returns 0, and if it
#'   exceeds `max_beta` it is capped with a warning.
#' * `type = "local"` returns \eqn{\hat\beta_a}, the maximizer of the edge
#'   direction accuracy \eqn{\sigma_a} (Eq. 12), found by bounded 1-d
#'   optimization over `[0, 30]` and capped at `max_beta`.
#'
#' If no edge points against the ranking, the optimum is infinite and
#' `max_beta` is returned with a warning. If all connected nodes are tied,
#' \eqn{\beta} is not identified and 0 is returned with a warning.
#'
#' @section Python compatibility:
#' With `compat = "python"` the estimate reproduces the Python package
#' (LarremoreLab/SpringRank 0.0.10) exactly, including its two departures
#' from the paper:
#' * **local:** Python sums Eq. 12 over the *stored* edges only, so a pair of
#'   nodes with edges in both directions counts twice and a one-directional
#'   pair once. The paper (and `compat = "paper"`) counts every pair equally.
#' * **global:** Python searches for the root on `[0.01, 20]` and returns the
#'   cap (20) whenever there is no sign change in that interval, also when the
#'   true root is below 0.01. `compat = "paper"` searches `[0, max_beta]` and
#'   returns 0 if the root is at 0.
#'
#' For data with few reciprocated pairs the two settings agree for
#' \eqn{\beta_L} to numerical precision; \eqn{\beta_a} can differ.
#'
#' @param fit A `"springrank"` object.
#' @param type `"global"` (default) or `"local"`.
#' @param max_beta Upper cap for \eqn{\beta} (default 20, as in the Python
#'   package).
#' @param compat `"paper"` (default) follows De Bacco et al. (2018);
#'   `"python"` reproduces the Python package. See the section below.
#' @return A single number, with attributes `sigma_a` (edge-direction
#'   accuracy, Eq. 12 as in the paper), `loglik_per_edge` (mean conditional
#'   log-likelihood per edge) evaluated at the returned \eqn{\beta}, `type`
#'   and `compat`.
sr_beta <- function(fit, type = c("global", "local"), max_beta = 20,
                    compat = c("paper", "python")) {
  .sr_check_fit(fit)
  type <- match.arg(type)
  compat <- match.arg(compat)
  p <- .sr_pairs(fit$A)
  s <- unname(fit$ranks)
  d <- s[p$i] - s[p$j]
  abar <- p$a_ij + p$a_ji

  if (length(d) == 0L) stop("Network has no edges between distinct nodes.")

  viol <- sr_violations(fit)
  if (viol$against == 0 && viol$along == 0) {
    warning("All connected nodes have the same rank: beta is not identified; returning 0.",
            call. = FALSE)
    beta <- 0
  } else if (viol$against == 0) {
    warning(sprintf("No edge points against the ranking: optimal beta is infinite; returning max_beta = %g.",
                    max_beta), call. = FALSE)
    beta <- max_beta
  } else if (type == "global" && compat == "python") {
    f <- function(beta) sum(d * (p$a_ij - abar * stats::plogis(2 * beta * d)))
    lo <- 0.01; hi <- 20   # fixed bracket used by the Python package
    if (f(lo) * f(hi) > 0) {
      warning(sprintf("No root of Eq. S39 in [0.01, 20] (Python behaviour): returning max_beta = %g.",
                      max_beta), call. = FALSE)
      beta <- max_beta
    } else {
      beta <- min(stats::uniroot(f, c(lo, hi), tol = 1e-12)$root, max_beta)
    }
  } else if (type == "global") {
    f <- function(beta) sum(d * (p$a_ij - abar * stats::plogis(2 * beta * d)))
    if (f(0) <= 0) {
      beta <- 0
    } else if (f(max_beta) > 0) {
      warning(sprintf(paste0("Estimating equation for beta_L has no root below max_beta = %g ",
                             "(steep or over-fitted hierarchy). Returning max_beta; ",
                             "consider larger alpha."), max_beta), call. = FALSE)
      beta <- max_beta
    } else {
      beta <- stats::uniroot(f, c(0, max_beta), tol = 1e-12)$root
    }
  } else {
    # Python visits stored edges only: reciprocated pairs get weight 2.
    w <- if (compat == "python") 1 + (p$a_ij > 0 & p$a_ji > 0) else 1
    g <- function(beta) sum(w * abs(p$a_ij - abar * stats::plogis(2 * beta * d)))
    grid <- seq(0, 30, length.out = 6L)
    best <- NULL
    for (k in seq_len(length(grid) - 1L)) {
      r <- stats::optimize(g, c(grid[k], grid[k + 1L]), tol = 1e-10)
      if (is.null(best) || r$objective < best$objective) best <- r
    }
    beta <- best$minimum
    if (beta > max_beta) {
      warning(sprintf("beta_a exceeds max_beta (possible over-fitting); capping at %g.", max_beta),
              call. = FALSE)
      beta <- max_beta
    }
  }
  acc <- .sr_accuracy(p, d, abar, beta)
  structure(beta, sigma_a = acc$sigma_a, loglik_per_edge = acc$loglik_per_edge,
            type = type, compat = compat)
}

.sr_accuracy <- function(p, d, abar, beta) {
  P <- stats::plogis(2 * beta * d)
  M <- sum(abar)
  # sigma_a (Eq. 12): 1 - (1/2M) sum over ordered pairs |A_ij - Abar_ij P_ij|;
  # both orderings of a pair contribute the same amount, hence 2 * sum / 2M.
  sigma_a <- 1 - sum(abs(p$a_ij - abar * P)) / M
  ll <- sum(p$a_ij * stats::plogis(2 * beta * d, log.p = TRUE) +
              p$a_ji * stats::plogis(-2 * beta * d, log.p = TRUE))
  list(sigma_a = sigma_a, loglik_per_edge = ll / M)
}

#' Predict edge direction between two nodes
#'
#' Probability that an edge between `i` and `j` points from `i` to `j`
#' (i.e. that `i` is observed above `j`), \eqn{1/(1+e^{-2\beta(s_i - s_j)})}.
#'
#' @param fit A `"springrank"` object.
#' @param i,j Node names or indices (vectorized).
#' @param beta Inverse temperature; estimated with [sr_beta()] if `NULL`.
#' @param ... Passed to [sr_beta()] when `beta` is `NULL`.
#' @return Numeric vector of probabilities.
sr_predict <- function(fit, i, j, beta = NULL, ...) {
  .sr_check_fit(fit)
  beta <- if (is.null(beta)) as.numeric(sr_beta(fit, ...)) else as.numeric(beta)
  ii <- .sr_index(fit, i); jj <- .sr_index(fit, j)
  stats::plogis(2 * beta * (fit$ranks[ii] - fit$ranks[jj]))
}

#' Rescale SpringRank scores to an interpretable unit
#'
#' Rescales ranks so that a difference of one unit corresponds to a
#' probability `target` that the edge points from the higher- to the
#' lower-ranked node (e.g. `target = 0.75`: a firm one unit higher wins a
#' move between the two firms 75% of the time).
#'
#' @param fit A `"springrank"` object.
#' @param target Probability in (0.5, 1).
#' @param beta Inverse temperature; estimated with [sr_beta()] if `NULL`.
#' @param ... Passed to [sr_beta()] when `beta` is `NULL`.
#' @return Named numeric vector of rescaled ranks.
sr_rescale <- function(fit, target = 0.75, beta = NULL, ...) {
  .sr_check_fit(fit)
  if (!(target > 0.5 && target < 1)) stop("`target` must be in (0.5, 1).")
  beta <- if (is.null(beta)) as.numeric(sr_beta(fit, ...)) else as.numeric(beta)
  fit$ranks * (2 * beta / stats::qlogis(target))
}

###############################################################################
# ---- from R/inference.R 
###############################################################################

#' Edges that go against the ranking
#'
#' Counts the edge weight pointing from a lower- to a higher-ranked node,
#' i.e. "violations" of the hierarchy. For [springrank_moves()] with
#' `higher = "destination"` these are moves from a higher- to a lower-ranked
#' employer (downward moves). Self-loops are ignored.
#'
#' @param fit A `"springrank"` object.
#' @return A list with `rate` (share of edge weight against the ranking, ties
#'   counted as half), `against`, `tied`, `along` and `total` edge weight.
sr_violations <- function(fit) {
  .sr_check_fit(fit)
  t <- .sr_triplets(fit$A)
  keep <- t$i != t$j
  s <- unname(fit$ranks)
  d <- s[t$i[keep]] - s[t$j[keep]]
  x <- t$x[keep]
  against <- sum(x[d < 0]); tied <- sum(x[d == 0]); along <- sum(x[d > 0])
  total <- against + tied + along
  list(rate = if (total > 0) (against + tied / 2) / total else NA_real_,
       against = against, tied = tied, along = along, total = total)
}

#' SpringRank energy
#'
#' Energy of the interaction springs, \eqn{H(s) = \frac12 \sum_{i \ne j}
#' A_{ij}(s_i - s_j - 1)^2}. Lower energy per edge means the network is closer
#' to a perfect hierarchy.
#'
#' @param A Adjacency matrix (or a `"springrank"` object, whose `A` and
#'   `ranks` are then used).
#' @param s Rank vector (ignored if `A` is a `"springrank"` object).
#' @return A single number.
sr_energy <- function(A, s = NULL) {
  if (inherits(A, "springrank")) { s <- A$ranks; A <- A$A }
  A <- .sr_as_sparse(A)
  s <- unname(s)
  if (length(s) != nrow(A)) stop("`s` must have length nrow(A).")
  t <- .sr_triplets(A)
  keep <- t$i != t$j
  0.5 * sum(t$x[keep] * (s[t$i[keep]] - s[t$j[keep]] - 1)^2)
}

#' Significance test for hierarchy
#'
#' Permutation test of De Bacco et al. (2018): the observed SpringRank energy
#' is compared with networks in which the direction of every edge is
#' randomized while the total weight between each pair of nodes,
#' \eqn{A_{ij} + A_{ji}}, is kept fixed. Ranks are re-estimated (same
#' `alpha`) for each null network. A small p-value means the network is more
#' hierarchical than expected given who interacts with whom.
#'
#' The same null networks give an interpretable baseline for the share of
#' edge weight that points down the ranking (`up_share`, for moves: the share
#' of moves to a higher-ranked employer). Because ranks are fitted to the data,
#' even random directions produce an up-share above 0.5; `up_share_null` is
#' the correct comparison.
#'
#' @param fit A `"springrank"` object. Edge weights must be integer counts.
#' @param n_null Number of randomized networks.
#' @param seed Optional random seed.
#' @param progress Print progress every 10% of draws.
#' @param ... Passed to [springrank()] for the null fits (e.g. `tol`).
#' @return A list with
#'   * `p_value`: one-sided p-value of the energy test, with +1 correction;
#'   * `up_share`: observed share of edge weight along the ranking
#'     (`1 - sr_violations(fit)$rate`);
#'   * `up_share_null`: the same share in each null network (vector);
#'   * `energy`, `energy_null`: the test statistic, observed and null, and the
#'     same per unit of edge weight (`energy_per_edge`,
#'     `energy_null_per_edge`).
sr_test <- function(fit, n_null = 1000L, seed = NULL, progress = FALSE, ...) {
  .sr_check_fit(fit)
  if (!is.null(seed)) set.seed(seed)
  A <- fit$A
  N <- nrow(A)
  dn <- dimnames(A)
  p <- .sr_pairs(A)
  abar <- p$a_ij + p$a_ji
  if (length(abar) == 0L) stop("Network has no edges between distinct nodes.")
  if (any(abs(A@x - round(A@x)) > 1e-8))
    stop("sr_test() randomizes the direction of individual edges and therefore ",
         "needs integer edge weights (counts).", call. = FALSE)
  abar <- round(abar)
  dg <- Matrix::diag(A)
  loops <- which(dg != 0)
  M <- sum(abar)
  H_obs <- sr_energy(A, fit$ranks)
  H_null <- numeric(n_null)
  up_null <- numeric(n_null)
  step <- max(1L, n_null %/% 10L)
  for (r in seq_len(n_null)) {
    fw <- stats::rbinom(length(abar), size = abar, prob = 0.5)
    bw <- abar - fw
    Ar <- Matrix::sparseMatrix(i = c(p$i, p$j, loops), j = c(p$j, p$i, loops),
                               x = c(fw, bw, dg[loops]), dims = c(N, N))
    Ar <- Matrix::drop0(Ar)
    sr <- suppressWarnings(springrank(Ar, alpha = fit$alpha, method = fit$method,
                                      check_connected = FALSE, ...))
    H_null[r] <- sr_energy(Ar, sr$ranks)
    up_null[r] <- 1 - sr_violations(sr)$rate
    if (progress && r %% step == 0L) message(sprintf("sr_test: %d / %d", r, n_null))
  }
  list(p_value = (1 + sum(H_null <= H_obs)) / (n_null + 1),
       up_share = 1 - sr_violations(fit)$rate, up_share_null = up_null,
       energy = H_obs, energy_null = H_null,
       energy_per_edge = H_obs / M, energy_null_per_edge = H_null / M)
}

#' Bootstrap standard errors for SpringRank scores
#'
#' Poisson bootstrap: each edge weight \eqn{A_{ij}} is replaced by a draw
#' from \eqn{Poisson(A_{ij})}, which approximates resampling individual
#' edges (moves) with replacement and scales to large networks. Ranks are
#' re-estimated for each replicate (warm-started from the original fit), and
#' running means and variances are accumulated so memory use does not grow
#' with `R` unless `keep = TRUE`.
#'
#' @param fit A `"springrank"` object.
#' @param R Number of bootstrap replicates.
#' @param seed Optional random seed.
#' @param keep If `TRUE`, also return the full `nodes x R` matrix of
#'   replicate ranks (memory: 8 * nodes * R bytes).
#' @param progress Print progress every 10% of replicates.
#' @param ... Passed to [springrank()] (e.g. `tol`).
#' @return A data frame with `node`, `rank`, `boot_mean`, `se` and `n_rep`
#'   (number of replicates the node entered), sorted by rank; with
#'   `keep = TRUE` a list with that data frame (`summary`) and the matrix
#'   (`replicates`).
#' @note Use `alpha > 0` for the bootstrap. With `alpha = 0` a node that
#'   loses all its edges in a replicate has no defined rank; it is then left
#'   out of that replicate (`NA`, counted in `n_rep`) and the remaining ranks
#'   are re-centred. Small groups of nodes that become disconnected from the
#'   rest still get arbitrary offsets, so a warning is given.
sr_bootstrap <- function(fit, R = 200L, seed = NULL, keep = FALSE, progress = FALSE, ...) {
  .sr_check_fit(fit)
  if (!is.null(seed)) set.seed(seed)
  if (fit$alpha == 0)
    warning(paste0("Bootstrap with alpha = 0: replicates can disconnect the network, which ",
                   "makes ranks of the disconnected parts arbitrary. Prefer alpha > 0."),
            call. = FALSE)
  A <- fit$A
  N <- nrow(A)
  t <- .sr_triplets(A)
  mean_ <- numeric(N); m2 <- numeric(N); n_ok <- numeric(N)
  reps <- if (keep) matrix(NA_real_, N, R, dimnames = list(names(fit$ranks), NULL)) else NULL
  step <- max(1L, R %/% 10L)
  for (r in seq_len(R)) {
    x <- stats::rpois(length(t$x), t$x)
    Ab <- Matrix::drop0(Matrix::sparseMatrix(i = t$i, j = t$j, x = x, dims = c(N, N)))
    sb <- suppressWarnings(springrank(Ab, alpha = fit$alpha, method = fit$method,
                                      x0 = if (fit$method == "cg") unname(fit$ranks) else NULL,
                                      check_connected = FALSE, ...))$ranks
    sb <- unname(sb)
    if (fit$alpha == 0) {
      # nodes without edges between distinct nodes have no defined rank
      off <- Ab; Matrix::diag(off) <- 0
      ok <- (Matrix::rowSums(off) + Matrix::colSums(off)) > 0
      sb[!ok] <- NA_real_
      sb[ok] <- sb[ok] - mean(sb[ok])
    } else {
      ok <- rep(TRUE, N)
    }
    n_ok <- n_ok + ok
    delta <- sb - mean_
    mean_[ok] <- mean_[ok] + delta[ok] / n_ok[ok]
    m2[ok] <- m2[ok] + delta[ok] * (sb[ok] - mean_[ok])
    if (keep) reps[, r] <- sb
    if (progress && r %% step == 0L) message(sprintf("sr_bootstrap: %d / %d", r, R))
  }
  mean_[n_ok == 0] <- NA_real_
  out <- data.frame(node = names(fit$ranks), rank = unname(fit$ranks),
                    boot_mean = mean_,
                    se = ifelse(n_ok > 1, sqrt(m2 / pmax(1, n_ok - 1)), NA_real_),
                    n_rep = as.integer(n_ok),
                    stringsAsFactors = FALSE)
  out <- out[order(out$rank, decreasing = TRUE), , drop = FALSE]
  rownames(out) <- NULL
  if (keep) list(summary = out, replicates = reps) else out
}

#' Simulate a network from the SpringRank generative model
#'
#' Draws ranks \eqn{s_i \sim N(0, 1/(\alpha\beta))} and edge counts
#' \eqn{A_{ij} \sim Poisson(c \exp[-\frac{\beta}{2}(s_i - s_j - 1)^2])},
#' with \eqn{c} set so the mean out-degree is `K`. Uses dense \eqn{N \times N}
#' computations, so it is intended for simulation studies with up to a few
#' thousand nodes. Self-loops are not generated.
#'
#' @param N Number of nodes.
#' @param beta Inverse temperature (steepness).
#' @param alpha Prior precision of the ranks.
#' @param K Mean (weighted) out-degree.
#' @param seed Optional random seed.
#' @return A list with `A` (sparse adjacency matrix) and `ranks` (true ranks).
sr_generate <- function(N, beta = 1, alpha = 1, K = 5, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  s <- stats::rnorm(N, 0, 1 / sqrt(alpha * beta))
  D <- outer(s, s, "-")
  E <- exp(-0.5 * beta * (D - 1)^2)
  diag(E) <- 0
  cc <- K * N / sum(E)
  A <- matrix(stats::rpois(N * N, cc * E), N, N)
  nm <- as.character(seq_len(N))
  A <- Matrix::Matrix(A, sparse = TRUE)
  A <- methods::as(methods::as(methods::as(A, "CsparseMatrix"), "generalMatrix"), "dMatrix")
  dimnames(A) <- list(nm, nm)
  list(A = A, ranks = stats::setNames(s, nm))
}

###############################################################################
# ---- from R/internal.R 
###############################################################################

# Internal helpers (not exported)

.sr_as_sparse <- function(A) {
  if (inherits(A, "springrank")) return(A$A)
  if (is.data.frame(A))
    stop("`A` is a data frame; use springrank_edgelist() or springrank_moves() for edge lists.")
  if (!inherits(A, "Matrix")) {
    A <- as.matrix(A)
    if (!is.numeric(A) && !is.logical(A)) stop("`A` must be numeric.")
    dn <- dimnames(A)
    A <- Matrix::Matrix(A * 1, sparse = TRUE)
    if (!is.null(dn)) dimnames(A) <- dn
  }
  A <- methods::as(A, "CsparseMatrix")
  A <- methods::as(A, "generalMatrix")
  A <- methods::as(A, "dMatrix")
  if (nrow(A) != ncol(A)) stop("Adjacency matrix must be square.")
  if (any(!is.finite(A@x))) stop("Adjacency matrix contains non-finite entries.")
  if (any(A@x < 0)) stop("Adjacency matrix cannot contain negative entries.")
  Matrix::drop0(A)
}

.sr_names <- function(A) {
  rn <- rownames(A)
  if (is.null(rn)) rn <- colnames(A)
  if (is.null(rn)) rn <- as.character(seq_len(nrow(A)))
  rn
}

.sr_operator <- function(A, kout, kin, alpha) {
  Matrix::Diagonal(x = kout + kin + alpha) - (A + Matrix::t(A))
}

# Triplets (i, j, x) of a dgCMatrix, 1-based
.sr_triplets <- function(A) {
  list(i = A@i + 1L,
       j = rep.int(seq_len(ncol(A)), diff(A@p)),
       x = A@x)
}

# Unordered node pairs with at least one edge (self-loops dropped).
# Returns i < j, a_ij = weight i -> j, a_ji = weight j -> i.
.sr_pairs <- function(A) {
  N <- nrow(A)
  t <- .sr_triplets(A)
  keep <- t$i != t$j
  i <- t$i[keep]; j <- t$j[keep]; x <- t$x[keep]
  lo <- pmin(i, j); hi <- pmax(i, j)
  fwd <- ifelse(i == lo, x, 0)
  bwd <- x - fwd
  key <- (as.numeric(lo) - 1) * N + hi
  o <- order(key)
  key <- key[o]; lo <- lo[o]; hi <- hi[o]; fwd <- fwd[o]; bwd <- bwd[o]
  n <- length(key)
  dup <- if (n > 1L) c(FALSE, key[-1L] == key[-n]) else rep(FALSE, n)
  grp <- cumsum(!dup)
  first <- !dup
  a_ij <- fwd[first]; a_ji <- bwd[first]
  if (any(dup)) {
    g <- grp[dup]
    a_ij[g] <- a_ij[g] + fwd[dup]
    a_ji[g] <- a_ji[g] + bwd[dup]
  }
  list(i = lo[first], j = hi[first], a_ij = a_ij, a_ji = a_ji)
}

# Jacobi-preconditioned conjugate gradient for symmetric PSD systems
.sr_pcg <- function(L, b, x0, minv, tol, maxit) {
  bn <- sqrt(sum(b^2))
  if (bn == 0) return(list(x = numeric(length(b)), iter = 0L, converged = TRUE, relres = 0))
  x <- x0
  r <- b - as.vector(L %*% x)
  rn <- sqrt(sum(r^2))
  if (rn <= tol * bn) return(list(x = x, iter = 0L, converged = TRUE, relres = rn / bn))
  z <- minv * r
  p <- z
  rz <- sum(r * z)
  k <- 0L
  conv <- FALSE
  while (k < maxit) {
    k <- k + 1L
    Lp <- as.vector(L %*% p)
    a <- rz / sum(p * Lp)
    x <- x + a * p
    r <- r - a * Lp
    rn <- sqrt(sum(r^2))
    if (rn <= tol * bn) { conv <- TRUE; break }
    z <- minv * r
    rz_new <- sum(r * z)
    p <- z + (rz_new / rz) * p
    rz <- rz_new
  }
  list(x = x, iter = k, converged = conv, relres = rn / bn)
}

.sr_direct <- function(L, b, alpha) {
  N <- length(b)
  if (alpha > 0) {
    return(as.vector(Matrix::solve(Matrix::forceSymmetric(L), b)))
  }
  # alpha = 0: Lagrange multiplier for the constraint sum(s) = 0
  one <- Matrix::sparseMatrix(i = seq_len(N), j = rep(1L, N), x = 1, dims = c(N, 1L))
  K <- rbind(cbind(L, one),
             cbind(Matrix::t(one), Matrix::sparseMatrix(i = integer(0), j = integer(0),
                                                        x = numeric(0), dims = c(1L, 1L))))
  K <- methods::as(methods::as(K, "generalMatrix"), "CsparseMatrix")
  sol <- tryCatch(Matrix::solve(K, c(b, 0)),
                  error = function(e) stop("Direct solve failed (is the network weakly connected?). ",
                                           "Use alpha > 0 or method = 'cg'. Original error: ",
                                           conditionMessage(e), call. = FALSE))
  as.vector(sol)[seq_len(N)]
}

# Warn if alpha = 0 and the network has several weak components.
# Uses igraph if installed; otherwise skipped.
.sr_check_connected <- function(A) {
  if (!requireNamespace("igraph", quietly = TRUE)) return(invisible(NULL))
  t <- .sr_triplets(A)
  g <- igraph::graph_from_edgelist(cbind(t$i, t$j), directed = FALSE)
  g <- igraph::add_vertices(g, max(0L, nrow(A) - igraph::vcount(g)))
  nc <- igraph::components(g)$no
  if (nc > 1L)
    warning(sprintf(paste0("Network has %d weakly connected components (incl. isolated nodes). ",
                           "With alpha = 0 ranks are not comparable across components; ",
                           "consider alpha > 0."), nc), call. = FALSE)
  invisible(nc)
}

.sr_id <- function(x) {
  # Node identifiers as character. as.character() on doubles gives "1e+05" for
  # 100000 and keeps only 15 significant digits, which breaks matching against
  # integer ids and can merge distinct long ids; whole numbers are therefore
  # printed in full.
  if (inherits(x, "integer64")) {
    # bit64 class (e.g. long ids read by data.table::fread): the payload is
    # not a real double, so it must be converted by bit64 itself.
    if (!requireNamespace("bit64", quietly = TRUE))
      stop("Node ids are of class 'integer64'; install 'bit64' or convert them ",
           "with as.character() first.", call. = FALSE)
    return(as.character(x))
  }
  if (is.double(x) && !inherits(x, c("Date", "POSIXt", "difftime"))) {
    ok <- is.finite(x)
    if (all(x[ok] == floor(x[ok])) && all(abs(x[ok]) < 2^53)) {
      out <- rep(NA_character_, length(x))
      out[ok] <- sprintf("%.0f", x[ok])
      return(out)
    }
  }
  as.character(x)
}

.sr_edgelist_matrix <- function(from, to, weight = 1, nodes = NULL) {
  if (length(from) != length(to)) stop("`from` and `to` must have the same length.")
  weight <- rep_len(as.numeric(weight), length(from))
  ok <- !(is.na(from) | is.na(to) | is.na(weight))
  if (any(!ok)) warning(sprintf("Dropping %d rows with missing values.", sum(!ok)), call. = FALSE)
  from <- .sr_id(from[ok]); to <- .sr_id(to[ok]); weight <- weight[ok]
  if (any(!is.finite(weight))) stop("Edge weights must be finite.")
  if (any(weight < 0)) stop("Edge weights cannot be negative.")
  lev <- if (is.null(nodes)) sort(unique(c(from, to))) else unique(.sr_id(nodes))
  fi <- match(from, lev); ti <- match(to, lev)
  if (anyNA(fi) || anyNA(ti)) stop("Some edge endpoints are not in `nodes`.")
  Matrix::sparseMatrix(i = fi, j = ti, x = weight, dims = c(length(lev), length(lev)),
                       dimnames = list(lev, lev))
}

.sr_index <- function(fit, v) {
  if (is.character(v)) {
    idx <- match(v, names(fit$ranks))
    if (anyNA(idx)) stop("Unknown node name(s): ", paste(v[is.na(idx)], collapse = ", "))
    idx
  } else {
    v <- as.integer(v)
    if (any(v < 1L | v > length(fit$ranks))) stop("Node index out of bounds.")
    v
  }
}

.sr_check_fit <- function(fit) {
  if (!inherits(fit, "springrank")) stop("`fit` must be a 'springrank' object from springrank().")
}
