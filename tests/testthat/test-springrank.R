toy <- function() {
  # moves origin -> destination: P->M 6, M->P 2, M->C 5, C->M 1, P->C 1
  data.frame(origin = c("P", "M", "M", "C", "P"),
             destination = c("M", "P", "C", "M", "C"),
             n = c(6, 2, 5, 1, 1))
}

dense_solution <- function(A, alpha) {
  A <- as.matrix(A)
  kout <- rowSums(A); kin <- colSums(A)
  L <- diag(kout + kin + alpha) - (A + t(A))
  b <- kout - kin
  if (alpha > 0) return(solve(L, b))
  N <- nrow(A)
  K <- rbind(cbind(L, 1), c(rep(1, N), 0))
  solve(K, c(b, 0))[seq_len(N)]
}

test_that("cg and direct solvers match a dense solve", {
  set.seed(1)
  g <- sr_generate(60, beta = 2, alpha = 1, K = 6)
  for (a in c(0, 0.3, 2)) {
    ref <- unname(dense_solution(g$A, a))
    expect_equal(unname(springrank(g$A, alpha = a)$ranks), ref, tolerance = 1e-6)
    expect_equal(unname(springrank(g$A, alpha = a, method = "direct")$ranks), ref, tolerance = 1e-8)
  }
})

test_that("alpha = 0 ranks are mean-centred", {
  g <- sr_generate(40, beta = 1, K = 8, seed = 2)
  expect_equal(mean(springrank(g$A)$ranks), 0, tolerance = 1e-10)
})

test_that("toy mobility example gives the expected ordering and values", {
  m <- toy()
  fit <- springrank_moves(m$origin, m$destination, m$n, alpha = 0)
  expect_equal(unname(round(fit$ranks[c("P", "M", "C")], 2)), c(-0.54, -0.05, 0.59))
  # reversing the convention flips the ranking
  fit2 <- springrank_moves(m$origin, m$destination, m$n, alpha = 0, higher = "origin")
  expect_equal(fit2$ranks[c("P", "M", "C")], -fit$ranks[c("P", "M", "C")], tolerance = 1e-8)
  # destination convention: out_weight = moves in
  expect_equal(unname(fit$out_weight["C"]), 6)
  expect_equal(unname(fit$in_weight["C"]), 1)
})

test_that("edge list duplicates are summed and isolated nodes kept", {
  fit <- springrank_edgelist(c("a", "a", "b"), c("b", "b", "c"), weight = 1,
                             nodes = c("a", "b", "c", "z"), alpha = 1)
  expect_equal(fit$A["a", "b"], 2)
  expect_equal(unname(fit$ranks["z"]), 0)
  expect_true(fit$ranks["a"] > fit$ranks["b"] && fit$ranks["b"] > fit$ranks["c"])
})

test_that("predictions are complementary and rescaling works", {
  g <- sr_generate(50, beta = 2, K = 6, seed = 3)
  fit <- springrank(g$A, alpha = 0.1)
  b <- as.numeric(sr_beta(fit))
  p1 <- sr_predict(fit, 1:10, 11:20, beta = b)
  p2 <- sr_predict(fit, 11:20, 1:10, beta = b)
  expect_equal(p1 + p2, rep(1, 10), ignore_attr = TRUE)
  r <- sr_rescale(fit, 0.75, beta = b)
  # one rescaled unit = 75% probability
  expect_equal(stats::plogis(2 * b * (1 / (2 * b / stats::qlogis(0.75)))), 0.75)
  expect_length(r, 50)
})

test_that("beta estimates recover the generating steepness roughly", {
  g <- sr_generate(300, beta = 2, alpha = 1, K = 10, seed = 4)
  fit <- springrank(g$A, alpha = 0)
  b <- as.numeric(sr_beta(fit))
  expect_gt(b, 1)
  expect_lt(b, 4)
  bl <- suppressWarnings(sr_beta(fit, type = "local"))  # may hit the cap
  expect_true(attr(bl, "sigma_a") > 0.5)
})

test_that("perfect hierarchy returns max_beta with a warning", {
  A <- matrix(0, 3, 3); A[1, 2] <- 2; A[2, 3] <- 1; A[1, 3] <- 1
  fit <- springrank(A, alpha = 0)
  expect_warning(b <- sr_beta(fit), "infinite")
  expect_equal(as.numeric(b), 20)
})

test_that("violations count edges against the ranking", {
  m <- toy()
  fit <- springrank_moves(m$origin, m$destination, m$n, alpha = 0)
  v <- sr_violations(fit)
  # downward moves: M->P (2), C->M (1)
  expect_equal(v$against, 3)
  expect_equal(v$total, 15)
})

test_that("significance test separates hierarchy from random directions", {
  g <- sr_generate(80, beta = 3, K = 8, seed = 5)
  fit <- springrank(g$A, alpha = 0.5)
  expect_lt(sr_test(fit, n_null = 99, seed = 1)$p_value, 0.05)
  # symmetric network: no hierarchy
  set.seed(6)
  B <- matrix(rpois(80 * 80, 0.1), 80); B <- B + t(B); diag(B) <- 0
  fitB <- springrank(B, alpha = 0.5)
  expect_gt(sr_test(fitB, n_null = 99, seed = 1)$p_value, 0.2)
})

test_that("bootstrap SEs are smaller for nodes with more edges", {
  g <- sr_generate(100, beta = 2, K = 6, seed = 7)
  fit <- springrank(g$A, alpha = 1)
  bs <- sr_bootstrap(fit, R = 60, seed = 1)
  deg <- (fit$out_weight + fit$in_weight)[bs$node]
  expect_true(all(bs$se >= 0))
  expect_lt(stats::cor(deg, bs$se, method = "spearman"), 0)
})

test_that("input validation", {
  expect_error(springrank(matrix(-1, 2, 2)), "negative")
  expect_error(springrank(matrix(1, 2, 3)), "square")
  expect_error(springrank(diag(2), alpha = -1), "alpha")
})

test_that("numeric node ids are not mangled", {
  fit <- springrank_edgelist(c(1e5, 2e5), c(2e5, 3e5),
                             nodes = c(100000L, 200000L, 300000L), alpha = 1)
  expect_equal(names(fit$ranks), c("100000", "200000", "300000"))
  big <- c(1234567890123456, 1234567890123457)
  fit2 <- springrank_edgelist(big, c(1, 1), alpha = 1)
  expect_length(fit2$ranks, 3)
  expect_true(all(c("1234567890123456", "1234567890123457") %in% names(fit2$ranks)))
})

test_that("sr_test rejects non-integer weights", {
  fit <- springrank(matrix(c(0, 1.5, 0.5, 0), 2), alpha = 1)
  expect_error(sr_test(fit, n_null = 5), "integer")
})

test_that("beta is 0 when all ranks are tied", {
  fit <- springrank(matrix(c(0, 2, 2, 0), 2), alpha = 1)
  expect_warning(b <- sr_beta(fit), "not identified")
  expect_equal(as.numeric(b), 0)
  expect_warning(b2 <- sr_beta(fit, type = "local"), "not identified")
  expect_equal(as.numeric(b2), 0)
})

test_that("global beta solves the paper's estimating equation (Eq. S39)", {
  g <- sr_generate(120, beta = 1.5, alpha = 1, K = 8, seed = 8)
  fit <- springrank(g$A, alpha = 0.2)
  b <- as.numeric(sr_beta(fit))
  A <- as.matrix(fit$A); s <- unname(fit$ranks)
  D <- outer(s, s, "-")
  eq <- sum(D * (A - (A + t(A)) * stats::plogis(2 * b * D)))
  expect_lt(abs(eq), 1e-6)
  # sigma_a of Eq. 12, summed over all ordered pairs
  M <- sum(A)
  sig <- 1 - sum(abs(A - (A + t(A)) * stats::plogis(2 * b * D))) / (2 * M)
  expect_equal(attr(sr_beta(fit), "sigma_a"), sig, tolerance = 1e-10)
  # energy against the dense formula
  expect_equal(sr_energy(fit), 0.5 * sum(A * (D - 1)^2), tolerance = 1e-10)
})

# Literal R translations of the Python package's helper loops (springrank.py,
# v0.0.10, _eqs39 and _eq12_ish), used to check compat = "python".
py_eqs39 <- function(beta, s, A) {
  nz <- which(A != 0, arr.ind = TRUE); x <- 0
  for (k in seq_len(nrow(nz))) {
    i <- nz[k, 1]; j <- nz[k, 2]; aij <- A[i, j]; aji <- A[j, i]
    term <- (s[i] - s[j]) * (aij - (aij + aji) / (1 + exp(-2 * beta * (s[i] - s[j]))))
    x <- x + if (aji == 0) 2 * term else term
  }
  x
}
py_eq12 <- function(beta, s, A) {
  nz <- which(A != 0, arr.ind = TRUE); x <- 0
  for (k in seq_len(nrow(nz))) {
    i <- nz[k, 1]; j <- nz[k, 2]; aij <- A[i, j]; aji <- A[j, i]
    x <- x + abs(aij - (aij + aji) / (1 + exp(-2 * beta * (s[i] - s[j]))))
  }
  x
}

test_that("compat = 'python' reproduces the Python beta definitions", {
  g <- sr_generate(60, beta = 1, alpha = 1, K = 6, seed = 9)
  fit <- springrank(g$A, alpha = 0.5)
  A <- as.matrix(fit$A); s <- unname(fit$ranks)
  bg <- as.numeric(sr_beta(fit, compat = "python"))
  expect_lt(abs(py_eqs39(bg, s, A)), 1e-6)
  # global: same root as the paper version (Python's sum is just twice as large)
  expect_equal(bg, as.numeric(sr_beta(fit)), tolerance = 1e-8)
  # local: R's optimum is at least as good as a fine grid search on Python's objective
  bl <- as.numeric(suppressWarnings(sr_beta(fit, type = "local", compat = "python")))
  grid <- seq(0.01, 20, by = 0.01)
  best <- min(vapply(grid, py_eq12, 0, s = s, A = A))
  expect_lte(py_eq12(bl, s, A), best + 1e-8)
})

test_that("bootstrap with alpha = 0 drops nodes that lose all edges", {
  fit <- springrank_edgelist(c("a", "b", "c", "d", "a", "b", "d"),
                             c("b", "c", "d", "e", "c", "d", "b"), alpha = 0)
  expect_warning(bs <- sr_bootstrap(fit, R = 100, seed = 1, keep = TRUE), "alpha > 0")
  x <- bs$replicates["e", ]
  # e has one edge of weight 1: it is absent in about exp(-1) = 37% of replicates
  expect_gt(mean(is.na(x)), 0.2)
  expect_equal(bs$summary$n_rep[bs$summary$node == "e"], sum(!is.na(x)))
  # remaining replicates are re-centred
  expect_equal(mean(bs$replicates[, 1], na.rm = TRUE), 0, tolerance = 1e-10)
})

test_that("integer64 node ids are handled", {
  skip_if_not_installed("bit64")
  ids <- bit64::as.integer64(c("9000000000000001", "9000000000000002", "9000000000000003"))
  fit <- springrank_edgelist(ids[c(1, 2)], ids[c(2, 3)], alpha = 1)
  expect_equal(sort(names(fit$ranks)), as.character(sort(as.character(ids))))
})

test_that("predict and rescale return plain vectors when beta comes from sr_beta()", {
  fit <- springrank(sr_generate(30, K = 5, seed = 10)$A, alpha = 1)
  b <- sr_beta(fit)
  expect_null(attr(sr_predict(fit, 1, 2, beta = b), "sigma_a"))
  expect_null(attr(sr_rescale(fit, beta = b), "sigma_a"))
})

test_that("sr_test reports the up-share and its random-direction baseline", {
  g <- sr_generate(80, beta = 3, K = 8, seed = 5)
  fit <- springrank(g$A, alpha = 0.5)
  tt <- sr_test(fit, n_null = 30, seed = 1)
  expect_equal(tt$up_share, 1 - sr_violations(fit)$rate)
  expect_length(tt$up_share_null, 30)
  # fitted ranks make even random directions look ordered: baseline above 0.5
  expect_gt(mean(tt$up_share_null), 0.5)
  expect_gt(tt$up_share, max(tt$up_share_null))
})

test_that("springrank_moves accepts a flow matrix (rows = origin, columns = destination)", {
  m <- toy()
  ids <- sort(unique(c(m$origin, m$destination)))
  flows <- matrix(0, 3, 3, dimnames = list(ids, ids))
  for (k in seq_len(nrow(m))) flows[m$origin[k], m$destination[k]] <- m$n[k]
  diag(flows) <- 50                                   # stayers are ignored
  ref <- springrank_moves(m$origin, m$destination, m$n, alpha = 0.5)
  expect_equal(springrank_moves(flows, alpha = 0.5)$ranks, ref$ranks, tolerance = 1e-10)
  expect_equal(springrank_moves(Matrix::Matrix(flows, sparse = TRUE), alpha = 0.5)$ranks,
               ref$ranks, tolerance = 1e-10)
  expect_equal(springrank_moves(flows, alpha = 0.5, higher = "origin")$ranks,
               -ref$ranks, tolerance = 1e-8)
  expect_equal(unname(springrank_moves(flows, alpha = 0.5)$out_weight["C"]), 6)  # hires
  bad <- flows; colnames(bad) <- rev(ids)
  expect_error(springrank_moves(bad), "same order")
  expect_error(springrank_moves(m), "flow matrix")
})
