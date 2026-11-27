# Cross-check the R package against the Python package SpringRank
# (LarremoreLab/SpringRank, `pip install springrank`).
#
# Everything the Python package can compute is compared:
#   ranks (SpringRank.fit), beta_L and beta_a (get_beta, "global"/"local"),
#   rescaled ranks (get_rescaled_ranks) and edge predictions (predict).
#
# Usage, from the repository root:
#   Rscript validation/compare_python.R
# The Python interpreter is taken from the environment variable
# SPRINGRANK_PYTHON (default "python3"); it needs numpy, scipy and springrank.
# Exits with status 1 if any check fails. Writes only to tempdir().

suppressPackageStartupMessages(library(springrank))
py_bin <- Sys.getenv("SPRINGRANK_PYTHON", "python3")
dir <- tempdir()

# Tolerances. Python's solver runs at rtol = 1e-12; its 1-d optimiser for
# beta_a stops at xatol = 1e-5, so beta_a gets a looser tolerance.
tol <- c(ranks = 1e-6, beta_L = 1e-6, beta_a = 1e-4, rescaled = 1e-5, predict = 1e-6)

# ---- Python side --------------------------------------------------------------
py <- '
import sys, json, warnings, numpy as np, scipy.sparse as sp
import springrank
from springrank import SpringRank
f, alpha, pairs_f, out = sys.argv[1], float(sys.argv[2]), sys.argv[3], sys.argv[4]
e = np.loadtxt(f, ndmin=2); N = int(open(f + ".n").read())
A = sp.csr_matrix((e[:, 2], (e[:, 0].astype(int), e[:, 1].astype(int))), shape=(N, N))
pairs = np.loadtxt(pairs_f, ndmin=2).astype(int)
g = SpringRank(alpha=alpha, rtol=1e-12, inverse_temp_type="global", inverse_temp_fit_warning=False)
g.fit(A)
l = SpringRank(alpha=alpha, rtol=1e-12, inverse_temp_type="local", inverse_temp_fit_warning=False)
l.fit(A)
try:  # the module __version__ string is stale in some releases
    from importlib.metadata import version as _v; ver = _v("springrank")
except Exception:
    ver = getattr(springrank, "__version__", "?")
res = {"version": ver,
       "ranks": g.ranks.tolist(),
       "beta_L": float(g.get_beta()), "beta_a": float(l.get_beta()),
       "rescaled": g.get_rescaled_ranks(0.75).tolist(),
       "predict": [float(g.predict([int(i), int(j)])) for i, j in pairs]}
json.dump(res, open(out, "w"))
'
pyfile <- file.path(dir, "sr_compare.py"); writeLines(py, pyfile)

run_python <- function(A, alpha, pairs) {
  t <- Matrix::summary(methods::as(A, "generalMatrix"))
  f <- file.path(dir, "edges.txt"); pf <- file.path(dir, "pairs.txt"); out <- file.path(dir, "py.json")
  utils::write.table(cbind(t$i - 1, t$j - 1, t$x), f, row.names = FALSE, col.names = FALSE)
  writeLines(as.character(nrow(A)), paste0(f, ".n"))
  utils::write.table(pairs - 1, pf, row.names = FALSE, col.names = FALSE)
  unlink(out)
  msg <- suppressWarnings(system2(py_bin, c(shQuote(pyfile), shQuote(f), alpha, shQuote(pf), shQuote(out)),
                                  stdout = TRUE, stderr = TRUE))
  if (!file.exists(out)) stop("Python run failed:\n", paste(msg, collapse = "\n"))
  r <- readLines(out, warn = FALSE)
  # minimal JSON reader for this flat structure (avoids a jsonlite dependency)
  get <- function(key) {
    m <- regmatches(r, regexpr(sprintf('"%s": (\\[[^]]*\\]|[^,}]*)', key), r))
    v <- sub(sprintf('"%s": ', key), "", m)
    as.numeric(strsplit(gsub("[][\" ]", "", v), ",")[[1]])
  }
  ver <- sub('.*"version": "([^"]*)".*', "\\1", r)
  list(version = ver, ranks = get("ranks"), beta_L = get("beta_L"), beta_a = get("beta_a"),
       rescaled = get("rescaled"), predict = get("predict"))
}

# ---- Test networks --------------------------------------------------------------
set.seed(11)
largest_component <- function(A) {
  g <- igraph::graph_from_adjacency_matrix(A, mode = "max", weighted = TRUE)
  cmp <- igraph::components(g)
  keep <- which(cmp$membership == which.max(cmp$csize))
  A[keep, keep]
}
mobility <- function(N, M) {
  true <- stats::rnorm(N); w <- stats::rexp(N)^2
  o <- sample(N, M, TRUE, w); d <- sample(N, M, TRUE, w)
  up <- stats::runif(M) < stats::plogis(2 * (true[d] - true[o]))
  from <- ifelse(up, d, o); to <- ifelse(up, o, d); keep <- from != to
  Matrix::sparseMatrix(from[keep], to[keep], x = 1, dims = c(N, N))
}
cases <- list()
# 1. the toy example from the README
cases$toy <- springrank_moves(c("P", "P", "M", "M", "C"), c("M", "C", "C", "P", "M"),
                              c(6, 1, 5, 2, 1))$A
# 2. drawn from the SpringRank generative model
cases$generated <- sr_generate(400, beta = 1.5, alpha = 1, K = 5)$A
# 3. sparse, skewed, mobility-like network
cases$mobility <- mobility(3000, 20000)
# 4. weighted, many reciprocated pairs, self-loops
W <- sr_generate(200, beta = 0.8, alpha = 1, K = 15)$A
Matrix::diag(W) <- stats::rpois(200, 1)
cases$weighted_loops <- Matrix::drop0(W)
# 5. edge directions assigned at random (no built-in hierarchy)
B <- Matrix::rsparsematrix(300, 300, density = 0.03, rand.x = function(n) stats::rpois(n, 2) + 1)
cases$random_dir <- Matrix::drop0(B)
# 6. acyclic network: every edge points down one fixed order (a DAG)
D <- matrix(0, 30, 30); D[upper.tri(D)] <- stats::rbinom(435, 1, 0.3); D[cbind(1:29, 2:30)] <- 1
cases$acyclic <- Matrix::Matrix(D, sparse = TRUE)
alphas <- c(0, 0.1, 1)

# ---- Run --------------------------------------------------------------------------
rows <- list()
py_version <- NA
for (nm in names(cases)) for (alpha in alphas) {
  A <- methods::as(methods::as(cases[[nm]], "generalMatrix"), "dMatrix")
  if (alpha == 0) A <- largest_component(A)
  N <- nrow(A)
  pairs <- cbind(sample(N, 20, TRUE), sample(N, 20, TRUE))
  P <- run_python(A, alpha, pairs)
  py_version <- P$version
  fit <- springrank(A, alpha = alpha)
  bL <- suppressWarnings(as.numeric(sr_beta(fit, compat = "python")))
  ba <- suppressWarnings(as.numeric(sr_beta(fit, type = "local", compat = "python")))
  ba_paper <- suppressWarnings(as.numeric(sr_beta(fit, type = "local")))
  bL_paper <- suppressWarnings(as.numeric(sr_beta(fit)))
  rs <- sr_rescale(fit, 0.75, beta = bL)
  pr <- sr_predict(fit, pairs[, 1], pairs[, 2], beta = bL)
  rel <- function(a, b) max(abs(a - b) / pmax(1, abs(b)))
  rows[[length(rows) + 1L]] <- data.frame(
    network = nm, alpha = alpha, nodes = N,
    ranks = max(abs(unname(fit$ranks) - P$ranks)),
    beta_L = abs(bL - P$beta_L), beta_a = abs(ba - P$beta_a),
    rescaled = rel(unname(rs), P$rescaled), predict = max(abs(unname(pr) - P$predict)),
    py_beta_L = P$beta_L, py_beta_a = P$beta_a,
    paper_beta_L = bL_paper, paper_beta_a = ba_paper)
}
res <- do.call(rbind, rows)
checks <- names(tol)
res$pass <- apply(res[checks], 1, function(x) all(x <= tol))

cat(sprintf("R springrank %s vs Python SpringRank %s\n\n",
            as.character(utils::packageVersion("springrank")), py_version))
cat("Largest absolute difference R - Python (relative for rescaled ranks):\n")
show <- res[c("network", "alpha", "nodes", checks, "pass")]
show[checks] <- lapply(show[checks], function(x) formatC(x, format = "e", digits = 1))
print(show, row.names = FALSE)
cat(sprintf("\nTolerances: %s\n", paste(sprintf("%s %g", checks, tol), collapse = ", ")))

cat("\nbeta estimates: Python vs R default (compat = \"paper\")\n")
b <- res[c("network", "alpha", "py_beta_L", "paper_beta_L", "py_beta_a", "paper_beta_a")]
b[3:6] <- lapply(b[3:6], round, 4)
print(b, row.names = FALSE)
cat("(Differences here are the documented departures of the Python code from the paper;",
    "see ?sr_beta.)\n")

if (all(res$pass)) {
  cat(sprintf("\nALL %d CASES PASS\n", nrow(res)))
} else {
  cat(sprintf("\n%d OF %d CASES FAIL\n", sum(!res$pass), nrow(res)))
  quit(status = 1)
}
