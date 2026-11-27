# Check that standalone/springrank_functions.R is up to date with R/ and gives
# exactly the same results as the installed package.
# Usage, from the repository root:  Rscript validation/check_standalone.R
# Exits with status 1 on any failure.

ok <- TRUE
fail <- function(...) { cat("FAIL:", ..., "\n"); ok <<- FALSE }

# 1. the file is what tools/build_standalone.R would produce now
if (!file.exists("standalone/springrank_functions.R"))
  stop("standalone/springrank_functions.R not found; run Rscript tools/build_standalone.R first.")
cur <- readLines("standalone/springrank_functions.R", warn = FALSE)
tmp <- tempfile(); dir.create(file.path(tmp, "standalone"), recursive = TRUE)
file.copy(c("DESCRIPTION", "R", "tools"), tmp, recursive = TRUE)
old <- setwd(tmp); invisible(capture.output(source("tools/build_standalone.R"))); setwd(old)
new <- readLines(file.path(tmp, "standalone/springrank_functions.R"), warn = FALSE)
if (!identical(cur, new)) fail("standalone file is out of date; run Rscript tools/build_standalone.R")

# 2. same results as the package
sa <- new.env()
sys.source("standalone/springrank_functions.R", envir = sa)
pk <- asNamespace("springrank")
exported <- getNamespaceExports("springrank")
missing <- setdiff(exported, ls(sa))
if (length(missing)) fail("missing in standalone:", paste(missing, collapse = ", "))

set.seed(3)
g <- pk$sr_generate(150, beta = 1.5, alpha = 1, K = 6)
moves <- data.frame(o = sample(150, 2000, TRUE), d = sample(150, 2000, TRUE))
run <- function(e) {
  set.seed(1)
  fit <- e$springrank(g$A, alpha = 0.5)
  fm <- e$springrank_moves(moves$o, moves$d, alpha = 1)
  list(ranks = fit$ranks, direct = e$springrank(g$A, alpha = 0, method = "direct")$ranks,
       moves = fm$ranks, beta = e$sr_beta(fit), beta_a = suppressWarnings(e$sr_beta(fit, "local")),
       beta_py = e$sr_beta(fit, compat = "python"),
       predict = e$sr_predict(fit, 1:5, 6:10), rescale = e$sr_rescale(fit),
       viol = e$sr_violations(fit), energy = e$sr_energy(fit),
       test = e$sr_test(fit, n_null = 20, seed = 2),
       boot = e$sr_bootstrap(fit, R = 20, seed = 2),
       gen = e$sr_generate(20, seed = 5)$ranks)
}
a <- run(pk); b <- run(sa)
for (nm in names(a)) if (!identical(a[[nm]], b[[nm]])) fail("results differ for", nm)

# 3. S3 methods work after source() into the global environment
local({
  ge <- globalenv()
  sys.source("standalone/springrank_functions.R", envir = ge)
  fit <- get("springrank", ge)(g$A, alpha = 1)
  if (!inherits(as.data.frame(fit), "data.frame")) fail("as.data.frame method not found")
  if (!any(grepl("SpringRank fit", capture.output(print(fit))))) fail("print method not found")
})

if (ok) cat("standalone/springrank_functions.R is up to date and matches the package: OK\n") else quit(status = 1)
