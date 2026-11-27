# Build standalone/springrank_functions.R from the package source in R/.
#
# The standalone file holds every function of the package in one script that
# can be source()d without installing the package (e.g. on a secure server
# for register data). Do not edit it by hand: change the code in R/ and
# re-run, from the repository root,
#   Rscript tools/build_standalone.R
# validation/check_standalone.R verifies that the result matches the package.

desc <- read.dcf("DESCRIPTION")
version <- desc[1, "Version"]
files <- file.path("R", c("springrank.R", "beta.R", "inference.R", "internal.R"))
stopifnot(all(file.exists(files)))

header <- c(
  "# =============================================================================",
  sprintf("# springrank %s -- standalone functions (all package code in one file)", version),
  "# =============================================================================",
  "#",
  "# Usage, without installing the package:",
  "#   source(\"springrank_functions.R\")",
  "#   fit <- springrank_moves(origin, destination, alpha = 1)",
  "#",
  "# Requires only the 'Matrix' package (>= 1.5-0), which ships with R.",
  "# 'igraph' (optional) is used to warn about disconnected networks when",
  "# alpha = 0; 'bit64' is needed only if node ids are of class integer64.",
  "# The documentation of each function is in the comments above it.",
  "#",
  "# SpringRank: C. De Bacco, D. B. Larremore and C. Moore (2018), A physical",
  "# model for efficient ranking in networks. Science Advances 4(7), eaar8260,",
  "# https://doi.org/10.1126/sciadv.aar8260 -- please cite this paper.",
  "# This R code is an unofficial port of the Python package",
  "# https://github.com/LarremoreLab/SpringRank (Larremore, Wapman, Venkateswaran,",
  "# Aoki-Sherwood), not affiliated with or endorsed by its authors.",
  "#",
  "# Copyright (C) 2026 Jingying Wang. GPL (>= 3); see LICENSE.md and",
  "# inst/COPYRIGHTS at https://github.com/jingyingWW/SpringRank-R-sparse",
  "#",
  "# GENERATED FILE -- do not edit; change R/ and run tools/build_standalone.R.",
  "# =============================================================================",
  "",
  "local({",
  "  if (!requireNamespace(\"Matrix\", quietly = TRUE))",
  "    stop(\"springrank_functions.R needs the 'Matrix' package.\", call. = FALSE)",
  "  if (utils::packageVersion(\"Matrix\") < \"1.5.0\")",
  "    stop(\"springrank_functions.R needs Matrix >= 1.5-0 (installed: \",",
  "         as.character(utils::packageVersion(\"Matrix\")), \").\", call. = FALSE)",
  "})",
  "")

body <- unlist(lapply(files, function(f) {
  x <- readLines(f, warn = FALSE)
  x <- x[!grepl("^#' @export\\s*$", x)]        # package-only tag
  c("", strrep("#", 79), sprintf("# ---- from %s ", f), strrep("#", 79), "", x)
}))

out <- "standalone/springrank_functions.R"
dir.create(dirname(out), showWarnings = FALSE)
writeLines(c(header, body), out)
cat(sprintf("Wrote %s (%d lines) from %s\n", out, length(header) + length(body),
            paste(files, collapse = ", ")))
