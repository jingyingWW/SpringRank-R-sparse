# =============================================================================
# SpringRank: technical reference (companion to springrank_example.R)
# =============================================================================
#
# Not needed for the main results. Use this when you need:
#   A. beta, and probabilities for specific pairs of employers
#   B. ranks in interpretable units
#   C. standard errors for individual employers' ranks
#   D. the choice of alpha
#   E. the direction convention
#   F. results identical to the Python package
#
# It first runs springrank_example.R to get `flows`, `fit`, `ranks` and
# `well_observed`, so adapt that script to your data first.
# =============================================================================

source("examples/springrank_example.R")   # adjust the path


# ---- A. beta and probabilities for pairs ---------------------------------------
# beta converts rank differences into probabilities: a move between employers
# i and j goes to i with probability 1 / (1 + exp(-2 * beta * (rank_i - rank_j))).
# It is not a result in itself (its size depends on the rank scale, which
# depends on alpha), but it is what the prediction accuracy is computed with.
b <- sr_beta(fit)                 # beta_L, maximum likelihood (the one to use)
as.numeric(b)
# The probability for a given rank difference:
round(sapply(c(0.1, 0.5, 1), function(d) plogis(2 * b * d)), 2)
# For two specific employers (top-ranked vs. 100th among the well-observed):
pair <- well_observed[c(1, 100)]
sr_predict(fit, pair[1], pair[2], beta = b)   # P(a move between them goes to pair[1])
# sr_beta(fit, type = "local") maximises prediction accuracy instead; on sparse
# data it often hits its cap (20) and is not recommended.


# ---- B. Ranks in interpretable units -------------------------------------------
# Rescaled so that one unit = a 75% chance that a move between two employers
# one unit apart goes to the higher-ranked one.
ranks$rank_75 <- sr_rescale(fit, target = 0.75, beta = b)[ranks$employer]
head(ranks)


# ---- C. Standard errors for individual employers -----------------------------
# Only needed if you report or compare individual employers. Poisson
# bootstrap: resample moves, refit, repeat. Use alpha > 0, and 200+ replicates
# for final results. Each replicate costs about one fit.
bs <- sr_bootstrap(fit, R = 100, seed = 1)
bs <- merge(bs, ranks[, c("employer", "moves")], by.x = "node", by.y = "employer")
# Standard errors shrink with the number of moves:
tapply(bs$se, cut(bs$moves, c(0, 5, 20, 100, Inf)), median)
# Approximate 95% interval for an employer: rank +/- 1.96 * se.


# ---- D. The choice of alpha ------------------------------------------------------
# alpha = 0: no regularisation; needs a connected network, and employers with a
# single move can get extreme ranks. alpha > 0: every employer is tied weakly
# to 0, so those with little data stay near 0. Rankings of well-observed
# employers should hardly depend on alpha; check and report:
alphas <- c(0.1, 1, 10)
by_alpha <- sapply(alphas, function(a)
  springrank_moves(flows, alpha = a)$ranks[well_observed])
colnames(by_alpha) <- paste0("alpha=", alphas)
round(cor(by_alpha, method = "spearman"), 3)


# ---- E. The direction convention -------------------------------------------------
# Default: the destination of a move ranks higher (revealed preference). For a
# placement logic (e.g. departments that train PhDs rank above those that hire
# them) use higher = "origin". This only flips the sign of all ranks, so the
# choice must be justified substantively, e.g. with the check in step 7 of the
# main example.
fit_origin <- springrank_moves(flows, alpha = 1, higher = "origin")
all.equal(unname(fit_origin$ranks), -unname(fit$ranks), tolerance = 1e-6)


# ---- F. Results identical to the Python package -------------------------------
# beta_L is the same as in the Python package (LarremoreLab/SpringRank). For
# the "local" beta the Python code departs from the paper; to reproduce it:
c(paper = as.numeric(b), python = as.numeric(sr_beta(fit, compat = "python")))
suppressWarnings(c(paper  = as.numeric(sr_beta(fit, type = "local")),
                   python = as.numeric(sr_beta(fit, type = "local", compat = "python"))))
