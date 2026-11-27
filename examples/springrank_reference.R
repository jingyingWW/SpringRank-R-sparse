# SpringRank: technical reference, companion to springrank_example.R
# Runs the example first, then shows details not needed for the main results.


# ---- 0. Setup -----------------------------------------------------------------
# Runs the main example to get `flows`, `fit`, `ranks`, `well_observed`.
source("examples/springrank_example.R")


# ---- A. beta: from rank differences to probabilities ------------------------
# Estimates beta, which converts a rank difference into a probability.
b <- sr_beta(fit)
round(sapply(c(0.1, 0.5, 1), function(diff) plogis(2 * b * diff)), 2)
# Read: chance a move goes to the higher employer when ranks differ by 0.1, 0.5, 1.


# ---- B. Probability for a specific pair -------------------------------------
# Chance that a move between two given employers goes to the first one.
pair <- well_observed[c(1, 100)]
sr_predict(fit, pair[1], pair[2], beta = b)
# Read: e.g. 0.9 = 9 in 10 moves between them go to pair[1].


# ---- C. Ranks in interpretable units ----------------------------------------
# Rescales ranks so that 1 unit = 75% chance of attracting a move.
ranks$rank_75 <- sr_rescale(fit, target = 0.75, beta = b)[ranks$employer]
head(ranks)
# Read: an employer 2 units higher wins about 90% of moves between the two.


# ---- D. Standard errors per employer ----------------------------------------
# Resamples moves 100 times and refits (use 200+ for final results).
bs <- sr_bootstrap(fit, R = 100, seed = 1)
bs <- merge(bs, ranks[, c("employer", "moves")], by.x = "node", by.y = "employer")
round(tapply(bs$se, cut(bs$moves, c(0, 5, 20, 100, Inf)), median), 2)
# Read: median standard error by number of moves; 95% interval = rank +/- 1.96 * se.


# ---- E. Choice of alpha ------------------------------------------------------
# Refits with alpha 0.1, 1, 10 and correlates the rankings.
by_alpha <- sapply(c(0.1, 1, 10), function(a) springrank_moves(flows, alpha = a)$ranks[well_observed])
colnames(by_alpha) <- c("0.1", "1", "10")
round(cor(by_alpha, method = "spearman"), 3)
# Read: values near 1 = results do not depend on alpha; report at least two values.


# ---- F. Direction convention -------------------------------------------------
# Treats the origin as higher (placement logic) instead of the destination.
fit_origin <- springrank_moves(flows, alpha = 1, higher = "origin")
all.equal(unname(fit_origin$ranks), -unname(fit$ranks), tolerance = 1e-6)
# Read: TRUE = the ranking simply flips, so the choice must be argued substantively.


# ---- G. Same results as the Python package ----------------------------------
# Compares beta following the paper with beta as in the Python package.
c(paper = as.numeric(b), python = as.numeric(sr_beta(fit, compat = "python")))
# Read: identical; only the rarely used type = "local" differs between the two.
