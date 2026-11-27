# =============================================================================
# SpringRank for employer-to-employer moves: a worked example
# =============================================================================
#
# What this script shows, step by step:
#   1. Load the functions (no package installation needed)
#   2. Turn a person-year employment panel into job-to-job moves
#   3. Fit SpringRank
#   4. Read the ranking table
#   5. How steep is the hierarchy? (beta, predictions, rescaled ranks)
#   6. How many moves go "down"? (violations)
#   7. Is there a hierarchy at all? (significance test)
#   8. How precise is each employer's rank? (bootstrap standard errors)
#   9. Robustness to the regularisation alpha
#  10. Save the results
#
# The data below are SIMULATED, with a known "true" employer quality, so you
# can see that the method recovers it. To use your own data, replace step 2's
# input with your own panel (one row per person and year, with the person's
# main employer that year) and delete the lines marked [simulation only].
#
# Runs in well under a minute. Requires only the Matrix package (ships with R).
# =============================================================================


# ---- 1. Load the functions --------------------------------------------------
# Either source the standalone file (no installation needed) ...
source("standalone/springrank_functions.R")   # adjust the path to where you put it
# ... or, if the package is installed:  library(springrank)

set.seed(2026)


# ---- 2. From an employment panel to moves -----------------------------------
# A register extract typically has one row per person and year with the
# person's main employer (if a person has several jobs in a year, choose one
# first, e.g. the one with the highest earnings).

# [simulation only] 2,000 employers of very unequal size, each with a latent
# quality; 40,000 people observed 2010-2019. Each year about 10% of people
# consider a move; a move to a better employer is more likely to happen.
n_firms <- 2000
quality <- rnorm(n_firms)                       # the "truth" we try to recover
size    <- rexp(n_firms)^2
firm_id <- sprintf("F%05d", seq_len(n_firms))   # employer ids (any type works)
n_people <- 40000
current <- sample(n_firms, n_people, replace = TRUE, prob = size)
panel <- vector("list", 10)
for (k in 1:10) {
  panel[[k]] <- data.frame(person = seq_len(n_people), year = 2009 + k,
                           employer = firm_id[current])
  try_move <- runif(n_people) < 0.10
  target   <- sample(n_firms, n_people, replace = TRUE, prob = size)
  accept   <- runif(n_people) < plogis(2 * (quality[target] - quality[current]))
  current  <- ifelse(try_move & accept, target, current)
}
panel <- do.call(rbind, panel)
# [end simulation only]

# `panel` has columns person, year, employer. Moves = the employer differs
# between two consecutive years of the same person.
panel <- panel[order(panel$person, panel$year), ]
n <- nrow(panel)
next_row  <- 2:n
this_row  <- 1:(n - 1)
is_move <- panel$person[next_row] == panel$person[this_row] &
           panel$year[next_row]   == panel$year[this_row] + 1 &
           panel$employer[next_row] != panel$employer[this_row]
moves <- data.frame(origin      = panel$employer[this_row][is_move],
                    destination = panel$employer[next_row][is_move])
nrow(moves)          # number of job-to-job moves
head(moves)


# ---- 3. Fit SpringRank -------------------------------------------------------
# springrank_moves() reads a move origin -> destination as revealed
# preference: the DESTINATION ranks higher (higher = "destination", default).
# Use higher = "origin" for a placement logic (e.g. PhD-granting departments
# rank above the departments that hire their graduates).
#
# alpha > 0 ties every employer weakly to 0. This gives a unique solution even
# if the network falls apart into pieces, and shrinks employers with few
# moves towards 0 instead of giving them extreme ranks. alpha = 1 is a
# reasonable start for sparse data; step 9 checks sensitivity.
fit <- springrank_moves(moves$origin, moves$destination, alpha = 1)
fit
# The print-out shows the number of employers and moves, the solver status
# ("converged = TRUE" is what you want) and the top-ranked employers.


# ---- 4. Read the ranking table ----------------------------------------------
ranks <- as.data.frame(fit)
head(ranks)
#   node        employer id
#   rank        SpringRank score. Higher = more attractive (people move there).
#               Only differences are meaningful: 0 is the alpha "anchor", and
#               employers with few moves sit close to it.
#   out_weight  moves INTO the employer (hires from other employers)
#   in_weight   moves OUT of the employer (departures to other employers)
#
# Ranks of employers with few moves are mostly the alpha prior, not data.
# Report, or at least interpret, only employers above a minimum number of moves:
ranks$moves <- ranks$out_weight + ranks$in_weight
summary(ranks$moves)
ranked <- ranks[ranks$moves >= 10, ]
nrow(ranked)

# [simulation only] how well does the ranking recover the true quality?
cor(ranked$rank, quality[match(ranked$node, firm_id)])


# ---- 5. How steep is the hierarchy? -----------------------------------------
b <- sr_beta(fit)          # beta_L: fitted by maximum likelihood
b
# beta is the inverse temperature: the probability that a move between
# employers i and j goes TO i is 1 / (1 + exp(-2 * beta * (rank_i - rank_j))).
# Larger beta = moves follow the ranking more strictly.
# Attributes: sigma_a = expected share of correctly predicted move directions
# (0.5 = coin flip, 1 = perfect); loglik_per_edge = fit per move.

# Probability that a move between the top and the 100th employer goes to the top:
top <- ranked$node[1]; hundredth <- ranked$node[100]
sr_predict(fit, top, hundredth, beta = b)

# Rescaled ranks: one unit = a 75% chance that a move between two employers
# one unit apart goes to the higher one. Easier to communicate than raw scores.
ranks$rank_75 <- sr_rescale(fit, target = 0.75, beta = b)[ranks$node]
head(ranks[, c("node", "rank", "rank_75", "moves")])


# ---- 6. How many moves go down the hierarchy? -------------------------------
v <- sr_violations(fit)
v$rate          # share of moves from a higher- to a lower-ranked employer
# 0 = perfect hierarchy; 0.5 = direction unrelated to the ranking.


# ---- 7. Is there a hierarchy at all? ----------------------------------------
# Permutation test: keeps who moves between which employers, randomises the
# direction of each move, and compares the fit (energy). Each draw costs one
# fit; use 1,000 draws for a paper, fewer to try things out.
tst <- sr_test(fit, n_null = 200, seed = 1)
tst$p_value
# Small p (here 1/201, the minimum with 200 draws) = moves are far more
# hierarchical than random directions would give.
c(observed = tst$energy_per_edge, null_mean = mean(tst$energy_null_per_edge))


# ---- 8. How precise is each employer's rank? --------------------------------
# Poisson bootstrap: resamples moves, refits, and gives a standard error per
# employer. Use alpha > 0 (as here). 200+ replicates for final results.
bs <- sr_bootstrap(fit, R = 100, seed = 1)
bs <- merge(bs, ranks[, c("node", "moves")], by = "node")
bs <- bs[order(bs$rank, decreasing = TRUE), ]
head(bs)
# se is large for employers with few moves: their position is uncertain.
tapply(bs$se, cut(bs$moves, c(0, 5, 20, 100, Inf)), median)
# An approximate 95% interval: rank +/- 1.96 * se.


# ---- 9. Robustness to alpha --------------------------------------------------
# Ranks of well-observed employers should hardly depend on alpha.
alphas <- c(0.1, 1, 10)
fits <- lapply(alphas, function(a) springrank_moves(moves$origin, moves$destination, alpha = a))
keep <- ranked$node
rank_by_alpha <- sapply(fits, function(f) f$ranks[keep])
colnames(rank_by_alpha) <- paste0("alpha=", alphas)
round(cor(rank_by_alpha, method = "spearman"), 3)
# Correlations close to 1 = conclusions do not hinge on alpha. Report the
# choice of alpha, and results for at least one other value.


# ---- 10. Save the results ----------------------------------------------------
results <- merge(ranks[, c("node", "rank", "rank_75", "out_weight", "in_weight", "moves")],
                 bs[, c("node", "se")], by = "node")
results <- results[order(results$rank, decreasing = TRUE), ]
# write.csv(results, "springrank_results.csv", row.names = FALSE)
#
# Register data: employer-level results may count as microdata. Check your
# data provider's output rules (e.g. minimum cell sizes) before exporting
# anything from the secure environment.
