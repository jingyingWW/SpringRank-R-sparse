# SpringRank for employer-to-employer moves: empirical workflow
# Input: a flow matrix of moves between employers. Data below are simulated.
# Details (beta, standard errors, alpha): springrank_reference.R


# ---- 1. Setup ---------------------------------------------------------------
# Loads the functions (needs only the Matrix package).
source("standalone/springrank_functions.R")   # or: library(springrank)
set.seed(2026)


# ---- 2. Data ----------------------------------------------------------------
# Creates `flows`, rows = origin, columns = destination, cell = number of moves.
# Own data: replace this block; use employer ids as row/column names, t(flows) if reversed.
n_firms <- 2000
quality <- rnorm(n_firms)                                    # true employer quality
size    <- rexp(n_firms)^2
firms   <- data.frame(employer  = sprintf("F%05d", seq_len(n_firms)),
                      mean_wage = 30000 + 4000 * quality + rnorm(n_firms, 0, 4000))
o <- sample(n_firms, 160000, replace = TRUE, prob = size)
d <- sample(n_firms, 160000, replace = TRUE, prob = size)
happens <- o != d & runif(160000) < 0.10 * plogis(2 * (quality[d] - quality[o]))
flows <- Matrix::sparseMatrix(i = o[happens], j = d[happens], x = 1,
                              dims = c(n_firms, n_firms),
                              dimnames = list(firms$employer, firms$employer))

sum(flows) - sum(Matrix::diag(flows))
# Read: number of moves between employers (stayers on the diagonal are ignored).


# ---- 3. Fit ------------------------------------------------------------------
# Ranks employers; a move counts as a vote for the destination over the origin.
fit <- springrank_moves(flows, alpha = 1)
fit
# Read: "converged = TRUE" means the fit worked; top 5 = highest-ranked employers.


# ---- 4. Ranking table --------------------------------------------------------
# One row per employer with its rank and number of moves.
ranks <- as.data.frame(fit)
names(ranks) <- c("employer", "rank", "hires", "departures")
ranks$moves  <- ranks$hires + ranks$departures
well_observed <- ranks$employer[ranks$moves >= 10]
head(ranks)
length(well_observed)
# Read: higher rank = more attractive; only differences matter, not the 0 point.
# Employers with few moves sit near 0 by construction: interpret only those with >= 10.


# ---- 5. Is there a hierarchy, and how strong? -------------------------------
# Compares real moves with 200 networks where each move's direction is random.
tst <- sr_test(fit, n_null = 200, seed = 1)            # use 1000 for a paper
round(c(up = tst$up_share, up_random = mean(tst$up_share_null), p = tst$p_value), 3)
# Read: up = share of moves to a higher-ranked employer; up_random = same share by chance.
# The gap up - up_random is the strength; p < 0.05 means the hierarchy is real.


# ---- 6. How well does the ranking predict moves? ----------------------------
# Expected share of move directions the ranking predicts correctly.
accuracy <- attr(sr_beta(fit), "sigma_a")
round(accuracy, 3)
# Read: 0.5 = no better than a coin flip, 1 = every move predicted correctly.


# ---- 7. Does the ranking mean anything? -------------------------------------
# Correlates the rank with an outside measure (here mean wage).
check <- merge(ranks[ranks$employer %in% well_observed, ], firms, by = "employer")
round(cor(check$rank, check$mean_wage, method = "spearman"), 2)
# Read: positive = people move towards better-paying employers; near 0 = rank is unrelated.


# ---- 8. Where in the hierarchy do moves go up? ------------------------------
# Share of moves going up, by the origin employer's rank fifth (1 = bottom).
cells <- Matrix::summary(methods::as(flows, "generalMatrix"))
cells <- cells[cells$i != cells$j, ]
up    <- fit$ranks[cells$j] > fit$ranks[cells$i]
fifth <- cut(fit$ranks[cells$i], quantile(fit$ranks[well_observed], 0:5 / 5),
             labels = 1:5, include.lowest = TRUE)
round(tapply(cells$x * up, fifth, sum) / tapply(cells$x, fifth, sum), 2)
# Read: near 1 at the bottom (little room to fall); lower at the top (little room to rise).


# ---- 9. Report and save --------------------------------------------------------
# Writes the two key results as sentences, ready for a paper.
cat(sprintf("%.0f%% of moves go to a higher-ranked employer (%.0f%% expected by chance, p %s).\n",
            100 * tst$up_share, 100 * mean(tst$up_share_null),
            if (tst$p_value * (n_draws <- length(tst$up_share_null)) < 1) sprintf("< %g", 1 / n_draws)
            else sprintf("= %.3f", tst$p_value)))
cat(sprintf("The ranking predicts the direction of %.0f%% of moves.\n", 100 * accuracy))
saveRDS(list(ranks = ranks, test = tst, accuracy = accuracy), "springrank_results.rds")
# Read back with readRDS("springrank_results.rds").
# Check your data provider's output rules before exporting employer-level results.
