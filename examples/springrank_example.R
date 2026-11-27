# =============================================================================
# SpringRank for employer-to-employer moves: the empirical workflow
# =============================================================================
#
#   1. Load the functions
#   2. The data: a flow matrix of moves between employers
#   3. Rank the employers
#   4. The ranking table
#   5. Is there a hierarchy, and how strong is it?   -> share of moves going up
#   6. How well does the ranking predict moves?       -> prediction accuracy
#   7. Does the ranking mean anything?                -> compare with wages
#   8. Where in the hierarchy do moves go up?
#   9. Save the results
#
# The data are SIMULATED, with a known employer "quality", so you can see that
# the method recovers it. For your own data, replace the part marked
# [simulation only] with your flow matrix.
#
# Technical details (beta, probabilities for pairs of employers, standard
# errors, the choice of alpha) are in springrank_reference.R.
# Runs in a few seconds and needs only the Matrix package (ships with R).
# =============================================================================


# ---- 1. Load the functions --------------------------------------------------
source("standalone/springrank_functions.R")   # adjust the path; or library(springrank)
set.seed(2026)


# ---- 2. The data: a flow matrix ------------------------------------------------
# flows[i, j] = number of moves FROM employer i (row) TO employer j (column),
# with employer ids as row and column names (the same ids in the same order).
# A base matrix or, for many employers, a sparse matrix from the Matrix
# package. Stayers on the diagonal may be included; they are ignored.
# If your matrix has destinations in the rows, use t(flows).

# [simulation only] 2,000 employers of unequal size with a latent quality and a
# mean wage that partly reflects it. 160,000 potential moves, of which those to
# a better employer are more likely to happen.
n_firms <- 2000
quality <- rnorm(n_firms)
size    <- rexp(n_firms)^2
firms <- data.frame(employer  = sprintf("F%05d", seq_len(n_firms)),
                    mean_wage = 30000 + 4000 * quality + rnorm(n_firms, 0, 4000))
o <- sample(n_firms, 160000, replace = TRUE, prob = size)
d <- sample(n_firms, 160000, replace = TRUE, prob = size)
happens <- o != d & runif(160000) < 0.10 * plogis(2 * (quality[d] - quality[o]))
flows <- Matrix::sparseMatrix(i = o[happens], j = d[happens], x = 1,
                              dims = c(n_firms, n_firms),
                              dimnames = list(firms$employer, firms$employer))
# [end simulation only]

sum(flows) - sum(Matrix::diag(flows))     # number of moves between employers


# ---- 3. Rank the employers ---------------------------------------------------
# A move is read as revealed preference: the destination ranks above the
# origin. alpha = 1 keeps employers with few moves close to 0 instead of giving
# them extreme ranks (see springrank_reference.R for this choice).
fit <- springrank_moves(flows, alpha = 1)
fit                                   # check: converged = TRUE


# ---- 4. The ranking table -----------------------------------------------------
ranks <- as.data.frame(fit)
names(ranks) <- c("employer", "rank", "hires", "departures")
ranks$moves <- ranks$hires + ranks$departures
head(ranks)
# rank: higher = more attractive. Only differences matter; 0 is not "average"
# but the anchor that employers with little data are pulled towards.
# Employers without any move get rank 0 and carry no information.
# Interpret only employers with enough moves, e.g. at least 10:
well_observed <- ranks$employer[ranks$moves >= 10]
length(well_observed)


# ---- 5. Is there a hierarchy, and how strong is it? -------------------------
# Compare the real moves with networks in which the direction of each move is
# random, keeping how many moves there are between each pair of employers.
# Use 1,000 draws for a paper; 200 is enough to try things out.
tst <- sr_test(fit, n_null = 200, seed = 1)
up_observed <- tst$up_share                 # share of moves to a higher-ranked employer
up_random   <- mean(tst$up_share_null)      # the same if directions were random
round(c(observed = up_observed, random = up_random, p_value = tst$p_value), 3)
# The random baseline is above 50% because the ranking is fitted to the same
# moves; compare with it, not with 50%.
# The smallest possible p-value is 1 / (draws + 1), here 1/201 = 0.005: if you
# get that, report "p < 0.005". With register data the p-value will almost
# always be at that minimum; it shows the hierarchy is not an artefact. The
# finding is the gap between the two shares. In words:
draws <- length(tst$up_share_null)
p_text <- if (tst$p_value <= 1 / (draws + 1)) sprintf("p < %g", 1 / draws) else
  sprintf("p = %.3f", tst$p_value)
cat(sprintf(paste0("%.0f%% of job-to-job moves go to a higher-ranked employer, compared with ",
                   "%.0f%% if the direction of moves were random (%s, %d randomisations).\n"),
            100 * up_observed, 100 * up_random, p_text, draws))


# ---- 6. How well does the ranking predict moves? ----------------------------
accuracy <- attr(sr_beta(fit), "sigma_a")
round(accuracy, 3)
# Expected share of move directions predicted correctly (0.5 = coin flip,
# 1 = perfect). Unlike the share in step 5 it gives less credit for employers
# with almost equal ranks. It is measured on the same moves the ranking was
# fitted to, so it is somewhat optimistic.
cat(sprintf("The ranking predicts the direction of %.0f%% of moves.\n", 100 * accuracy))


# ---- 7. Does the ranking mean anything? -------------------------------------
# A ranking built only from moves should relate to things it was not built
# from. Here: the employer's mean wage (in register data e.g. from the earnings
# register). Other candidates: size, growth, survival, sector.
check <- merge(ranks[ranks$employer %in% well_observed, ], firms, by = "employer")
round(cor(check$rank, check$mean_wage, method = "spearman"), 2)
# A clear positive correlation: workers move towards better-paying employers.
# A rank that relates to nothing outside the move data would be hard to interpret.


# ---- 8. Where in the hierarchy do moves go up? ------------------------------
# Every non-zero cell of the matrix is an origin-destination pair with a count.
cells <- Matrix::summary(methods::as(flows, "generalMatrix"))
cells <- cells[cells$i != cells$j, ]
cells$rank_gain <- fit$ranks[cells$j] - fit$ranks[cells$i]     # destination - origin
cells$origin_fifth <- cut(fit$ranks[cells$i],
                          quantile(fit$ranks[well_observed], 0:5 / 5),
                          labels = paste("fifth", 1:5), include.lowest = TRUE)
# Share of moves going up, by the origin employer's position (fifth 1 = bottom).
# Moves from employers outside the range of well-observed ranks are NA and dropped.
up_by_origin <- tapply(cells$x * (cells$rank_gain > 0), cells$origin_fifth, sum) /
                tapply(cells$x, cells$origin_fifth, sum)
round(up_by_origin, 2)
# Moves from the bottom almost always go up; from the top, there is little room
# left, so more moves go down. This is the "ladder" seen from each rung.
#
# With person-level move data (one row per move, with the person's
# characteristics) you can go further and ask WHO moves up:
#   moves$rank_gain <- fit$ranks[moves$destination] - fit$ranks[moves$origin]
#   lm(rank_gain ~ gender + education + age, data = moves)


# ---- 9. Save the results ------------------------------------------------------
# write.csv(ranks, "employer_ranks.csv", row.names = FALSE)
# Register data: employer-level results may count as microdata. Check your data
# provider's output rules (e.g. minimum cell sizes) before exporting anything.
