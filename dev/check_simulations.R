# dev/check_simulations.R — checks for the Monte Carlo layer:
#   run_simulations(), summarise_sims(), and the operating characteristics of Z1
# Run from the project root with:  source("dev/check_simulations.R")

source("R/engine.R")

# ---- 0. Settings ------------------------------------------------------------
n     <- 200
n0    <- 6
M     <- 2000
alpha <- 0.05
se0   <- sqrt(alpha * (1 - alpha) / M)   # MC SE of a rejection rate if the true size is 5%

# Run one scenario with its own seed, so results don't depend on the order of scenarios
run_scenario <- function(theta_A, theta_B, seed) {
  set.seed(seed)
  res <- run_simulations(theta_A, theta_B, n, n0, M)
  list(res = res, summary = summarise_sims(res))
}

# ---- 1. Output shape --------------------------------------------------------
set.seed(1)
res_small <- run_simulations(0.7, 0.4, n, n0, M = 20)
stopifnot(
  is.data.frame(res_small),
  nrow(res_small) == 20,
  identical(names(res_small), c("prop_A", "z", "reject")),
  is.logical(res_small$reject),
  nrow(summarise_sims(res_small)) == 1
)

# ---- 2. Reproducibility -----------------------------------------------------
set.seed(42); r1 <- run_simulations(0.7, 0.4, n, n0, M = 50)
set.seed(42); r2 <- run_simulations(0.7, 0.4, n, n0, M = 50)
stopifnot(identical(r1, r2))

# ---- 3. Type I error: theta_A = theta_B = 0.4 -------------------------------
null <- run_scenario(0.4, 0.4, seed = 101)

# Diagnostic plot first, so it is available if the check below fails
hist(null$res$z, breaks = 50, freq = FALSE,
     main = "Z1 under H0 (theta_A = theta_B = 0.4)", xlab = "Z1")
curve(dnorm(x), add = TRUE, col = "red", lwd = 2)
abline(v = qnorm(1 - alpha), lty = 2)

size <- null$summary$rej_rate
if (abs(size - alpha) > 3 * se0) {
  stop(sprintf("Type I error = %.4f, outside 0.05 +/- %.4f. Check the histogram before changing code.",
               size, 3 * se0))
}

# ---- 4. Power: theta_B = 0.4, theta_A = 0.5 and 0.6 -------------------------
alt05 <- run_scenario(0.5, 0.4, seed = 102)
alt06 <- run_scenario(0.6, 0.4, seed = 103)
pow05 <- alt05$summary$rej_rate
pow06 <- alt06$summary$rej_rate
stopifnot(
  pow05 > alpha + 3 * se0,     # clearly above the nominal level
  pow06 > pow05                # larger effect, more power
)

# ---- 5. Allocation: theta_A = 0.7, theta_B = 0.4 ----------------------------
alloc <- run_scenario(0.7, 0.4, seed = 104)
target <- R_A(0.7, 0.4)
# At n = 200 the mean sits slightly below the limit, because early allocations
# use noisy estimates; 0.03 allows for that finite-sample gap
stopifnot(abs(alloc$summary$mean_prop_A - target) < 0.03)

# ---- 5b. inferior_count(): hand-computed cases -------------------------------
# n = 200, n0 = 6, so 188 patients are allocated adaptively
stopifnot(
  isTRUE(all.equal(inferior_count(0.7, 0.4, 200, 6, 0.67), 6 + 188 * 0.33)),  # B inferior
  isTRUE(all.equal(inferior_count(0.4, 0.7, 200, 6, 0.33), 6 + 188 * 0.33)),  # A inferior
  is.na(inferior_count(0.4, 0.4, 200, 6, 0.50))                               # no inferior arm
)

# ---- 6. Report --------------------------------------------------------------
report <- rbind(
  cbind(scenario = "H0: 0.4 vs 0.4", null$summary),
  cbind(scenario = "H1: 0.5 vs 0.4", alt05$summary),
  cbind(scenario = "H1: 0.6 vs 0.4", alt06$summary),
  cbind(scenario = "H1: 0.7 vs 0.4", alloc$summary)
)
print(report, digits = 3)
cat(sprintf("Target R_A(0.7, 0.4) = %.3f\n", target))

cat("All simulation checks passed.\n")