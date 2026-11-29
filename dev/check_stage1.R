# dev/check_stage1.R — checks for the stage-1 (period-1) design:
#   R_A(), simulate_stage1(), z_stat_stage1()
# Run from the project root with:  source("dev/check_stage1.R")

source("R/engine.R")

# ---- 0. Settings ------------------------------------------------------------
theta_A <- 0.7
theta_B <- 0.4
n       <- 5000
n0      <- 6
set.seed(1)

burn <- seq_len(2 * n0)                     # indices of the burn-in patients
target <- R_A(theta_A, theta_B)             # limiting allocation to A

# ---- 1. R_A(): algebra ------------------------------------------------------
stopifnot(
  isTRUE(all.equal(R_A(0.7, 0.4), 1.12 / 1.64)),        # = 0.6829...
  isTRUE(all.equal(R_A(0.5, 0.5), 0.5)),                # equal arms -> 1/2
  isTRUE(all.equal(R_A(0.7, 0.4) + R_A(0.4, 0.7), 1))   # symmetry
)

# ---- 2. R_A(): against a direct simulation of P(XA < XB) + P(XA = XB)/2 -----
M  <- 1e6
XA <- rgeom(M, theta_A) + 1L
XB <- rgeom(M, theta_B) + 1L
R_mc <- mean(XA < XB) + 0.5 * mean(XA == XB)
# each term takes values in {0, 1/2, 1}, so its variance is at most 1/4
stopifnot(abs(R_mc - target) < 4 * sqrt(0.25 / M))

# ---- 2b. z_stat_stage1(): hand-computed cases -------------------------------
d_toy <- data.frame(treatment = c("A", "A", "B", "B"),
                    response  = c(1, 1, 2, 2))
# theta0 = 4/6, numerator = 1, denominator = 4 / (3 * sqrt(3)), so Z = 3 * sqrt(3) / 4
stopifnot(isTRUE(all.equal(z_stat_stage1(d_toy), 3 * sqrt(3) / 4)))   # = 1.299...

d_ones <- data.frame(treatment = c("A", "A", "B", "B"),
                     response  = c(1, 1, 1, 1))
stopifnot(z_stat_stage1(d_ones) == 0)                                  # all responses 1

# ---- 3. One long trial under the alternative --------------------------------
sim <- simulate_stage1(theta_A, theta_B, n, n0)
print(head(sim, 2 * n0 + 2))

# Burn-in structure
stopifnot(
  all(sim$treatment[seq_len(n0)] == "A"),
  all(sim$treatment[n0 + seq_len(n0)] == "B"),
  all(sim$prob_A[seq_len(n0)] == 1),
  all(sim$prob_A[n0 + seq_len(n0)] == 0),
  all(is.na(sim$theta_hat_A[burn])),
  !anyNA(sim$prob_A[-burn])
)

isA <- sim$treatment == "A"
nA  <- sum(isA)
nB  <- sum(!isA)

# Nature: responses on each arm are Geo(theta), mean 1/theta, var (1-theta)/theta^2
mA <- mean(sim$response[isA])
mB <- mean(sim$response[!isA])
stopifnot(
  abs(mA - 1 / theta_A) < 4 * sqrt((1 - theta_A) / theta_A^2 / nA),
  abs(mB - 1 / theta_B) < 4 * sqrt((1 - theta_B) / theta_B^2 / nB)
)

# Trialist: final MLEs within 4 delta-method SEs of the truth
stopifnot(
  abs(sim$theta_hat_A[n] - theta_A) < 4 * sqrt(theta_A^2 * (1 - theta_A) / nA),
  abs(sim$theta_hat_B[n] - theta_B) < 4 * sqrt(theta_B^2 * (1 - theta_B) / nB)
)

# Allocation: what patients actually received, after the burn-in.
# The variance of an adaptive allocation proportion exceeds the binomial one,
# so this tolerance is a fixed 0.05 rather than a binomial SE.
alloc <- mean(sim$treatment[-burn] == "A")
stopifnot(abs(alloc - target) < 0.05)

# Test: with n = 5000 and theta_A - theta_B = 0.3, Z1 should be far above 1.645
# (its rough expected size here is about 28)
z_alt <- z_stat_stage1(sim)
stopifnot(z_alt > 10)

cat(sprintf("Alternative: alloc to A = %.3f (target %.3f), theta_hat_A = %.3f, theta_hat_B = %.3f, Z1 = %.2f\n",
            alloc, target, sim$theta_hat_A[n], sim$theta_hat_B[n], z_alt))

# ---- 4. One long trial under the null ---------------------------------------
sim0   <- simulate_stage1(0.4, 0.4, n, n0)
alloc0 <- mean(sim0$treatment[-burn] == "A")
stopifnot(abs(alloc0 - 0.5) < 0.05)

# Test: under H0, Z1 is approximately N(0, 1), so |Z1| < 4 almost surely
z_null <- z_stat_stage1(sim0)
stopifnot(abs(z_null) < 4)

cat(sprintf("Null: alloc to A = %.3f (target 0.500), Z1 = %.2f\n", alloc0, z_null))

# ---- 5. Input validation ----------------------------------------------------
expect_error <- function(expr) {
  failed <- tryCatch({ expr; FALSE }, error = function(e) TRUE)
  if (!failed) stop("Expected an error, but none was raised")
}
expect_error(simulate_stage1(0.7, 0.4, 10, 6))     # n <= 2 * n0
expect_error(simulate_stage1(1.2, 0.4, 100, 6))    # theta_A > 1
expect_error(simulate_stage1(0.7, 0, 100, 6))      # theta_B = 0
expect_error(simulate_stage1(0.7, 0.4, 100, 0))    # n0 = 0

# ---- 6. Plots (visual check) ------------------------------------------------
par(mfrow = c(1, 2))
plot(sim$patient, sim$prob_A, type = "l", ylim = c(0, 1),
     xlab = "Patient", ylab = "P(allocate A)",
     main = sprintf("theta_A = %.1f, theta_B = %.1f", theta_A, theta_B))
abline(h = target, lty = 2, col = "red")
plot(sim0$patient, sim0$prob_A, type = "l", ylim = c(0, 1),
     xlab = "Patient", ylab = "P(allocate A)", main = "Null: theta_A = theta_B = 0.4")
abline(h = 0.5, lty = 2, col = "red")
par(mfrow = c(1, 1))

cat("All stage-1 checks passed.\n")
