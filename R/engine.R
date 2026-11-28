R_A <- function(theta_A, theta_B) {
	(2 * theta_A - theta_A * theta_B) / (2 * (theta_A + theta_B - theta_A * theta_B))
}

simulate_stage1 <- function(theta_A, theta_B, n, n0) {
	#sanity checks
	stopifnot(theta_A > 0, theta_A <= 1, theta_B > 0, theta_B <= 1, n > 2 * n0, n0 >= 1)

	#define the types
	treatment <- character(n)
	response <- integer(n)
	theta_hat_A <- numeric(n)
	theta_hat_B <- numeric(n)
	prob_A <- numeric(n)

	#initialise
	treatment[1 : n0] <- 'A'
	treatment[(n0 + 1) : (2 * n0)] <- 'B'
	response[1 : n0] <- rgeom(n0, theta_A) + 1L
	response[(n0 + 1) : (2 * n0)] <- rgeom(n0, theta_B) + 1L
	theta_hat_A[1 : (2 * n0)] <- NA
	theta_hat_B[1 : (2 * n0)] <- NA
	prob_A[1 : (2 * n0)] <- c(rep(1, n0), rep(0, n0))
	rand_vec <- c(rep(NA, 2 * n0), runif(n - 2 * n0))

	nA <- n0; nB <- n0
	sA <- sum(response[1 : n0]); sB <- sum(response[(n0 + 1) : (2 * n0)])

	#simulations
	for(i in seq(2 * n0 + 1, n)) {
		theta_hat_A[i] <- nA / sA; theta_hat_B[i] <- nB / sB
		prob_A[i] <- R_A(theta_hat_A[i], theta_hat_B[i])
		if(prob_A[i] >= rand_vec[i]) {
			treatment[i] <- 'A'
			response[i] <- rgeom(1, theta_A) + 1L
			nA <- nA + 1; sA <- sA + response[i]
		} else {
			treatment[i] <- 'B'
			response[i] <- rgeom(1, theta_B) + 1L
			nB <- nB + 1; sB <- sB + response[i]
		}
	}
	data.frame(patient = seq_len(n), treatment, response, theta_hat_A, theta_hat_B, prob_A)
}