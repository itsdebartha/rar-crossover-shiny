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

z_stat_stage1 <- function(d) {
	n <- nrow(d)
	thetahat_0 <- n / sum(d$response)
	XAbar <- mean(d$response[d$treatment == 'A'])
	XBbar <- mean(d$response[d$treatment == 'B'])
	if(sum(d$response) == n) {
		Z1 <- 0
	} else {
		Z1 <- sqrt(n) * ((1 / XAbar) - (1 / XBbar)) / (2 * thetahat_0 * sqrt(1 - thetahat_0))
	}
	Z1
}

run_simulations <- function(theta_A, theta_B, n, n0, M, progress = NULL) {
	MC <- function(m) {
		sim <- simulate_stage1(theta_A, theta_B, n, n0)
		prop_A <- mean(sim[(2 * n0 + 1) : n, ]$treatment == 'A')
		z <- z_stat_stage1(sim)
		if(!is.null(progress) && m %% 50 == 0) {
			progress(50 / M)
		}
		c(prop_A = prop_A, z = z)
	}
	out <- vapply(seq_len(M), MC, FUN.VALUE = c(prop_A = 0, z = 0))

	res <- as.data.frame(t(out))
	res$reject <- (res$z > qnorm(0.95))
	res
}

summarise_sims <- function(res) {
	M <- nrow(res)
	mean_prop_A <- mean(res$prop_A); sd_prop_A <- sd(res$prop_A)
	rej_rate <- mean(res$reject)
	mc_se <- sqrt(rej_rate * (1 - rej_rate) / M)
	data.frame(M, mean_prop_A, sd_prop_A, rej_rate, mc_se)
}

inferior_count <- function(theta_A, theta_B, n, n0, mean_prop_A) {
	n_adapt <- n - 2 * n0
	if(theta_A > theta_B) {
		n0 + n_adapt * (1 - mean_prop_A)
	} else if(theta_A < theta_B) {
		n0 + n_adapt * mean_prop_A
	} else {
		NA
	}
}