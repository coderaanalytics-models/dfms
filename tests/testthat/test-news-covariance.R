news_kfs_augmented_reference <- function(X, state, k) {
	d <- ncol(state$C)
	aug_dim <- d * (k + 1L)
	idx <- seq_len(d)

	A <- matrix(0, aug_dim, aug_dim)
	A[idx, idx] <- state$A

	C <- cbind(state$C, matrix(0, nrow(state$C), d * k))

	Q <- matrix(0, aug_dim, aug_dim)
	Q[idx, idx] <- state$Q

	R <- state$R

	F_0 <- c(state$F_0, rep(0, d * k))

	P_0 <- matrix(0, aug_dim, aug_dim)
	P_0[idx, idx] <- state$P_0

	if(k > 0L) {
		lag_idx <- (d + 1L):aug_dim

		A[lag_idx, seq_len(d * k)] <- diag(d * k)
		diag(P_0)[lag_idx] <- 1e-8

		# Regularisation used by the previous augmented smoother
		diag(Q)[diag(Q) == 0] <- 1e-8
	}

	kfs_res <- SKFS(X, A, C, Q, R, F_0, P_0, FALSE)

	list(
		X_sm = tcrossprod(
			kfs_res$F_smooth[, idx, drop = FALSE],
			state$C
		),
		P = kfs_res$P_smooth,
		kfs = kfs_res,
		C = state$C,
		R = state$R,
		state_dim = d
	)
}


test_that("cross-period covariance matches lag-one smoother covariance", {
	set.seed(123)

	X <- matrix(rnorm(100), nrow = 50)

	A <- matrix(
		c(0.7, 0.1,
			0.2, 0.5),
		nrow = 2,
		byrow = TRUE
	)

	C <- matrix(
		c(1, 0.3,
			0.2, 1),
		nrow = 2,
		byrow = TRUE
	)

	Q <- diag(c(0.2, 0.3))
	R <- diag(c(0.1, 0.2))

	X[45:50, 1] <- NA_real_
	X[48:50, 2] <- NA_real_

	kfs <- SKFS(
		X, A, C, Q, R,
		c(0, 0),
		diag(2),
		FALSE
	)

	for(t in 2:nrow(X)) {
		expect_equal(
			dfm_news_cross_cov(kfs, A, t, t - 1L),
			kfs$PPm_smooth[, , t],
			tolerance = 1e-10
		)
	}
})


test_that("cross-period covariance matches augmented smoother", {
	set.seed(456)

	X <- matrix(rnorm(100), nrow = 50)

	state <- list(
		A = matrix(
			c(0.7, 0.1,
				0.2, 0.5),
			nrow = 2,
			byrow = TRUE
		),
		C = matrix(
			c(1, 0.3,
				0.2, 1),
			nrow = 2,
			byrow = TRUE
		),
		Q = diag(c(0.2, 0.3)),
		R = diag(c(0.1, 0.2)),
		F_0 = c(0, 0),
		P_0 = diag(2)
	)

	X[40:50, 1] <- NA_real_
	X[45:50, 2] <- NA_real_

	kfs <- SKFS(
		X,
		state$A,
		state$C,
		state$Q,
		state$R,
		state$F_0,
		state$P_0,
		FALSE
	)

	d <- nrow(state$A)
	k <- 6L

	augmented <- news_kfs_augmented_reference(X, state, k)

	for(t in 10:50) {
		for(h in 0:k) {
			s <- t - h
			idx <- (h * d + 1L):(h * d + d)

			reference <- augmented$P[
				seq_len(d), idx, t
			]

			actual <- dfm_news_cross_cov(
				kfs, state$A, t, s
			)

			expect_equal(
				actual,
				reference,
				tolerance = 1e-7
			)

			expect_equal(
				dfm_news_cross_cov(kfs, state$A, s, t),
				t(reference),
				tolerance = 1e-7
			)
		}
	}
})
