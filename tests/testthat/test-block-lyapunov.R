test_that("squared Smith agrees with the small Kronecker reference", {
  A <- matrix(c(0.7, 0, 1.2, 0.4), 2L, 2L)
  Q <- matrix(c(1, 0.3, 0.3, 0.5), 2L, 2L)
  n <- nrow(A)
  expected <- matrix(
    solve(diag(n * n) - kronecker(A, A), as.vector(Q)), n, n
  )
  result <- initialise_full_state(A, Q)
  expect_equal(result$F_0, numeric(n))
  expect_equal(result$P_0, expected, tolerance = 1e-10)
  expect_equal(result$P_0, t(result$P_0), tolerance = 1e-12)
  expect_equal(result$P_0, A %*% result$P_0 %*% t(A) + Q,
               tolerance = 1e-10)
})

test_that("squared Smith handles persistent scalar dynamics", {
  rho <- 0.999999
  Q <- matrix(0.5, 1L, 1L)
  P <- initialise_full_state(matrix(rho, 1L, 1L), Q)$P_0
  expect_equal(P, Q / (1 - rho^2), tolerance = 1e-8)
})

test_that("squared Smith handles zero innovations and nilpotent dynamics", {
  A <- matrix(c(0, 1, 0, 0), 2L, 2L)
  zero <- matrix(0, 2L, 2L)
  expect_equal(initialise_full_state(A, zero)$P_0, zero)
  Q <- diag(c(1, 0))
  expect_equal(initialise_full_state(A, Q)$P_0,
               Q + A %*% Q %*% t(A))
})

test_that("initialisation rejects nonstationary or malformed inputs", {
  expect_error(initialise_full_state(matrix(1, 1L, 1L), diag(1)),
               "not sufficiently stationary")
  expect_error(initialise_full_state(matrix(1.1, 1L, 1L), diag(1)),
               "not sufficiently stationary")
  expect_error(initialise_full_state(matrix(0, 0L, 0L), matrix(0, 0L, 0L)),
               "finite square matrix")
  expect_error(initialise_full_state(diag(0.5, 2), matrix(1, 1L, 1L)),
               "finite covariance matrix")
  expect_error(initialise_full_state(diag(0.5, 2), matrix(c(1, 0, 1, 1), 2)),
               "symmetric")
  expect_error(initialise_full_state(diag(0.5, 2), diag(2), tolerance = 0),
               "positive finite scalar")
})

test_that("squared Smith initialises 157 states with singular innovation covariance", {
  # Synthetic mixed-frequency-style layout: 24 five-state AR(1)
  # companions plus 37 one-state AR(1) components.
  n <- 157L
  A <- Q <- expected <- matrix(0, n, n)
  for (j in seq_len(24L)) {
    idx <- (j - 1L) * 5L + seq_len(5L)
    rho <- 0.2 + j / 40
    A[idx[1L], idx[1L]] <- rho
    A[idx[-1L], idx[-5L]] <- diag(4L)
    Q[idx[1L], idx[1L]] <- 1
    expected[idx, idx] <- toeplitz(rho^(0:4)) / (1 - rho^2)
  }
  idx <- 121:157
  A[cbind(idx, idx)] <- 0.8
  Q[cbind(idx, idx)] <- 0.5
  expected[cbind(idx, idx)] <- 0.5 / (1 - 0.8^2)
  result <- initialise_full_state(A, Q)
  P <- result$P_0
  expect_identical(dim(P), c(n, n))
  expect_equal(result$F_0, numeric(n))
  expect_equal(P, expected, tolerance = 1e-10)
  expect_equal(P, t(P), tolerance = 1e-12)
  expect_equal(P, A %*% P %*% t(A) + Q, tolerance = 1e-10)
  expect_true(min(eigen(P, symmetric = TRUE, only.values = TRUE)$values) >= -1e-10)
})
