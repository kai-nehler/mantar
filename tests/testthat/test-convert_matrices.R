#### Tests for inv_to_net() ----

test_that("inv_to_net() returns symmetric matrix with zero diagonal", {
  theta <- matrix(c(
    1,  0.3, -0.2,
    0.3, 1,   0.1,
    -0.2, 0.1, 1
  ), nrow = 3, byrow = TRUE)

  net <- inv_to_net(theta)

  expect_true(is.matrix(net) || methods::is(net, "Matrix"))
  expect_equal(dim(net), dim(theta))
  expect_true(all(diag(net) == 0))
  expect_true(all(abs(net - t(net)) < 1e-10))
})

test_that("inv_to_net() computes partial correlations from the precision matrix", {
  theta <- matrix(c(2, -0.5, -0.5, 1), nrow = 2)
  net <- inv_to_net(theta)

  # Partial correlation: -theta[i, j] / sqrt(theta[i, i] * theta[j, j])
  expect_equal(net[1, 2], 0.5 / sqrt(2 * 1))
})

#### Tests for transform_inverse() ----

test_that("transform_inverse() returns identity for identity inverse covariance", {
  res <- transform_inverse(diag(3))

  expect_true(is.matrix(res))
  expect_equal(res, diag(3))
})

test_that("transform_inverse() preserves dimensions and symmetry", {
  inv_cov <- matrix(c(
    2, 0.5, 0.1,
    0.5, 1, 0.3,
    0.1, 0.3, 0.7
  ), nrow = 3, byrow = TRUE)

  res <- transform_inverse(inv_cov)

  expect_equal(dim(res), dim(inv_cov))
  expect_true(all(abs(res - t(res)) < 1e-10))
})


#### Tests for cor_to_cov() ----

test_that("cor_to_cov() scales a correlation matrix by the standard deviations", {
  cor_mat <- matrix(c(1, 0.5, 0.5, 1), nrow = 2)
  res <- cor_to_cov(cor_mat, sds = c(2, 3))

  expect_equal(res, matrix(c(4, 3, 3, 9), nrow = 2))
  expect_equal(stats::cov2cor(res), cor_mat)
})


#### Tests for calculate_pdc() ----

test_that("calculate_pdc() computes partial directed correlations", {
  # Rows of beta are outcomes, columns are predictors
  beta <- matrix(c(0.4, 0.2, 0, 0.3), nrow = 2)
  sigma <- matrix(c(1, 0.3, 0.3, 2), nrow = 2)
  kappa <- solve(sigma)

  res <- calculate_pdc(beta, sigma, kappa)

  # Effect of node 1 on node 2: beta[2, 1] / sqrt(sigma[2, 2] * kappa[1, 1] + beta[2, 1]^2)
  expect_equal(res[1, 2], 0.2 / sqrt(sigma[2, 2] * kappa[1, 1] + 0.2^2))
  # The result is transposed: rows are predictors, columns are outcomes
  expect_equal(res[2, 1], 0)
  expect_equal(dim(res), c(2L, 2L))
})

test_that("calculate_pdc() reduces to beta / sqrt(1 + beta^2) for identity matrices", {
  beta <- matrix(c(0.5, -0.2, 0.1, 0.3), nrow = 2)
  res <- calculate_pdc(beta, diag(2), diag(2))

  expect_equal(res, t(beta / sqrt(1 + beta^2)))
})


