# Minimal stand-in for the input matrix
example_matrix <- matrix(c(1, 0.3, 0.5,
                           0.3, 1, 0.2,
                           0.5, 0.2, 1), nrow = 3, ncol = 3)


#### Tests for matrix_regression() ----

test_that("matrix_regression() returns a list with expected elements and types", {
  res <- matrix_regression(mat = example_matrix, dep_ind = 1, pred_ind = c(2, 3))

  expect_type(res, "list")
  expect_named(res, c("beta", "resid_var"))
  expect_true(is.matrix(res$beta))
  expect_length(res$beta, 2)
  expect_true(is.numeric(res$resid_var))
  expect_length(res$resid_var, 1)
})

test_that("matrix_regression() computes regression weights and residual variance", {
  res <- matrix_regression(mat = example_matrix, dep_ind = 1, pred_ind = c(2, 3))

  # Normal equations: beta = R_xx^-1 r_xy, residual variance = 1 - r_xy' beta
  r_xx <- example_matrix[2:3, 2:3]
  r_xy <- example_matrix[2:3, 1]
  beta <- solve(r_xx, r_xy)

  expect_equal(as.vector(res$beta), beta)
  expect_equal(res$resid_var, 1 - sum(r_xy * beta))

  # With a single predictor, beta is the correlation
  res_single <- matrix_regression(mat = example_matrix, dep_ind = 1, pred_ind = 2)
  expect_equal(as.vector(res_single$beta), 0.3)
  expect_equal(res_single$resid_var, 1 - 0.3^2)
})

test_that("matrix_regression() with no predictors returns variance of dependent variable", {
  res <- matrix_regression(mat = example_matrix, dep_ind = 2, pred_ind = integer(0))
  expect_null(res$beta)
  expect_equal(res$resid_var, example_matrix[2, 2])

  res_null <- matrix_regression(mat = example_matrix, dep_ind = 1, pred_ind = NULL)
  expect_null(res_null$beta)
  expect_length(res_null$resid_var, 1)
})

test_that("errors in matrix_regression() work", {
  expect_error(
    matrix_regression(mat = example_matrix, dep_ind = c(1, 2), pred_ind = 3),
    "dep_ind must have exactly one index as the function supports only a single dependent variable.",
    fixed = TRUE
  )

  expect_error(
    matrix_regression(mat = example_matrix, dep_ind = integer(0), pred_ind = 1),
    "dep_ind must have exactly one index as the function supports only a single dependent variable.",
    fixed = TRUE
  )
})
