#### Tests for reg_calculate_sample_size() ----

test_that("reg_calculate_sample_size() uses the number of rows for complete data", {
  expect_message(
    res <- reg_calculate_sample_size(data = mantar_dummy_full_cont),
    "No missing values in data. Sample size for each variable is equal to the number of rows in the data.",
    fixed = TRUE
  )
  expect_equal(res, rep(400, 8))
})

test_that("reg_calculate_sample_size() computes the sample size for each n_calc option", {
  # Non-missing values per variable: 3, 3 and 4
  dat <- matrix(c(1, NA, 3, 4,
                  1, 2, NA, 4,
                  1, 2, 3, 4), ncol = 3)

  expect_equal(unname(reg_calculate_sample_size(dat, n_calc = "individual")), c(3, 3, 4))
  expect_equal(reg_calculate_sample_size(dat, n_calc = "average"), rep(10 / 3, 3))
  expect_equal(reg_calculate_sample_size(dat, n_calc = "max"), rep(4, 3))
  expect_equal(reg_calculate_sample_size(dat, n_calc = "total"), rep(4, 3))
})

test_that("reg_calculate_sample_size() ignores the case of n_calc", {
  expect_equal(
    reg_calculate_sample_size(data = mantar_dummy_mis_cont, n_calc = "Total"),
    rep(400, 8)
  )
})

test_that("errors in reg_calculate_sample_size() work", {
  expect_error(
    reg_calculate_sample_size(data = mantar_dummy_mis_cont, n_calc = "abc"),
    "should be one of",
    fixed = TRUE
  )
})


#### Tests for reg_ic_calc() ----

test_that("reg_ic_calc() computes the information criteria", {
  n <- 400
  n_preds <- 2
  # Log-likelihood of a regression model with residual variance 1
  ll <- -(n / 2) * (log(1) + log(2 * pi) + 1)

  res_bic <- reg_ic_calc(resid_var = 1, n = n, n_preds = n_preds, ic_type = "bic")
  expect_type(res_bic, "double")
  expect_equal(res_bic, -2 * ll + log(n) * (n_preds + 1))

  expect_equal(
    reg_ic_calc(resid_var = 1, n = n, n_preds = n_preds, ic_type = "aic"),
    -2 * ll + 2 * (n_preds + 1)
  )

  k <- n_preds + 1
  aic <- -2 * ll + 2 * k
  expect_equal(
    reg_ic_calc(resid_var = 1, n = n, n_preds = n_preds, ic_type = "aicc"),
    aic + 2 * k * (k + 1) / (n - k - 1)
  )
})

test_that("reg_ic_calc() ignores the case of ic_type", {
  expect_equal(
    reg_ic_calc(resid_var = 1, n = 400, n_preds = 2, ic_type = "BIC"),
    reg_ic_calc(resid_var = 1, n = 400, n_preds = 2, ic_type = "bic")
  )
})

test_that("errors in reg_ic_calc() work", {
  expect_error(
    reg_ic_calc(resid_var = 1, n = 400, n_preds = 2, ic_type = "abc"),
    "should be one of",
    fixed = TRUE
  )
})


#### Tests for mat_calculate_sample_size() ----

test_that("mat_calculate_sample_size() computes the sample size for each n_calc option", {
  # Pairwise complete observations: 3, 3 and 4 on the diagonal;
  # 2 for variables 1 and 2, 3 for the other two pairs
  dat <- matrix(c(1, NA, 3, 4,
                  1, 2, NA, 4,
                  1, 2, 3, 4), ncol = 3)

  expect_equal(mat_calculate_sample_size(dat, n_calc = "average"), 18 / 6)
  expect_equal(
    mat_calculate_sample_size(dat, n_calc = "average", count_diagonal = FALSE),
    8 / 3
  )
  expect_equal(mat_calculate_sample_size(dat, n_calc = "max"), 3)
  expect_equal(mat_calculate_sample_size(dat, n_calc = "total"), 4)
})

test_that("mat_calculate_sample_size() ignores the case of n_calc", {
  expect_equal(
    mat_calculate_sample_size(data = mantar_dummy_mis_cont, n_calc = "Total"),
    400
  )
})

test_that("errors in mat_calculate_sample_size() work", {
  expect_error(
    mat_calculate_sample_size(data = mantar_dummy_mis_cont, n_calc = "abc"),
    "should be one of",
    fixed = TRUE
  )
})


#### Tests for mat_ic_calc() ----

test_that("mat_ic_calc() gives the same result for obs_based and mat_based with complete data", {
  # Standardized data, so that the model-implied mean is zero
  data <- scale(mantar_dummy_full_mix)
  n <- nrow(data)
  p <- ncol(data)
  sample_cor <- stats::cor(data)
  theta <- solve(sample_cor)

  ic_obs <- mat_ic_calc(
    data = data,
    sample_cor = sample_cor,
    theta = theta,
    mu = rep(0, p),
    n = n,
    ic_type = "bic",
    likelihood = "obs_based"
  )

  ic_mat <- mat_ic_calc(
    sample_cor = sample_cor,
    theta = theta,
    n = n,
    ic_type = "bic",
    likelihood = "mat_based"
  )

  expect_equal(ic_obs, ic_mat, tolerance = 1e-10)
})

test_that("mat_ic_calc() uses the penalty of the requested information criterion", {
  n <- 100
  p <- 3
  sample_cor <- diag(p)
  # One nonzero edge between variables 1 and 2
  theta <- matrix(c(1, 0.2, 0,
                    0.2, 1, 0,
                    0, 0, 1), nrow = 3)

  ll <- -0.5 * n * p * log(2 * pi) +
    n / 2 * (log(det(theta)) - sum(diag(theta %*% sample_cor)))

  ic <- function(ic_type, ...) {
    mat_ic_calc(sample_cor = sample_cor, theta = theta, n = n,
                ic_type = ic_type, likelihood = "mat_based", ...)
  }

  expect_equal(ic("bic"), -2 * ll + log(n))
  expect_equal(ic("aic"), -2 * ll + 2)
  expect_equal(ic("ebic"), -2 * ll + log(n) + 4 * 0.5 * log(p))
  expect_equal(ic("ebic", extended_gamma = 0), ic("bic"))
})

test_that("errors in mat_ic_calc() work", {
  expect_error(
    mat_ic_calc(sample_cor = diag(2), theta = diag(2), n = 10,
                ic_type = "abc", likelihood = "mat_based"),
    "should be one of",
    fixed = TRUE
  )
})


#### Tests for pattern_ll() ----

test_that("pattern_ll() matches closed-form log-likelihood for complete data", {
  data <- matrix(
    c(0.5, 1.0,
      1.5, 2.0,
      0.0, -1.0),
    ncol = 2,
    byrow = TRUE
  )
  data <- scale(data)

  mu <- c(0, 0)
  sigma <- matrix(c(1, 0.3,
                    0.3, 1), ncol = 2, byrow = TRUE)
  theta <- solve(sigma)

  # pattern_ll() expects data rescaled as in mat_ic_calc()
  cova <- sigma * (nrow(data) - 1) / nrow(data)
  vars <- t(rbind(replicate(nrow(data), sqrt(diag(cova)), simplify = TRUE)))
  data_st <- data / vars

  rows <- seq_len(nrow(data_st))
  cols <- rep(TRUE, 2)

  ll_pattern <- pattern_ll(
    data = data_st,
    rows = rows,
    cols = cols,
    sigma = sigma,
    theta = theta,
    mu = mu
  )

  # Closed-form log-likelihood of the multivariate normal distribution
  observations <- data[rows, cols, drop = FALSE]
  sigma_oo <- sigma[cols, cols, drop = FALSE]
  theta_oo <- solve(sigma_oo)
  pre_log <- ncol(observations) * log(2 * pi)
  logdet <- log(det(sigma_oo))
  observations_c <- sweep(observations, 2, mu[cols], FUN = "-")
  cova <- stats::cov(observations_c) * (nrow(observations_c) - 1) / nrow(observations_c)
  vars <- t(rbind(replicate(nrow(observations_c), sqrt(diag(cova)), simplify = TRUE)))
  observations_c <- observations_c / vars
  mahalanobis <- rowSums((observations_c %*% theta_oo) * observations_c)
  ll_manual <- sum(-(pre_log + logdet + mahalanobis) / 2)

  expect_equal(ll_pattern, ll_manual, tolerance = 1e-10)
})

test_that("pattern_ll() handles a missing data pattern correctly", {
  data <- matrix(
    c(1, 2, 3,
      -1, 0, 1,
      0, -2, 4),
    ncol = 3,
    byrow = TRUE
  )

  mu <- c(0, 0, 0)
  sigma <- matrix(c(1.0, 0.2, 0.1,
                    0.2, 1.0, 0.3,
                    0.1, 0.3, 1.0),
                  ncol = 3, byrow = TRUE)
  theta <- solve(sigma)

  cova <- sigma * (nrow(data) - 1) / nrow(data)
  vars <- t(rbind(replicate(nrow(data), sqrt(diag(cova)), simplify = TRUE)))
  data_st <- data / vars

  rows <- seq_len(nrow(data_st))
  # Variable 2 is missing in this pattern
  cols <- c(TRUE, FALSE, TRUE)

  ll_pattern <- pattern_ll(
    data = data_st,
    rows = rows,
    cols = cols,
    sigma = sigma,
    theta = theta,
    mu = mu
  )

  # Manual calculation with the observed variables 1 and 3 only
  observations <- data_st[rows, cols, drop = FALSE]
  sigma_oo <- sigma[cols, cols, drop = FALSE]
  theta_oo <- solve(sigma_oo)
  pre_log <- ncol(observations) * log(2 * pi)
  logdet <- log(det(sigma_oo))
  observations_c <- sweep(observations, 2, mu[cols], FUN = "-")
  mahalanobis <- rowSums((observations_c %*% theta_oo) * observations_c)
  ll_manual <- sum(-(pre_log + logdet + mahalanobis) / 2)

  expect_equal(ll_pattern, ll_manual, tolerance = 1e-10)
})

test_that("pattern_ll() returns zero with a warning when no variables are observed", {
  data <- matrix(
    c(1, 2, 3,
      4, 5, 6),
    ncol = 3,
    byrow = TRUE
  )

  expect_warning(
    ll_pattern <- pattern_ll(
      data = data,
      rows = seq_len(nrow(data)),
      cols = c(FALSE, FALSE, FALSE),
      sigma = diag(3),
      theta = diag(3),
      mu = c(0, 0, 0)
    ),
    "There are observations with no observed variables.",
    fixed = TRUE
  )

  expect_equal(ll_pattern, 0)
})


#### Tests for mat_inverse_update() ----

test_that("mat_inverse_update() matches lavaan for typical deletion patterns", {
  testthat::skip_if_not_installed("lavaan")

  S <- crossprod(matrix(c(1, 0.5, 0.3, 0.2,
                          0.5, 1, 0.4, 0.3,
                          0.3, 0.4, 1, 0.5,
                          0.2, 0.3, 0.5, 1), nrow = 4))
  theta <- solve(S)
  S_logdet <- as.numeric(determinant(S, logarithm = TRUE)$modulus)

  # Remove nothing, one index and several (but not all) indices
  rm_list <- list(
    integer(0L),
    2L,
    c(1L, 4L)
  )

  for (rm_idx in rm_list) {
    lav_res <- lavaan:::lav_matrix_symmetric_inverse_update(
      S.inv = theta,
      rm.idx = rm_idx,
      logdet = TRUE,
      S.logdet = S_logdet
    )

    res <- mat_inverse_update(
      theta = theta,
      rm_idx = rm_idx,
      logdet = TRUE,
      mat_logdet = S_logdet
    )

    expect_true(
      isTRUE(all.equal(as.matrix(res), as.matrix(lav_res), tolerance = 1e-8)),
      info = paste("Mismatch for rm_idx =", paste(rm_idx, collapse = ","))
    )
    expect_equal(attr(res, "logdet"), attr(lav_res, "logdet"))
  }
})

test_that("mat_inverse_update() returns an empty matrix if all indices are removed", {
  S <- crossprod(matrix(c(1, 0.5, 0.3,
                          0.5, 1, 0.4,
                          0.3, 0.4, 1), nrow = 3))
  theta <- solve(S)

  res <- mat_inverse_update(
    theta = theta,
    rm_idx = seq_len(ncol(theta)),
    logdet = FALSE
  )

  expect_equal(dim(res), c(0L, 0L))
})

test_that("errors in mat_inverse_update() work", {
  S <- crossprod(matrix(c(1, 0.5, 0.3,
                          0.5, 1, 0.4,
                          0.3, 0.4, 1), nrow = 3))
  theta <- solve(S)

  expect_error(
    mat_inverse_update(theta = theta, rm_idx = c(1, 1), logdet = FALSE, mat_logdet = NULL),
    "`rm_idx` must contain unique indices.",
    fixed = TRUE
  )

  expect_error(
    mat_inverse_update(theta = theta, rm_idx = 4, logdet = FALSE, mat_logdet = NULL),
    "All entries of `rm_idx` must be between 1 and 3.",
    fixed = TRUE
  )

  expect_error(
    mat_inverse_update(theta = theta, rm_idx = 1, logdet = TRUE, mat_logdet = NULL),
    "`logdet = TRUE`, but `mat_logdet` is NULL. Provide the log-determinant of the original covariance matrix.",
    fixed = TRUE
  )

  expect_error(
    mat_inverse_update(theta = theta, rm_idx = 1, logdet = TRUE),
    "`logdet = TRUE`, but `mat_logdet` is NULL. Provide the log-determinant of the original covariance matrix.",
    fixed = TRUE
  )
})
