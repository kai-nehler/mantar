#### Tests for regression_opt() ----

test_that("regression_opt() works with full data and AIC", {
  res <- suppressMessages(regression_opt(
    data = mantar_dummy_full_cont,
    dep_ind = 1,
    ic_type = "aic"
  ))

  expect_type(res, "list")
  expect_named(res, c("regression", "R2", "n", "args"))
  expect_type(res$regression, "double")
  expect_type(res$R2, "double")
})

test_that("regression_opt() works with data with two-step EM missingness and BIC", {
  res <- regression_opt(
    data = mantar_dummy_mis_cont,
    dep_ind = 2,
    n_calc = "individual",
    missing_handling = "two-step-em"
  )

  expect_type(res, "list")
  expect_named(res, c("regression", "R2", "n", "args"))
  expect_type(res$regression, "double")
  expect_type(res$R2, "double")
})

test_that("regression_opt() works with data with stacked MI missingness and BIC", {
  set.seed(1901)
  res <- regression_opt(
    data = mantar_dummy_mis_cont,
    dep_ind = 2,
    n_calc = "individual",
    missing_handling = "stacked-mi",
    nimp = 2
  )

  expect_type(res, "list")
  expect_named(res, c("regression", "R2", "n", "args"))
  expect_type(res$regression, "double")
  expect_type(res$R2, "double")
})

test_that("regression_opt() works when mat and n are supplied", {
  mat <- stats::cov(mantar_dummy_full_cont)
  n <- nrow(mantar_dummy_full_cont)

  res <- regression_opt(mat = mat, n = n, dep_ind = 1)

  expect_s3_class(res, "mantar_regression")
  expect_named(res, c("regression", "R2", "n", "args"))
  expect_equal(res$n, n)
  expect_type(res$regression, "double")

  # Without raw data there is no information on missing data handling
  expect_equal(res$args$ic_type, "bic")
  expect_null(res$args$cor_method)
  expect_null(res$args$missing_handling)
  expect_null(res$args$nimp)
  expect_null(res$args$imp_method)
})

test_that("regression_opt() accepts dep_ind as column name", {
  res_index <- suppressMessages(regression_opt(
    data = mantar_dummy_full_cont,
    dep_ind = 1,
    ic_type = "aic"
  ))

  res_name <- suppressMessages(regression_opt(
    data = mantar_dummy_full_cont,
    dep_ind = colnames(mantar_dummy_full_cont)[1],
    ic_type = "aic"
  ))

  expect_equal(res_index$regression, res_name$regression)
  expect_equal(res_index$R2, res_name$R2)
  expect_equal(res_index$n, res_name$n)
})

test_that("regression_opt() gives the same result for mat + data and listwise deletion", {
  dat <- mantar_dummy_mis_cont[1:(nrow(mantar_dummy_mis_cont) / 2), ]
  mat <- stats::cor(dat, use = "complete")

  # The messages are tested separately below
  res_provided <- suppressMessages(
    regression_opt(data = dat, mat = mat, dep_ind = 1, n = sum(!is.na(dat[, 1])))
  )
  res_computed <- suppressMessages(regression_opt(data = dat, mat = mat, dep_ind = 1))
  res_auto <- regression_opt(data = dat, dep_ind = 1, missing_handling = "listwise")

  expect_equal(res_provided$regression, res_auto$regression)
  expect_equal(res_provided$regression, res_computed$regression)
  expect_equal(res_provided$n, res_computed$n, ignore_attr = TRUE)
})

test_that("regression_opt() informs which input is used if mat and data are provided", {
  dat <- mantar_dummy_mis_cont[1:(nrow(mantar_dummy_mis_cont) / 2), ]
  mat <- stats::cor(dat, use = "complete")

  expect_message(
    regression_opt(data = dat, mat = mat, dep_ind = 1, n = sum(!is.na(dat[, 1]))),
    "Both 'data' and 'mat' are provided. 'mat' will be used for the regression.",
    fixed = TRUE
  )

  expect_message(
    regression_opt(data = dat, mat = mat, dep_ind = 1),
    "Both 'data' and 'mat' are provided. 'mat' will be used for the regression, and 'n' will be computed from 'data'.",
    fixed = TRUE
  )
})

test_that("regression_opt() passes the imputation and lavaan arguments to cor_calc()", {
  res <- regression_opt(
    data = mantar_dummy_mis_cont, dep_ind = 1, missing_handling = "stacked-mi",
    nimp = 2, maxit = 2, seed = 1901, mice_args = list(donors = 1)
  )
  cor_res <- cor_calc(
    data = mantar_dummy_mis_cont, missing_handling = "stacked-mi",
    nimp = 2, maxit = 2, seed = 1901, mice_args = list(donors = 1)
  )
  res_mat <- regression_opt(mat = cor_res$mat, n = res$n, dep_ind = 1)
  expect_equal(res$regression, res_mat$regression)

  expect_error(
    regression_opt(data = mantar_dummy_mis_cont, dep_ind = 1,
                   lavaan_args = list(notanoption = 1)),
    "notanoption"
  )
  # Misspelled arguments are no longer ignored silently
  expect_error(
    regression_opt(data = mantar_dummy_full_cont, dep_ind = 1, maxitt = 5),
    "unused argument"
  )
})


test_that("errors in regression_opt() work", {
  mat <- stats::cov(mantar_dummy_full_cont)
  n <- nrow(mantar_dummy_full_cont)

  # Dependent variable
  expect_error(
    regression_opt(data = mantar_dummy_full_cont, dep_ind = "not_a_column"),
    "dep_ind must be a valid column name.",
    fixed = TRUE
  )

  expect_error(
    regression_opt(mat = mat, n = n, dep_ind = 0),
    "dep_ind must be a valid column index.",
    fixed = TRUE
  )

  # Matrix input
  expect_error(
    regression_opt(mat = matrix(c("a", "b", "b", "a"), nrow = 2), dep_ind = 1,
                   n = 100, ic_type = "bic"),
    "All entries in 'mat' must be numeric.",
    fixed = TRUE
  )

  expect_error(
    regression_opt(mat = matrix(c(1, 2, NA, 3), nrow = 2), dep_ind = 1,
                   n = 100, ic_type = "bic"),
    "'mat' must be a symmetric matrix.",
    fixed = TRUE
  )

  expect_error(
    regression_opt(mat = matrix(c(1, NA, NA, 1), nrow = 2), dep_ind = 1,
                   n = 100, ic_type = "bic"),
    "'mat' must not contain missing values.",
    fixed = TRUE
  )

  # Data input with a non-numeric variable
  dat_char <- cbind(mantar_dummy_full_cont, rep("a", nrow(mantar_dummy_full_cont)))

  expect_error(
    regression_opt(data = dat_char, dep_ind = 1, n = 100, ic_type = "bic"),
    "All variables selected in 'network_vars' must be numeric or ordered factors.",
    fixed = TRUE
  )

  expect_error(
    regression_opt(data = dat_char, dep_ind = 1, mat = matrix(1:9, nrow = 3),
                   n = 100, ic_type = "bic"),
    "'mat' must be a symmetric matrix.",
    fixed = TRUE
  )
})


#### Tests for pred_search() ----

test_that("pred_search() works for correct specification", {
  mat <- stats::cor(mantar_dummy_full_cont)
  dep_ind <- 1

  res <- pred_search(
    mat = mat,
    dep_ind = dep_ind,
    possible_pred_ind = setdiff(seq_len(ncol(mat)), dep_ind),
    n = nrow(mantar_dummy_full_cont),
    ic_type = "bic"
  )

  expect_type(res, "list")
  expect_named(res, c("actual_preds", "actual_betas", "actual_resid_var", "best_IC"),
               ignore.order = TRUE)
  expect_equal(length(res$actual_preds), length(res$actual_betas))
  expect_type(res$best_IC, "double")
})

test_that("pred_search() keeps null model when predictors do not improve IC", {
  res <- pred_search(
    mat = diag(3),
    dep_ind = 1,
    possible_pred_ind = 2:3,
    n = 100,
    ic_type = "bic"
  )

  expect_equal(length(res$actual_preds), 0)
  expect_equal(length(res$actual_betas), 0)
  # Without predictors, the residual variance is the variance of the dependent variable
  expect_equal(res$actual_resid_var, 1)
  expect_type(res$best_IC, "double")
})
