#### Tests for regularization_net() ----

test_that("regularization_net() works with full data and glasso defaults", {
  res <- regularization_net(
    data = mantar_dummy_full_cont,
    penalty = "glasso"
  )

  expect_type(res, "list")
  expect_named(res, c("pcor", "n", "cor_method", "imputed_data", "full_results", "args"))
  expect_s3_class(res, "mantar_regularization")
  expect_s3_class(res, "mantar_network")

  p <- ncol(mantar_dummy_full_cont)
  expect_true(is.matrix(res$pcor))
  expect_equal(dim(res$pcor), c(p, p))

  # Defaults for glasso
  expect_equal(res$args$penalty, "glasso")
  expect_equal(res$args$likelihood, "obs_based")
  expect_equal(res$args$n_lambda, 100)
  expect_equal(res$args$ic_type, "ebic")
})

test_that("regularization_net() sets conditional defaults for extended and n_lambda", {
  # The defaults do not depend on the likelihood; mat_based is faster
  res_glasso <- regularization_net(
    data = mantar_dummy_full_cont,
    penalty = "glasso",
    likelihood = "mat_based"
  )

  expect_message(
    res_atan <- regularization_net(
      data = mantar_dummy_full_cont,
      penalty = "atan",
      likelihood = "mat_based"
    ),
    "Varying 'lambda' only, n_gamma is set to 1.",
    fixed = TRUE
  )

  expect_equal(res_glasso$args$ic_type, "ebic")
  expect_equal(res_glasso$args$n_lambda, 100)

  expect_equal(res_atan$args$ic_type, "bic")
  expect_equal(res_atan$args$n_lambda, 50)
})

test_that("regularization_net() works with mat + ns input", {
  mat <- stats::cov(mantar_dummy_full_cont)
  ns <- matrix(data = nrow(mantar_dummy_full_cont), nrow = ncol(mat), ncol = ncol(mat))

  res <- regularization_net(
    mat = mat,
    ns = ns,
    n_calc = "average",
    penalty = "glasso",
    likelihood = "mat_based"
  )

  expect_true(is.matrix(res$pcor))
  expect_equal(res$n, mean(ns))
  expect_null(res$cor_method)
})

test_that("regularization_net() works with ns as matrix", {
  p <- ncol(mantar_dummy_full_cont)

  res <- regularization_net(
    mat = stats::cov(mantar_dummy_full_cont),
    penalty = "glasso",
    likelihood = "mat_based",
    ns = matrix(100, nrow = p, ncol = p)
  )

  expect_equal(res$n, 100)
})

test_that("regularization_net() works with network_vars only", {
  res <- regularization_net(
    data = mantar_dummy_full_cont,
    likelihood = "mat_based",
    penalty = "glasso",
    network_vars = 1:4
  )

  expect_s3_class(res, "mantar_regularization")
  expect_equal(dim(res$pcor), c(4L, 4L))
})

test_that("regularization_net() works with network_vars and auxiliary_vars", {
  res <- regularization_net(
    data = mantar_dummy_mis_cont,
    likelihood = "mat_based",
    penalty = "glasso",
    network_vars = 1:3,
    auxiliary_vars = 4:5,
    missing_handling = "two-step-em"
  )

  expect_s3_class(res, "mantar_regularization")
  expect_equal(dim(res$pcor), c(3L, 3L))
})

test_that("regularization_net() gives same result for preselected data and network_vars", {
  res_network_vars <- regularization_net(
    data = mantar_dummy_full_cont,
    likelihood = "mat_based",
    penalty = "glasso",
    network_vars = c(1, 2, 3)
  )

  res_reduced_data <- regularization_net(
    data = mantar_dummy_full_cont[, c(1, 2, 3)],
    likelihood = "mat_based",
    penalty = "glasso"
  )

  expect_equal(res_network_vars$pcor, res_reduced_data$pcor)
})

test_that("regularization_net() can differ when auxiliary_vars are included", {
  res_reduced_data <- regularization_net(
    data = mantar_dummy_mis_cont[, c(1, 2, 3, 4)],
    likelihood = "mat_based",
    penalty = "glasso",
    missing_handling = "two-step-em"
  )

  res_auxiliary <- regularization_net(
    data = mantar_dummy_mis_cont,
    likelihood = "mat_based",
    penalty = "glasso",
    network_vars = c(1, 2, 3, 4),
    auxiliary_vars = c(5, 6),
    missing_handling = "two-step-em"
  )

  expect_false(isTRUE(all.equal(res_reduced_data$pcor, res_auxiliary$pcor)))
})

test_that("regularization_net() respects the order of network_vars", {
  res_12 <- regularization_net(
    data = mantar_dummy_full_cont,
    likelihood = "mat_based",
    penalty = "glasso",
    network_vars = c(1, 2)
  )

  res_21 <- regularization_net(
    data = mantar_dummy_full_cont,
    likelihood = "mat_based",
    penalty = "glasso",
    network_vars = c(2, 1)
  )

  expect_equal(res_12$pcor, res_21$pcor[c(2, 1), c(2, 1)])
})

test_that("regularization_net() returns imputed data with stacked-mi and auxiliary_vars", {
  set.seed(1901)
  res_aux <- regularization_net(
    data = mantar_dummy_mis_cont,
    likelihood = "mat_based",
    penalty = "glasso",
    network_vars = 1:6,
    auxiliary_vars = 7:8,
    missing_handling = "stacked-mi",
    nimp = 2,
    imp_method = NULL
  )

  res_no_aux <- regularization_net(
    data = mantar_dummy_mis_cont[, 1:6],
    likelihood = "mat_based",
    penalty = "glasso",
    missing_handling = "stacked-mi",
    nimp = 2
  )

  expect_s3_class(res_aux, "mantar_regularization")
  expect_s3_class(res_aux$imputed_data, "mids")
  expect_equal(res_aux$imputed_data$m, 2)
  expect_equal(ncol(res_aux$imputed_data$data), 8L)
  expect_equal(dim(res_aux$pcor), c(6L, 6L))
  expect_false(isTRUE(all.equal(res_aux$pcor, res_no_aux$pcor)))
})

test_that("regularization_net() works with obs_based likelihood and ordered factors as network variables", {
  dat <- mantar_dummy_mis_cat
  dat[[1]] <- factor(dat[[1]], ordered = TRUE)

  # A short lambda path is sufficient to check that the estimation runs
  res <- regularization_net(
    data = dat,
    likelihood = "obs_based",
    penalty = "glasso",
    missing_handling = "two-step-em",
    n_lambda = 10
  )

  expect_s3_class(res, "mantar_regularization")
  expect_equal(dim(res$pcor), c(8L, 8L))
})

test_that("regularization_net() works with an unordered factor as auxiliary variable", {
  set.seed(1901)
  dat <- mantar_dummy_mis_cont
  dat$group <- factor(rep(c("a", "b", "c"), length.out = nrow(dat)))

  res <- regularization_net(
    data = dat,
    likelihood = "mat_based",
    penalty = "glasso",
    network_vars = 1:8,
    auxiliary_vars = "group",
    missing_handling = "stacked-mi",
    nimp = 2
  )

  expect_s3_class(res, "mantar_regularization")
  expect_equal(dim(res$pcor), c(8L, 8L))
})

# The following tests compare estimation paths. They use short lambda paths,
# because the observed-data likelihood is evaluated for every lambda and this
# is the slowest part of the tests.

test_that("regularization_net() works identically for obs_based likelihood while using cor_calc or providing values", {
  dat <- mantar_dummy_mis_cont[1:(nrow(mantar_dummy_mis_cont) / 2), ]
  pair_n <- t(!is.na(dat)) %*% !is.na(dat)

  res_provided <- suppressMessages(regularization_net(
    mat = stats::cor(dat, use = "complete"),
    data = dat,
    penalty = "glasso",
    likelihood = "obs_based",
    means = colMeans(stats::na.omit(scale(dat))),
    ns = mean(pair_n[upper.tri(pair_n, diag = TRUE)]),
    n_lambda = 20
  ))

  res_aut <- regularization_net(
    data = dat,
    penalty = "glasso",
    missing_handling = "listwise",
    n_lambda = 20
  )

  expect_equal(res_provided$pcor, res_aut$pcor)
})

test_that("regularization_net() gives numerically equivalent results for obs_based and mat_based likelihood when using cor_calc", {
  data_obs <- regularization_net(data = mantar_dummy_full_cont,
                                 likelihood = "obs_based",
                                 n_calc = "average",
                                 penalty = "glasso",
                                 n_lambda = 20)

  mat_data_obs <- suppressMessages(regularization_net(
    data = mantar_dummy_full_cont,
    mat = stats::cor(mantar_dummy_full_cont),
    means = colMeans(mantar_dummy_full_cont),
    likelihood = "obs_based",
    n_calc = "average",
    penalty = "glasso",
    n_lambda = 20
  ))

  mat_mat <- regularization_net(mat = stats::cor(mantar_dummy_full_cont),
                                ns = nrow(mantar_dummy_full_cont),
                                likelihood = "mat_based",
                                n_calc = "average",
                                penalty = "glasso",
                                n_lambda = 20)

  expect_lt(max(abs(data_obs$pcor - mat_data_obs$pcor), na.rm = TRUE), 1e-4)
  expect_lt(max(abs(data_obs$pcor - mat_mat$pcor), na.rm = TRUE), 1e-4)
})

test_that("regularization_net() gives numerically equivalent results for obs_based and mat_based likelihood when using cor_calc with missing data handling", {
  data_obs <- regularization_net(data = mantar_dummy_mis_cont,
                                 likelihood = "obs_based",
                                 n_calc = "average",
                                 penalty = "glasso",
                                 n_lambda = 20,
                                 missing_handling = "two-step-em")

  mis_handling <- cor_calc(data = mantar_dummy_mis_cont)

  mat_data_obs <- suppressMessages(regularization_net(
    data = mantar_dummy_mis_cont,
    mat = mis_handling$mat,
    means = mis_handling$means,
    likelihood = "obs_based",
    n_calc = "average",
    penalty = "glasso",
    n_lambda = 20,
    missing_handling = "two-step-em"
  ))

  expect_lt(max(abs(data_obs$pcor - mat_data_obs$pcor), na.rm = TRUE), 1e-4)
})

test_that("regularization_net() mat based differs from observation based but not from matbased with data (data ignored)", {
  # With n_lambda = 30, the two likelihoods select different networks
  dat <- mantar_dummy_mis_cont[1:180, ]
  mis_handling <- cor_calc(data = dat)
  n_avg <- mat_calculate_sample_size(dat, n_calc = "average", count_diagonal = FALSE)

  mat_data_obs <- suppressMessages(regularization_net(
    data = dat,
    mat = mis_handling$mat,
    means = mis_handling$means,
    likelihood = "obs_based",
    n_calc = "average",
    count_diagonal = FALSE,
    penalty = "glasso",
    n_lambda = 30,
    missing_handling = "two-step-em"
  ))

  mat_mat <- regularization_net(mat = mis_handling$mat,
                                ns = n_avg,
                                likelihood = "mat_based",
                                n_calc = "average",
                                penalty = "glasso",
                                n_lambda = 30,
                                missing_handling = "two-step-em")

  mat_mat_dataignore <- suppressMessages(regularization_net(
    data = dat,
    mat = mis_handling$mat,
    ns = n_avg,
    likelihood = "mat_based",
    n_calc = "average",
    penalty = "glasso",
    n_lambda = 30
  ))

  expect_failure(expect_equal(mat_data_obs$pcor, mat_mat$pcor))
  expect_equal(mat_mat$pcor, mat_mat_dataignore$pcor)
})

test_that("regularization_net() informs which input is used for mat_based likelihood if mat and data are provided", {
  expect_message(
    regularization_net(
      mat = stats::cor(mantar_dummy_full_cont),
      data = mantar_dummy_full_cont,
      penalty = "glasso",
      likelihood = "mat_based"
    ),
    "Both 'data' and 'mat' are provided. 'mat' will be used for regularization and likelihood computation. 'data' is ignored, and 'ns' will be computed from 'data'.",
    fixed = TRUE
  )

  expect_message(
    regularization_net(
      mat = stats::cor(mantar_dummy_full_cont),
      data = mantar_dummy_full_cont,
      penalty = "glasso",
      likelihood = "mat_based",
      ns = nrow(mantar_dummy_full_cont)
    ),
    "Both 'data' and 'mat' are provided. 'mat' will be used for regularization",
    fixed = TRUE
  )
})

test_that("regularization_net() informs which input is used for obs_based likelihood if mat, means and data are provided", {
  expect_message(
    regularization_net(
      mat = stats::cor(mantar_dummy_full_cont),
      data = mantar_dummy_full_cont,
      penalty = "glasso",
      likelihood = "obs_based",
      means = colMeans(mantar_dummy_full_cont),
      ns = nrow(mantar_dummy_full_cont),
      n_lambda = 20
    ),
    "Both 'data' and 'mat' are provided. 'mat' will be used for regularization, while 'data' will be used in the calculation of the observed-data loglikelihood.",
    fixed = TRUE
  )
})

test_that("regularization_net() passes the imputation arguments to cor_calc()", {
  res <- regularization_net(
    data = mantar_dummy_mis_cont, missing_handling = "stacked-mi",
    nimp = 2, maxit = 2, seed = 1901, mice_args = list(donors = 1)
  )
  cor_res <- cor_calc(
    data = mantar_dummy_mis_cont, missing_handling = "stacked-mi",
    nimp = 2, maxit = 2, seed = 1901, mice_args = list(donors = 1)
  )
  expect_equal(mice::complete(res$imputed_data, "all"),
               mice::complete(cor_res$imputed_data, "all"))
})

test_that("regularization_net() passes glassofast_args to glassoFast", {
  # A single, very loose iteration must change the estimated precision matrices
  res <- regularization_net(data = mantar_dummy_full_cont, n_lambda = 5)
  res_loose <- regularization_net(data = mantar_dummy_full_cont, n_lambda = 5,
                                  glassofast_args = list(thr = 10, maxIt = 1))
  expect_false(isTRUE(all.equal(res$full_results[[1]]$wi, res_loose$full_results[[1]]$wi)))

  # Only one warning, although several networks are estimated
  warns <- testthat::capture_warnings(
    res_rho <- regularization_net(data = mantar_dummy_full_cont, n_lambda = 5,
                                  glassofast_args = list(rho = 0.5))
  )
  expect_length(warns, 1)
  expect_match(warns, "Ignoring `rho` in `glassofast_args`", fixed = TRUE)
  expect_equal(res_rho$pcor, res$pcor)

})


test_that("errors in regularization_net() work", {
  # Penalty and likelihood
  expect_error(
    regularization_net(data = mantar_dummy_full_cont, penalty = "foo"),
    "Invalid penalty type.",
    fixed = TRUE
  )

  expect_error(
    regularization_net(
      mat = stats::cov(mantar_dummy_full_cont),
      likelihood = "obs_based",
      penalty = "glasso",
      ns = nrow(mantar_dummy_full_cont)
    ),
    "Calculation of the observed data loglikelihood is only implemented when data is provided.",
    fixed = TRUE
  )

  expect_error(
    regularization_net(
      data = mantar_dummy_full_cont,
      ordered = TRUE,
      likelihood = "obs_based",
      penalty = "glasso"
    ),
    "Calculation of the observed data loglikelihood is only implemented for data treated as continuous.",
    fixed = TRUE
  )

  expect_error(
    regularization_net(
      mat = stats::cor(mantar_dummy_full_cont),
      data = mantar_dummy_full_cont,
      penalty = "glasso",
      likelihood = "obs_based",
      ns = nrow(mantar_dummy_full_cont)
    ),
    "When likelihood = 'obs_based' and a user-supplied matrix is used for regularization, 'means' must be provided, as no estimation from raw data is performed.",
    fixed = TRUE
  )

  # glasso has only one penalty parameter
  for (vary in c("gamma", "both")) {
    expect_error(
      regularization_net(
        data = mantar_dummy_full_cont,
        likelihood = "obs_based",
        penalty = "glasso",
        vary = vary
      ),
      "For 'glasso' penalty, 'vary' must be set to 'lambda' as this is the only penalty parameter. If you want to provide your own lambda values you can do this in the corresponding argument 'lambda' but you still have to set 'vary' to 'lambda'.",
      fixed = TRUE
    )
  }

  # Sample size
  expect_error(
    regularization_net(
      mat = stats::cov(mantar_dummy_full_cont),
      penalty = "glasso",
      likelihood = "mat_based"
    ),
    "If 'mat' is provided, 'ns' must also be specified.",
    fixed = TRUE
  )

  expect_error(
    regularization_net(
      mat = stats::cov(mantar_dummy_full_cont),
      penalty = "glasso",
      likelihood = "mat_based",
      ns = colSums(!is.na(mantar_dummy_full_cont))
    ),
    "'ns' must be either a single value or a matrix with dimensions matching the matrix used for network estimation in 'mat' (after optional selection via 'network_vars').",
    fixed = TRUE
  )

  # Variable selection
  expect_error(
    regularization_net(
      data = mantar_dummy_full_cont,
      likelihood = "mat_based",
      penalty = "glasso",
      auxiliary_vars = 1
    ),
    "'auxiliary_vars' can only be used when 'network_vars' is specified.",
    fixed = TRUE
  )

  expect_error(
    regularization_net(
      data = mantar_dummy_full_cont,
      likelihood = "mat_based",
      penalty = "glasso",
      network_vars = c(1, 1)
    ),
    "'network_vars' must not contain duplicate variables.",
    fixed = TRUE
  )

  expect_error(
    regularization_net(
      data = mantar_dummy_mis_cont,
      likelihood = "mat_based",
      penalty = "glasso",
      network_vars = 1:3,
      auxiliary_vars = c(4, 4)
    ),
    "'auxiliary_vars' must not contain duplicate variables.",
    fixed = TRUE
  )

  expect_error(
    regularization_net(
      data = mantar_dummy_mis_cont,
      likelihood = "mat_based",
      penalty = "glasso",
      network_vars = 1:4,
      auxiliary_vars = c(4, 5)
    ),
    "'network_vars' and 'auxiliary_vars' must not contain overlapping variables.",
    fixed = TRUE
  )


  # Unknown lavaan options and misspelled arguments
  expect_error(
    regularization_net(data = mantar_dummy_mis_cont, lavaan_args = list(notanoption = 1)),
    "notanoption"
  )

  expect_error(
    regularization_net(data = mantar_dummy_full_cont, maxitt = 5),
    "unused argument"
  )

  # Unknown glassoFast arguments
  expect_error(
    regularization_net(data = mantar_dummy_full_cont, n_lambda = 5,
                       glassofast_args = list(not_an_argument = 1)),
    "unused argument"
  )
})


#### Tests for regularization_sel() ----

test_that("regularization_sel() runs and returns expected structure for glasso", {
  mat <- stats::cov2cor(stats::cov(mantar_dummy_full_cont))

  res <- regularization_sel(
    mat = mat,
    data = NULL,
    means = NULL,
    n = nrow(mantar_dummy_full_cont),
    likelihood = "mat_based",
    ic_type = "bic",
    extended_gamma = 0.5,
    penalty = "glasso",
    vary = "lambda",
    n_lambda = 5,
    lambda_min_ratio = 0.1,
    n_gamma = 1,
    pen_diag = FALSE
  )

  expect_type(res, "list")
  expect_named(res, c("opt_net", "full_results"))
  expect_true(is.matrix(res$opt_net))

  # One result per combination of lambda and gamma (5 x 1)
  expect_equal(length(res$full_results), 5)

  first <- res$full_results[[1]]
  expect_true(is.matrix(first$wi))
  expect_true(is.matrix(first$w))
  expect_type(first$ic, "double")
  expect_true(is.matrix(first$rho_mat))
})


#### Tests for def_pen_mats() ----

test_that("def_pen_mats() constructs correct grid and penalty matrices for glasso", {
  mat <- stats::cov2cor(stats::cov(mantar_dummy_full_cont))
  p <- ncol(mat)

  pm <- def_pen_mats(
    mat = mat,
    penalty = "glasso",
    vary = "lambda",
    n_lambda = 10,
    n_gamma = 1,
    n = nrow(mantar_dummy_full_cont),
    pen_diag = FALSE
  )

  expect_named(pm, c("grid", "pen_mats"))
  expect_s3_class(pm$grid, "data.frame")
  expect_equal(nrow(pm$grid), 10)

  # One penalty matrix per grid row
  expect_equal(length(pm$pen_mats), 10)
  expect_true(all(vapply(pm$pen_mats, is.matrix, logical(1L))))
  expect_true(all(vapply(pm$pen_mats, function(m) all(dim(m) == p), logical(1L))))

  # The diagonal is not penalized with pen_diag = FALSE
  expect_true(all(vapply(pm$pen_mats, function(m) all(diag(m) == 0), logical(1L))))
})

test_that("def_pen_mats() works for atan penalty", {
  mat <- stats::cov2cor(stats::cov(mantar_dummy_full_cont))
  p <- ncol(mat)

  pm <- def_pen_mats(
    mat = mat,
    penalty = "atan",
    vary = "both",
    n_lambda = 3,
    n_gamma = 2,
    n = nrow(mantar_dummy_full_cont),
    pen_diag = FALSE
  )

  expect_equal(nrow(pm$grid), 3 * 2)
  expect_equal(length(pm$pen_mats), 3 * 2)
  expect_true(all(vapply(pm$pen_mats, function(m) all(dim(m) == p), logical(1L))))
})

test_that("def_pen_mats() uses user-specified lambda and gamma", {
  # Both values are user-specified, so two messages are given
  expect_message(
    expect_message(
      pm <- def_pen_mats(
        mat = diag(3),
        penalty = "atan",
        vary = "lambda",
        lambda = c(0.1, 0.2),
        gamma = c(0.5, 1)
      ),
      "Using user-specified lambda values.",
      fixed = TRUE
    ),
    "Using user-specified gamma values.",
    fixed = TRUE
  )

  expect_equal(nrow(pm$grid), 4)
  expect_equal(pm$grid$lambda, rep(c(0.1, 0.2), times = 2))
  expect_equal(pm$grid$gamma, rep(c(0.5, 1), each = 2))
})

test_that("def_pen_mats() warns that gamma is ignored for glasso", {
  expect_warning(
    pm <- suppressMessages(def_pen_mats(
      mat = diag(3),
      penalty = "glasso",
      vary = "lambda",
      lambda = c(0.1, 0.2),
      gamma = c(0.5, 1)
    )),
    "Gamma values are not used for the glasso penalty and will be ignored.",
    fixed = TRUE
  )

  expect_equal(nrow(pm$grid), 2)
  expect_equal(pm$grid$lambda, c(0.1, 0.2))
  expect_equal(pm$grid$gamma, rep(NA, 2))
})
