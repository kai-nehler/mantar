#### Tests for mlvar_simulate() ####

test_that("mlvar_simulate() returns data in long format with the expected structure", {
  set.seed(1901)
  sim <- mlvar_simulate(
    ntime = 20, nperson = 5, nnode = 3,
    temporal_beta_re_sd_range = c(0.05, 0.1)
  )

  expect_s3_class(sim, "mlGVARsim")
  expect_equal(nrow(sim$data), 5 * 20)
  expect_named(sim$data, c("V1", "V2", "V3", "time", "ID"))
  expect_equal(sim$vars, c("V1", "V2", "V3"))
  expect_equal(sim$idvar, "ID")
  expect_true(all(is.finite(as.matrix(sim$data[, sim$vars]))))
  expect_equal(as.vector(table(sim$data$ID)), rep(20, 5))
})

test_that("mlvar_simulate() allows one ntime value per person", {
  set.seed(1901)
  sim <- mlvar_simulate(
    ntime = c(10, 12, 14), nperson = 3, nnode = 2,
    temporal_beta_re_sd_range = c(0.05, 0.1)
  )

  expect_equal(as.vector(table(sim$data$ID)), c(10, 12, 14))
})

test_that("mlvar_simulate() returns only the generating parameters with only_nets = TRUE", {
  set.seed(1901)
  sim <- mlvar_simulate(
    nperson = 5, nnode = 3, only_nets = TRUE,
    temporal_beta_re_sd_range = c(0.05, 0.1)
  )

  expect_null(sim$data)
  expect_true(all(c("fixed_kappa", "fixed_pcc", "fixed_beta", "fixed_pdc",
                    "between", "model_parameters") %in% names(sim)))
  expect_length(sim$model_parameters$beta$subject, 5)
  expect_equal(dim(sim$model_parameters$beta$mean), c(3, 3, 1))
})

test_that("generated population temporal matrices are stationary", {
  set.seed(1901)
  sim <- mlvar_simulate(
    nperson = 5, nnode = 4, only_nets = TRUE, temporal_sparsity = 0,
    temporal_beta_re_sd_range = c(0.05, 0.1)
  )

  radius <- max(Mod(eigen(sim$fixed_beta, only.values = TRUE)$values))
  expect_lte(radius, 0.8 + 1e-12)
})

test_that("mlvar_simulate() uses a supplied beta_fixed", {
  beta <- matrix(c(0.3, 0.1, 0, 0.2), 2, 2)

  set.seed(1901)
  expect_message(
    sim <- mlvar_simulate(
      nperson = 5, nnode = 2, beta_fixed = beta, only_nets = TRUE,
      temporal_beta_re_sd_range = c(0.05, 0.1)
    ),
    "beta_fixed supplied",
    fixed = TRUE
  )

  expect_equal(sim$fixed_beta, beta)
  expect_true(is.na(sim$model_parameters$generation_info$requested_sparsity$temporal))
})

test_that("mlvar_simulate() stores contemporaneous regression parameters for orthogonal_re", {
  set.seed(1901)
  sim <- mlvar_simulate(
    nperson = 5, nnode = 3, contemporaneous = "orthogonal_re",
    only_nets = TRUE, temporal_beta_re_sd_range = c(0.05, 0.1)
  )

  gamma <- sim$model_parameters$gamma_theta
  expect_equal(dim(gamma$mean), c(3, 3))
  expect_equal(diag(gamma$mean), rep(0, 3))
  expect_length(gamma$subject, 5)

  set.seed(1901)
  sim_fixed <- mlvar_simulate(
    nperson = 5, nnode = 3, contemporaneous = "fixed",
    only_nets = TRUE, temporal_beta_re_sd_range = c(0.05, 0.1)
  )
  expect_null(sim_fixed$model_parameters$gamma_theta)
})

test_that("mlvar_simulate() reports generation information", {
  set.seed(1901)
  sim <- mlvar_simulate(
    nperson = 5, nnode = 3, only_nets = TRUE,
    temporal_beta_re_sd_range = c(0.05, 0.1)
  )

  info <- sim$model_parameters$generation_info
  expect_named(info, c("requested_sparsity", "realized_sparsity",
                       "random_effect_sd", "shrinkage"))
  expect_equal(info$requested_sparsity$temporal, 0.5)
  expect_true(info$realized_sparsity$temporal >= 0 &&
                info$realized_sparsity$temporal <= 1)
})

test_that("mlvar_simulate() uses population parameters for a single person", {
  set.seed(1901)
  expect_warning(
    sim <- mlvar_simulate(ntime = 10, nperson = 1, nnode = 2),
    "nperson = 1: person-specific parameters equal population parameters",
    fixed = TRUE
  )

  expect_s3_class(sim, "GVARsim")
  expect_null(sim$between)
  expect_false("ID" %in% names(sim$data))
})

test_that("errors and warnings in mlvar_simulate() work", {
  expect_error(
    mlvar_simulate(lag = 2),
    "mlvar_simulate() currently supports lag = 1 only.",
    fixed = TRUE
  )

  expect_error(
    suppressMessages(
      mlvar_simulate(nnode = 2, beta_fixed = diag(c(1.2, 0.2)))
    ),
    "Supplied beta_fixed is not stationary (spectral radius >= 1).",
    fixed = TRUE
  )

  expect_error(
    mlvar_simulate(nnode = 2, contemporaneous = "random_ggm",
                   theta_fixed = diag(2)),
    "theta_fixed cannot be specified with contemporaneous = 'random_ggm'",
    fixed = TRUE
  )

  expect_error(
    mlvar_simulate(nperson = 0),
    "'nperson' must be a single positive integer.",
    fixed = TRUE
  )

  set.seed(1901)
  expect_warning(
    mlvar_simulate(nnode = 2, only_nets = TRUE, contemporaneous = "fixed",
                   contemporaneous_pcor_re_sd_range = c(0.1, 0.1),
                   temporal_beta_re_sd_range = c(0.05, 0.06)),
    "contemporaneous_pcor_re_sd_range is ignored when contemporaneous = 'fixed'.",
    fixed = TRUE
  )
})


#### Tests for simulate_var1() ####

test_that("simulate_var1() returns ntime rows and starts from the person means", {
  set.seed(1901)
  res <- simulate_var1(
    beta = matrix(0, 2, 2), means = c(5, -5), theta = diag(1e-12, 2),
    ntime = 10, burnin = 0
  )

  expect_equal(dim(res), c(10, 2))
  expect_equal(res[1, ], c(5, -5))
  expect_equal(colMeans(res), c(5, -5), tolerance = 1e-5)
})


#### Tests for generate_sparse_ggm_cor() ####

test_that("generate_sparse_ggm_cor() returns a correlation matrix with the requested sparsity", {
  set.seed(1901)
  cor_mat <- generate_sparse_ggm_cor(nnode = 5, sparsity = 0.6)

  expect_equal(diag(cor_mat), rep(1, 5))
  expect_true(isSymmetric(cor_mat))
  expect_true(min(eigen(cor_mat, only.values = TRUE)$values) > 0)

  pcor <- inv_to_net(solve(cor_mat))
  n_edges <- sum(abs(pcor[upper.tri(pcor)]) > 1e-8)
  expect_equal(n_edges, round(0.4 * 10))

  expect_equal(generate_sparse_ggm_cor(nnode = 3, sparsity = 1), diag(3))
})
