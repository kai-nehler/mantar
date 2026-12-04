# Arguments of setup_population() with the defaults of mlvar_simulate()
setup_args <- function(nnode = 3, contemporaneous = "fixed", ...) {
  args <- list(
    nnode = nnode,
    n_temporal = nnode^2,
    n_random_effects = nnode + nnode^2,
    random_intercept_sd_range = c(1, 1),
    temporal_beta_re_sd_range = c(0.1, 0.5),
    between_sparsity = 0.5,
    temporal_re_correlation_sparsity = 0.5,
    theta_var = rep(1, nnode),
    contemporaneous = contemporaneous,
    contemporaneous_sparsity = 0.5,
    contemporaneous_pcor_re_sd_range = c(0.05, 0.05),
    fixed_mean_sd = 1,
    temporal_sparsity = 0.5,
    temporal_prop_positive = 0.8
  )
  utils::modifyList(args, list(...))
}


#### Tests for mlvar_simulate() ----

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

test_that("mlvar_simulate() warns about ignored arguments", {
  set.seed(1901)
  expect_warning(
    mlvar_simulate(nnode = 2, only_nets = TRUE, contemporaneous = "fixed",
                   contemporaneous_pcor_re_sd_range = c(0.1, 0.1),
                   temporal_beta_re_sd_range = c(0.05, 0.06)),
    "contemporaneous_pcor_re_sd_range is ignored when contemporaneous = 'fixed'.",
    fixed = TRUE
  )
})

test_that("mlvar_simulate() warns when temporal random-effect SDs are shrunk", {
  # Large random-effect SDs make individual networks nonstationary
  set.seed(1901)
  expect_warning(
    sim <- mlvar_simulate(nperson = 20, nnode = 3, only_nets = TRUE,
                          temporal_beta_re_sd_range = c(1, 1)),
    "Temporal random-effect SDs were shrunk",
    fixed = TRUE
  )
  expect_gt(sim$model_parameters$generation_info$shrinkage$n_temporal_shrink, 0)
})

test_that("errors in mlvar_simulate() work", {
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
    "theta_fixed cannot be specified with contemporaneous = 'random_ggm': the population innovation covariance is computed from the individual covariance matrices.",
    fixed = TRUE
  )

  expect_error(
    mlvar_simulate(nperson = 0),
    "'nperson' must be a single positive integer.",
    fixed = TRUE
  )
})


#### Tests for setup_population() ----

test_that("setup_population() returns the population parameters", {
  set.seed(1901)
  pop <- do.call(setup_population, setup_args())

  expect_length(pop$mu_fixed, 3)
  expect_length(pop$beta_fixed, 9)
  radius <- max(Mod(eigen(matrix(pop$beta_fixed, 3, 3), only.values = TRUE)$values))
  expect_lte(radius, 0.8 + 1e-12)

  # Joint covariance of 3 random intercepts and 9 random slopes
  expect_equal(dim(pop$omega), c(12L, 12L))
  # Random intercepts and random slopes are uncorrelated
  expect_true(all(pop$omega_cor[1:3, 4:12] == 0))
  expect_equal(dim(pop$theta_fixed), c(3L, 3L))
  expect_null(pop$k_fixed)
})

test_that("setup_population() prepares the edge random effects for orthogonal_re", {
  set.seed(1901)
  pop <- do.call(setup_population, setup_args(contemporaneous = "orthogonal_re"))

  expect_equal(pop$n_contemporaneous_edges, choose(3, 2))
  expect_equal(pop$k_fixed, solve(pop$theta_fixed), tolerance = 1e-8)
  expect_named(pop$contemporaneous_pcor_re_sd_current,
               c("edge_1_2", "edge_1_3", "edge_2_3"))
})

test_that("setup_population() leaves theta_fixed empty for random_ggm", {
  set.seed(1901)
  pop <- do.call(setup_population, setup_args(contemporaneous = "random_ggm"))

  # The population covariance is computed later from the individual draws
  expect_null(pop$theta_fixed)
})

test_that("setup_population() uses supplied population matrices", {
  beta <- matrix(c(0.3, 0.1, 0, 0, 0.2, 0, 0.1, 0, 0.4), 3, 3)
  between <- matrix(c(2, 0.5, 0, 0.5, 1, 0, 0, 0, 1), 3, 3)

  set.seed(1901)
  pop <- do.call(setup_population, setup_args(beta_fixed = beta, between_cov = between))

  expect_equal(pop$beta_fixed, as.vector(beta))
  expect_equal(pop$omega[1:3, 1:3], between)
})

test_that("errors in setup_population() work", {
  expect_error(
    do.call(setup_population, setup_args(beta_fixed = diag(c(1.2, 0.2, 0.2)))),
    "Supplied beta_fixed is not stationary (spectral radius >= 1).",
    fixed = TRUE
  )
})


#### Tests for generate_contemporaneous_subjects() ----

test_that("generate_contemporaneous_subjects() uses theta_fixed for every person with fixed", {
  set.seed(1901)
  pop <- do.call(setup_population, setup_args(contemporaneous = "fixed"))
  res <- generate_contemporaneous_subjects(pop, nperson = 4, nnode = 3,
                                           contemporaneous = "fixed",
                                           contemporaneous_sparsity = 0.5,
                                           theta_var = rep(1, 3))

  expect_true(res$valid)
  expect_equal(dim(res$theta), c(3L, 3L, 4L))
  expect_equal(res$theta[, , 4], pop$theta_fixed)
})

test_that("generate_contemporaneous_subjects() averages the individual covariances for random_ggm", {
  set.seed(1901)
  pop <- do.call(setup_population, setup_args(contemporaneous = "random_ggm"))
  res <- generate_contemporaneous_subjects(pop, nperson = 4, nnode = 3,
                                           contemporaneous = "random_ggm",
                                           contemporaneous_sparsity = 0.5,
                                           theta_var = rep(2, 3))

  expect_equal(res$theta_fixed, apply(res$theta, c(1, 2), mean))
  # Every person has the requested innovation variances
  expect_equal(diag(res$theta[, , 1]), rep(2, 3))
})

test_that("generate_contemporaneous_subjects() keeps the precision diagonal fixed for orthogonal_re", {
  set.seed(1901)
  pop <- do.call(setup_population, setup_args(contemporaneous = "orthogonal_re"))
  res <- generate_contemporaneous_subjects(pop, nperson = 4, nnode = 3,
                                           contemporaneous = "orthogonal_re",
                                           contemporaneous_sparsity = 0.5,
                                           theta_var = rep(1, 3))

  expect_true(res$valid)
  expect_equal(diag(solve(res$theta[, , 1])), pop$k_diag, tolerance = 1e-8)
  expect_length(res$gamma_theta_subject_true, 4)
  expect_equal(diag(res$gamma_theta_fixed_true), rep(0, 3))
})

test_that("generate_contemporaneous_subjects() reports invalid draws for orthogonal_re", {
  set.seed(1901)
  pop <- do.call(setup_population, setup_args(contemporaneous = "orthogonal_re"))
  # Huge edge deviations make the precision matrices indefinite
  pop$contemporaneous_pcor_re_sd_current[] <- 10

  res <- generate_contemporaneous_subjects(pop, nperson = 4, nnode = 3,
                                           contemporaneous = "orthogonal_re",
                                           contemporaneous_sparsity = 0.5,
                                           theta_var = rep(1, 3))
  expect_false(res$valid)
})


#### Tests for generate_temporal_subjects() ----

test_that("generate_temporal_subjects() draws person-specific means and temporal matrices", {
  set.seed(1901)
  beta <- c(0.3, 0.1, 0, 0.2)
  res <- generate_temporal_subjects(nperson = 5, nnode = 2, mu_fixed = c(1, 2),
                                    beta_fixed = beta, omega = diag(0.01, 6))

  expect_equal(dim(res$person_means), c(5L, 2L))
  expect_equal(dim(res$person_betas), c(2L, 2L, 5L))
  expect_true(res$stationary)
})

test_that("generate_temporal_subjects() fills the temporal matrices column-wise", {
  set.seed(1901)
  # Without random effects every person has the population parameters
  beta <- c(0.3, 0.1, 0, 0.2)
  res <- generate_temporal_subjects(nperson = 2, nnode = 2, mu_fixed = c(1, 2),
                                    beta_fixed = beta, omega = matrix(0, 6, 6))

  expect_equal(res$person_betas[, , 2], matrix(beta, 2, 2))
  expect_equal(res$person_means[2, ], c(1, 2))
})

test_that("generate_temporal_subjects() detects nonstationary individual matrices", {
  set.seed(1901)
  res <- generate_temporal_subjects(nperson = 2, nnode = 2, mu_fixed = c(0, 0),
                                    beta_fixed = c(1.2, 0, 0, 0.2),
                                    omega = matrix(0, 6, 6))

  expect_false(res$stationary)
})


#### Tests for generate_sparse_ggm_cor() ----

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


#### Tests for generate_sparse_temporal_re_cor() ----

test_that("generate_sparse_temporal_re_cor() returns a sparse correlation matrix", {
  set.seed(1901)
  cor_mat <- generate_sparse_temporal_re_cor(n_param = 6, sparsity = 0.6)

  expect_equal(diag(cor_mat), rep(1, 6))
  expect_true(isSymmetric(cor_mat))
  expect_true(min(eigen(cor_mat, only.values = TRUE)$values) > 0)

  off_diag <- cor_mat[upper.tri(cor_mat)]
  expect_equal(sum(off_diag != 0), 15 - round(15 * 0.6))
  expect_true(all(abs(off_diag) <= 0.3))
})

test_that("generate_sparse_temporal_re_cor() returns an identity matrix without correlations", {
  expect_equal(generate_sparse_temporal_re_cor(n_param = 4, sparsity = 1), diag(4))
  expect_equal(generate_sparse_temporal_re_cor(n_param = 1, sparsity = 0.5), diag(1))
})


#### Tests for make_covariance_output() ----

test_that("make_covariance_output() returns all matrix representations", {
  cov_mat <- matrix(c(2, 0.5, 0.5, 1), 2)
  res <- make_covariance_output(
    make_parameter_output(mean = cov_mat, subject = list(cov_mat, diag(2)))
  )

  expect_named(res, c("cov", "cor", "prec", "pcor"))
  expect_equal(res$cor$mean, stats::cov2cor(cov_mat))
  expect_equal(res$prec$mean, solve(cov_mat))
  expect_equal(diag(res$pcor$mean), c(1, 1))
  expect_equal(res$prec$subject[[2]], diag(2))
})

test_that("make_covariance_output() returns NA for singular covariance matrices", {
  # Zero variance for the second variable
  cov_mat <- matrix(c(1, 0, 0, 0), 2)
  res <- make_covariance_output(make_parameter_output(mean = cov_mat))

  expect_equal(res$cor$mean[1, 1], 1)
  expect_true(is.na(res$cor$mean[2, 2]))
  expect_true(all(is.na(res$prec$mean)))
  expect_true(all(is.na(res$pcor$mean)))
})


#### Tests for make_parameter_output() ----

test_that("make_parameter_output() computes the between-person SD from the subjects", {
  res <- make_parameter_output(mean = 0, subject = list(1, 2, 3))
  expect_equal(res$SD, 1)
  expect_equal(res$subject, list(1, 2, 3))

  # A supplied SD is kept
  expect_equal(make_parameter_output(mean = 0, SD = 5, subject = list(1, 2))$SD, 5)
  # Without subjects there is no SD
  expect_null(make_parameter_output(mean = 0)$SD)
})


#### Tests for simulate_var1() ----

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
