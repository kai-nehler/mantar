#### Tests for pool_rubin_scalar() ####

test_that("pool_rubin_scalar() applies Rubin's rules", {
  res <- pool_rubin_scalar(q = c(1, 2, 3), se = c(0.5, 0.5, 0.5))

  ubar <- 0.25
  b <- 1
  t <- ubar + (1 + 1 / 3) * b
  riv <- (1 + 1 / 3) * b / ubar

  expect_equal(res[["estimate"]], 2)
  expect_equal(res[["ubar"]], ubar)
  expect_equal(res[["b"]], b)
  expect_equal(res[["t"]], t)
  expect_equal(res[["riv"]], riv)
  expect_equal(res[["df"]], 2 * (1 + 1 / riv)^2)
})

test_that("pool_rubin_scalar() applies the Barnard-Rubin adjustment for finite dfcom", {
  res_inf <- pool_rubin_scalar(q = c(1, 2, 3), se = c(0.5, 0.5, 0.5))
  res_fin <- pool_rubin_scalar(q = c(1, 2, 3), se = c(0.5, 0.5, 0.5), dfcom = 10)

  expect_lt(res_fin[["df"]], res_inf[["df"]])
  expect_equal(res_fin[["estimate"]], res_inf[["estimate"]])
})

test_that("pool_rubin_scalar() returns NA for parameters that cannot be pooled", {
  res <- pool_rubin_scalar(q = c(1, NA, 3), se = c(0.5, 0.5, 0.5))
  expect_true(is.na(res[["estimate"]]))
  expect_equal(res[["nimp"]], 3)

  res <- pool_rubin_scalar(q = c(1, 2, 3), se = c(0, 0, 0))
  expect_true(is.na(res[["estimate"]]))
})

test_that("errors in pool_rubin_scalar() work", {
  expect_error(
    pool_rubin_scalar(q = c(1, 2), se = c(0.5, -0.5)),
    "`se` must be non-negative.",
    fixed = TRUE
  )

  expect_error(
    pool_rubin_scalar(q = 1, se = 0.5),
    "Rubin pooling requires at least two imputations.",
    fixed = TRUE
  )

  expect_error(
    pool_rubin_scalar(q = c(1, 2), se = c(0.5, 0.5), dfcom = 0),
    "`dfcom` must be a positive number or `Inf`.",
    fixed = TRUE
  )
})


#### Tests for pool_rubin() ####

test_that("pool_rubin() pools matrices element-wise and labels the parameters", {
  est <- list(
    matrix(1:4, 2, dimnames = list(c("a", "b"), c("a", "b"))),
    matrix(2:5, 2, dimnames = list(c("a", "b"), c("a", "b")))
  )
  ses <- lapply(est, function(x) x / 10)

  res <- pool_rubin(est, ses)

  expect_equal(nrow(res), 4)
  expect_equal(res$term, c("a:a", "b:a", "a:b", "b:b"))
  expect_equal(res$dim1, c("a", "b", "a", "b"))
  expect_equal(res$estimate, c(1.5, 2.5, 3.5, 4.5))
})

test_that("pool_rubin() warns and returns NA for non-finite estimates", {
  est <- list(c(x = 1, y = NA), c(x = 2, y = 3))
  ses <- list(c(x = 0.1, y = 0.1), c(x = 0.1, y = 0.1))

  expect_warning(
    res <- pool_rubin(est, ses),
    "Rubin pooling not possible for: y",
    fixed = TRUE
  )
  expect_true(is.na(res$estimate[res$term == "y"]))
  expect_equal(res$estimate[res$term == "x"], 1.5)
})

test_that("errors in pool_rubin() work", {
  expect_error(
    pool_rubin(list(1, 2), list(0.1)),
    "`estimates` and `ses` must have the same length.",
    fixed = TRUE
  )

  expect_error(
    pool_rubin(list(c(a = 1), c(b = 1)), list(c(a = 0.1), c(b = 0.1))),
    "All estimates and standard errors must have the same dimensions and names.",
    fixed = TRUE
  )
})


#### Tests for summarize_pooled() ####

test_that("summarize_pooled() uses the normal distribution for infinite df", {
  pooled <- pool_rubin(list(c(x = 1), c(x = 1)), list(c(x = 0.5), c(x = 0.5)))
  res <- summarize_pooled(pooled, conf_level = 0.95)

  expect_true(is.infinite(res$df))
  expect_equal(res$SE, 0.5)
  expect_equal(res$lower, 1 - stats::qnorm(0.975) * 0.5)
  expect_equal(res$p, 2 * stats::pnorm(-2))
})


#### Tests for rescale_coef() and rescale_cov() ####

test_that("rescale_coef() and rescale_cov() rescale rows and columns", {
  x <- matrix(1, 2, 2)
  k <- c(2, 4)

  expect_equal(rescale_coef(x, k), matrix(c(1, 2, 0.5, 1), 2))
  expect_equal(rescale_cov(x, k), matrix(c(4, 8, 8, 16), 2))

  arr <- array(1, c(2, 2, 1))
  expect_equal(rescale_coef(arr, k)[, , 1], matrix(c(1, 2, 0.5, 1), 2))
})


#### Tests for correct_mlvar_matrix() and convert_mlvar_matrix() ####

test_that("correct_mlvar_matrix() matches the eigenvalue correction of mlVAR", {
  mat <- matrix(c(1, 2, 2, 1), 2)
  ev <- min(eigen(mat, only.values = TRUE)$values)

  # mlVAR::forcePositive: x - (diag(nrow(x)) * min(ev) - 0.001)
  expected <- mat - (diag(2) * ev - 0.001)

  expect_equal(correct_mlvar_matrix(mat), expected)
  expect_equal(correct_mlvar_matrix(diag(2)), diag(2))
})

test_that("convert_mlvar_matrix() returns consistent network representations", {
  cov_mat <- matrix(c(2, 0.5, 0.5, 1), 2, dimnames = list(c("a", "b"), c("a", "b")))
  res <- convert_mlvar_matrix(cov_mat, type = "cov")

  expect_named(res, c("cov", "cor", "prec", "pcor"))
  expect_equal(res$prec$mean, solve(cov_mat))
  expect_equal(res$cor$mean, stats::cov2cor(cov_mat))
  expect_equal(diag(res$pcor$mean), c(a = 1, b = 1))
  expect_equal(dimnames(res$pcor$mean), dimnames(cov_mat))
})

test_that("convert_mlvar_matrix() returns NA for missing or singular matrices", {
  mat <- diag(2)
  mat[1, 2] <- NA
  res <- convert_mlvar_matrix(mat, type = "cov")
  expect_true(all(is.na(res$pcor$mean)))

  expect_warning(
    res <- convert_mlvar_matrix(matrix(1, 2, 2), type = "cov"),
    "Pooled cov matrix is singular; returning NA.",
    fixed = TRUE
  )
  expect_true(all(is.na(res$cov$mean)))
})


#### Tests for derive_mlvar_network() and derive_omega_mu() ####

test_that("derive_mlvar_network() derives the precision matrix from regression weights", {
  prec <- matrix(c(2, -0.5, -0.5, 1), 2)
  gamma <- diag(2) - sweep(prec, 1, diag(prec), "/")
  resid_var <- 1 / diag(prec)

  res <- derive_mlvar_network(gamma, resid_var)
  expect_equal(res$prec$mean, prec)
})

test_that("derive_mlvar_network() and derive_omega_mu() return NA networks with a warning", {
  gamma <- matrix(c(0, NA, 0.2, 0), 2)
  expect_warning(
    res <- derive_mlvar_network(gamma, c(1, 1)),
    "Network could not be derived because pooled parameters are NA.",
    fixed = TRUE
  )
  expect_true(all(is.na(res$prec$mean)))

  expect_warning(
    res <- derive_omega_mu(matrix(0, 2, 2), mu_sd = c(a = 1, b = 0)),
    "Zero pooled random-intercept SD for: b",
    fixed = TRUE
  )
  expect_true(all(is.na(res$cor$mean)))
})


#### Tests for mlvar_scale_factors() ####

# Minimal stand-in for the input part of an mlVAR fit
fake_mlvar_fit <- function(data, scaled) {
  vars <- c("A", "B")
  list(input = list(
    vars = vars,
    idvar = "ID",
    dayvar = "DAY",
    beepvar = "BEEP",
    scaled = scaled,
    scaleWithin = FALSE,
    scale_sds = if (scaled) {
      vapply(data[vars], stats::sd, numeric(1))
    } else {
      stats::setNames(c(1, 1), vars)
    },
    originalData = data
  ))
}

test_that("mlvar_scale_factors() returns the factors for each output scale", {
  d1 <- data.frame(ID = 1, DAY = 1, BEEP = 1:4, A = c(1, 2, 3, 4), B = c(2, 4, 6, 8))
  d2 <- data.frame(ID = 1, DAY = 1, BEEP = 1:4, A = c(1, 3, 5, 7), B = c(2, 4, 6, 8))
  sd1 <- vapply(d1[c("A", "B")], stats::sd, numeric(1))
  sd2 <- vapply(d2[c("A", "B")], stats::sd, numeric(1))
  pooled_sd <- sqrt((sd1^2 + sd2^2) / 2)

  unscaled <- list(fake_mlvar_fit(d1, FALSE), fake_mlvar_fit(d2, FALSE))
  scaled <- list(fake_mlvar_fit(d1, TRUE), fake_mlvar_fit(d2, TRUE))

  # fitted: no transformation
  expect_equal(mlvar_scale_factors(scaled, TRUE, "fitted")[[1]], c(A = 1, B = 1))

  # raw: unscaled fits stay, scaled fits are multiplied by their SDs
  expect_equal(mlvar_scale_factors(unscaled, FALSE, "raw")[[2]], c(A = 1, B = 1))
  expect_equal(mlvar_scale_factors(scaled, TRUE, "raw")[[2]], sd2)

  # standardized: divided by the pooled SDs
  expect_equal(mlvar_scale_factors(unscaled, FALSE, "standardized")[[1]],
               1 / pooled_sd)
  expect_equal(mlvar_scale_factors(scaled, TRUE, "standardized")[[1]],
               sd1 / pooled_sd)
})


#### Tests for mlvar_pool() ####

test_that("errors in mlvar_pool() work", {
  d <- data.frame(ID = 1, DAY = 1, BEEP = 1:4, A = 1:4, B = 1:4)
  fits <- list(fits = list(fake_mlvar_fit(d, FALSE), fake_mlvar_fit(d, TRUE)))

  expect_error(
    mlvar_pool(fits),
    "All fits must use the same `scale` setting.",
    fixed = TRUE
  )

  fit <- fake_mlvar_fit(d, FALSE)
  fit$input$scaleWithin <- TRUE
  expect_error(
    mlvar_pool(list(fits = list(fit, fit))),
    "mlvar_pool() does not support scaleWithin = TRUE.",
    fixed = TRUE
  )

  fit <- fake_mlvar_fit(d, FALSE)
  fit$input$scaled <- NULL
  expect_error(
    mlvar_pool(list(fits = list(fit, fit))),
    "The mlVAR fits contain no scaling information.",
    fixed = TRUE
  )
})

test_that("mlvar_pool() gives the same raw-scale results for scaled and unscaled fits", {
  testthat::skip_if_not_installed("mlVAR")
  testthat::skip_if_not_installed("lme4")

  set.seed(1)
  sim <- mlvar_simulate(
    ntime = 30, nperson = 20, nnode = 2,
    contemporaneous = "orthogonal_re",
    temporal_beta_re_sd_range = c(0.05, 0.1)
  )
  # Two "imputed" datasets that differ slightly
  data_2 <- sim$data
  data_2$V1 <- data_2$V1 + stats::rnorm(nrow(data_2), sd = 0.05)
  imputations <- list(datasets = list(sim$data, data_2))

  fits_raw <- suppressWarnings(mlvar_fits(
    imputations, network_vars = sim$vars, idvar = "ID", beepvar = "time",
    scale = FALSE, mlvar_args = list(verbose = FALSE)
  ))
  fits_scaled <- suppressWarnings(mlvar_fits(
    imputations, network_vars = sim$vars, idvar = "ID", beepvar = "time",
    scale = TRUE, mlvar_args = list(verbose = FALSE)
  ))

  pooled_raw <- suppressWarnings(mlvar_pool(fits_raw, output_scale = "raw"))
  pooled_scaled <- suppressWarnings(mlvar_pool(fits_scaled, output_scale = "raw"))

  expect_equal(pooled_raw$results$Beta$mean, pooled_scaled$results$Beta$mean,
               tolerance = 1e-3)
  expect_equal(pooled_raw$results$Theta$pcor$mean,
               pooled_scaled$results$Theta$pcor$mean, tolerance = 1e-3)
  expect_true(all(is.na(pooled_scaled$results$mu$mean)))
})
