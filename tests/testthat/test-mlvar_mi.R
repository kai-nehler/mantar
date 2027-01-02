# Small long-format ESM dataset: 20 persons x 5 beeps, two network variables
# and one time-invariant auxiliary variable
make_esm_data <- function() {
  set.seed(1901)
  dat <- data.frame(
    ID = rep(sprintf("P%02d", 1:20), each = 5),
    beep = rep(1:5, times = 20),
    A = stats::rnorm(100),
    B = stats::rnorm(100),
    age = rep(sample(20:70, 20), each = 5)
  )
  dat$A[c(3, 12, 45, 78)] <- NA
  dat$B[c(7, 20, 51, 90)] <- NA
  dat
}


#### Tests for mlvar_mi() ----

test_that("mlvar_mi() runs the complete workflow", {
  testthat::skip_if_not_installed("mice")
  testthat::skip_if_not_installed("pan")
  testthat::skip_if_not_installed("mlVAR")
  testthat::skip_if_not_installed("lme4")

  set.seed(1901)
  sim <- mlvar_simulate(nbeep = 30, nperson = 20, nnode = 2,
                        contemporaneous = "orthogonal_re",
                        beta_re_sd_range = c(0.03, 0.04))
  dat <- sim$data
  dat$V1[sample(nrow(dat), 60)] <- NA

  for (format in c("wide", "long")) {
    res <- suppressWarnings(mlvar_mi(
      dat, idvar = "ID", beepvar = "beep", network_vars = sim$vars,
      nimp = 2, maxit = 2, imp_format = format, output_scale = "raw",
      seed = 1901
    ))

    expect_s3_class(res, "mantar_mlvar_mi")
    expect_equal(res$output_scale, "raw")
    expect_equal(dim(res$results$Beta$mean), c(2, 2, 1))
    expect_false(anyNA(res$results$Beta$mean))
  }
})

test_that("mlvar_mi() shows messages or the output of mice and mlVAR", {
  testthat::skip_if_not_installed("mice")
  testthat::skip_if_not_installed("mlVAR")
  testthat::skip_if_not_installed("lme4")

  set.seed(1901)
  sim <- mlvar_simulate(nbeep = 30, nperson = 20, nnode = 2,
                        contemporaneous = "orthogonal_re",
                        beta_re_sd_range = c(0.03, 0.04))
  dat <- sim$data
  dat$V1[sample(nrow(dat), 60)] <- NA

  run <- function(verbose) {
    suppressWarnings(mlvar_mi(
      dat, idvar = "ID", beepvar = "beep", network_vars = sim$vars,
      nimp = 2, maxit = 2, imp_format = "wide", seed = 1901, verbose = verbose
    ))
  }

  # Default: one message per step, no output of mice and mlVAR
  log <- capture.output(messages <- testthat::capture_messages(res <- run(FALSE)))
  expect_length(log, 0)
  expect_true("Imputing missing values (2 imputations, 2 iterations)\n" %in% messages)
  expect_true("Estimating the models (2 data sets)\n" %in% messages)

  # verbose = TRUE: iteration log of mice and progress bars of mlVAR
  log <- capture.output(
    messages <- testthat::capture_messages(res_verbose <- run(TRUE))
  )
  expect_true(any(grepl("iter", log)))
  expect_true(any(grepl("100%", log)))
  expect_false(any(grepl("Imputing missing values|\\(2 data sets\\)", messages)))

  # The output does not affect the results
  expect_equal(res$results, res_verbose$results)
})


test_that("errors in mlvar_mi() work", {
  dat <- make_esm_data()

  # These checks come before any package is needed
  expect_error(
    mlvar_mi(dat, idvar = "ID", beepvar = "beep", network_vars = c("A", "B"),
             nimp = 2, maxit = 1, estimator = "lm"),
    "mlvar_mi() supports only estimator = 'lmer'.",
    fixed = TRUE
  )

  expect_error(
    mlvar_mi(dat, idvar = "ID", beepvar = "beep", network_vars = c("A", "B"),
             nimp = 2, maxit = 1, AR = TRUE),
    "mlvar_mi() supports only AR = FALSE.",
    fixed = TRUE
  )

  # This check comes after the check for the required packages
  testthat::skip_if_not_installed("mice")
  testthat::skip_if_not_installed("mlVAR")
  testthat::skip_if_not_installed("lme4")

  names(dat)[names(dat) == "B"] <- "my var"
  names(dat)[names(dat) == "ID"] <- "my id"
  expect_error(
    mlvar_mi(dat, idvar = "my id", beepvar = "beep",
             network_vars = c("A", "my var")),
    "Please rename: 'my var', 'my id'.",
    fixed = TRUE
  )
})


#### Tests for mlvar_impute() ----

test_that("mlvar_impute() works in wide format", {
  testthat::skip_if_not_installed("mice")
  dat <- make_esm_data()
  dat <- dat[!(dat$ID == "P01" & dat$beep == 2), ]

  imp <- mlvar_impute(dat, idvar = "ID", beepvar = "beep",
                      network_vars = c("A", "B"), auxiliary_vars = "age",
                      nimp = 2, maxit = 2, imp_format = "wide", seed = 1901)

  expect_length(imp$datasets, 2)
  expect_equal(nrow(imp$datasets[[1]]), 100)
  expect_false(anyNA(imp$datasets[[1]]))
  # Normal model by default, as the network variables are continuous
  expect_equal(unique(imp$imp_method[imp$imp_method != ""]), "norm")
  expect_equal(imp$window, 1)
})

test_that("mlvar_impute() works in long format with passive lags", {
  testthat::skip_if_not_installed("mice")
  testthat::skip_if_not_installed("pan")
  dat <- make_esm_data()
  dat <- dat[!(dat$ID == "P01" & dat$beep == 2), ]

  imp <- mlvar_impute(dat, idvar = "ID", beepvar = "beep",
                      network_vars = c("A", "B"), auxiliary_vars = "age",
                      nimp = 2, maxit = 2, imp_format = "long", seed = 1901)

  completed <- imp$datasets[[1]]
  expect_equal(nrow(completed), 100)
  expect_false(anyNA(completed))
  expect_named(completed, c("ID", "beep", "A", "B", "age"))
  # The missing row of P01 is added and imputed
  expect_equal(completed$beep[completed$ID == "P01"], 1:5)

  # Observed values are kept
  merged <- merge(dat, completed, by = c("ID", "beep"), suffixes = c("_obs", "_imp"))
  obs <- !is.na(merged$A_obs)
  expect_equal(merged$A_obs[obs], merged$A_imp[obs])

  # The lags are the (imputed) previous values; person mean at the first beep
  internal <- mice::complete(imp$mids, 1)
  expected_lag <- stats::ave(internal$A, internal$.mlvar_id,
                             FUN = function(z) c(mean(z), z[-length(z)]))
  expect_equal(internal$A_lag1, expected_lag)
})

test_that("mlvar_impute() uses character auxiliary variables as predictors", {
  testthat::skip_if_not_installed("mice")
  dat <- make_esm_data()
  dat$group <- ifelse(dat$age > 45, "old", "young")

  # Without the conversion to a factor, mice logs the variable as constant
  imp <- mlvar_impute(dat, idvar = "ID", beepvar = "beep",
                      network_vars = c("A", "B"), auxiliary_vars = "group",
                      nimp = 2, maxit = 1, imp_format = "wide", seed = 1901)

  expect_null(imp$mids$loggedEvents)
  expect_true(all(imp$predictor_matrix[imp$imp_method != "", "group"] == 1))
})

test_that("mlvar_impute() ignores imp_method in long format with a warning", {
  testthat::skip_if_not_installed("mice")
  testthat::skip_if_not_installed("pan")

  expect_warning(
    mlvar_impute(make_esm_data(), idvar = "ID", beepvar = "beep",
                 network_vars = c("A", "B"), nimp = 2, maxit = 1,
                 imp_format = "long", imp_method = "pmm", seed = 1901),
    "`imp_method` is ignored for imp_format = 'long'; network variables are imputed with '2l.pan'.",
    fixed = TRUE
  )
})

test_that("errors in mlvar_impute() work", {
  testthat::skip_if_not_installed("mice")
  dat <- make_esm_data()
  run <- function(...) {
    mlvar_impute(nimp = 2, maxit = 1, imp_format = "wide", ...)
  }

  expect_error(
    run(data = as.matrix(dat), idvar = "ID", beepvar = "beep",
        network_vars = c("A", "B")),
    "`data` must be a data frame.",
    fixed = TRUE
  )

  # Variable selection
  expect_error(
    run(data = dat, idvar = "ID", beepvar = "beep", network_vars = c("A", "X")),
    "Unknown variable name(s) in 'network_vars': X",
    fixed = TRUE
  )

  expect_error(
    run(data = dat, idvar = "ID", beepvar = "beep", network_vars = 3:4),
    "'network_vars' must be a character vector of column names.",
    fixed = TRUE
  )

  expect_error(
    run(data = dat, idvar = "ID", beepvar = "beep", network_vars = c("A", "B"),
        auxiliary_vars = "A"),
    "'network_vars' and 'auxiliary_vars' must not contain overlapping variables.",
    fixed = TRUE
  )

  # Person and beep identifiers
  expect_error(
    run(data = dat, idvar = "ID", beepvar = "ID", network_vars = c("A", "B")),
    "'idvar' and 'beepvar' must be two different columns that are not part of 'network_vars'.",
    fixed = TRUE
  )

  dat_dup <- rbind(dat, dat[1, ])
  expect_error(
    run(data = dat_dup, idvar = "ID", beepvar = "beep", network_vars = c("A", "B")),
    "Each combination of 'idvar' and 'beepvar' must occur only once.",
    fixed = TRUE
  )

  expect_error(
    run(data = dat, idvar = "ID", beepvar = "beep", network_vars = c("A", "B"),
        planned_beeps = 1:3),
    "'data' contains beeps that are not part of 'planned_beeps'.",
    fixed = TRUE
  )

  expect_error(
    run(data = dat, idvar = "ID", beepvar = "beep", network_vars = c("A", "B"),
        planned_beeps = c(1:5, 7)),
    "'planned_beeps' must not contain gaps",
    fixed = TRUE
  )

  # Auxiliary variables must be constant within persons
  dat_aux <- dat
  dat_aux$age[1] <- 99
  expect_error(
    run(data = dat_aux, idvar = "ID", beepvar = "beep", network_vars = c("A", "B"),
        auxiliary_vars = "age"),
    "Auxiliary variable 'age' is not constant within persons.",
    fixed = TRUE
  )

  # Format-specific arguments
  expect_error(
    run(data = dat, idvar = "ID", beepvar = "beep", network_vars = c("A", "B"),
        window = 0),
    "'window' must be a single positive integer.",
    fixed = TRUE
  )

  # Occasion without any observed value in wide format
  expect_error(
    run(data = dat, idvar = "ID", beepvar = "beep", network_vars = c("A", "B"),
        planned_beeps = 1:6),
    "Affected occasion(s): 6. Use imp_format = 'long' instead.",
    fixed = TRUE
  )

  # negative beeps
  dat_neg <- dat
  dat_neg$beep[1] <- -1
  expect_error(
    run(data = dat_neg, idvar = "ID", beepvar = "beep", network_vars = c("A", "B")),
    "'beepvar' must contain non-negative whole numbers.",
    fixed = TRUE
  )

  testthat::skip_if_not_installed("pan")
  expect_error(
    mlvar_impute(dat, idvar = "ID", beepvar = "beep", network_vars = c("A", "B"),
                 nimp = 2, maxit = 1, imp_format = "long", random_lag_slopes = NA),
    "random_lag_slopes must be TRUE or FALSE.",
    fixed = TRUE
  )
})


#### Tests for mlvar_fits() ----

test_that("mlvar_fits() drops the temporal models if requested", {
  testthat::skip_if_not_installed("mlVAR")
  testthat::skip_if_not_installed("lme4")

  set.seed(1901)
  sim <- mlvar_simulate(nbeep = 30, nperson = 20, nnode = 2,
                        contemporaneous = "orthogonal_re",
                        beta_re_sd_range = c(0.03, 0.04))
  imputations <- list(datasets = list(sim$data, sim$data))

  fits <- suppressWarnings(mlvar_fits(
    imputations, idvar = sim$idvar, beepvar = sim$beepvar,
    network_vars = sim$vars
  ))

  # Default: the temporal models are dropped, everything needed for pooling is kept
  expect_null(fits$fits[[1]]$output$temporal)
  expect_length(fits$fits[[1]]$output$contemporaneous, 2)
  expect_false(is.null(fits$fits[[1]]$results$Beta$SD))

  fits_kept <- suppressWarnings(mlvar_fits(
    imputations, idvar = sim$idvar, beepvar = sim$beepvar,
    network_vars = sim$vars, keep_temporal_models = TRUE
  ))
  expect_length(fits_kept$fits[[1]]$output$temporal, 2)
})

test_that("errors in mlvar_fits() work", {
  testthat::skip_if_not_installed("mlVAR")

  expect_error(
    mlvar_fits(list(datasets = list()), network_vars = "A", idvar = "ID",
               estimator = "lm"),
    "mlvar_fits() supports only estimator = 'lmer'.",
    fixed = TRUE
  )

  expect_error(
    mlvar_fits(list(datasets = list()), network_vars = "A", idvar = "ID",
               AR = TRUE),
    "mlvar_fits() supports only AR = FALSE.",
    fixed = TRUE
  )

  expect_error(
    mlvar_fits(list(datasets = list()), network_vars = "my var", idvar = "ID"),
    "Please rename: 'my var'.",
    fixed = TRUE
  )
})


#### Tests for merge_args() ----

test_that("merge_args() combines fixed and extra arguments", {
  res <- merge_args(fixed = list(m = 5), extra = list(maxit = 3),
                    arg_name = "mice_args")

  expect_equal(res, list(m = 5, maxit = 3))
  expect_equal(merge_args(fixed = list(m = 5), extra = list(), arg_name = "mice_args"),
               list(m = 5))
})

test_that("merge_args() ignores duplicated arguments with a warning", {
  expect_warning(
    res <- merge_args(fixed = list(m = 5), extra = list(m = 2, maxit = 3),
                      arg_name = "mice_args"),
    "Ignoring `m` in `mice_args` because the wrapper already supplies these arguments.",
    fixed = TRUE
  )
  # The value supplied by the wrapper is kept
  expect_equal(res, list(m = 5, maxit = 3))
})

test_that("errors in merge_args() work", {
  expect_error(
    merge_args(fixed = list(m = 5), extra = list(2), arg_name = "mice_args"),
    "All entries in `mice_args` must be named.",
    fixed = TRUE
  )
})


#### Tests for mlvar_to_wide() ----

test_that("mlvar_to_wide() creates one row per person and missing beeps as NA", {
  dat <- make_esm_data()
  dat <- dat[!(dat$ID == "P01" & dat$beep == 2), ]
  # The row order of the input is irrelevant
  dat <- dat[sample(nrow(dat)), ]

  shape <- mlvar_to_wide(dat, "ID", "beep", c("A", "B"),
                         auxiliary_vars = "age", planned_beeps = 1:6)

  expect_equal(nrow(shape$wide), 20)
  expect_equal(ncol(shape$wide), 2 * 6 + 1)
  expect_equal(shape$ids, sprintf("P%02d", 1:20))

  # Beep 2 of P01 is missing as a row; beep 6 is planned but never observed
  col_a2 <- shape$layout$column[shape$layout$var == "A" & shape$layout$beep == 2]
  col_a6 <- shape$layout$column[shape$layout$var == "A" & shape$layout$beep == 6]
  expect_true(is.na(shape$wide[1, col_a2]))
  expect_true(all(is.na(shape$wide[, col_a6])))
})


#### Tests for mlvar_mtw_predictors() ----

test_that("mlvar_mtw_predictors() uses all network variables within the time window", {
  dat <- make_esm_data()
  shape <- mlvar_to_wide(dat, "ID", "beep", c("A", "B"), auxiliary_vars = "age")
  layout <- shape$layout

  pred <- mlvar_mtw_predictors(shape, window = 1)
  col_a3 <- layout$column[layout$var == "A" & layout$beep == 3]
  used <- layout[layout$column %in% names(which(pred[col_a3, ] == 1)), ]

  # A at beep 3 is predicted by B at beeps 2-4 and by A at beeps 2 and 4
  expect_equal(sort(unique(used$beep)), c(2, 3, 4))
  expect_equal(nrow(used), 5)
  expect_equal(unname(pred[col_a3, shape$auxiliary_cols]), 1)

  # A window of 2 covers beeps 1-5: 2 variables x 5 beeps minus A itself
  pred_2 <- mlvar_mtw_predictors(shape, window = 2)
  expect_equal(sum(pred_2[col_a3, layout$column]), 2 * 5 - 1)
})


#### Tests for mlvar_to_long() ----

test_that("mlvar_to_long() reverses mlvar_to_wide()", {
  dat <- make_esm_data()
  shape <- mlvar_to_wide(dat, "ID", "beep", c("A", "B"), auxiliary_vars = "age")
  back <- mlvar_to_long(shape$wide, shape)

  expect_named(back, c("ID", "beep", "A", "B", "age"))
  expect_equal(back, dat, ignore_attr = TRUE)
})


#### Tests for mlvar_complete_grid() ----

test_that("mlvar_complete_grid() adds missing beeps as rows", {
  dat <- make_esm_data()
  dat <- dat[!(dat$ID == "P01" & dat$beep == 4), ]

  shape <- mlvar_complete_grid(dat, "ID", "beep", c("A", "B"),
                               auxiliary_vars = "age", planned_beeps = 1:6)
  grid <- shape$grid

  expect_equal(nrow(grid), 20 * 6)
  # Multilevel imputation methods require an integer cluster variable
  expect_true(is.integer(grid$.mlvar_id))
  expect_true(is.na(grid$A[grid$.mlvar_id == 1 & grid$.mlvar_beep == 4]))
  expect_true(all(is.na(grid$A[grid$.mlvar_beep == 6])))
  expect_equal(grid$age[grid$.mlvar_id == 1], rep(dat$age[1], 6))
})

test_that("mlvar_complete_grid() adds beeps that are missing for all persons", {
  dat <- make_esm_data()
  dat <- dat[dat$beep != 3, ]

  shape <- mlvar_complete_grid(dat, "ID", "beep", c("A", "B"))

  expect_equal(shape$planned_beeps, 1:5)
  expect_true(all(is.na(shape$grid$A[shape$grid$.mlvar_beep == 3])))
})

#### Tests for mlvar_2l_setup() ----

test_that("mlvar_2l_setup() builds the FCS-2L imputation model", {
  dat <- make_esm_data()
  shape <- mlvar_complete_grid(dat, "ID", "beep", c("A", "B"), auxiliary_vars = "age")
  setup <- mlvar_2l_setup(shape)
  pred <- setup$predictor_matrix

  expect_equal(unname(setup$method[c("A", "B")]), c("2l.pan", "2l.pan"))
  # Lags are passive variables, recomputed in every row and iteration
  expect_true(all(startsWith(setup$method[setup$lag_vars], "~ I(")))
  expect_true(all(setup$where[, setup$lag_vars]))

  # Person as cluster (-2), other variable, both lags and auxiliary as fixed effects
  expect_equal(unname(pred["A", c(".mlvar_id", "B", "A_lag1",
                                          "B_lag1", "age")]),
               c(-2, 1, 1, 1, 1))
  expect_equal(unname(pred["A", "A"]), 0)
})

test_that("mlvar_2l_setup() uses random slopes for the lags if requested", {
  dat <- make_esm_data()
  shape <- mlvar_complete_grid(dat, "ID", "beep", c("A", "B"))
  setup <- mlvar_2l_setup(shape, random_lag_slopes = TRUE)

  expect_equal(unname(setup$predictor_matrix["A", setup$lag_vars]), c(2, 2))
})

test_that("mlvar_2l_setup() keeps the lags separate from variables with the same name", {
  dat <- make_esm_data()
  names(dat)[names(dat) == "B"] <- "A_lag1"
  shape <- mlvar_complete_grid(dat, "ID", "beep", c("A", "A_lag1"))
  setup <- mlvar_2l_setup(shape)

  expect_false(any(duplicated(names(setup$data))))
  expect_equal(setup$data$A_lag1, shape$grid$A_lag1)
})


#### Tests for mlvar_from_2l() ----

test_that("mlvar_from_2l() restores the original identifiers and names", {
  dat <- make_esm_data()
  # Non-syntactic names are replaced internally and must be restored
  names(dat)[names(dat) == "B"] <- "my var"
  shape <- mlvar_complete_grid(dat, "ID", "beep", c("A", "my var"),
                               auxiliary_vars = "age")
  back <- mlvar_from_2l(shape$grid, shape)

  expect_named(back, c("ID", "beep", "A", "my var", "age"))
  expect_equal(back, dat, ignore_attr = TRUE)
})
