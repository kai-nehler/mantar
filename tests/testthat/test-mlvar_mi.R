# Small long-format ESM dataset: 20 persons x 5 beeps, two network variables
# and one time-invariant auxiliary variable
make_esm_data <- function() {
  set.seed(1)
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


#### Tests for merge_args() ####

test_that("merge_args() ignores duplicated arguments with a warning", {
  expect_warning(
    res <- merge_args(fixed = list(m = 5), extra = list(m = 2, maxit = 3),
                      arg_name = "mice_args"),
    "Ignoring `m` in `mice_args` because the wrapper already supplies these arguments.",
    fixed = TRUE
  )
  expect_equal(res, list(m = 5, maxit = 3))

  expect_error(
    merge_args(fixed = list(m = 5), extra = list(2), arg_name = "mice_args"),
    "All entries in `mice_args` must be named.",
    fixed = TRUE
  )
})


#### Tests for mlvar_to_wide() and mlvar_to_long() ####

test_that("mlvar_to_wide() creates one row per person and missing beeps as NA", {
  dat <- make_esm_data()
  dat <- dat[!(dat$ID == "P01" & dat$beep == 2), ]   # missing row
  dat <- dat[sample(nrow(dat)), ]                    # row order is irrelevant

  shape <- mlvar_to_wide(dat, "ID", "beep", c("A", "B"),
                         auxiliary_vars = "age", planned_beeps = 1:6)

  expect_equal(nrow(shape$wide), 20)
  expect_equal(ncol(shape$wide), 2 * 6 + 1)
  expect_equal(shape$ids, sprintf("P%02d", 1:20))

  col_a2 <- shape$layout$column[shape$layout$var == "A" & shape$layout$beep == 2]
  col_a6 <- shape$layout$column[shape$layout$var == "A" & shape$layout$beep == 6]
  expect_true(is.na(shape$wide[1, col_a2]))
  expect_true(all(is.na(shape$wide[, col_a6])))
})

test_that("mlvar_to_long() reverses mlvar_to_wide()", {
  dat <- make_esm_data()
  shape <- mlvar_to_wide(dat, "ID", "beep", c("A", "B"), auxiliary_vars = "age")
  back <- mlvar_to_long(shape$wide, shape)

  expect_named(back, c("ID", "beep", "A", "B", "age"))
  expect_equal(back, dat, ignore_attr = TRUE)
})


#### Tests for mlvar_mtw_predictors() ####

test_that("mlvar_mtw_predictors() uses all network variables within the time window", {
  dat <- make_esm_data()
  shape <- mlvar_to_wide(dat, "ID", "beep", c("A", "B"), auxiliary_vars = "age")
  layout <- shape$layout

  pred <- mlvar_mtw_predictors(shape, window = 1)
  col_a3 <- layout$column[layout$var == "A" & layout$beep == 3]
  used <- layout[layout$column %in% names(which(pred[col_a3, ] == 1)), ]

  expect_equal(sort(unique(used$beep)), c(2, 3, 4))
  expect_equal(nrow(used), 5)                            # 3 x B, A at 2 and 4
  expect_equal(unname(pred[col_a3, shape$auxiliary_cols]), 1)

  pred_2 <- mlvar_mtw_predictors(shape, window = 2)
  expect_equal(sum(pred_2[col_a3, layout$column]), 2 * 5 - 1)
})


#### Tests for mlvar_complete_grid(), mlvar_2l_setup() and mlvar_from_2l() ####

test_that("mlvar_complete_grid() adds missing beeps as rows", {
  dat <- make_esm_data()
  dat <- dat[!(dat$ID == "P01" & dat$beep == 4), ]

  shape <- mlvar_complete_grid(dat, "ID", "beep", c("A", "B"),
                               auxiliary_vars = "age", planned_beeps = 1:6)
  grid <- shape$grid

  expect_equal(nrow(grid), 20 * 6)
  expect_true(is.integer(grid$.mlvar_id))
  expect_true(is.na(grid$.mlvar_v1[grid$.mlvar_id == 1 & grid$.mlvar_beep == 4]))
  expect_true(all(is.na(grid$.mlvar_v1[grid$.mlvar_beep == 6])))
  expect_equal(grid$.mlvar_aux1[grid$.mlvar_id == 1], rep(dat$age[1], 6))
})

test_that("mlvar_2l_setup() builds the FCS-2L imputation model", {
  dat <- make_esm_data()
  shape <- mlvar_complete_grid(dat, "ID", "beep", c("A", "B"), auxiliary_vars = "age")
  setup <- mlvar_2l_setup(shape)
  pred <- setup$predictor_matrix

  expect_equal(unname(setup$method[c(".mlvar_v1", ".mlvar_v2")]), c("2l.pan", "2l.pan"))
  expect_true(all(startsWith(setup$method[setup$lag_vars], "~ I(")))
  expect_equal(unname(pred[".mlvar_v1", c(".mlvar_id", ".mlvar_v2", ".mlvar_lag1",
                                          ".mlvar_lag2", ".mlvar_aux1")]),
               c(-2, 1, 1, 1, 1))
  expect_equal(unname(pred[".mlvar_v1", ".mlvar_v1"]), 0)
  expect_true(all(setup$where[, setup$lag_vars]))

  setup_rs <- mlvar_2l_setup(shape, random_lag_slopes = TRUE)
  expect_equal(unname(setup_rs$predictor_matrix[".mlvar_v1", setup_rs$lag_vars]),
               c(2, 2))
})

test_that("mlvar_from_2l() restores the original identifiers and names", {
  dat <- make_esm_data()
  names(dat)[names(dat) == "B"] <- "my var"
  shape <- mlvar_complete_grid(dat, "ID", "beep", c("A", "my var"),
                               auxiliary_vars = "age")
  back <- mlvar_from_2l(shape$grid, shape)

  expect_named(back, c("ID", "beep", "A", "my var", "age"))
  expect_equal(back, dat, ignore_attr = TRUE)
})


#### Tests for mlvar_impute() ####

test_that("mlvar_impute() works in wide format", {
  testthat::skip_if_not_installed("mice")
  dat <- make_esm_data()
  dat <- dat[!(dat$ID == "P01" & dat$beep == 2), ]

  imp <- mlvar_impute(dat, idvar = "ID", beepvar = "beep",
                      network_vars = c("A", "B"), auxiliary_vars = "age",
                      nimp = 2, maxit = 2, imp_format = "wide", seed = 1)

  expect_length(imp$datasets, 2)
  expect_equal(nrow(imp$datasets[[1]]), 100)
  expect_false(anyNA(imp$datasets[[1]]))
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
                      nimp = 2, maxit = 2, imp_format = "long", seed = 1)

  completed <- imp$datasets[[1]]
  expect_equal(nrow(completed), 100)
  expect_false(anyNA(completed))
  expect_named(completed, c("ID", "beep", "A", "B", "age"))
  expect_equal(completed$beep[completed$ID == "P01"], 1:5)

  # Observed values are kept
  merged <- merge(dat, completed, by = c("ID", "beep"), suffixes = c("_obs", "_imp"))
  obs <- !is.na(merged$A_obs)
  expect_equal(merged$A_obs[obs], merged$A_imp[obs])

  # The lags are the (imputed) previous values; person mean at the first beep
  internal <- mice::complete(imp$mids, 1)
  expected_lag <- stats::ave(internal$.mlvar_v1, internal$.mlvar_id,
                             FUN = function(z) c(mean(z), z[-length(z)]))
  expect_equal(internal$.mlvar_lag1, expected_lag)
})

test_that("mlvar_impute() ignores imp_method in long format with a warning", {
  testthat::skip_if_not_installed("mice")
  testthat::skip_if_not_installed("pan")

  expect_warning(
    mlvar_impute(make_esm_data(), idvar = "ID", beepvar = "beep",
                 network_vars = c("A", "B"), nimp = 2, maxit = 1,
                 imp_format = "long", imp_method = "pmm"),
    "`imp_method` is ignored for imp_format = 'long'",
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
    run(data = dat, idvar = "ID", beepvar = "ID", network_vars = c("A", "B")),
    "'idvar' and 'beepvar' must be two different columns",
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

  dat_aux <- dat
  dat_aux$age[1] <- 99
  expect_error(
    run(data = dat_aux, idvar = "ID", beepvar = "beep", network_vars = c("A", "B"),
        auxiliary_vars = "age"),
    "Auxiliary variable 'age' is not constant within persons.",
    fixed = TRUE
  )

  expect_error(
    run(data = dat, idvar = "ID", beepvar = "beep", network_vars = c("A", "B"),
        auxiliary_vars = "A"),
    "'network_vars' and 'auxiliary_vars' must not contain overlapping variables.",
    fixed = TRUE
  )

  expect_error(
    run(data = dat, idvar = "ID", beepvar = "beep", network_vars = c("A", "B"),
        window = 0),
    "'window' must be a single positive integer.",
    fixed = TRUE
  )
})


#### Tests for mlvar_fits() and mlvar_mi() ####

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
})

test_that("mlvar_mi() runs the complete workflow", {
  testthat::skip_if_not_installed("mice")
  testthat::skip_if_not_installed("pan")
  testthat::skip_if_not_installed("mlVAR")
  testthat::skip_if_not_installed("lme4")

  set.seed(1)
  sim <- mlvar_simulate(ntime = 30, nperson = 20, nnode = 2,
                        contemporaneous = "orthogonal_re",
                        temporal_beta_re_sd_range = c(0.05, 0.1))
  dat <- sim$data
  dat$V1[sample(nrow(dat), 60)] <- NA

  for (format in c("wide", "long")) {
    res <- suppressWarnings(mlvar_mi(
      dat, idvar = "ID", beepvar = "time", network_vars = sim$vars,
      nimp = 2, maxit = 2, imp_format = format, output_scale = "raw",
      seed = 1, mlvar_args = list(verbose = FALSE)
    ))

    expect_s3_class(res, "mlvar_mi")
    expect_equal(res$output_scale, "raw")
    expect_equal(dim(res$results$Beta$mean), c(2, 2, 1))
    expect_false(anyNA(res$results$Beta$mean))
  }
})
