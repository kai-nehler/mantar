#### Tests for cor_calc() ----

test_that("cor_calc() works with treating variables as continuous", {
  res <- cor_calc(data = mantar_dummy_full_cat, ordered = FALSE)

  expect_type(res, "list")
  expect_true(all(res$cor_method[lower.tri(res$cor_method)] == "pearson"))
  expect_equal(res$means, colMeans(scale(mantar_dummy_full_cat)))
  expect_null(res$args$missing_handling)
  expect_null(res$args$nimp)
})

test_that("cor_calc() works with treating variables as ordered categorical", {
  res <- cor_calc(data = mantar_dummy_full_cat, ordered = rep(TRUE, 8))

  expect_type(res, "list")
  expect_true(is.numeric(res$mat))
  expect_true("matrix" %in% class(res$mat))
  expect_true(all(res$cor_method[lower.tri(res$cor_method)] == "polychoric"))
})

test_that("cor_calc() recycles ordered if length 1", {
  res <- cor_calc(data = mantar_dummy_full_cat, ordered = TRUE)

  expect_true(all(res$cor_method[lower.tri(res$cor_method)] == "polychoric"))
})

test_that("cor_calc() works with mixed variable types", {
  res <- cor_calc(
    data = mantar_dummy_full_mix,
    ordered = c(FALSE, FALSE, TRUE, TRUE, FALSE, FALSE, TRUE, TRUE)
  )

  expect_type(res, "list")
  expect_true(is.numeric(res$mat))
  expect_true("matrix" %in% class(res$mat))
  expect_true(all(c("pearson", "polychoric", "polyserial") %in%
                    res$cor_method[lower.tri(res$cor_method)]))
})

test_that("cor_calc() expects one entry of ordered per network variable", {
  res <- cor_calc(
    data = mantar_dummy_mis_cont,
    network_vars = 1:6,
    auxiliary_vars = 7:8,
    ordered = rep(FALSE, 6),
    missing_handling = "two-step-em"
  )

  # cor_method only covers the network variables, not the auxiliary ones
  expect_equal(dim(res$cor_method), c(6L, 6L))
})

test_that("cor_calc() converts ordered factors to integer scores", {
  dat_ord <- mantar_dummy_full_cat
  dat_ord[[1]] <- factor(dat_ord[[1]], ordered = TRUE)

  # An ordered factor must give the same result as its integer scores
  res_num <- cor_calc(data = mantar_dummy_full_cat, ordered = TRUE)
  res_ord <- cor_calc(data = dat_ord, ordered = TRUE)
  expect_equal(res_ord$mat, res_num$mat)

  # Ordered auxiliary variables are allowed for two-step-em
  dat_aux <- mantar_dummy_mis_cont
  dat_aux$group <- factor(rep(c("low", "mid", "high"), length.out = nrow(dat_aux)),
                          levels = c("low", "mid", "high"), ordered = TRUE)
  res_em <- cor_calc(data = dat_aux, network_vars = 1:8, auxiliary_vars = "group",
                     missing_handling = "two-step-em")
  expect_equal(dim(res_em$mat), c(8L, 8L))
})

test_that("cor_calc() works with an unordered factor as auxiliary variable", {
  set.seed(1901)
  dat <- mantar_dummy_mis_cont
  dat$group <- factor(rep(c("a", "b", "c"), length.out = nrow(dat)))
  dat$group[seq(1, nrow(dat), by = 10)] <- NA

  res <- cor_calc(
    data = dat,
    network_vars = 1:8,
    auxiliary_vars = "group",
    missing_handling = "stacked-mi",
    nimp = 2
  )

  expect_equal(dim(res$mat), c(8L, 8L))
  expect_equal(rownames(res$mat), colnames(mantar_dummy_mis_cont))
  expect_equal(names(res$means), colnames(mantar_dummy_mis_cont))
  expect_equal(dim(res$cor_method), c(8L, 8L))
  expect_equal(unname(res$imputed_data$method["group"]), "polyreg")
})

test_that("cor_calc() converts character auxiliary variables to factors", {
  set.seed(1901)
  dat <- mantar_dummy_mis_cont
  dat$group <- rep(c("a", "b", "c"), length.out = nrow(dat))
  dat$group[seq(1, nrow(dat), by = 10)] <- NA

  res <- cor_calc(
    data = dat,
    network_vars = 1:8,
    auxiliary_vars = "group",
    missing_handling = "stacked-mi",
    nimp = 2
  )

  expect_true(is.factor(res$imputed_data$data$group))
  expect_equal(unname(res$imputed_data$method["group"]), "polyreg")
  expect_null(res$imputed_data$loggedEvents)
})

test_that("cor_calc() uses polychoric correlations for network variables with non-syntactic names", {
  dat <- mantar_dummy_mis_cat
  dat_space <- dat
  colnames(dat_space)[1:2] <- c("var one", "var two")

  res <- cor_calc(data = dat, ordered = TRUE, missing_handling = "stacked-mi",
                  nimp = 2, seed = 1901)
  res_space <- cor_calc(data = dat_space, ordered = TRUE, missing_handling = "stacked-mi",
                        nimp = 2, seed = 1901)

  # Same seed, so renaming the variables must not change the estimates
  expect_equal(rownames(res_space$mat)[1:2], c("var one", "var two"))
  expect_equal(unname(res_space$mat), unname(res$mat))
})

test_that("cor_calc() uses user-specified imputation methods", {
  set.seed(1901)
  res <- cor_calc(
    data = mantar_dummy_mis_cat,
    ordered = TRUE,
    missing_handling = "stacked-mi",
    nimp = 2,
    imp_method = c("polr", rep("pmm", 7))
  )

  expect_equal(unname(res$imputed_data$method[1]), "polr")
  expect_true(is.ordered(res$imputed_data$data[[1]]))
  expect_equal(dim(res$mat), c(8L, 8L))
})

test_that("cor_calc() warns about binary network variables", {
  dat <- mantar_dummy_full_cont
  dat$binary <- rep(c(0, 1), length.out = nrow(dat))

  expect_warning(
    cor_calc(data = dat, ordered = c(rep(FALSE, 8), TRUE)),
    "Binary network variable(s): binary.",
    fixed = TRUE
  )

  expect_warning(
    cor_calc(data = dat, ordered = FALSE),
    "Binary variables with ordered = FALSE enter the correlation matrix with Pearson (phi) correlations",
    fixed = TRUE
  )
})

test_that("cor_calc() warns if ordered also covers the auxiliary variables", {
  expect_warning(
    cor_calc(
      data = mantar_dummy_mis_cont,
      network_vars = 1:6,
      auxiliary_vars = 7:8,
      ordered = rep(FALSE, 8),
      missing_handling = "two-step-em"
    ),
    "`ordered` now only refers to the variables in `network_vars`.",
    fixed = TRUE
  )
})

test_that("cor_calc() passes seed and mice_args to mice", {
  res <- cor_calc(data = mantar_dummy_mis_cont, missing_handling = "stacked-mi",
                  nimp = 2, maxit = 2, seed = 1901)
  res_same <- cor_calc(data = mantar_dummy_mis_cont, missing_handling = "stacked-mi",
                       nimp = 2, maxit = 2, seed = 1901)
  res_donors <- cor_calc(data = mantar_dummy_mis_cont, missing_handling = "stacked-mi",
                         nimp = 2, maxit = 2, seed = 1901,
                         mice_args = list(donors = 1))

  expect_equal(res$mat, res_same$mat)
  expect_false(isTRUE(all.equal(res$mat, res_donors$mat)))
  expect_equal(res$imputed_data$iteration, 2)
})

test_that("cor_calc() ignores mice_args that are set internally with a warning", {
  expect_warning(
    res <- cor_calc(data = mantar_dummy_mis_cont, missing_handling = "stacked-mi",
                    nimp = 2, maxit = 2, mice_args = list(m = 3)),
    "Ignoring `m` in `mice_args`",
    fixed = TRUE
  )
  expect_equal(res$imputed_data$m, 2)
})

test_that("cor_calc() ignores lavaan_args that are set internally with a warning", {

  expect_warning(
    cor_calc(data = mantar_dummy_mis_cont, missing_handling = "two-step-em",
             lavaan_args = list(output = "cor")),
    "Ignoring `output` in `lavaan_args`",
    fixed = TRUE
  )
})


test_that("cor_calc() shows a message or the iteration log of mice during the imputation", {
  # Default: only the message
  log <- capture.output(
    expect_message(
      cor_calc(data = mantar_dummy_mis_cont, missing_handling = "stacked-mi",
               nimp = 2, maxit = 3),
      "Imputing missing values (2 imputations, 3 iterations)",
      fixed = TRUE
    )
  )
  expect_length(log, 0)

  # verbose = TRUE: only the iteration log
  log <- capture.output(
    expect_no_message(
      cor_calc(data = mantar_dummy_mis_cont, missing_handling = "stacked-mi",
               nimp = 2, maxit = 3, verbose = TRUE)
    )
  )
  expect_true(any(grepl("iter", log)))
})

test_that("errors in cor_calc() work", {
  # Specification of ordered
  expect_error(
    cor_calc(data = mantar_dummy_full_cat, ordered = c(FALSE, TRUE)),
    "If `ordered` has length > 1, its length must equal the number of network variables (p = 8).",
    fixed = TRUE
  )

  expect_error(
    cor_calc(data = mantar_dummy_full_cat, ordered = NA),
    "`ordered` must not contain NA.",
    fixed = TRUE
  )

  expect_error(
    cor_calc(data = mantar_dummy_full_cat, ordered = "yes"),
    "All entries of `ordered` must be logical (TRUE/FALSE).",
    fixed = TRUE
  )

  expect_error(
    cor_calc(
      data = mantar_dummy_mis_cont,
      network_vars = 1:6,
      auxiliary_vars = 7:8,
      ordered = rep(FALSE, 7),
      missing_handling = "two-step-em"
    ),
    "If `ordered` has length > 1, its length must equal the number of network variables (p = 6).",
    fixed = TRUE
  )

  # two-step-em cannot handle ordered variables; one missing value is enough
  # to trigger the missing data handling
  dat <- mantar_dummy_full_cat
  dat[1, 1] <- NA
  expect_error(
    cor_calc(data = dat, ordered = TRUE, missing_handling = "two-step-em"),
    "'two-step-em' treats all variables as continuous and cannot handle ordered variables. Either set ordered = FALSE or choose a different missing data method.",
    fixed = TRUE
  )

  # Auxiliary variables
  dat <- mantar_dummy_mis_cont
  dat$group <- factor(rep(c("a", "b", "c"), length.out = nrow(dat)))

  expect_error(
    cor_calc(data = dat, network_vars = 1:8, auxiliary_vars = "group",
             missing_handling = "two-step-em"),
    "All variables selected in 'auxiliary_vars' must be numeric or ordered factors when 'missing_handling' is 'two-step-em'",
    fixed = TRUE
  )

  expect_error(
    cor_calc(data = dat, network_vars = 1:8, auxiliary_vars = "group",
             missing_handling = "pairwise"),
    "'auxiliary_vars' can only be used with 'two-step-em' or 'stacked-mi'.",
    fixed = TRUE
  )

  expect_error(
    cor_calc(data = dat, network_vars = 1:8, auxiliary_vars = "group",
             missing_handling = "listwise"),
    "'auxiliary_vars' can only be used with 'two-step-em' or 'stacked-mi'.",
    fixed = TRUE
  )

  expect_error(
    cor_calc(data = mantar_dummy_full_cont, network_vars = 1:6, auxiliary_vars = 7:8,
             missing_handling = "stacked-mi"),
    "'auxiliary_vars' were supplied, but all selected network variables are fully observed. Remove 'auxiliary_vars' to continue.",
    fixed = TRUE
  )

  expect_error(
    cor_calc(data = dat, network_vars = c(1, 9), missing_handling = "stacked-mi"),
    "All variables selected in 'network_vars' must be numeric or ordered factors.",
    fixed = TRUE
  )

  # Imputation methods
  expect_error(
    cor_calc(data = mantar_dummy_mis_cat, missing_handling = "stacked-mi",
             imp_method = "pmm"),
    "'imp_method' must be NULL or contain one entry per variable in 'network_vars' and 'auxiliary_vars' (p = 8).",
    fixed = TRUE
  )


  # Unknown lavaan options: two-step EM
  expect_error(
    cor_calc(data = mantar_dummy_mis_cont, missing_handling = "two-step-em",
             lavaan_args = list(notanoption = 1)),
    "notanoption"
  )
  # Unknown lavaan options: polychoric correlations with complete data,
  # listwise deletion and stacked MI
  expect_error(
    cor_calc(data = mantar_dummy_full_cat, ordered = TRUE,
             lavaan_args = list(notanoption = 1)),
    "notanoption"
  )
  expect_error(
    cor_calc(data = mantar_dummy_mis_cat, ordered = TRUE, missing_handling = "listwise",
             lavaan_args = list(notanoption = 1)),
    "notanoption"
  )
  expect_error(
    cor_calc(data = mantar_dummy_mis_cat, ordered = TRUE, missing_handling = "stacked-mi",
             nimp = 2, maxit = 1, lavaan_args = list(notanoption = 1)),
    "notanoption"
  )

  # Output during the imputation
  expect_error(
    cor_calc(data = mantar_dummy_mis_cont, verbose = "yes"),
    "verbose must be TRUE or FALSE.",
    fixed = TRUE
  )
})




#### Tests for chosen_vars_handling() ----

test_that("chosen_vars_handling() returns network variable names", {
  dat <- data.frame(a = 1:3, b = 2:4, c = 3:5)

  expect_equal(
    chosen_vars_handling(vars = c(1, 3), data = dat, type = "network"),
    c("a", "c")
  )
})

test_that("chosen_vars_handling() returns auxiliary variable names", {
  dat <- data.frame(a = 1:3, b = 2:4, c = 3:5)

  expect_equal(
    chosen_vars_handling(vars = c(2, 3), data = dat, type = "auxiliary"),
    c("b", "c")
  )
})

test_that("errors in chosen_vars_handling() work", {
  dat <- data.frame(a = 1:3, b = 2:4, c = 3:5)
  mat <- diag(3)
  colnames(mat) <- rownames(mat) <- c("a", "b", "c")

  expect_error(
    chosen_vars_handling(vars = c(1, 4), data = dat, type = "network"),
    "'network_vars' contains indices outside the valid range 1 to 3.",
    fixed = TRUE
  )

  expect_error(
    chosen_vars_handling(vars = "b", mat = mat, type = "auxiliary"),
    "'auxiliary_vars' can only be used when raw data are provided via 'data', not when a correlation matrix is supplied via 'mat'.",
    fixed = TRUE
  )

  expect_error(
    chosen_vars_handling(vars = c("b", "d"), data = dat, type = "auxiliary"),
    "Unknown variable name(s) in 'auxiliary_vars': d",
    fixed = TRUE
  )
})




#### Tests for run_with_progress() ----

test_that("run_with_progress() shows the message and returns the output of the function", {
  expect_message(
    res <- run_with_progress(function() 1 + 1, msg = "Computing", verbose = FALSE),
    "Computing"
  )
  expect_equal(res, 2)

  expect_no_message(
    res <- run_with_progress(function() 1 + 1, msg = "Computing", verbose = TRUE)
  )
  expect_equal(res, 2)
})

test_that("run_with_progress() shows a progress bar unless the message is suppressed", {
  testthat::skip_if_not_installed("progressr")

  # Progress bars are only shown in interactive sessions by default
  old <- options(progressr.enable = TRUE)
  on.exit(options(old))

  fun <- function() {
    step <- progressr::progressor(steps = 2)
    step()
    step()
    "done"
  }

  out <- capture.output(
    res <- run_with_progress(fun, msg = "Computing", verbose = FALSE),
    type = "message"
  )
  expect_equal(res, "done")
  expect_true(any(grepl("100%", out)))

  out <- capture.output(
    res <- suppressMessages(run_with_progress(fun, msg = "Computing", verbose = FALSE)),
    type = "message"
  )
  expect_equal(res, "done")
  expect_length(out, 0)
})
