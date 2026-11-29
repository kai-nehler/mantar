#### Tests for cor_calc() ####

test_that("cor_calc() works with treating variables as continuous", {
  res <- cor_calc(data = mantar_dummy_full_cat, ordered = FALSE)
  expect_type(res, "list")
  expect_true(all(res$cor_method[lower.tri(res$cor_method)] == "pearson"))
  expect_equal(res$means, colMeans(scale(mantar_dummy_full_cat)))
  expect_null(res$args$missing_handling)
  expect_null(res$args$nimp)
})

test_that("cor_calc() works with treating variables as ordered categorical", {
  result <- cor_calc(data = mantar_dummy_full_cat, ordered = rep(T, 8))
  expect_type(result, "list")
  expect_true(is.numeric(result$mat))
  expect_true("matrix" %in% class(result$mat))
  expect_true(all(result$cor_method[lower.tri(result$cor_method)] == "polychoric"))
})

test_that("cor_calc() recycles ordered if length 1", {
  res <- cor_calc(data = mantar_dummy_full_cat, ordered = TRUE)
  expect_true(all(res$cor_method[lower.tri(res$cor_method)] == "polychoric"))
})


test_that("errors in cor_calc work", {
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
    'All entries of `ordered` must be logical (TRUE/FALSE).',
    fixed = TRUE
  )
})

test_that("cor_calc() works with mixed variable types", {
  result <- cor_calc(data = mantar_dummy_full_mix, ordered = c(FALSE, FALSE, TRUE, TRUE, FALSE, FALSE, TRUE, TRUE))
  expect_type(result, "list")
  expect_true(is.numeric(result$mat))
  expect_true("matrix" %in% class(result$mat))
  expect_true(all(c("pearson", "polychoric", "polyserial") %in% result$cor_method[lower.tri(result$cor_method)]))
})

test_that("cor_calc() errors for two-step-em with ordered variables", {
  dat <- mantar_dummy_full_cat
  dat[1, 1] <- NA

  expect_error(
    cor_calc(
      data = dat,
      ordered = TRUE,
      missing_handling = "two-step-em"
    ),
    "'two-step-em' treats all variables as continuous and cannot handle ordered variables",
    fixed = FALSE
  )
})

test_that("cor_calc() works with an unordered factor as auxiliary variable", {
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

test_that("errors for auxiliary variables in cor_calc work", {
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
})

test_that("cor_calc() expects one entry of ordered per network variable", {
  res <- cor_calc(
    data = mantar_dummy_mis_cont,
    network_vars = 1:6,
    auxiliary_vars = 7:8,
    ordered = rep(FALSE, 6),
    missing_handling = "two-step-em"
  )
  expect_equal(dim(res$cor_method), c(6L, 6L))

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
})

test_that("cor_calc() converts ordered factors to integer scores", {
  dat_ord <- mantar_dummy_full_cat
  dat_ord[[1]] <- factor(dat_ord[[1]], ordered = TRUE)

  res_num <- cor_calc(data = mantar_dummy_full_cat, ordered = TRUE)
  res_ord <- cor_calc(data = dat_ord, ordered = TRUE)
  expect_equal(res_ord$mat, res_num$mat)

  dat_aux <- mantar_dummy_mis_cont
  dat_aux$group <- factor(rep(c("low", "mid", "high"), length.out = nrow(dat_aux)),
                          levels = c("low", "mid", "high"), ordered = TRUE)
  res_em <- cor_calc(data = dat_aux, network_vars = 1:8, auxiliary_vars = "group",
                     missing_handling = "two-step-em")
  expect_equal(dim(res_em$mat), c(8L, 8L))
})

test_that("cor_calc() uses polychoric correlations for network variables with non-syntactic names", {
  dat <- mantar_dummy_mis_cat
  dat_space <- dat
  colnames(dat_space)[1:2] <- c("var one", "var two")

  res <- cor_calc(data = dat, ordered = TRUE, missing_handling = "stacked-mi",
                  nimp = 2, seed = 1)
  res_space <- cor_calc(data = dat_space, ordered = TRUE, missing_handling = "stacked-mi",
                        nimp = 2, seed = 1)

  expect_equal(rownames(res_space$mat)[1:2], c("var one", "var two"))
  expect_equal(unname(res_space$mat), unname(res$mat))
})

test_that("cor_calc() uses user-specified imputation methods", {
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

  expect_error(
    cor_calc(data = mantar_dummy_mis_cat, missing_handling = "stacked-mi",
             imp_method = "pmm"),
    "'imp_method' must be NULL or contain one entry per variable in 'network_vars' and 'auxiliary_vars' (p = 8).",
    fixed = TRUE
  )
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

#### Tests for transform_inverse() ####
test_that("transform_inverse() returns identity for identity inverse covariance", {
  inv_cov <- diag(3)
  res <- transform_inverse(inv_cov)

  expect_true(is.matrix(res))
  expect_equal(res, diag(3))
})


test_that("transform_inverse() preserves dimensions and symmetry", {
  inv_cov <- matrix(c(
    2, 0.5, 0.1,
    0.5, 1, 0.3,
    0.1, 0.3, 0.7
  ), nrow = 3, byrow = TRUE)

  res <- transform_inverse(inv_cov)

  expect_equal(dim(res), dim(inv_cov))
  expect_true(all(abs(res - t(res)) < 1e-10))
})

#### Tests for inv_to_net() ####
test_that("inv_to_net() returns symmetric matrix with zero diagonal", {
  theta <- matrix(c(
    1,  0.3, -0.2,
    0.3, 1,   0.1,
    -0.2, 0.1, 1
  ), nrow = 3, byrow = TRUE)

  net <- inv_to_net(theta)

  expect_true(is.matrix(net) || methods::is(net, "Matrix"))
  expect_equal(dim(net), dim(theta))
  expect_true(all(diag(net) == 0))

  expect_true(all(abs(net - t(net)) < 1e-10))
})

#### Tests for chosen_vars_handling() ####


test_that("chosen_vars_handling() returns network variable indices", {
  dat <- data.frame(a = 1:3, b = 2:4, c = 3:5)

  expect_equal(
    chosen_vars_handling(
      vars = c(1, 3),
      data = dat,
      type = "network"
    ),
    c("a", "c")
  )
})

test_that("chosen_vars_handling() fails for invalid network variable indices", {
  dat <- data.frame(a = 1:3, b = 2:4, c = 3:5)

  expect_error(
    chosen_vars_handling(
      vars = c(1, 4),
      data = dat,
      type = "network"
    ),
    "'network_vars' contains indices outside the valid range 1 to 3.",
    fixed = TRUE
  )
})



test_that("chosen_vars_handling() returns auxiliary variable indices", {
  dat <- data.frame(a = 1:3, b = 2:4, c = 3:5)

  expect_equal(
    chosen_vars_handling(
      vars = c(2, 3),
      data = dat,
      type = "auxiliary"
    ),
    c("b", "c")
  )
})

test_that("chosen_vars_handling() fails for auxiliary variables with mat input", {
  mat <- diag(3)
  colnames(mat) <- rownames(mat) <- c("a", "b", "c")

  expect_error(
    chosen_vars_handling(
      vars = "b",
      mat = mat,
      type = "auxiliary"
    ),
    "'auxiliary_vars' can only be used when raw data are provided via 'data', not when a correlation matrix is supplied via 'mat'.",
    fixed = TRUE
  )
})

test_that("chosen_vars_handling() fails for unknown auxiliary variable names", {
  dat <- data.frame(a = 1:3, b = 2:4, c = 3:5)

  expect_error(
    chosen_vars_handling(
      vars = c("b", "d"),
      data = dat,
      type = "auxiliary"
    ),
    "Unknown variable name(s) in 'auxiliary_vars': d",
    fixed = TRUE
  )
})
