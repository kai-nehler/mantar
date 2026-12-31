#### Tests for neighborhood_net() ----

test_that("neighborhood_net() works with complete data and default arguments", {
  # The message about complete data is tested for reg_calculate_sample_size()
  res <- suppressMessages(neighborhood_net(data = mantar_dummy_full_cont))

  expect_type(res, "list")
  expect_named(res, c("pcor", "betas", "ns", "imputed_data", "args"))
  expect_true(is.matrix(res$pcor))
  expect_true(is.matrix(res$betas))
  expect_equal(ncol(res$pcor), ncol(mantar_dummy_full_cont))
  expect_equal(nrow(res$pcor), ncol(mantar_dummy_full_cont))
})

test_that("neighborhood_net() works with mat + ns input", {
  mat <- stats::cov(mantar_dummy_full_cont)
  ns <- nrow(mantar_dummy_full_cont)
  p <- ncol(mantar_dummy_full_cont)

  res <- neighborhood_net(mat = mat, ns = ns)

  expect_type(res, "list")
  expect_named(res, c("pcor", "betas", "ns", "imputed_data", "args"))
  expect_s3_class(res, "mantar_neighborhood")
  expect_s3_class(res, "mantar_network")

  expect_true(is.matrix(res$pcor))
  expect_true(is.matrix(res$betas))
  expect_equal(dim(res$pcor), c(p, p))
  expect_equal(dim(res$betas), c(p, p))

  # A single ns is recycled for all variables
  expect_equal(res$ns, rep(ns, p))

  # Without raw data there is no information on missing data handling
  expect_equal(res$args$ic_type, "bic")
  expect_null(res$args$cor_method)
  expect_null(res$args$missing_handling)
  expect_null(res$args$nimp)
  expect_null(res$args$imp_method)
})

test_that("neighborhood_net() recycles scalar ns for data input", {
  res <- neighborhood_net(data = mantar_dummy_full_cont, ns = 50)

  expect_equal(res$ns, rep(50, ncol(mantar_dummy_full_cont)))
})

test_that("neighborhood_net() gives the same result for mat + data and listwise deletion", {
  dat <- mantar_dummy_mis_cont[1:(nrow(mantar_dummy_mis_cont) / 2), ]
  mat <- stats::cor(dat, use = "complete")

  # The messages are tested separately below
  res_provided <- suppressMessages(
    neighborhood_net(data = dat, mat = mat, ns = colSums(!is.na(dat)))
  )
  res_computed <- suppressMessages(neighborhood_net(data = dat, mat = mat))
  res_auto <- neighborhood_net(data = dat, missing_handling = "listwise")

  expect_equal(res_provided$pcor, res_auto$pcor)
  expect_equal(res_provided$pcor, res_computed$pcor)
})

test_that("neighborhood_net() works with an unordered factor as auxiliary variable", {
  set.seed(1901)
  dat <- mantar_dummy_mis_cont
  dat$group <- factor(rep(c("a", "b", "c"), length.out = nrow(dat)))

  res <- neighborhood_net(
    data = dat,
    network_vars = 1:8,
    auxiliary_vars = "group",
    missing_handling = "stacked-mi",
    nimp = 2
  )

  expect_s3_class(res, "mantar_neighborhood")
  expect_equal(dim(res$pcor), c(8L, 8L))
})

test_that("neighborhood_net() informs which input is used if mat and data are provided", {
  dat <- mantar_dummy_mis_cont[1:(nrow(mantar_dummy_mis_cont) / 2), ]
  mat <- stats::cor(dat, use = "complete")

  expect_message(
    neighborhood_net(data = dat, mat = mat),
    "Both 'data' and 'mat' are provided. 'mat' will be used for neighborhood selection, and 'ns' will be computed from 'data'.",
    fixed = TRUE
  )

  expect_message(
    neighborhood_net(data = dat, mat = mat, ns = colSums(!is.na(dat))),
    "Both 'data' and 'mat' are provided. 'mat' will be used for neighborhood selection.",
    fixed = TRUE
  )
})

test_that("neighborhood_net() passes the imputation and lavaan arguments to cor_calc()", {
  res <- neighborhood_net(
    data = mantar_dummy_mis_cont, missing_handling = "stacked-mi",
    nimp = 2, maxit = 2, seed = 1901, mice_args = list(donors = 1)
  )
  cor_res <- cor_calc(
    data = mantar_dummy_mis_cont, missing_handling = "stacked-mi",
    nimp = 2, maxit = 2, seed = 1901, mice_args = list(donors = 1)
  )
  expect_equal(mice::complete(res$imputed_data, "all"),
               mice::complete(cor_res$imputed_data, "all"))

  expect_error(
    neighborhood_net(data = mantar_dummy_mis_cont, lavaan_args = list(notanoption = 1)),
    "notanoption"
  )
  # Misspelled arguments are no longer ignored silently
  expect_error(
    neighborhood_net(data = mantar_dummy_full_cont, maxitt = 5),
    "unused argument"
  )
})


test_that("errors in neighborhood_net() work", {
  # Matrix input
  expect_error(
    neighborhood_net(mat = matrix(c("a", "b", "b", "a"), nrow = 2), ic_type = "bic"),
    "All entries in 'mat' must be numeric.",
    fixed = TRUE
  )

  expect_error(
    neighborhood_net(mat = matrix(c(1, 2, NA, 3), nrow = 2), ic_type = "bic"),
    "'mat' must be a symmetric matrix.",
    fixed = TRUE
  )

  expect_error(
    neighborhood_net(mat = matrix(c(1, NA, NA, 1), nrow = 2), ic_type = "bic"),
    "'mat' must not contain missing values.",
    fixed = TRUE
  )

  expect_error(
    neighborhood_net(mat = diag(3)),
    "If 'mat' is provided, 'ns' must also be specified.",
    fixed = TRUE
  )

  expect_error(
    neighborhood_net(mat = diag(3), ns = c(100, 100)),
    "'ns' must be either a single value or a vector with one entry per column used for network estimation in 'mat' (after optional selection via 'network_vars').",
    fixed = TRUE
  )

  # Data input with a non-numeric variable
  expect_error(
    neighborhood_net(
      data = cbind(mantar_dummy_full_cont, rep("a", nrow(mantar_dummy_full_cont))),
      ic_type = "bic"
    ),
    "All variables selected in 'network_vars' must be numeric or ordered factors.",
    fixed = TRUE
  )

  expect_error(
    neighborhood_net(
      data = cbind(mantar_dummy_full_cont, non_numeric = "a"),
      mat = `dimnames<-`(
        diag(ncol(mantar_dummy_full_cont) + 1L),
        rep(list(c(colnames(mantar_dummy_full_cont), "non_numeric")), 2L)
      ),
      ic_type = "bic"
    ),
    "All variables selected in 'network_vars' must be numeric or ordered factors.",
    fixed = TRUE
  )

  expect_error(
    neighborhood_net(data = mantar_dummy_full_cont, ns = c(100, 100)),
    "'ns' must be either a single value or a vector with one entry per column used for network estimation in 'data' (after optional selection via 'network_vars').",
    fixed = TRUE
  )
})


#### Tests for neighborhood_sel() ----

test_that("neighborhood_sel() returns zero network for identity correlation matrix", {
  mat <- diag(3)
  colnames(mat) <- paste0("V", 1:3)

  res <- neighborhood_sel(mat = mat, ns = rep(100, 3), ic_type = "bic",
                          pcor_merge_rule = "and")

  expect_type(res, "list")
  expect_named(res, c("partials", "beta_mat"))
  expect_equal(dim(res$partials), c(3, 3))
  expect_equal(dim(res$beta_mat), c(3, 3))
  expect_equal(colnames(res$partials), colnames(mat))
  expect_equal(rownames(res$partials), colnames(mat))
  expect_true(all(abs(res$partials - t(res$partials)) < 1e-10))
  expect_true(all(res$partials == 0))
})

test_that("neighborhood_sel() recovers a single strong edge", {
  # Only variables 1 and 2 are correlated
  mat <- diag(3)
  mat[1, 2] <- mat[2, 1] <- 0.5
  colnames(mat) <- paste0("V", 1:3)

  res <- neighborhood_sel(mat = mat, ns = rep(1000, 3), ic_type = "bic",
                          pcor_merge_rule = "and")

  expect_equal(res$partials["V1", "V2"], 0.5)
  expect_equal(res$partials["V1", "V3"], 0)
  expect_equal(res$partials["V2", "V3"], 0)
})

test_that("errors in neighborhood_sel() work", {
  expect_error(
    neighborhood_sel(mat = diag(3), ns = c(100, 100), ic_type = "bic",
                     pcor_merge_rule = "and"),
    "'ns' must be either a single value or a vector with one entry per column used for network estimation in 'mat' (after optional selection via 'network_vars').",
    fixed = TRUE
  )
})


#### Tests for compute_partials() ----

test_that("compute_partials() with 'and' rule uses only edges with non-zero betas in both directions and same sign", {
  betas <- matrix(0, nrow = 3, ncol = 3)
  colnames(betas) <- rownames(betas) <- c("A", "B", "C")

  # A <-> B: both positive
  betas["A", "B"] <- 0.5
  betas["B", "A"] <- 0.4

  # A <-> C: only one direction
  betas["A", "C"] <- 0.3
  betas["C", "A"] <- 0

  # B <-> C: different signs
  betas["B", "C"] <- 0.2
  betas["C", "B"] <- -0.1

  res <- compute_partials(betas, rule = "and")
  wadj <- res$wadj
  adj <- res$adj

  # A-B: partial correlation sqrt(0.5 * 0.4)
  expect_equal(wadj["A", "B"], sqrt(0.5 * 0.4))
  expect_equal(wadj["A", "B"], wadj["B", "A"])
  expect_equal(adj["A", "B"], 1)
  expect_equal(adj["B", "A"], 1)

  # A-C: only one direction, so no edge
  expect_equal(wadj["A", "C"], 0)
  expect_equal(wadj["C", "A"], 0)
  expect_equal(adj["A", "C"], 0)
  expect_equal(adj["C", "A"], 0)

  # B-C: different signs, so no edge
  expect_equal(wadj["B", "C"], 0)
  expect_equal(wadj["C", "B"], 0)
  expect_equal(adj["B", "C"], 0)
  expect_equal(adj["C", "B"], 0)

  expect_true(all(diag(wadj) == 0))
})

test_that("compute_partials() with 'or' rule uses edges estimated in one direction", {
  # NA marks predictors that were not selected in the nodewise regression
  betas <- matrix(NA_real_, nrow = 4, ncol = 4)
  colnames(betas) <- rownames(betas) <- c("A", "B", "C", "D")

  # A <-> B: both directions
  betas["A", "B"] <- 0.5
  betas["B", "A"] <- 0.4
  # B -> C and D -> A: only one direction each
  betas["B", "C"] <- 0.3
  betas["D", "A"] <- -0.2

  wadj <- compute_partials(betas, rule = "or")$wadj

  expect_equal(wadj["A", "B"], sqrt(0.5 * 0.4))
  # The missing direction is taken from the estimated one
  expect_equal(wadj["B", "C"], 0.3)
  expect_equal(wadj["C", "B"], 0.3)
  expect_equal(wadj["A", "D"], -0.2)
  expect_equal(wadj["A", "C"], 0)

  # With the 'and' rule, the one-directional edges are not included
  wadj_and <- compute_partials(betas, rule = "and")$wadj
  expect_equal(wadj_and["B", "C"], 0)
  expect_equal(wadj_and["A", "D"], 0)
})
