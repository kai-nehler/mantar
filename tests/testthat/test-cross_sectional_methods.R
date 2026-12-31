#### Tests for print.mantar_network() ----

test_that("print.mantar_network() prints pcor and returns invisibly", {
  pcor <- matrix(c(1, 0.3,
                   0.3, 1), nrow = 2)
  obj <- list(pcor = pcor)
  class(obj) <- "mantar_network"

  expect_output(out <- print(obj), "0.3", fixed = TRUE)
  expect_identical(out, obj)
})

test_that("print.mantar_network() rounds only the output if digits is set", {
  pcor <- matrix(c(0, 0.3456,
                   0.3456, 0), nrow = 2)
  obj <- list(pcor = pcor)
  class(obj) <- "mantar_network"

  # Default: no rounding
  expect_output(print(obj), "0.3456", fixed = TRUE)

  expect_output(out <- print(obj, digits = 2), "0.35", fixed = TRUE)
  expect_identical(out, obj)
})

#### Tests for summary.mantar_neighborhood() ----

test_that("summary.mantar_neighborhood() computes density and stores meta info", {
  pcor <- matrix(c(
    0, 0.5, 0,
    0.5, 0, 0.2,
    0, 0.2, 0
  ), nrow = 3, byrow = TRUE)
  colnames(pcor) <- c("A", "B", "C")

  obj <- list(
    pcor = pcor,
    args = list(
      ic_type = "bic",
      pcor_merge_rule = "and",
      missing_handling = "stacked-mi",
      nimp = 20
    ),
    ns = c(100, 110, 120)
  )
  class(obj) <- "mantar_neighborhood"

  s <- summary(obj)

  expect_s3_class(s, "summary.mantar_neighborhood")
  expect_named(s, c("density", "args", "ns", "varnames"))
  # Density: number of edges / number of possible edges
  expect_equal(s$density, 2 / choose(3, 2))
  expect_equal(s$args, obj$args)
  expect_equal(s$ns, obj$ns)
  expect_equal(s$varnames, colnames(pcor))
})

test_that("errors in summary.mantar_neighborhood() work", {
  expect_error(
    summary.mantar_neighborhood(list(pcor = diag(2))),
    "inherits(object, \"mantar_neighborhood\") is not TRUE",
    fixed = TRUE
  )
})


#### Tests for print.summary.mantar_neighborhood() ----

test_that("print.summary.mantar_neighborhood() reports density and settings for complete data", {
  pcor <- matrix(c(
    0, 0.5,
    0.5, 0
  ), nrow = 2)
  colnames(pcor) <- c("A", "B")

  obj <- list(
    pcor = pcor,
    args = list(
      ic_type = "bic",
      pcor_merge_rule = "or",
      missing_handling = NULL,
      nimp = NULL
    ),
    ns = c(100, 120)
  )
  class(obj) <- "mantar_neighborhood"

  s <- summary(obj)

  expect_output(print(s), "The density of the estimated network is 1.000", fixed = TRUE)
  expect_output(print(s), "and the 'or' rule for the inclusion of edges", fixed = TRUE)
  expect_output(
    print(s),
    "The sample sizes used for the nodewise regressions were as follows:",
    fixed = TRUE
  )
})

test_that("print.summary.mantar_neighborhood() reports the missing data handling", {
  pcor <- matrix(c(
    0, 0.5,
    0.5, 0
  ), nrow = 2)
  colnames(pcor) <- c("A", "B")

  obj <- list(
    pcor = pcor,
    args = list(
      ic_type = "bic",
      pcor_merge_rule = "and",
      missing_handling = "stacked-mi",
      nimp = 20
    ),
    ns = c(100, 120)
  )
  class(obj) <- "mantar_neighborhood"

  s <- summary(obj)

  expect_output(print(s), "Missing data were handled using 'stacked-mi'.", fixed = TRUE)
  expect_output(
    print(s),
    "Stacked multiple imputation was performed with 20 imputations.",
    fixed = TRUE
  )
})


#### Tests for summary.mantar_regularization() ----

test_that("summary.mantar_regularization() computes density and stores meta info", {
  pcor <- matrix(c(
    0, 0.4,
    0.4, 0
  ), nrow = 2)
  colnames(pcor) <- c("X1", "X2")

  obj <- list(
    pcor = pcor,
    args = list(
      penalty = "glasso",
      missing_handling = "stacked-mi",
      nimp = 10,
      likelihood = "obs_based"
    ),
    n = 150
  )
  class(obj) <- "mantar_regularization"

  s <- summary(obj)

  expect_s3_class(s, "summary.mantar_regularization")
  # The only possible edge between two nodes is present
  expect_equal(s$density, 1 / choose(2, 2))
  expect_equal(s$varnames, colnames(pcor))
  expect_equal(s$n, 150)
  expect_equal(s$args$penalty, "glasso")
})

test_that("errors in summary.mantar_regularization() work", {
  expect_error(
    summary.mantar_regularization(list(pcor = diag(2))),
    "inherits(object, \"mantar_regularization\") is not TRUE",
    fixed = TRUE
  )
})


#### Tests for print.summary.mantar_regularization() ----

test_that("print.summary.mantar_regularization() reports the matrix-based likelihood and missing handling", {
  pcor <- diag(2)
  colnames(pcor) <- c("X1", "X2")

  obj <- list(
    pcor = pcor,
    args = list(
      penalty = "glasso",
      missing_handling = "two-step-em",
      nimp = NULL,
      likelihood = "mat_based"
    ),
    n = 200
  )
  class(obj) <- "mantar_regularization"

  s <- summary(obj)

  expect_output(print(s), "The density of the estimated network is 0.000", fixed = TRUE)
  expect_output(
    print(s),
    "Network was estimated using regularization with the glasso penalty.",
    fixed = TRUE
  )
  expect_output(
    print(s),
    "The log-likelihood calculation was based on the sample correlation matrix.",
    fixed = TRUE
  )
  expect_output(print(s), "Missing data were handled using 'two-step-em'.", fixed = TRUE)
})

test_that("print.summary.mantar_regularization() reports the observed-data likelihood", {
  pcor <- diag(2)
  colnames(pcor) <- c("X1", "X2")

  obj <- list(
    pcor = pcor,
    args = list(
      penalty = "glasso",
      missing_handling = "stacked-mi",
      nimp = 10,
      likelihood = "obs_based"
    ),
    n = 150
  )
  class(obj) <- "mantar_regularization"

  s <- summary(obj)

  expect_output(
    print(s),
    "The observed-data log-likelihood was used in the model selection.",
    fixed = TRUE
  )
  expect_output(
    print(s),
    "Stacked multiple imputation was performed with 10 imputations.",
    fixed = TRUE
  )
})


#### Tests for plot.mantar_network() ----

test_that("plot.mantar_network() calls qgraph when available", {
  testthat::skip_if_not_installed("qgraph")

  pcor <- matrix(c(
    0, 0.2,
    0.2, 0
  ), nrow = 2)
  colnames(pcor) <- c("A", "B")

  obj <- list(pcor = pcor)
  class(obj) <- "mantar_network"

  expect_silent(plot(obj))
})


#### Tests for print.mantar_regression() ----

test_that("print.mantar_regression() prints the regression results and returns invisibly", {
  obj <- list(regression = c(X1 = 0.25, X2 = 0))
  class(obj) <- "mantar_regression"

  expect_output(out <- print(obj), "0.25", fixed = TRUE)
  expect_identical(out, obj)
})


#### Tests for summary.mantar_regression() ----

test_that("summary.mantar_regression() stores the regression results and meta info", {
  obj <- list(
    regression = c(X1 = 0.25, X2 = 0),
    R2 = 0.4,
    n = 150,
    args = list(ic_type = "bic")
  )
  class(obj) <- "mantar_regression"

  s <- summary(obj)

  expect_s3_class(s, "summary.mantar_regression")
  expect_named(s, c("regression", "R2", "n", "args"))
  expect_equal(s$regression, obj$regression)
  expect_equal(s$R2, 0.4)
  expect_equal(s$n, 150)
})

test_that("errors in summary.mantar_regression() work", {
  expect_error(
    summary.mantar_regression(list(regression = 1)),
    "inherits(object, \"mantar_regression\") is not TRUE",
    fixed = TRUE
  )
})


#### Tests for print.summary.mantar_regression() ----

test_that("print.summary.mantar_regression() reports R-squared and the sample size", {
  obj <- list(
    regression = c(X1 = 0.25, X2 = 0),
    R2 = 0.4,
    n = 150,
    args = list(ic_type = "bic")
  )
  class(obj) <- "mantar_regression"

  s <- summary(obj)

  expect_output(print(s), "Regression results:", fixed = TRUE)
  expect_output(print(s), "R-squared: 0.400", fixed = TRUE)
  expect_output(
    print(s),
    "The sample size used in the predictor selection: 150",
    fixed = TRUE
  )
})

test_that("print.summary.mantar_regression() works with a non-integer sample size", {
  obj <- list(
    regression = c(X1 = 0.25),
    R2 = 0.4,
    n = 312.5,
    args = list(ic_type = "bic")
  )
  class(obj) <- "mantar_regression"

  expect_output(
    print(summary(obj)),
    "The sample size used in the predictor selection: 312.5",
    fixed = TRUE
  )
})
