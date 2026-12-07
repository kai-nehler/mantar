#### Tests for network_density() ----

test_that("network_density() counts each node pair once for undirected networks", {
  pcor <- matrix(c(
    1.0, 0.4, 0.0,
    0.4, 1.0, 0.2,
    0.0, 0.2, 1.0
  ), nrow = 3, byrow = TRUE)

  # Two of three possible edges are present
  expect_equal(network_density(pcor), 2 / 3)
})

test_that("network_density() uses the absolute edge weights", {
  pcor <- matrix(c(
    1.0, -0.4, 0.0,
    -0.4, 1.0, -0.2,
    0.0, -0.2, 1.0
  ), nrow = 3, byrow = TRUE)

  expect_equal(network_density(pcor), 2 / 3)
})

test_that("network_density() returns 0 for an empty and 1 for a full network", {
  empty <- diag(4)
  full <- matrix(0.3, 4, 4)
  diag(full) <- 1

  expect_equal(network_density(empty), 0)
  expect_equal(network_density(full), 1)
})

test_that("network_density() counts both directions for directed networks", {
  beta <- matrix(c(
    0.3, -0.2, 0.0,
    0.0,  0.1, 0.0,
    0.4,  0.0, 0.2
  ), nrow = 3, byrow = TRUE)

  # Off-diagonal: two of six possible effects are present
  expect_equal(network_density(beta, directed = TRUE), 2 / 6)
  # Including the diagonal: five of nine possible effects are present
  expect_equal(network_density(beta, directed = TRUE, include_diag = TRUE), 5 / 9)
})

test_that("network_density() includes self-loops for undirected networks if requested", {
  x <- matrix(c(
    0.5, 0.4, 0.0,
    0.4, 0.0, 0.0,
    0.0, 0.0, 0.0
  ), nrow = 3, byrow = TRUE)

  # Upper triangle with diagonal: 6 possible entries, 2 non-zero
  expect_equal(network_density(x, include_diag = TRUE), 2 / 6)
  # Without the diagonal: 3 possible edges, 1 non-zero
  expect_equal(network_density(x), 1 / 3)
})

test_that("network_density() treats weights up to tol as zero", {
  pcor <- matrix(c(
    1.00, 0.05, 0.30,
    0.05, 1.00, 0.10,
    0.30, 0.10, 1.00
  ), nrow = 3, byrow = TRUE)

  expect_equal(network_density(pcor), 1)
  expect_equal(network_density(pcor, tol = 0.05), 2 / 3)
  # Weights equal to tol count as zero
  expect_equal(network_density(pcor, tol = 0.1), 1 / 3)
})

test_that("network_density() ignores the lower triangle for undirected networks", {
  pcor <- matrix(c(
    1.0, 0.4, 0.0,
    NA,  1.0, 0.2,
    0.0, 0.2, 1.0
  ), nrow = 3, byrow = TRUE)

  expect_equal(network_density(pcor), 2 / 3)
})

test_that("network_density() returns NA for missing weights or no possible edges", {
  pcor <- matrix(c(
    1.0, NA,  0.0,
    NA,  1.0, 0.2,
    0.0, 0.2, 1.0
  ), nrow = 3, byrow = TRUE)

  expect_identical(network_density(pcor), NA_real_)
  expect_identical(network_density(matrix(1)), NA_real_)
  expect_identical(network_density(matrix(1), directed = TRUE), NA_real_)
})

test_that("errors in network_density() work", {
  expect_error(
    network_density(c(0.1, 0.2)),
    "x must be a square numeric matrix.",
    fixed = TRUE
  )
  expect_error(
    network_density(matrix(0, 2, 3)),
    "x must be a square numeric matrix.",
    fixed = TRUE
  )
  expect_error(
    network_density(matrix("a", 2, 2)),
    "x must be a square numeric matrix.",
    fixed = TRUE
  )
  expect_error(
    network_density(diag(2), directed = NA),
    "directed must be TRUE or FALSE.",
    fixed = TRUE
  )
  expect_error(
    network_density(diag(2), directed = c(TRUE, FALSE)),
    "directed must be TRUE or FALSE.",
    fixed = TRUE
  )
  expect_error(
    network_density(diag(2), include_diag = "yes"),
    "include_diag must be TRUE or FALSE.",
    fixed = TRUE
  )
  expect_error(
    network_density(diag(2), tol = -0.1),
    "tol must be one finite, non-negative number.",
    fixed = TRUE
  )
  expect_error(
    network_density(diag(2), tol = Inf),
    "tol must be one finite, non-negative number.",
    fixed = TRUE
  )
  expect_error(
    network_density(diag(2), tol = c(0, 0.1)),
    "tol must be one finite, non-negative number.",
    fixed = TRUE
  )
})

#### Tests for n_zero_entries() ----

test_that("n_zero_entries() rounds halves up independent of n", {
  expect_identical(n_zero_entries(3, 0.5), 2L)
  expect_identical(n_zero_entries(9, 0.5), 5L)
  expect_identical(n_zero_entries(10, 0.45), 5L)
  expect_identical(n_zero_entries(10, 0.4), 4L)
  expect_identical(n_zero_entries(10, 0), 0L)
  expect_identical(n_zero_entries(10, 1), 10L)
})
