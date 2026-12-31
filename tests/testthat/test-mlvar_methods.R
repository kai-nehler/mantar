# Minimal mantar_mlvar_mi object with three nodes, so that no model has to be
# estimated. As in mlVAR, only Beta and the Gamma matrices have node names.
make_mlvar_mi <- function(contemporaneous = "default", conf_level = 0.95) {
  nodes <- c("A", "B", "C")
  named <- list(nodes, nodes)

  # Rows: outcomes, columns: predictors
  beta <- matrix(c(0.3, 0.1234, 0,
                   0.2, 0.4,    0.05,
                   0,   0.1,    0.25), nrow = 3, byrow = TRUE)
  beta_p <- matrix(c(0.001, 0.02, 0.9,
                     0.03,  0.001, 0.5,
                     0.8,   0.3,   0.001), nrow = 3, byrow = TRUE)

  # A-B: both p-values significant, B-C: only one, A-C: none
  pcor <- matrix(c(1,   0.5, 0.1,
                   0.5, 1,   0.2,
                   0.1, 0.2, 1), nrow = 3)
  gamma_p <- matrix(c(NaN,   0.02, 0.6,
                      0.001, NaN,  0.03,
                      0.7,   0.4,  NaN),
                    nrow = 3, byrow = TRUE, dimnames = named)

  results <- list(
    Beta = list(
      mean = array(beta, c(3, 3, 1), dimnames = c(named, "1")),
      P = array(beta_p, c(3, 3, 1), dimnames = c(named, "1"))
    ),
    Theta = list(pcor = list(mean = pcor)),
    Omega_mu = list(pcor = list(mean = -pcor)),
    Gamma_Omega_mu = list(P = gamma_p)
  )
  # mlVAR estimates Gamma_Theta only for "correlated" and "orthogonal"
  if (!contemporaneous %in% c("fixed", "unique")) {
    results$Gamma_Theta <- list(P = gamma_p)
  }

  obj <- list(
    results = results,
    output_scale = "standardized",
    nperson = 60,
    nbeep = 50,
    args = list(
      nimp = 20,
      imp_format = "long",
      temporal = "default",
      contemporaneous = contemporaneous,
      conf_level = conf_level
    )
  )
  class(obj) <- "mantar_mlvar_mi"
  obj
}


#### Tests for print.mantar_mlvar_mi() ----

test_that("print.mantar_mlvar_mi() prints the three networks and returns invisibly", {
  obj <- make_mlvar_mi()

  expect_output(out <- print(obj), "Temporal network", fixed = TRUE)
  expect_identical(out, obj)
  expect_output(print(obj), "Contemporaneous network", fixed = TRUE)
  expect_output(print(obj), "Between-person network", fixed = TRUE)
})

test_that("print.mantar_mlvar_mi() rounds to the number of digits", {
  obj <- make_mlvar_mi()

  # Default: three decimal places
  expect_output(print(obj), "0.123", fixed = TRUE)
  expect_output(print(obj, digits = 4), "0.1234", fixed = TRUE)
})


#### Tests for summary.mantar_mlvar_mi() ----

test_that("summary.mantar_mlvar_mi() computes densities and stores meta info", {
  obj <- make_mlvar_mi()

  s <- summary(obj)

  expect_s3_class(s, "summary.mantar_mlvar_mi")
  expect_named(s, c("density", "rule", "alpha", "nperson", "nbeep",
                    "output_scale", "args"))
  # Temporal: directed edges including the diagonal; others: 'and' rule
  expect_equal(s$density, c(temporal = 5 / 9,
                            contemporaneous = 1 / choose(3, 2),
                            between = 1 / choose(3, 2)))
  expect_equal(s$rule, "and")
  expect_equal(s$alpha, 0.05)
  expect_equal(s$nperson, 60)
  expect_equal(s$nbeep, 50)
  expect_equal(s$output_scale, "standardized")
  expect_equal(s$args, obj$args)
})

test_that("summary.mantar_mlvar_mi() uses the 'or' rule only for undirected networks", {
  s <- summary(make_mlvar_mi(), rule = "or")

  expect_equal(s$density, c(temporal = 5 / 9,
                            contemporaneous = 2 / choose(3, 2),
                            between = 2 / choose(3, 2)))
})

test_that("summary.mantar_mlvar_mi() takes alpha from conf_level unless specified", {
  obj <- make_mlvar_mi(conf_level = 0.99)

  # Only the three autoregressive effects have p < 0.01
  s <- summary(obj)
  expect_equal(s$alpha, 0.01)
  expect_equal(s$density[["temporal"]], 3 / 9)

  s <- summary(obj, alpha = 0.05)
  expect_equal(s$alpha, 0.05)
  expect_equal(s$density[["temporal"]], 5 / 9)
})

test_that("summary.mantar_mlvar_mi() returns NA for networks without p-values or estimates", {
  for (contemporaneous in c("fixed", "unique")) {
    s <- summary(make_mlvar_mi(contemporaneous = contemporaneous))
    expect_equal(is.na(s$density), c(temporal = FALSE, contemporaneous = TRUE,
                                     between = FALSE))
  }

  # Between-person network that could not be derived
  obj <- make_mlvar_mi()
  obj$results$Omega_mu$pcor$mean[] <- NA
  expect_true(is.na(summary(obj)$density[["between"]]))
})

test_that("errors in summary.mantar_mlvar_mi() work", {
  expect_error(
    summary.mantar_mlvar_mi(list(args = list(conf_level = 0.95))),
    "inherits(object, \"mantar_mlvar_mi\") is not TRUE",
    fixed = TRUE
  )

  expect_error(
    summary(make_mlvar_mi(), alpha = 1),
    "alpha must be strictly between 0 and 1.",
    fixed = TRUE
  )
})


#### Tests for print.summary.mantar_mlvar_mi() ----

test_that("print.summary.mantar_mlvar_mi() reports densities and settings", {
  s <- summary(make_mlvar_mi())

  expect_output(out <- print(s), "Density of the networks (edges with p < 0.05):",
                fixed = TRUE)
  expect_identical(out, s)
  expect_output(print(s), "Temporal:        0.556\n", fixed = TRUE)
  expect_output(print(s), "Contemporaneous: 0.333 ('and' rule)", fixed = TRUE)
  expect_output(print(s), "Between-person:  0.333 ('and' rule)", fixed = TRUE)
  expect_output(
    print(s),
    "Random effects: temporal = 'default', contemporaneous = 'default'",
    fixed = TRUE
  )
  expect_output(
    print(s),
    "Missing data were handled using multiple imputation in long format with 20 imputations.",
    fixed = TRUE
  )
  expect_output(print(s), "The results are on the 'standardized' scale.", fixed = TRUE)
  expect_output(
    print(s),
    "Sample: 60 persons with 50 planned measurement occasions each.",
    fixed = TRUE
  )
})

test_that("print.summary.mantar_mlvar_mi() reports unavailable densities", {
  s <- summary(make_mlvar_mi(contemporaneous = "fixed"))
  expect_output(print(s), "Contemporaneous: not available (no p-values)", fixed = TRUE)

  obj <- make_mlvar_mi()
  obj$results$Omega_mu$pcor$mean[] <- NA
  expect_output(print(summary(obj)), "Between-person:  not available\n", fixed = TRUE)
})


#### Tests for plot.mantar_mlvar_mi() ----

test_that("plot.mantar_mlvar_mi() draws the significant edges of each network", {
  testthat::skip_if_not_installed("qgraph")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())

  obj <- make_mlvar_mi()

  # Temporal network is the default; edges point from predictor to outcome
  p <- plot(obj)
  expect_s3_class(p, "qgraph")
  expect_true(all(p$Edgelist$directed))
  expect_equal(
    unname(qgraph::getWmat(p)),
    matrix(c(0.3,    0.2, 0,
             0.1234, 0.4, 0,
             0,      0,   0.25), nrow = 3, byrow = TRUE)
  )

  # A-B is the only edge with the 'and' rule, B-C is added with the 'or' rule
  p <- plot(obj, type = "contemporaneous")
  expect_false(any(p$Edgelist$directed))
  expect_equal(p$Edgelist$weight, 0.5)

  p <- plot(obj, type = "between", rule = "or")
  expect_setequal(p$Edgelist$weight, c(-0.5, -0.2))
})

test_that("plot.mantar_mlvar_mi() shows nonsignificant edges if requested", {
  testthat::skip_if_not_installed("qgraph")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())

  p <- plot(make_mlvar_mi(), type = "contemporaneous", nonsig = "show")
  expect_setequal(p$Edgelist$weight, c(0.5, 0.2, 0.1))
})

test_that("plot.mantar_mlvar_mi() shows all edges with a message without p-values", {
  testthat::skip_if_not_installed("qgraph")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())

  expect_message(
    p <- plot(make_mlvar_mi(contemporaneous = "fixed"), type = "contemporaneous"),
    "No p-values are available for the contemporaneous network. All edges are shown.",
    fixed = TRUE
  )
  expect_setequal(p$Edgelist$weight, c(0.5, 0.2, 0.1))
})

test_that("errors in plot.mantar_mlvar_mi() work", {
  testthat::skip_if_not_installed("qgraph")

  obj <- make_mlvar_mi()
  obj$results$Omega_mu$pcor$mean[] <- NA

  expect_error(
    plot(obj, type = "between"),
    "The between network contains missing values and cannot be plotted.",
    fixed = TRUE
  )

  expect_error(
    plot(obj, alpha = 0),
    "alpha must be strictly between 0 and 1.",
    fixed = TRUE
  )
})


#### Tests for get_mlvar_network() ----

test_that("get_mlvar_network() returns named networks", {
  obj <- make_mlvar_mi()
  nodes <- c("A", "B", "C")

  for (type in c("temporal", "contemporaneous", "between")) {
    expect_equal(dimnames(get_mlvar_network(obj, type)), list(nodes, nodes))
  }

  # The temporal network keeps the autoregressive effects, the others have a
  # diagonal of zero
  expect_equal(unname(diag(get_mlvar_network(obj, "temporal"))), c(0.3, 0.4, 0.25))
  expect_equal(unname(diag(get_mlvar_network(obj, "contemporaneous"))), rep(0, 3))
  expect_equal(unname(diag(get_mlvar_network(obj, "between"))), rep(0, 3))
})


#### Tests for select_mlvar_edges() ----

test_that("select_mlvar_edges() sets nonsignificant edges to zero", {
  obj <- make_mlvar_mi()

  net <- select_mlvar_edges(obj, "temporal", rule = "and", alpha = 0.05)
  expect_equal(net["A", "B"], 0.1234)
  expect_equal(net["C", "B"], 0)

  net <- select_mlvar_edges(obj, "contemporaneous", rule = "and", alpha = 0.05)
  expect_equal(net["A", "B"], 0.5)
  expect_equal(net["B", "C"], 0)

  net <- select_mlvar_edges(obj, "contemporaneous", rule = "or", alpha = 0.05)
  expect_equal(net["B", "C"], 0.2)
  expect_equal(net["C", "B"], 0.2)
  expect_equal(net["A", "C"], 0)
})

test_that("select_mlvar_edges() returns NULL without p-values", {
  obj <- make_mlvar_mi(contemporaneous = "unique")
  expect_null(select_mlvar_edges(obj, "contemporaneous", rule = "and", alpha = 0.05))
})
