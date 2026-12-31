#' @title Methods for Cross-Sectional Networks and Regressions
#'
#' @name mantar_cross_sectional_methods
#'
#' @description
#' Print, summary, and plot methods for cross-sectional networks estimated with
#' [neighborhood_net()] or [regularization_net()] and for regressions
#' estimated with [regression_opt()].
#'
#' @param x An object of class `mantar_network` (for `print()` and `plot()`),
#' `mantar_regression` (for `print()`), or a summary object created by
#' `summary()`.
#' @param object An object of class `mantar_neighborhood`,
#' `mantar_regularization`, or `mantar_regression`.
#' @param digits Number of decimal places shown by `print()` for networks. If
#'   `NULL` (default), the values are not rounded.
#' @param layout Layout passed to [qgraph::qgraph()]. Defaults to `"spring"`.
#' @param ... Further arguments passed to [qgraph::qgraph()] for `plot()`;
#' not used otherwise.
#'
#' @details
#' `print()` shows the estimated partial correlation matrix of a network or
#' the regression coefficients of the selected predictors.
#'
#' `summary()` collects the network density (see [network_density()]), the
#' sample size(s), and the estimation settings of a network, or the
#' coefficients, \eqn{R^2}, the sample size, and the estimation settings of a
#' regression. Printing the summary displays this information in readable
#' form.
#'
#' `plot()` draws the network with [qgraph::qgraph()] and requires the
#' \pkg{qgraph} package.
#'
#' @returns
#' `print()` methods return `x` invisibly. `summary()` methods return an
#' object of class `summary.mantar_neighborhood`,
#' `summary.mantar_regularization`, or `summary.mantar_regression`, a list
#' with the elements described in Details. `plot()` returns the object
#' created by [qgraph::qgraph()], invisibly.
#'
#' @examples
#' result <- neighborhood_net(data = mantar_dummy_full_cont)
#' result
#' summary(result)
#' if (requireNamespace("qgraph", quietly = TRUE)) {
#'   plot(result)
#' }
#'
#' @seealso [mantar_mlvar_methods] for the methods for [mlvar_mi()].
#'
#' @export
print.mantar_network <- function(x, digits = NULL, ...) {
  pcor <- x$pcor
  if (!is.null(digits)) pcor <- round(pcor, digits)
  print(pcor)

  invisible(x)
}

#' @rdname mantar_cross_sectional_methods
#' @export
summary.mantar_neighborhood <- function(object, ...) {
  stopifnot(inherits(object, "mantar_neighborhood"))

  # Compute network density
  density <- network_density(object$pcor)

  result <- list(
    density = density,
    args = object$args,
    ns = object$ns,
    varnames = colnames(object$pcor)
  )

  class(result) <- "summary.mantar_neighborhood"
  return(result)
}

#' @rdname mantar_cross_sectional_methods
#' @export
print.summary.mantar_neighborhood <- function(x, ...) {
  cat(sprintf("The density of the estimated network is %.3f\n\n", x$density))

  # Extract arguments
  ic_type <- toupper(x$args$ic_type)
  pcor_rule <- x$args$pcor_merge_rule
  missing_handling <- x$args$missing_handling
  nimp <- x$args$nimp

  if (is.null(missing_handling)) {
    cat(sprintf("Network was estimated using neighborhood selection with the information criterion: %s\n", ic_type))
    cat(sprintf("and the '%s' rule for the inclusion of edges based on a full data set.\n\n", pcor_rule))
  } else {
    cat("Network was estimated using neighborhood selection on data with missing values.\n")
    cat(sprintf("Missing data were handled using '%s'.\n", missing_handling))
    if (!is.null(nimp)) {
      cat(sprintf("Stacked multiple imputation was performed with %d imputations.\n", nimp))
    }
    cat(sprintf("The information criterion was %s and the '%s' rule was used for edge inclusion.\n\n", ic_type, pcor_rule))
  }

  cat("The sample sizes used for the nodewise regressions were as follows:\n")
  ns_named <- stats::setNames(x$ns, x$varnames)
  print(ns_named)


  invisible(x)
}

#' @rdname mantar_cross_sectional_methods
#' @export
summary.mantar_regularization <- function(object, ...) {
  stopifnot(inherits(object, "mantar_regularization"))

  # Compute network density
  density <- network_density(object$pcor)

  result <- list(
    density = density,
    args = object$args,
    n = object$n,
    varnames = colnames(object$pcor)
  )

  class(result) <- "summary.mantar_regularization"
  return(result)
}

#' @rdname mantar_cross_sectional_methods
#' @export
print.summary.mantar_regularization <- function(x, ...) {
  cat(sprintf("The density of the estimated network is %.3f\n\n", x$density))

  # Extract arguments
  penalty <- x$args$penalty
  missing_handling <- x$args$missing_handling
  nimp <- x$args$nimp
  likelihood <- x$args$likelihood

  cat(sprintf("Network was estimated using regularization with the %s penalty.", penalty))
  if (likelihood == "obs_based") {
    cat(" The observed-data log-likelihood was used in the model selection.\n")
    cat(sprintf(paste0("The effective sample size used for the information ",
                       "criterion computation was %s.\n"), format(x$n)))
  } else if (likelihood == "mat_based") {
    cat(" The log-likelihood calculation was based on the sample correlation matrix.\n")
    cat(sprintf(paste0("The effective sample size used for the information ",
                       "criterion and log-likelihood computation was %s.\n"),
                format(x$n)))
  }

  if (!is.null(missing_handling)) {
    cat(sprintf("Missing data were handled using '%s'.\n", missing_handling))
    if (!is.null(nimp)) {
      cat(sprintf("Stacked multiple imputation was performed with %d imputations.\n", nimp))
    }
  }

  invisible(x)
}

#' @rdname mantar_cross_sectional_methods
#' @export
plot.mantar_network <- function(x, layout = "spring", ...) {
  if (!requireNamespace("qgraph", quietly = TRUE)) {
    stop(
      "The 'qgraph' package must be installed to plot a mantar_network object.\n",
      "You can install it with: install.packages('qgraph')"
    )
  }

  # Call qgraph::qgraph using the partial correlation matrix and user arguments
  qgraph::qgraph(x$pcor, layout = layout, ...)
}

#' @rdname mantar_cross_sectional_methods
#' @export
print.mantar_regression <- function(x, ...) {
  print(x$regression)

  invisible(x)
}

#' @rdname mantar_cross_sectional_methods
#' @export
summary.mantar_regression <- function(object, ...) {
  stopifnot(inherits(object, "mantar_regression"))

  result <- list(
    regression = object$regression,
    R2 = object$R2,
    n = object$n,
    args = object$args
  )

  class(result) <- "summary.mantar_regression"
  return(result)
}

#' @rdname mantar_cross_sectional_methods
#' @export
print.summary.mantar_regression <- function(x, ...) {
  cat("Regression results:\n")
  print(x$regression)

  cat(sprintf("\nR-squared: %.3f\n", x$R2))
  cat(sprintf("The sample size used in the predictor selection: %s\n", format(x$n)))

  invisible(x)
}
