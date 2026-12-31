#' @title Methods for Multilevel VAR Models
#'
#' @name mantar_mlvar_methods
#'
#' @description
#' Print, summary, and plot methods for multilevel VAR models estimated with
#' [mlvar_mi()].
#'
#' @param x An object of class `mantar_mlvar_mi` or, for the `print()` method
#' of the summary, an object created by `summary()`.
#' @param object An object of class `mantar_mlvar_mi`.
#' @param digits Number of decimal places shown by `print()`. Defaults to `3`.
#' @param type Network to plot. One of `"temporal"` (default),
#' `"contemporaneous"`, or `"between"`.
#' @param rule Rule for the selection of edges in the contemporaneous and
#' between-person networks. With `"and"` (default), both nodewise regression
#' coefficients of an edge must be significant; with `"or"`, one is
#' sufficient. Not used for the temporal network.
#' @param alpha Significance level for the selection of edges. Defaults to
#' `1 - conf_level` as specified in [mlvar_mi()], i.e., `0.05` unless
#' `conf_level` was changed.
#' @param nonsig Whether to `"hide"` (default) or `"show"` nonsignificant
#' edges in the plot.
#' @param layout Layout passed to [qgraph::qgraph()]. Defaults to `"spring"`.
#' @param ... Further arguments passed to [qgraph::qgraph()] for `plot()`;
#' not used otherwise.
#'
#' @details
#' `print()` shows the pooled temporal, contemporaneous, and between-person
#' networks with all edges, regardless of their significance. The temporal
#' network contains regression coefficients, with outcomes in the rows and
#' lag-1 predictors in the columns. The other two networks contain partial
#' correlations.
#'
#' `summary()` collects the density of the three networks (see
#' [network_density()]), the sample size, and the estimation settings. The
#' density is the proportion of significant edges; for the temporal network,
#' it includes the autoregressive effects. Printing the summary displays this
#' information in readable form.
#'
#' `plot()` draws one of the networks with [qgraph::qgraph()] and requires the
#' \pkg{qgraph} package. In the temporal network, edges point from the
#' predictor to the outcome.
#'
#' Edges are selected with the pooled p-values, which are based on the pooled
#' degrees of freedom of each parameter. The selection does not change the
#' estimates. For `contemporaneous = "fixed"` or `"unique"`, `mlVAR::mlVAR()`
#' provides no p-values for the contemporaneous network. Its density is then
#' `NA`, and `plot()` shows all edges.
#'
#' @returns
#' `print()` methods return `x` invisibly. `summary()` returns an object of
#' class `summary.mantar_mlvar_mi`, a list with the elements `density`,
#' `rule`, `alpha`, `nperson`, `nbeep`, `output_scale`, and `args`. `plot()`
#' returns the object created by [qgraph::qgraph()], invisibly.
#'
#' @seealso [mantar_cross_sectional_methods] for the methods for
#' cross-sectional networks and regressions.
#'
#' @export
print.mantar_mlvar_mi <- function(x, digits = 3, ...) {
  cat("Temporal network (rows: outcomes at t, columns: predictors at t-1)\n")
  print(round(get_mlvar_network(x, "temporal"), digits))

  cat("\nContemporaneous network (partial correlations)\n")
  print(round(get_mlvar_network(x, "contemporaneous"), digits))

  cat("\nBetween-person network (partial correlations)\n")
  print(round(get_mlvar_network(x, "between"), digits))

  invisible(x)
}

#' @rdname mantar_mlvar_methods
#' @export
summary.mantar_mlvar_mi <- function(object, rule = c("and", "or"),
                                    alpha = 1 - object$args$conf_level, ...) {
  stopifnot(inherits(object, "mantar_mlvar_mi"))
  rule <- match.arg(rule)
  validate_proportion(alpha, "alpha", inclusive = FALSE)

  # Compute density of the significant edges for each network
  types <- c("temporal", "contemporaneous", "between")
  density <- vapply(types, function(type) {
    net <- select_mlvar_edges(object, type, rule = rule, alpha = alpha)
    if (is.null(net) || anyNA(net)) return(NA_real_)

    is_temporal <- type == "temporal"
    network_density(net, directed = is_temporal, include_diag = is_temporal)
  }, numeric(1))

  result <- list(
    density = density,
    rule = rule,
    alpha = alpha,
    nperson = object$nperson,
    nbeep = object$nbeep,
    output_scale = object$output_scale,
    args = object$args
  )

  class(result) <- "summary.mantar_mlvar_mi"
  return(result)
}

#' @rdname mantar_mlvar_methods
#' @export
print.summary.mantar_mlvar_mi <- function(x, ...) {
  # Format densities; NA if there are no p-values or no estimated network
  density <- sprintf("%.3f", x$density)
  names(density) <- names(x$density)
  undirected <- c("contemporaneous", "between")
  density[undirected] <- sprintf("%s ('%s' rule)", density[undirected], x$rule)
  density[is.na(x$density)] <- "not available"
  if (x$args$contemporaneous %in% c("fixed", "unique")) {
    density["contemporaneous"] <- "not available (no p-values)"
  }

  cat(sprintf("Density of the networks (edges with p < %g):\n", x$alpha))
  cat(sprintf("  Temporal:        %s\n", density["temporal"]))
  cat(sprintf("  Contemporaneous: %s\n", density["contemporaneous"]))
  cat(sprintf("  Between-person:  %s\n\n", density["between"]))

  cat("The multilevel VAR model was estimated with mlVAR.\n")
  cat(sprintf("Random effects: temporal = '%s', contemporaneous = '%s'\n",
              x$args$temporal, x$args$contemporaneous))
  cat(sprintf("Missing data were handled using multiple imputation in %s format with %d imputations.\n",
              x$args$imp_format, x$args$nimp))
  cat(sprintf("The results are on the '%s' scale.\n\n", x$output_scale))

  cat(sprintf("Sample: %d persons with %d planned measurement occasions each.\n",
              x$nperson, x$nbeep))

  invisible(x)
}

#' @rdname mantar_mlvar_methods
#' @export
plot.mantar_mlvar_mi <- function(x,
                                 type = c("temporal", "contemporaneous", "between"),
                                 rule = c("and", "or"),
                                 alpha = 1 - x$args$conf_level,
                                 nonsig = c("hide", "show"),
                                 layout = "spring", ...) {
  if (!requireNamespace("qgraph", quietly = TRUE)) {
    stop(
      "The 'qgraph' package must be installed to plot a mantar_mlvar_mi object.\n",
      "You can install it with: install.packages('qgraph')"
    )
  }

  type <- match.arg(type)
  rule <- match.arg(rule)
  nonsig <- match.arg(nonsig)
  validate_proportion(alpha, "alpha", inclusive = FALSE)

  net <- get_mlvar_network(x, type)
  if (anyNA(net)) {
    stop("The ", type, " network contains missing values and cannot be plotted.",
         call. = FALSE)
  }

  if (nonsig == "hide") {
    selected <- select_mlvar_edges(x, type, rule = rule, alpha = alpha)
    if (is.null(selected)) {
      message("No p-values are available for the ", type, " network. ",
              "All edges are shown.")
    } else {
      net <- selected
    }
  }

  # qgraph draws edges from rows to columns, but the outcomes are in the rows
  if (type == "temporal") net <- t(net)

  qgraph::qgraph(net, layout = layout, directed = type == "temporal", ...)
}

#' @title Extract a pooled network
#'
#' @param x An object of class `mantar_mlvar_mi`.
#' @param type One of `"temporal"`, `"contemporaneous"`, or `"between"`.
#'
#' @returns A matrix with node names. For `"temporal"`, the lag-1 regression
#' coefficients (rows = outcomes); otherwise, the partial correlations with a
#' diagonal of zero.
#' @noRd
get_mlvar_network <- function(x, type) {
  beta <- x$results$Beta$mean
  nodes <- dimnames(beta)[[1]]

  if (type == "temporal") {
    return(matrix(beta[, , 1], nrow = length(nodes),
                  dimnames = list(nodes, nodes)))
  }

  # mlVAR returns these matrices without node names
  element <- if (type == "contemporaneous") "Theta" else "Omega_mu"
  net <- x$results[[element]]$pcor$mean
  dimnames(net) <- list(nodes, nodes)
  diag(net) <- 0

  net
}

#' @title Set nonsignificant edges of a pooled network to zero
#'
#' @param x An object of class `mantar_mlvar_mi`.
#' @param type One of `"temporal"`, `"contemporaneous"`, or `"between"`.
#' @param rule,alpha See `plot.mantar_mlvar_mi()`.
#'
#' @returns The network from `get_mlvar_network()` with nonsignificant edges
#' set to zero, or `NULL` if no p-values are available.
#' @noRd
select_mlvar_edges <- function(x, type, rule, alpha) {
  net <- get_mlvar_network(x, type)

  if (type == "temporal") {
    significant <- x$results$Beta$P[, , 1] < alpha
  } else {
    # Two p-values per edge, one from each nodewise regression
    element <- if (type == "contemporaneous") "Gamma_Theta" else "Gamma_Omega_mu"
    p <- x$results[[element]]$P
    if (is.null(p)) return(NULL)

    significant <- if (rule == "and") {
      p < alpha & t(p) < alpha
    } else {
      p < alpha | t(p) < alpha
    }
  }

  net[which(!significant)] <- 0
  net
}
