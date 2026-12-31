#' @title
#' Regularized Network Estimation
#'
#' @description
#' Estimate cross-sectional network structures using regularization. The function first
#' computes the correlations (if needed),
#' constructs a grid of tuning parameters tailored to the chosen penalty,
#' and then selects the final network by minimizing a user‑specified
#' information criterion.
#'
#' @inheritParams cor_calc
#'
#' @param data Optional raw data matrix or data frame containing the variables.
#' May include missing values. If `data` is provided and `mat` is `NULL`, a
#' correlation matrix is estimated from `data` and used for network estimation.
#' If both `data` and `mat` are supplied, `mat` is used for network estimation,
#' while `data` is used to compute `ns` (if not provided) and for model selection
#' when `likelihood = "obs_based"`.
#' @param mat Optional covariance or correlation matrix for the variables to be
#' included in the network. If `mat` is provided without `data`, `ns` must also
#' be specified. If both `data` and `mat` are supplied, `mat` is used for network
#' estimation (see `data`).
#' @param ns Optional numeric sample size specification. Can be either a single
#' value or a matrix containing pairwise sample sizes, with variable-specific
#' sample sizes on the diagonal. In the matrix case, `ns` must be symmetric and
#' have dimensions equal to the number of variables. When `data` is provided and
#' `ns` is `NULL`, sample sizes are derived automatically from `data`. When `mat`
#' is supplied instead of raw data, `ns` must be provided.
#' @param likelihood Character string specifying how the log-likelihood used
#' in the information criterion is computed. Possible values are:
#' \describe{
#'   \item{`"obs_based"`}{(default) Uses the observed-data log-likelihood of the
#'   raw data. Requires `data` and that all network variables are treated as
#'   continuous (`ordered = FALSE`).}
#'   \item{`"mat_based"`}{Uses the log-likelihood based on the sample
#'   correlation matrix and the effective sample size.}
#' }
#' @param means Optional vector of means of the network variables in `data`
#' after standardization with the means and standard deviations of the observed
#' values (as done by [scale()]). Only used when `likelihood = "obs_based"` and
#' both raw data via `data` and a user-supplied matrix via `mat` are provided,
#' as the means are not estimated from the data in this setting; ignored
#' otherwise. Note that in the presence of missing data, the true means are not
#' necessarily zero even if the variables are centered. This argument
#' is primarily intended for internal integration purposes (e.g.,
#' with \pkg{bootnet}) and should usually not be specified by users directly.
#' @param network_vars Optional character or numeric vector specifying the variables
#' in the data set or matrix that are used for network estimation. When `data` is
#' used, all selected variables must be numeric or ordered factors. Default is
#' `NULL`, which means that all variables are used.
#' @param n_calc Character string specifying how the effective sample size is
#' determined. When `data` are provided, it controls how the observation counts
#' across variables are aggregated. When `ns` is a matrix, it controls how the
#' entries of `ns` are combined. If both `data` and `ns` are supplied, the
#' values in `ns` take precedence. This argument is ignored when `ns` is a
#' single numeric value. Possible values are:
#' \describe{
#'   \item{`"average"`}{(default) Uses the average of the pairwise sample sizes
#'   (off-diagonal entries of `ns`, or the pairwise numbers of observed values
#'   in `data`) and, if `count_diagonal = TRUE`, the variable-specific sample
#'   sizes (diagonal entries). Each variable pair is counted only once, even
#'   though `ns` is a symmetric matrix.}
#'   \item{`"max"`}{Uses the maximum pairwise sample size across variable pairs
#'   (off-diagonal entries of `ns`, or the pairwise numbers of observed values
#'   in `data`). Variable-specific sample sizes are not considered.}
#'   \item{`"total"`}{Uses the total number of observations. Only applicable when
#'   `ns` is not provided and raw data are supplied via `data`.}
#' }
#' @param count_diagonal Logical; should observations contributing to the
#' diagonal elements be included when computing the sample size? Only relevant
#' when `n_calc = "average"` and `data` or `ns` are provided. Defaults to `TRUE`.
#' @param ic_type Character string specifying the type of information criterion
#' used for model selection. Possible values are: `"aic"`, `"bic"`, and `"ebic"`.
#' If no input is provided, defaults to `"ebic"` when `penalty = "glasso"` and
#' `"bic"` otherwise.
#' @param extended_gamma Numeric gamma parameter used in the extended information
#' criterion calculation. Only relevant when `ic_type = "ebic"`. Defaults to
#' `0.5`.
#' @param penalty Character string indicating the type of penalty used for
#' regularization. Defaults to `"atan"`. Available options are described in the
#' Details section.
#' @param vary Character string specifying which penalty parameter(s) are varied
#' during regularization to determine the optimal network. Possible values are
#' `"lambda"` (default), `"gamma"`, or `"both"`. For `penalty = "glasso"`, only
#' `"lambda"` is allowed.
#' @param n_lambda Number of lambda values to be evaluated when lambda is
#' varied (`vary = "lambda"` or `"both"`). If `NULL` (default), 100 values are
#' used for `penalty = "glasso"` and 50 otherwise. If `vary = "gamma"`, a
#' single lambda value of \eqn{\sqrt{\log(p)/n}} is used instead.
#' @param lambda_min_ratio Ratio of the smallest to the largest lambda value.
#' The largest lambda value is the largest absolute off-diagonal correlation.
#' Defaults to `0.01`.
#' @param n_gamma Number of gamma values to be evaluated when gamma is varied
#' (`vary = "gamma"` or `"both"`). Defaults to `50`. If `vary = "lambda"`, a
#' single penalty-specific default value of gamma is used instead. Ignored for
#' `penalty = "glasso"`.
#' @param pen_diag Logical; should the diagonal elements be penalized in the
#' regularization process? Defaults to `FALSE`.
#' @param lambda Optional user-specified vector of lambda values. If supplied,
#' these values are used instead of the generated grid.
#' @param gamma Optional user-specified vector of positive gamma values. If
#' supplied, these values are used instead of the generated grid or the
#' penalty-specific default. Ignored for `penalty = "glasso"`.
#' @param glassofast_args Named list with further arguments for
#' [glassoFast::glassoFast()], which estimates the networks for all penalties
#' (e.g., `list(thr = 1e-6)` for a stricter convergence threshold). Arguments
#' that are already set internally (`S` and `rho`) are ignored with a warning.
#'
#'
#' @return A list with the following elements:
#' \describe{
#'   \item{pcor}{Estimated partial correlation matrix corresponding to the
#'   selected (optimal) network.}
#'   \item{n}{Effective sample size used, derived from `ns` or `data` based on
#'   `n_calc` (or `ns` itself if it is a single value).}
#'   \item{cor_method}{Correlation estimation method used for each
#'   variable pair.}
#'   \item{imputed_data}{The imputed data used for estimation, returned as a `mids` object from the \pkg{mice} package when
#'                       `missing_handling = "stacked-mi"`; otherwise `NULL`.}
#'   \item{full_results}{Full set of results returned by the model selection
#'   procedure, including all evaluated networks and their fit statistics.}
#'   \item{args}{A list of settings used in the estimation procedure.}
#' }
#'
#' @import mathjaxr
#'
#' @details
#' \loadmathjax
#' \strong{Penalties}
#'
#' This function supports a range of convex and nonconvex penalties for
#' regularized network estimation.
#'
#' For convex penalties, the graphical lasso can be used via
#' `penalty = "glasso"` \insertCite{friedman.2008}{mantar}.
#'
#' Another option is the adaptive lasso, specified with
#' `penalty = "adapt"`.
#' By default, it employs \mjseqn{\gamma = 0.5} \insertCite{zou.2008}{mantar}.
#' Smaller values of \mjseqn{\gamma} (i.e., \mjseqn{\gamma \to 0}) correspond
#' to stronger penalization, whereas \mjseqn{\gamma = 1} yields standard
#' \mjseqn{\ell_1} regularization.
#'
#' The available nonconvex penalties follow the work of
#' \insertCite{williams.2020;textual}{mantar}, who identified the
#' atan penalty as particularly promising. It serves as the default in this
#' implementation because it has desirable theoretical properties, including
#' consistency in recovering the true model as \eqn{n \to \infty}.
#' Additional nonconvex penalties are included for completeness. These were
#' originally implemented in the now–deprecated `R` package \pkg{GGMncv} \insertCite{williams.2021}{mantar},
#' and the implementation in \pkg{mantar} is based on the corresponding methods
#' from that package.
#'
#' Several algorithms exist for nonconvex regularized network estimation.
#' In \pkg{mantar}, we use the one-step estimator of \insertCite{zou.2008;textual}{mantar}
#' because of its computational efficiency and its good performance in settings
#' where \eqn{n > p}, which is typically the case in psychological research.
#'
#'
#' \itemize{
#'
#' \item \strong{Atan}: `penalty = "atan"` \insertCite{wang.2016}{mantar}.
#'  This is currently the default.
#'
#'
#'   \item \strong{Exponential}: `penalty = "exp"`
#'   \insertCite{wang.2018}{mantar}.
#'
#'   \item \strong{Log}: `penalty = "log"`
#'   \insertCite{mazumder.2011}{mantar}.
#'
#'   \item \strong{Lq}: `penalty = "lq"`
#'   \insertCite{fu.1998}{mantar}.
#'
#'   \item \strong{MCP}: `penalty = "mcp"`
#'   \insertCite{zhang.2010}{mantar}.
#'
#'   \item \strong{SCAD}: `penalty = "scad"`
#'   \insertCite{fan.2001}{mantar}.
#'
#'   \item \strong{Seamless } \mjseqn{\ell_0}: `penalty = "selo"`
#'   \insertCite{dicker.2013}{mantar}.
#'
#'   \item \strong{SICA}: `penalty = "sica"`
#'   \insertCite{lv.2009}{mantar}.
#'
#' }
#'
#' \strong{Information Criteria}
#'
#' The argument `ic_type` specifies which information criterion is computed.
#' All criteria are computed based on the log-likelihood of the estimated model.
#'
#' \describe{
#'
#'   \item{\code{"aic"}:}{
#'     Akaike Information Criterion \insertCite{akaike.1974}{mantar};
#'     defined as
#'     \mjseqn{\mathrm{AIC} = -2 \ell + 2k},
#'     where \eqn{\ell} is the log-likelihood of the model and \eqn{k} is the
#'     number of freely estimated edge parameters (non-zero edges).
#'   }
#'
#'   \item{\code{"bic"}:}{
#'     Bayesian Information Criterion \insertCite{schwarz.1978}{mantar};
#'     defined as
#'     \mjseqn{\mathrm{BIC} = -2 \ell + k \log(n)},
#'     where \eqn{\ell} is the log-likelihood of the model, \eqn{k} is the
#'     number of freely estimated edge parameters (non-zero edges), and \eqn{n} is the sample size.
#'   }
#'
#'   \item{\code{"ebic"}:}{
#'     Extended Bayesian Information Criterion \insertCite{chen.2008}{mantar};
#'     particularly useful in high-dimensional settings. Defined as
#'     \mjseqn{\mathrm{EBIC} = -2 \ell + k \log(n) + 4 \gamma k \log(p)},
#'     where \eqn{\ell} is the log-likelihood, \eqn{k} is the number of freely
#'     estimated edges (non-zero edges), \eqn{n} is the sample size, \eqn{p} is the number of
#'     variables, and \eqn{\gamma} is the extended-penalty parameter.
#'   }
#'
#' }
#'
#' \strong{Conditional Defaults}
#'
#' By default, some tuning parameters depend on the chosen penalty.
#' Specifically, when `penalty = "glasso"`, the number of lambda
#' values `n_lambda` defaults to `100` and `ic_type`
#' defaults to `"ebic"`. For all other penalties, the defaults are
#' `n_lambda = 50` and `ic_type = "bic"`. These defaults can
#' be overridden by specifying `n_lambda` and/or `ic_type`
#' explicitly.
#'
#' \strong{Missing Handling}
#'
#' Correlations are estimated with [cor_calc()], which also handles missing
#' values; see its documentation for the available methods, the treatment of
#' ordered, binary and auxiliary variables, and the default imputation methods.
#' According to simulations by \insertCite{nehler.2025;textual}{mantar},
#' stacked multiple imputation performs reliably across a range of sample sizes.
#' In contrast, the two-step EM algorithm provides accurate results primarily
#' when the sample size is large relative to the amount of missingness and
#' network complexity - but may still be preferred in such cases due to its much
#' faster runtime.
#'
#' When `auxiliary_vars` are used, they inform the estimation of the
#' correlation matrix and the means, but the observed-data log-likelihood used
#' for model selection (`likelihood = "obs_based"`) is computed for the network
#' variables only.
#'
#' @seealso [mantar_cross_sectional_methods] for the print, summary, and plot
#' methods.
#'
#' @references
#' \insertAllCited{}
#'
#' @examples
#' # Estimate regularized network from full data set
#' # Using observed-data loglikelihood and atan penalty
#' result <- regularization_net(mantar_dummy_full_cont,
#'                             likelihood = "obs_based",
#'                             penalty = "atan")
#'
#' # View estimated partial correlation network
#' result$pcor
#'
#' # Estimate regularized network from data set with missings
#' # Using correlation-matrix-based loglikelihood, glasso penalty,
#' # and stacked multiple imputation to handle missings
#' # nimp is set to 10 for faster computation in this example (not recommended
#' # in practice)
#' result <- regularization_net(mantar_dummy_mis_mix,
#'                            likelihood = "mat_based",
#'                            penalty = "glasso",
#'                            missing_handling = "stacked-mi",
#'                            nimp = 10,
#'                            ordered = c(FALSE,FALSE,TRUE,TRUE,
#'                                        FALSE,FALSE,TRUE,TRUE))
#'
#' # View used correlation method and effective sample size
#' result$cor_method
#' result$n
#' # View estimated partial correlation network
#' result$pcor
#'
#'
#' @export
#'
regularization_net <- function(data = NULL, ns = NULL, mat = NULL,
                               likelihood = "obs_based",  means = NULL,
                               network_vars = NULL, auxiliary_vars = NULL,
                               n_calc = "average", count_diagonal = TRUE,
                               ic_type = NULL,
                               extended_gamma = 0.5,
                               penalty = "atan",
                               vary = "lambda", n_lambda = NULL,
                               lambda_min_ratio = 0.01,
                               n_gamma = 50, pen_diag = FALSE,
                               lambda = NULL, gamma = NULL,
                               ordered = FALSE,
                               missing_handling = "two-step-em",
                               nimp = 20, imp_method = NULL,
                               maxit = 10, seed = NULL, verbose = FALSE,
                               mice_args = list(), lavaan_args = list(),
                               glassofast_args = list()) {


  # Check: Valid penalty type, likelihood
  if (!penalty %in% c("atan", "mcp", "scad", "exp", "selo",
                      "log", "glasso", "sica", "lq", "adapt")){
    stop("Invalid penalty type. Choose from 'atan', 'mcp', 'scad', 'exp', 'selo',
         'log', 'glasso', 'sica', 'lq', or 'adapt'.")
  }
  likelihood <- match.arg(tolower(likelihood),
                          choices = c("obs_based", "mat_based"))
  vary <- match.arg(tolower(vary),
                          choices = c("lambda", "gamma", "both"))
  checker(penalty = penalty, vary = vary)

  # Set conditional defaults for the ic_type and n_lambda arguments
  if (is.null(n_lambda)) {
    n_lambda <- if (identical(penalty, "glasso")) 100 else 50
  }
  if (!is.null(ic_type)){
    ic_type <- match.arg(tolower(ic_type),
                            choices = c("aic", "bic", "ebic"))
  } else {
    ic_type <- if (identical(penalty, "glasso")) "ebic" else "bic"
  }

  # Set variable names if not provided
  if (!is.null(data) && is.null(colnames(data))) {
    colnames(data) <- paste0("V", seq_len(ncol(data)))
  }

  if (!is.null(mat) && is.null(colnames(mat))) {
    colnames(mat) <- paste0("V", seq_len(ncol(mat)))
    rownames(mat) <- colnames(mat)
  }
  # Check: Which input is provided? If both is provided, check that they are compatible
  checker(data = data, mat = mat)
  # Transform the indicators for the used variables to character and perform some checks
  checker(network_vars = network_vars, auxiliary_vars = auxiliary_vars, called_from = "before_network_vars_check")  # Check that auxiliary vars are not used when network_vars is NULL
  network_vars <- chosen_vars_handling(vars = network_vars, data = data, mat = mat, type = "network")
  auxiliary_vars <- chosen_vars_handling(vars = auxiliary_vars, data = data, mat = mat, type = "auxiliary")
  checker(network_vars = network_vars, auxiliary_vars = auxiliary_vars, data = data, called_from = "after_network_vars_check")

  # Checks for the observed-data log-likelihood: data must be provided and all network variables must be treated as continuous
  if (likelihood == "obs_based"){
    if (any(rep_len(ordered, length(network_vars))[seq_along(network_vars)])) {
    stop("Calculation of the observed data loglikelihood is only implemented for data treated as continuous.",
         call. = FALSE)
    } else if (is.null(data)){
      stop("Calculation of the observed data loglikelihood is only implemented when data is provided.")
    } else if (!is.null(data) & !is.null(mat) & is.null(means)){
      stop("When likelihood = 'obs_based' and a user-supplied matrix is used for regularization, 'means' must be provided, as no estimation from raw data is performed.")
    }
  }


  # Calculate correlation matrix if data is provided and mat is not provided
  if (!is.null(data) & is.null(mat)) {

    cor_out <- cor_calc(data = data, network_vars = network_vars,
                        auxiliary_vars = auxiliary_vars, missing_handling = missing_handling,
                        ordered = ordered, nimp = nimp, imp_method = imp_method,
                        maxit = maxit, seed = seed, verbose = verbose,
                        mice_args = mice_args, lavaan_args = lavaan_args)
    list2env(cor_out, envir = environment())
    list2env(cor_out$args, envir = environment())

    data <- data[, network_vars, drop = FALSE]

    # Determine effective sample size if not provided; check that ns is valid if provided
    if (is.null(ns)){
      if (!(n_calc %in% c("average", "max", "total"))){
        stop("Invalid n_calc value. Choose from 'average', 'max', or 'total'.")
      }
      n <- mat_calculate_sample_size(data = data, n_calc = n_calc, count_diagonal = count_diagonal)
    } else checker(ns = ns, data = data, called_from = "regularization")
  } else if (!is.null(data) & !is.null(mat)) {
    msg <- "Both 'data' and 'mat' are provided. 'mat' will be used for regularization"
    if (likelihood == "obs_based") {
      msg <- paste0(msg, ", while 'data' will be used in the calculation of the observed-data loglikelihood")
    }
    if (likelihood == "mat_based") {
      msg <- paste0(msg, " and likelihood computation. 'data' is ignored")
      }
    if (is.null(ns)) {
      msg <- paste0(msg, ", and 'ns' will be computed from 'data'")
      }
    message(msg, ".")
    mat <- mat[network_vars, network_vars]
    data <- data[, network_vars, drop = FALSE]
    # If ns is not provided, calculate it based on data
    if (is.null(ns)) {
      n <- mat_calculate_sample_size(data = data, n_calc = n_calc, count_diagonal = count_diagonal)
    } else {
      checker(ns = ns, data = data, called_from = "regularization")
      if (n_calc == "average"){
        if (count_diagonal == FALSE) {
          n <- mean(ns[upper.tri(ns)])
        } else {
          n <- mean(ns[upper.tri(ns, diag = TRUE)])
        }
      } else if (n_calc == "max"){
        n <- max(ns[upper.tri(ns)])
      } else {
        stop("When 'ns' are provided, 'n_calc' must be one of 'average' or 'max'.")
      }
    }
    # Ensure mat is a correlation matrix
    mat <- stats::cov2cor(mat)
    nimp <- missing_handling <- cor_method <- imputed_data <-  NULL
  } else if (is.null(data) & !is.null(mat)) {
    mat <- mat[network_vars, network_vars]
    if (is.null(ns)) {
      stop("If 'mat' is provided, 'ns' must also be specified.")
    }
    checker(mat = mat, ns = ns, called_from = "regularization")
    # calculate n based on ns and n_calc
    if (n_calc == "average"){
      if (count_diagonal == FALSE) {
        n <- mean(ns[upper.tri(ns)])
      } else {
      n <- mean(ns[upper.tri(ns, diag = TRUE)])
      }
    } else if (n_calc == "max"){
      n <- max(ns[upper.tri(ns)])
    } else {
      stop("When only 'mat' is provided, 'n_calc' must be one of 'average' or 'max'.")
    }
    # Ensure mat is a correlation matrix
    mat <- stats::cov2cor(mat)
    nimp <- missing_handling <- cor_method <- imputed_data <-  NULL
  }

  # scale the remaining network data including the missings here;
  # ordered factors are converted to integer scores as in cor_calc()
  if (likelihood == "obs_based") {
    data <- as.data.frame(data)
    data[] <- lapply(data, function(x) if (is.ordered(x)) as.integer(x) else x)
    data <- as.data.frame(scale(data))
  }

  # Call helper function to perform regularization and model selection
  mod <- regularization_sel(
    mat = mat,
    data = data,
    means = means,
    n = n,
    likelihood = likelihood,
    ic_type = ic_type,
    extended_gamma = extended_gamma,
    penalty = penalty,
    vary = vary,
    n_lambda = n_lambda,
    lambda_min_ratio = lambda_min_ratio,
    n_gamma = n_gamma,
    pen_diag = pen_diag,
    lambda = lambda,
    gamma = gamma,
    glassofast_args = glassofast_args
  )

  # Prepare output
  result <- list(
    pcor = mod$opt_net,
    n = n,
    cor_method = cor_method,
    imputed_data = imputed_data,
    full_results = mod$full_results,
    args = list(likelihood = likelihood, n_calc = n_calc, count_diagonal = count_diagonal,
                ic_type = ic_type, extended_gamma = extended_gamma,
                penalty = penalty, vary = vary, n_lambda = n_lambda,
                lambda_min_ratio = lambda_min_ratio, n_gamma = n_gamma,
                pen_diag = pen_diag, lambda = lambda, gamma = gamma,
                ordered = ordered,
                missing_handling = missing_handling,
                nimp = nimp, imp_method = imp_method)
  )

  # Set class and return
  class(result) <- c("mantar_regularization", "mantar_network")
  return(result)

}


#' @title Regularized network analysis helper function
#'
#' @param mat Covariance or correlation matrix.
#' @param data Optional raw data matrix or data frame containing the variables. Required if `likelihood = "obs_based"`.
#' @param means Optional vector of variable means.
#' @param n Effective sample size.
#' @param likelihood Character string specifying how the log-likelihood is computed.
#' @param ic_type Character string specifying the type of information criterion used for model selection.
#' @param extended_gamma Numeric gamma parameter used in the extended information criterion calculation.
#' @param penalty Character string indicating the type of penalty used for regularization.
#' @param vary Character string specifying which penalty parameter(s) are varied during regularization.
#' @param n_lambda Number of lambda values to be evaluated.
#' @param lambda_min_ratio Ratio of the smallest to the largest lambda value.
#' @param n_gamma Number of gamma values to be evaluated.
#' @param pen_diag Logical; should the diagonal elements be penalized in the regularization process?
#' @param lambda Optional user-specified vector of lambda values.
#' @param gamma Optional user-specified vector of gamma values.
#' @param glassofast_args Named list with further arguments for `glassoFast::glassoFast()`.
#'
#' @returns
#' \describe{
#'   \item{opt_net}{Optimal network based on the information criterion.}
#'   \item{full_results}{A list of fitted models (one per tuning-parameter
#'                       combination), each containing the estimated
#'                       precision matrix `wi`, the covariance matrix
#'                       `w`, the information criterion `ic`, and
#'                       the corresponding penalty matrix `rho_mat`.}
#' }
#' @noRd
regularization_sel <- function(mat, data = NULL, means = NULL, n,
                               likelihood, ic_type, extended_gamma,
                               penalty = "glasso", vary = "lambda",
                               n_lambda = 50,
                               lambda_min_ratio = 0.01,
                               n_gamma = 50, pen_diag = FALSE,
                               lambda = NULL, gamma = NULL,
                               glassofast_args = list()) {


  # be sure that mat is of class matrix
  class(mat) <- "matrix"
  # store variable names
  varnames <- colnames(mat)
  # check combination of inputs to be valid
  checker(n = n, mat = mat)
  # check that data is provided if obs_based likelihood is used
  if (is.null(data) & likelihood == "obs_based"){
    stop("Calculation of the observed data loglikelihood is only implemented when data is provided.")
  }

  # be sure to only handle correlation matrices
  mat <- stats::cov2cor(mat)

  # define penalty matrices based on specified penalty and tuning parameters
  pen_results <- def_pen_mats(
    mat = mat,
    penalty = penalty,
    vary = vary,
    n_lambda = n_lambda,
    lambda_min_ratio = lambda_min_ratio,
    n_gamma = n_gamma,
    n = n,
    pen_diag = pen_diag,
    lambda = lambda,
    gamma = gamma
  )

  # combine fixed and user-specified arguments (rho is filled in for each penalty matrix)
  args <- merge_args(fixed = list(S = mat, rho = NULL), extra = glassofast_args,
                     arg_name = "glassofast_args")

  # process separately for all penalty matrices
  results <- lapply(pen_results$pen_mats, function(rho_mat) {
    # estimate network for given penalty matrix
    args$rho <- rho_mat
    cand_net <- do.call(glassoFast::glassoFast, args)
    dimnames(cand_net$wi) <- list(varnames, varnames)
    dimnames(cand_net$w)  <- list(varnames, varnames)

    # calculate information criterion for the candidate network
    cand_net$ic <- mat_ic_calc(data = data,
                               sample_cor = mat,
                               theta = cand_net$wi,
                               mu = means,
                               n = n,
                               ic_type = ic_type,
                               extended_gamma = extended_gamma,
                               likelihood = likelihood)
    # store penalty matrix
    cand_net$rho_mat <- rho_mat
    return(cand_net)
  })

  # select optimal network based on information criterion
  opt_wi <- results[[ which.min(
    vapply(results, function(x) x$ic, numeric(1L))
  ) ]]$wi
  opt_net <- inv_to_net(theta = opt_wi)

  # return optimal network and full results
  return(list(
    opt_net = opt_net,
    full_results = results
  ))

}


#' @title Create penalty matrix for regularization based on specified penalty
#'
#' @description Construct a grid of penalty parameters (`lambda`, `gamma`)
#' and the corresponding penalty matrices for a variety of penalties used
#' in graphical model estimation.
#'
#' @param mat Correlation or covariance matrix.
#' @param penalty Penalty type used for regularization. Supported options are
#' `"atan"`, `"mcp"`, `"scad"`, `"exp"`, `"selo"`, `"log"`, `"glasso"`,
#' `"sica"`, `"lq"`, and `"adapt"`.
#' @param vary Character string specifying which penalty parameter(s) are varied
#' during regularization to determine the optimal network. Possible values are
#' `"lambda"`, `"gamma"`, or `"both"`.
#' @param n_lambda Number of lambda values to be evaluated when varying lambda.
#' @param lambda_min_ratio Ratio of the smallest to the largest lambda value.
#' @param n_gamma Number of gamma values to be evaluated when varying gamma.
#' @param n Sample size used for calculating default lambda when not varying lambda.
#' @param pen_diag Logical; should the diagonal elements be penalized in the
#' regularization process?
#' @param lambda Optional user-specified vector of lambda values.
#' @param gamma Optional user-specified vector of gamma values.
#'
#' @returns
#' A list with two elements:
#' \describe{
#'   \item{grid}{A data frame with all combinations of `lambda` and `gamma`
#'               used to construct penalty matrices.}
#'   \item{pen_mats}{A list of penalty matrices, one for each row in `grid`.}
#' }
#' @noRd
def_pen_mats <- function(mat,
                         penalty = "glasso",
                         vary =  "lambda",
                         n_lambda = 50,
                         lambda_min_ratio = 0.01,
                         n_gamma = 50,
                         n = NULL,
                         pen_diag = FALSE,
                         lambda = NULL,
                         gamma  = NULL) {

  checker(penalty = penalty, vary = vary)

  # Be sure to only handle correlation matrices - set up precision and identity matrices
  mat <- stats::cov2cor(mat)
  theta <- solve(mat)
  p <- ncol(theta)
  I_p <- diag(p)



  # create values for lambda when varying lambda and it is not user-specified
  if (!is.null(lambda)) {
    lambda_vec <- lambda
    message("Using user-specified lambda values.")
  } else if (vary %in% c("lambda", "both")) {

    if (vary == "lambda" & n_gamma > 1 & penalty != "glasso") {
      n_gamma <- 1
      message("Varying 'lambda' only, n_gamma is set to 1.")
    }

    # largest lambda value is the largest off-diagonal absolute value in the correlation matrix
    lambda_max <- max(max(mat - I_p), -min(mat - I_p))
    # minimal lambda value at the specified ratio
    lambda_min <- lambda_min_ratio * lambda_max
    # space lambda values on log scale
    lambda_vec <- exp(seq(log(lambda_max), log(lambda_min), length.out = n_lambda)) |> sort()

  } else {
    # if lambda is not varied and not user-specified, set to default value
    lambda_vec <- sqrt(log(p) / n)
  }

  # create values for gamma when varying gamma and it is not user-specified
  if (penalty == "glasso") {

    if (length(gamma) > 0){
      warning("Gamma values are not used for the glasso penalty and will be ignored.")
    }
    gamma_vec <- NA

  } else if (!is.null(gamma)) {

    if (any(gamma <0)){
      stop("Gamma values must be positive.")
    }

    gamma_vec <- gamma
    message("Using user-specified gamma values.")
  } else if (vary %in% c("gamma", "both")) {

    if (vary == "gamma" & n_lambda > 1) {
      message("Varying 'gamma' only, n_lambda is set to 1.")
    }
    # Defaults for multiple gamma values based on penalty type
    if (penalty == "scad") {
      gamma_vec <- seq(2.001, 5, length.out = n_gamma)
    } else if (penalty == "mcp") {
      gamma_vec <- seq(1.001, 4, length.out = n_gamma)
    } else if (penalty == "adapt") {
      gamma_vec <- seq(0.1, 1, length.out = n_gamma)
    } else {
      gamma_vec <- seq(0.001, 0.1, length.out = n_gamma)
    }

  } else {
    # if gamma is not varied and not user-specified, set to default value  based on penalty type
    if (penalty == "scad") {
      gamma_vec <- 3.7
    } else if (penalty == "mcp") {
      gamma_vec <- 2
    } else if (penalty == "adapt") {
      gamma_vec <- 0.5
    } else {
      gamma_vec <- 0.01
    }
  }

 # create grid of (lambda, gamma) combinations
  grid <- expand.grid(
    lambda = lambda_vec,
    gamma  = gamma_vec,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )

  # create penalty matrices for each (lambda, gamma) combination
  pen_mats <- lapply(
    X = seq_len(nrow(grid)),
    FUN = function(i, theta) {
      lam <- grid$lambda[i]
      gam <- grid$gamma[i]
      p   <- ncol(theta)

      # Penalty functions and corresponding derivatives were adapted from the
      # original implementation in the now-deprecated GGMncv package
      # (authored by Donald R. Williams).

      if (penalty == "glasso") {

        # for glasso, penalty matrix is simply lambda times a matrix of ones
        pen_mat <- matrix(lam, p, p)

      # other penalties differ in their definition
      } else if (penalty == "atan") {

        theta_safe <- abs(theta)
        pen_mat <- lam * ((gam * (gam + 2/pi)) / (gam^2 + theta_safe^2))

      } else if (penalty == "scad") {

        if (any(gamma <= 2)){
          stop("Gamma must be greater than 2 for SCAD penalty.")
        }

        theta_safe <- abs(theta)
        pen_mat <- lam * (theta_safe <= lam) +
          (pmax(gam * lam - theta_safe, 0) / (gam - 1)) * (theta_safe > lam)

      } else if (penalty == "mcp") {

        if (any(gamma <= 1)){
          stop("Gamma must be greater than 1 for MCP penalty.")
        }

        theta_safe <- abs(theta)
        pen_mat <- (theta_safe <= gam * lam) * (lam - theta_safe / gam)

      } else if (penalty == "exp") {

        theta_safe <- abs(theta)
        pen_mat <- (lam / gam) * exp(-(theta_safe / gam))

      } else if (penalty == "selo") {

        if (!requireNamespace("numDeriv", quietly = TRUE)) {
          stop("Package 'numDeriv' must be installed to use selo penalty.", call. = FALSE)
        }

        theta_safe <- abs(theta)
        theta_safe <- ifelse(theta == 0, 1e-5, theta_safe)

        selo_pen <- function(x, lam, gam = 0.01) {
          x <- abs(x)
          (lam / log(2)) * log((x / (x + gam)) + 1)
        }

        pen_mat <- matrix(
          numDeriv::grad(selo_pen, x = theta_safe, lam = lam, gam = gam),
          nrow = p, ncol = p
        )

      } else if (penalty == "sica") {

        if (!requireNamespace("numDeriv", quietly = TRUE)) {
          stop("Package 'numDeriv' must be installed to use sica penalty.", call. = FALSE)
        }

        sica_pen <- function(x, lam, gam){
          x <- abs(x + 1e-4)
          lam * (((gam + 1) * x) /(x + gam))
        }

        theta_safe <- abs(theta)
        pen_mat <- matrix(
          numDeriv::grad(sica_pen, x = theta_safe, lam = lam, gam = gam),
          nrow = p, ncol = p
        )

      } else if (penalty == "log") {

        if (!requireNamespace("numDeriv", quietly = TRUE)) {
          stop("Package 'numDeriv' must be installed to use log penalty.", call. = FALSE)
        }

        log_pen <- function(x, lam, gam = 0.01){
          x <- abs(x + 1e-4)
          gam_inv <- 1/gam
          (lam / log(gam_inv + 1)) * log(gam_inv * x + 1)
        }

        theta_safe <- abs(theta)
        pen_mat <- matrix(
          numDeriv::grad(log_pen, x = theta_safe, lam = lam, gam = gam),
          nrow = p, ncol = p
        )

      } else if (penalty == "lq") {

        theta_safe <- abs(theta)
        epsilon <- 1e-4
        pen_mat <- lam * gam * (theta_safe + epsilon)^(gam - 1)

      } else if (penalty == "adapt") {

        theta_safe <- abs(theta + 1e-4)
        pen_mat <- lam * (theta_safe)^(-(1 - gam))
      }

      pen_mat
    },
    theta = theta
  )


  # set penalty for diagonal to 0 if pen_diag = FALSE
  if (!pen_diag) {
    pen_mats <- lapply(pen_mats, function(mat) {
      diag(mat) <- 0
      return(mat)
    })
  }

  list(
    grid     = grid,
    pen_mats = pen_mats
  )
}
