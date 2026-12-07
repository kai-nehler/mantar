#' @title Convert Inverse Covariance Matrix to Network Matrix
#'
#' @description
#' Computes partial correlations as the negative standardized precision
#' matrix, sets the diagonal to zero and enforces exact symmetry by copying
#' the upper triangle to the lower triangle.
#'
#' @param theta Inverse covariance (precision) matrix.
#'
#' @returns Symmetric matrix of partial correlations with zeros on the
#' diagonal.
#' @noRd
inv_to_net <- function(theta){
  net <- -stats::cov2cor(theta)
  diag(net) <- 0
  net <- Matrix::forceSymmetric(net) |> as.matrix()
  return(net)
}

#' @title Convert an Inverse Covariance Matrix to an Inverse Correlation Matrix
#'
#' @description
#' Rescales a precision matrix so that it corresponds to the inverse of the
#' implied correlation matrix, i.e. `D^(1/2) %*% inverse_cov %*% D^(1/2)`, where
#' `D` contains the diagonal of the implied covariance matrix.
#'
#' @param inverse_cov Inverse covariance (precision) matrix.
#'
#' @returns Inverse correlation matrix of the same dimensions (without
#' dimnames).
#' @noRd
transform_inverse <- function(inverse_cov){
  rows <- nrow(inverse_cov)
  cols <- ncol(inverse_cov)
  cov <- solve(inverse_cov)
  inverse_cor <- matrix(NA, rows, cols)

  # rescale elementwise, because solve(), cov2cor() and solve() again would
  # introduce small numerical errors
  for (i in 1:rows){
    for (j in 1:cols){
      inverse_cor[i,j] <- inverse_cov[i,j] * sqrt(diag(cov)[i]) * sqrt(diag(cov)[j])
    }
  }
  return(inverse_cor)
}


#' Convert a correlation matrix to a covariance matrix using standard deviations
#'
#' @param cor_mat Correlation matrix.
#' @param sds Vector of standard deviations, one per variable.
#'
#' @returns Covariance matrix with entries `cor_mat[i, j] * sds[i] * sds[j]`.
#' @noRd
cor_to_cov <- function(cor_mat, sds) {
  cor_mat * outer(sds, sds)
}

#' Convert temporal VAR coefficients to partial directed correlations
#'
#' Computes partial directed correlations (PDC) as in `computePDC()` of the
#' \pkg{graphicalVAR} package:
#' `beta[i, j] / sqrt(sigma[i, i] * kappa[j, j] + beta[i, j]^2)`.
#'
#' @param beta Matrix of temporal VAR(1) coefficients (rows: outcomes at time
#'   t, columns: predictors at time t - 1).
#' @param sigma Innovation covariance matrix.
#' @param kappa Innovation precision matrix (inverse of `sigma`).
#'
#' @returns PDC matrix, transposed relative to `beta`: rows correspond to
#'   predictors (time t - 1) and columns to outcomes (time t).
#' @noRd
calculate_pdc <- function(beta, sigma, kappa) {
  t(beta / sqrt(diag(sigma) %o% diag(kappa) + beta^2))
}

