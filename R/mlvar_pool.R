#' @title Pool multilevel VAR models across imputations
#'
#' @description
#' Pools the results of multilevel VAR models that were estimated in
#' multiply imputed data sets. This is the third step of [mlvar_mi()]; see
#' its Details for the pooling rules.
#'
#' @inheritParams mlvar_mi
#' @param fits Output of `mlvar_fits()`. All fits must use the same `scale`
#'   setting and no within-person standardization.
#'
#' @returns A list with the elements:
#' \describe{
#'   \item{`results`}{Pooled results; see the `results` element in the
#'   Value section of [mlvar_mi()].}
#'   \item{`output_scale`}{Scale of the results.}
#'   \item{`scaled_fits`}{Logical; whether the variables were standardized in
#'   `mlVAR::mlVAR()`.}
#' }
#'
#' @export
mlvar_pool <- function(fits,
                       output_scale = c("standardized", "raw", "fitted"),
                       conf_level = 0.95,
                       dfcom = Inf) {

  checker(conf_level = conf_level,
          dfcom = dfcom)
  output_scale <- match.arg(tolower(output_scale),
                            choices = c("standardized", "raw", "fitted"))

  if (!requireNamespace("lme4", quietly = TRUE)) {
    stop("Package 'lme4' is required to use this function.", call. = FALSE)
  }

  scaled <- lapply(fits$fits, function(x) x$input$scaled)
  within <- lapply(fits$fits, function(x) x$input$scaleWithin)

  if (any(vapply(c(scaled, within), is.null, logical(1)))) {
    stop("The mlVAR fits contain no scaling information. ",
         "Please update mlVAR.", call. = FALSE)
  }
  if (any(unlist(within))) {
    stop("mlvar_pool() does not support scaleWithin = TRUE.", call. = FALSE)
  }
  scaled <- unlist(scaled)
  if (length(unique(scaled)) != 1L) {
    stop("All fits must use the same `scale` setting.", call. = FALSE)
  }
  scaled <- scaled[[1]]
  k <- mlvar_scale_factors(fits$fits, scaled, output_scale)
  # Intercepts can only be pooled when nothing is rescaled
  transform_mu <- any(vapply(k, function(x) any(x != 1), logical(1)))

  if (fits$fits[[1]]$input$estimator != "lmer") {
    stop("mlvar_pool() supports only estimator = 'lmer'.", call. = FALSE)
  }
  if (!identical(fits$fits[[1]]$input$AR, FALSE)) {
    stop("mlvar_pool() supports only AR = FALSE.", call. = FALSE)
  }

  mu <- Map(function(fit, k) {
    x <- fit$results$mu
    x$SD <- x$SD * k
    x
  }, fits$fits, k)

  if (transform_mu) {
    # The intercept is conditional on the uncentered person means; it
    # cannot be rescaled by multiplication (see Details of mlvar_mi()).
    mu_pooled <- mu[[1]]
    for (el in c("mean", "SE", "lower", "upper", "P")) {
      mu_pooled[[el]] <- rep(NA_real_, length(mu_pooled$mean))
    }
    mu_pooled$subject <- lapply(mu_pooled$subject, function(x) {
      x[] <- NA_real_
      x
    })
    mu_table <- NULL
  } else {

    # Pool the fixed intercept of each node with Rubin's rules.
    mu_table <- pool_rubin(
      estimates = lapply(mu, function(x) x$mean),
      ses = lapply(mu, function(x) x$SE),
      dfcom = dfcom
    )

    mu_summary <- summarize_pooled(mu_table, conf_level = conf_level)

    mu_pooled <- update_mlvar_array(
      x = mu[[1]],
      pooled = mu_summary,
      index = seq_along(mu[[1]]$mean)
    )

    # Average each person's intercepts across imputations.
    mu_pooled$subject <- lapply(seq_along(mu[[1]]$subject), function(i) {
      pool_mean(lapply(mu, function(x) x$subject[[i]]))
    })
  }

  # Average the random-intercept variances and return them as SDs.
  mu_pooled$SD <- sqrt(pool_mean(lapply(mu, function(x) x$SD^2)))
  mu_pooled$imp_infos_table <- mu_table

  gamma_omega <- Map(function(fit, k) {
    rescale_mlvar_entry(fit$results$Gamma_Omega_mu, k)
  }, fits$fits, k)
  gamma_omega_pooled <- pool_mlvar_gamma(gamma_omega, conf_level, dfcom)

  # Derive the between-person matrices from the pooled parameters.
  omega_derived <- derive_omega_mu(
    gamma = gamma_omega_pooled$mean,
    mu_sd = mu_pooled$SD
  )

  # Keep the mlVAR structure and insert the four derived matrices.
  omega_pooled <- fits$fits[[1]]$results$Omega_mu

  for (component in names(omega_derived)) {
    omega_pooled[[component]]$mean[] <- omega_derived[[component]]$mean
  }

  beta <- Map(function(fit, k) rescale_mlvar_entry(fit$results$Beta, k),
              fits$fits, k)

  # Pool all temporal coefficients, including the autoregressive diagonal.
  beta_table <- pool_rubin(
    estimates = lapply(beta, function(x) x$mean),
    ses = lapply(beta, function(x) x$SE),
    dfcom = dfcom
  )

  beta_summary <- summarize_pooled(
    beta_table,
    conf_level = conf_level
  )

  beta_pooled <- update_mlvar_array(
    x = beta[[1]],
    pooled = beta_summary,
    index = rep(TRUE, length(beta[[1]]$mean))
  )

  beta_pooled$SD <- sqrt(pool_mean(lapply(beta, function(x) x$SD^2)))

  if (fits$fits[[1]]$input$temporal != "fixed") {
    beta_pooled$subject <- lapply(seq_along(beta[[1]]$subject), function(i) {
      pool_mean(lapply(beta, function(x) x$subject[[i]]))
    })
  }

  beta_pooled$imp_infos_table <- beta_table

  results <- list(
    mu = mu_pooled,
    Gamma_Omega_mu = gamma_omega_pooled,
    Omega_mu = omega_pooled,
    Beta = beta_pooled
  )

  theta <- Map(function(fit, k) {
    x <- fit$results$Theta
    x$cov$mean <- rescale_cov(x$cov$mean, k)
    x$cov$subject <- lapply(x$cov$subject, rescale_cov, k = k)
    x
  }, fits$fits, k)

  theta_pooled <- theta[[1]]
  is_fixed_theta <- FALSE

  if (is.null(fits$fits[[1]]$results$Gamma_Theta)) {
    # contemporaneous = "fixed" or "unique": no regression coefficients
    theta_cov <- theta_pooled$cov
    is_fixed_theta <- all(vapply(
      theta_cov$subject, identical, logical(1), y = theta_cov$mean
    ))

    if (is_fixed_theta) {
      group_cor <- pool_mean(lapply(theta, function(x) x$cor$mean))
    } else {
      # "unique": first average the covariance matrix of each person.
      subject_derived <- lapply(seq_along(theta_cov$subject), function(i) {
        cov_i <- pool_mean(lapply(theta, function(x) x$cov$subject[[i]]))
        convert_mlvar_matrix(cov_i, type = "cov")
      })

      subject_cov <- lapply(subject_derived, function(x) x$cov$mean)
      group_cor <- stats::cov2cor(pool_mean(subject_cov))
    }

    group_var <- pool_mean(lapply(theta, function(x) diag(x$cov$mean)))
    group_sd <- sqrt(group_var)
    group_cov <- group_cor * outer(group_sd, group_sd)
    group_derived <- convert_mlvar_matrix(group_cov, type = "cov")

  } else {
    # "correlated" or "orthogonal": pool the directed regression coefficients.
    gamma_theta <- Map(function(fit, k) {
      rescale_mlvar_entry(fit$results$Gamma_Theta, k)
    }, fits$fits, k)
    gamma_theta_pooled <- pool_mlvar_gamma(gamma_theta, conf_level, dfcom)

    # Extract the random-slope variances from all nodewise models of each imputation.
    slope_vars <- Map(function(fit, k) {
      vars <- fit$results$Gamma_Theta$SD
      vars[] <- 0

      for (i in seq_len(nrow(vars))) {
        model <- fit$output$contemporaneous[[i]]
        vc <- as.data.frame(lme4::VarCorr(model))
        slopes <- vc[!is.na(vc$var1) & is.na(vc$var2), ]
        vars[i, as.character(slopes$var1)] <- slopes$vcov
      }

      # Variances are rescaled with the factor (k_i / k_j)^2.
      rescale_coef(rescale_coef(vars, k), k)
    }, fits$fits, k)

    gamma_theta_pooled$SD[] <- sqrt(pool_mean(slope_vars))

    # Person-specific matrices already contain fixed plus random effects.
    for (i in seq_along(gamma_theta_pooled$subject)) {
      gamma_theta_pooled$subject[[i]][] <- pool_mean(
        lapply(gamma_theta, function(x) x$subject[[i]]))
    }

    # One pooled residual variance per node from the second estimation step.
    resid_var <- pool_mean(Map(function(fit, k) {
      vapply(fit$output$contemporaneous, stats::sigma, numeric(1))^2 * k^2
    }, fits$fits, k))

    # Population and persons use the same nodewise residual variances.
    group_derived <- derive_mlvar_network(gamma_theta_pooled$mean, resid_var)
    subject_derived <- lapply(
      gamma_theta_pooled$subject, derive_mlvar_network, resid_var = resid_var
    )

    idvar <- fits$fits[[1]]$input$idvar
    nodes <- rownames(gamma_theta_pooled$mean)
    model <- fits$fits[[1]]$output$contemporaneous[[1]]
    ids <- rownames(lme4::ranef(model, condVar = FALSE)[[idvar]])

    # If a person's derived covariance matrix is implausibly large (trace
    # above ten times that of the population matrix), use the pooled
    # covariance of the person's first-step residuals instead.
    cutoff <- 10 * sum(diag(group_derived$cov$mean))

    for (i in seq_along(subject_derived)) {
      trace_i <- sum(diag(subject_derived[[i]]$cov$mean))
      if (is.na(trace_i) || is.na(cutoff) || trace_i <= cutoff) next

      posthoc_cov <- Map(function(fit, k) {
        rows <- as.character(fit$data[[idvar]]) == ids[i]
        res <- fit$step1_residuals[rows, nodes, drop = FALSE]
        rescale_cov(stats::cov(res, use = "pairwise.complete.obs"), k)
      }, fits$fits, k)

      subject_derived[[i]] <- convert_mlvar_matrix(pool_mean(posthoc_cov), "cov")
    }

    results$Gamma_Theta <- gamma_theta_pooled
  }

  # All variants share the mlVAR output structure.
  for (component in names(group_derived)) {
    entry <- theta_pooled[[component]]
    entry$mean[] <- group_derived[[component]]$mean

    if (is_fixed_theta) {
      entry$subject[] <- list(entry$mean)
      entry$SD[] <- 0
    } else {
      for (i in seq_along(entry$subject)) {
        entry$subject[[i]][] <- subject_derived[[i]][[component]]$mean
      }
      entry$SD[] <- apply(simplify2array(entry$subject), c(1, 2), stats::sd)
    }

    theta_pooled[[component]] <- entry
  }

  results$Theta <- theta_pooled

  list(results = results, output_scale = output_scale, scaled_fits = scaled)
}

#' @title Insert pooled statistics into an mlVAR entry
#'
#' @param x mlVAR result entry (e.g., `Beta`) with `mean`, `SE`, `lower`,
#'   `upper`, and `P`.
#' @param pooled Output of `summarize_pooled()`.
#' @param index Positions in `x$mean` that correspond to the rows of `pooled`.
#'
#' @returns `x` with the pooled values inserted.
#' @noRd
update_mlvar_array <- function(x, pooled, index) {
  x$mean[index] <- pooled$estimate
  x$SE[index] <- pooled$SE
  x$lower[index] <- pooled$lower
  x$upper[index] <- pooled$upper
  x$P[index] <- pooled$p
  x
}

#' @title Raw-scale SD of each node in one imputed data set
#'
#' @description
#' Returns the SDs stored by mlVAR for scaled fits; otherwise, computes
#' them as in mlVAR (zero SDs are set to 1).
#'
#' @param fit One `mlVAR` object.
#'
#' @returns A named numeric vector with one SD per node.
#' @noRd
mlvar_raw_sd <- function(fit) {
  vars <- fit$input$vars
  if (isTRUE(fit$input$scaled)) return(fit$input$scale_sds[vars])

  dat <- fit$input$originalData
  keep <- !is.na(dat[[fit$input$idvar]]) &
    !is.na(dat[[fit$input$dayvar]]) &
    !is.na(dat[[fit$input$beepvar]])
  sds <- vapply(dat[keep, vars, drop = FALSE], stats::sd, numeric(1),
                na.rm = TRUE)
  sds[sds == 0] <- 1   # as in mlVAR
  sds
}

#' @title Nodewise multipliers that bring each fit onto the output scale
#'
#' @param fit_list List of `mlVAR` objects.
#' @param scaled Logical; whether the fits used `scale = TRUE`.
#' @param output_scale See [mlvar_mi()].
#'
#' @returns A list with one named vector of multipliers per fit.
#' @noRd
mlvar_scale_factors <- function(fit_list, scaled, output_scale) {
  vars <- fit_list[[1L]]$input$vars
  ones <- rep(list(stats::setNames(rep(1, length(vars)), vars)),
              length(fit_list))
  if (output_scale == "fitted") return(ones)

  raw_sd <- lapply(fit_list, mlvar_raw_sd)
  to_raw <- if (scaled) raw_sd else ones
  if (output_scale == "raw") return(to_raw)

  pooled_sd <- sqrt(pool_mean(lapply(raw_sd, function(s) s^2)))
  lapply(to_raw, function(k) k / pooled_sd)
}

#' @title Rescale regression coefficients
#'
#' @description
#' Computes `x[i, j] * k[i] / k[j]` (rows = outcomes). Works for matrices
#' and 3D arrays.
#'
#' @param x Coefficient matrix or array.
#' @param k Nodewise multipliers.
#'
#' @returns The rescaled `x`.
#' @noRd
rescale_coef <- function(x, k) {
  sweep(sweep(x, 1L, k, "*"), 2L, k, "/")
}

#' @title Rescale a covariance matrix
#'
#' @description
#' Computes `x[i, j] * k[i] * k[j]`.
#'
#' @param x Covariance matrix.
#' @param k Nodewise multipliers.
#'
#' @returns The rescaled `x`.
#' @noRd
rescale_cov <- function(x, k) {
  sweep(sweep(x, 1L, k, "*"), 2L, k, "*")
}

#' @title Rescale an mlVAR coefficient entry
#'
#' @description
#' Rescales `mean`, `SE`, `SD`, and the person-specific matrices with
#' `rescale_coef()`.
#'
#' @param x mlVAR result entry with coefficient matrices.
#' @param k Nodewise multipliers.
#'
#' @returns The rescaled `x`.
#' @noRd
rescale_mlvar_entry <- function(x, k) {
  for (el in c("mean", "SE", "SD")) {
    if (!is.null(x[[el]])) x[[el]] <- rescale_coef(x[[el]], k)
  }
  if (!is.null(x$subject)) x$subject <- lapply(x$subject, rescale_coef, k = k)
  x
}

#' @title Network entry with missing values
#'
#' @param template Matrix whose dimensions and node names are used.
#'
#' @returns A list with `cov`, `cor`, `prec`, and `pcor`, each containing a
#' matrix of `NA` values as `mean`.
#' @noRd
na_mlvar_network <- function(template) {
  template[] <- NA_real_
  missing <- list(mean = template)
  list(cov = missing, cor = missing, prec = missing, pcor = missing)
}

#' @title Pool the off-diagonal coefficients of an mlVAR gamma entry
#'
#' @param gamma List with one `Gamma_Omega_mu` or `Gamma_Theta` entry per
#'   imputation.
#' @param conf_level,dfcom See [mlvar_mi()].
#'
#' @returns The entry of the first imputation with pooled off-diagonal
#' values and the additional element `imp_infos_table`.
#' @noRd
pool_mlvar_gamma <- function(gamma, conf_level, dfcom) {
  template <- gamma[[1]]
  mat <- template$mean
  off_diag <- row(mat) != col(mat)

  terms <- outer(rownames(mat), colnames(mat), paste, sep = ":")[off_diag]

  gamma_table <- pool_rubin(
    estimates = lapply(gamma, function(x) {
      stats::setNames(x$mean[off_diag], terms)
    }),
    ses = lapply(gamma, function(x) {
      stats::setNames(x$SE[off_diag], terms)
    }),
    dfcom = dfcom
  )

  pooled <- update_mlvar_array(
    x = template,
    pooled = summarize_pooled(gamma_table, conf_level = conf_level),
    index = off_diag
  )

  pooled$imp_infos_table <- gamma_table
  pooled
}

#' @title Derive network matrices from nodewise regression coefficients
#'
#' @description
#' Computes the precision matrix as `(I - gamma) / resid_var` (row-wise),
#' applies the mlVAR eigenvalue correction, and converts it to all matrix
#' representations.
#'
#' @param gamma Matrix of nodewise regression coefficients (rows = outcomes).
#' @param resid_var Residual variance of each node.
#'
#' @returns Output of `convert_mlvar_matrix()`, or an `NA` network if
#' `gamma` or `resid_var` contain missing values.
#' @noRd
derive_mlvar_network <- function(gamma, resid_var) {
  if (anyNA(gamma) || anyNA(resid_var)) {
    warning("Network could not be derived because pooled parameters ",
            "are NA.", call. = FALSE)
    return(na_mlvar_network(gamma))
  }

  prec <- sweep(diag(nrow(gamma)) - gamma, 1L, resid_var, "/")
  prec <- correct_mlvar_matrix(prec)

  convert_mlvar_matrix(prec, type = "prec")
}

#' @title Derive the between-person network from pooled parameters
#'
#' @param gamma Pooled between-person regression coefficients.
#' @param mu_sd Pooled random-intercept SDs.
#'
#' @returns Output of `derive_mlvar_network()`, or an `NA` network if a
#' random-intercept SD is zero.
#' @noRd
derive_omega_mu <- function(gamma, mu_sd) {
  if (any(mu_sd == 0)) {
    warning(
      "Zero pooled random-intercept SD for: ",
      paste(names(mu_sd)[mu_sd == 0], collapse = ", "),
      ". The between-person network could not be derived.",
      call. = FALSE
    )

    return(na_mlvar_network(gamma))
  }

  derive_mlvar_network(gamma, resid_var = mu_sd^2)
}

#' @title Convert a covariance or precision matrix to all representations
#'
#' @param mat Covariance or precision matrix.
#' @param type Either `"prec"` (default) or `"cov"`, giving the type of `mat`.
#'
#' @returns A list with `cov`, `cor`, `prec`, and `pcor`, each with the
#' matrix as `mean`. Returns an `NA` network if `mat` contains missing values
#' or is singular.
#' @noRd
convert_mlvar_matrix <- function(mat, type = c("prec", "cov")) {

  if (anyNA(mat)) return(na_mlvar_network(mat))

  type <- match.arg(type)
  node_names <- dimnames(mat)
  mat <- correct_mlvar_matrix(mat)

  if (min(eigen(mat, symmetric = TRUE, only.values = TRUE)$values) <=
      sqrt(.Machine$double.eps)) {
    warning("Pooled ", type, " matrix is singular; returning NA.",
            call. = FALSE)
    return(na_mlvar_network(mat))
  }

  if (type == "prec") {
    prec <- mat
    cov <- solve(prec)
  } else {
    cov <- mat
    prec <- solve(cov)
  }

  pcor <- inv_to_net(prec)
  diag(pcor) <- 1
  dimnames(pcor) <- node_names

  list(
    cov  = list(mean = cov),
    cor  = list(mean = stats::cov2cor(cov)),
    prec = list(mean = prec),
    pcor = list(mean = pcor)
  )
}

#' @title Apply the eigenvalue correction used in mlVAR
#'
#' @description
#' Symmetrizes the matrix. If its smallest eigenvalue is negative, it is
#' subtracted from the diagonal and 0.001 is added to all entries.
#'
#' @param mat Square matrix.
#'
#' @returns The corrected matrix.
#' @noRd
correct_mlvar_matrix <- function(mat) {
  mat <- (mat + t(mat)) / 2
  min_ev <- min(eigen(mat, symmetric = TRUE, only.values = TRUE)$values)

  if (min_ev < 0) {
    diag(mat) <- diag(mat) - min_ev
    mat <- mat + 0.001
  }

  mat
}

#' @title Add inference statistics to pooled estimates
#'
#' @description
#' Adds standard errors, confidence intervals, test statistics, and
#' p-values to the data frame returned by `pool_rubin()`.
#'
#' @param pooled A data frame returned by `pool_rubin()`, containing
#'   `estimate`, `t`, and `df` columns.
#' @param conf_level Confidence level for the interval. Defaults to 0.95.
#'
#' @returns The input data frame with additional `SE`, `lower`, `upper`,
#'   `statistic`, and `p` columns.
#'
#' @details
#' The pooled standard error is calculated as `sqrt(t)`. Confidence
#' intervals and p-values use the pooled degrees of freedom in `df`.
#' When `df` is infinite, the normal distribution is used.
#'
#' @noRd
summarize_pooled <- function(pooled, conf_level = 0.95) {
  pooled$SE <- sqrt(pooled$t)
  pooled$statistic <- pooled$estimate / pooled$SE

  critical_value <- stats::qt(
    1 - (1 - conf_level) / 2,
    df = pooled$df
  )

  infinite_df <- is.infinite(pooled$df)
  critical_value[infinite_df] <- stats::qnorm(
    1 - (1 - conf_level) / 2
  )

  pooled$lower <- pooled$estimate - critical_value * pooled$SE
  pooled$upper <- pooled$estimate + critical_value * pooled$SE

  pooled$p <- 2 * stats::pt(
    -abs(pooled$statistic),
    df = pooled$df
  )
  pooled$p[infinite_df] <- 2 * stats::pnorm(
    -abs(pooled$statistic[infinite_df])
  )

  pooled
}

#' @title Pool structured estimates across multiple imputations
#'
#' @description
#' Pools corresponding estimates and standard errors across multiple
#' imputed datasets using Rubin's rules. Each scalar parameter receives
#' one row in the returned data frame.
#'
#' @param estimates A list of numeric vectors, matrices, or arrays.
#'   Each element contains estimates from one imputed dataset.
#' @param ses A list of numeric vectors, matrices, or arrays containing
#'   the corresponding standard errors.
#' @param dfcom Degrees of freedom for the complete-data analysis. A
#'   single value is applied to all parameters. Alternatively, provide a
#'   numeric object with the same structure as each element of
#'   `estimates`. Defaults to `Inf`, which assumes large complete-data
#'   degrees of freedom.
#'
#' @returns A data frame with one row per scalar parameter and columns
#'   for `term`, `nimp`, `estimate`, `ubar`, `b`, `t`, `dfcom`, `df`,
#'   `riv`, `lambda`, and `fmi`. For matrices and arrays, additional
#'   columns (`dim1`, `dim2`, ...) identify each parameter's position.
#'
#' @details
#' All estimate and standard-error objects must have the same dimensions
#' and names. Parameters are pooled independently. Parameters with non-finite
#' estimates or standard errors, or zero within-imputation variance, are
#' returned as NA with a warning.
#'
#' @noRd
pool_rubin <- function(estimates, ses, dfcom = Inf) {

  # Estimates and standard errors must be supplied as lists.
  if (!is.list(estimates) || !is.list(ses)) {
    stop("`estimates` and `ses` must be lists.", call. = FALSE)
  }

  # Each estimate list must have a corresponding standard-error list.
  if (length(estimates) != length(ses)) {
    stop("`estimates` and `ses` must have the same length.", call. = FALSE)
  }

  # At least two imputations are needed to calculate between-imputation variance.
  if (length(estimates) < 2L) {
    stop("Rubin pooling requires at least two imputations.", call. = FALSE)
  }

  # If both lists are named, require the imputations to be in matching order.
  if (
    !is.null(names(estimates)) &&
    !is.null(names(ses)) &&
    !identical(names(estimates), names(ses))
  ) {
    stop(
      "When named, `estimates` and `ses` must have matching names and order.",
      call. = FALSE
    )
  }

  template <- estimates[[1]]

  if (!is.numeric(template) || length(template) == 0L) {
    stop("Each input must be a non-empty numeric object.", call. = FALSE)
  }

  # Verify that all estimates and SEs have the same structure as the template.
  for (i in seq_along(estimates)) {
    estimate_i <- estimates[[i]]
    se_i <- ses[[i]]

    if (!is.numeric(estimate_i) || !is.numeric(se_i)) {
      stop("All estimates and standard errors must be numeric.", call. = FALSE)
    }

    estimate_matches <- identical(dim(estimate_i), dim(template)) &&
      identical(dimnames(estimate_i), dimnames(template)) &&
      (
        !is.null(dim(template)) ||
          identical(names(estimate_i), names(template))
      )

    se_matches <- identical(dim(se_i), dim(template)) &&
      identical(dimnames(se_i), dimnames(template)) &&
      (
        !is.null(dim(template)) ||
          identical(names(se_i), names(template))
      )

    if (!estimate_matches || !se_matches) {
      stop(
        "All estimates and standard errors must have the same dimensions and names.",
        call. = FALSE
      )
    }
  }

  n_parameters <- length(template)

  # dfcom may be one value for all parameters or match the template structure.
  if (!is.numeric(dfcom)) {
    stop("`dfcom` must be numeric.", call. = FALSE)
  }

  if (length(dfcom) == 1L) {
    dfcom_values <- rep(dfcom, n_parameters)
  } else {
    dfcom_matches <- identical(dim(dfcom), dim(template)) &&
      identical(dimnames(dfcom), dimnames(template)) &&
      (
        !is.null(dim(template)) ||
          identical(names(dfcom), names(template))
      )

    if (!dfcom_matches) {
      stop(
        "`dfcom` must be a single value or have the same structure as the estimates.",
        call. = FALSE
      )
    }

    dfcom_values <- as.vector(dfcom)
  }

  # Flatten each imputation to a column:
  # rows correspond to parameters, columns correspond to imputations.
  Q <- do.call(cbind, lapply(estimates, as.vector))
  SE <- do.call(cbind, lapply(ses, as.vector))

  # Pool each parameter, storing parameters in rows and statistics in columns.
  first_result <- pool_rubin_scalar(
    q = Q[1, ],
    se = SE[1, ],
    dfcom = dfcom_values[1]
  )

  pooled <- matrix(
    NA_real_,
    nrow = n_parameters,
    ncol = length(first_result),
    dimnames = list(NULL, names(first_result))
  )

  pooled[1, ] <- first_result

  if (n_parameters > 1L) {
    for (j in 2:n_parameters) {
      pooled[j, ] <- pool_rubin_scalar(
        q = Q[j, ],
        se = SE[j, ],
        dfcom = dfcom_values[j]
      )
    }
  }

  # Give each row a readable parameter label.
  if (is.null(dim(template))) {
    term <- names(template)

    if (is.null(term)) {
      term <- paste0("parameter_", seq_len(n_parameters))
    }
  } else {
    # arrayInd() provides the coordinates of each flattened parameter.
    coordinates <- arrayInd(seq_len(n_parameters), .dim = dim(template))
    term <- rep("", n_parameters)

    for (d in seq_len(ncol(coordinates))) {
      dimension_names <- dimnames(template)[[d]]

      if (is.null(dimension_names)) {
        labels <- as.character(coordinates[, d])
      } else {
        labels <- dimension_names[coordinates[, d]]
      }

      if (d == 1L) {
        term <- labels
      } else {
        term <- paste(term, labels, sep = ":")
      }
    }
  }

  failed <- is.na(pooled[, "estimate"])
  if (any(failed)) {
    warning("Rubin pooling not possible for: ",
            paste(term[failed], collapse = ", "),
            " (non-finite estimates/SEs or zero within-variance). ",
            "Returning NA.", call. = FALSE)
  }

  # Assemble the MICE-like table: one row per parameter.
  out <- data.frame(
    term = term,
    pooled,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  # Keep the separate coordinates too, so matrix/array parameters remain identifiable.
  if (!is.null(dim(template))) {
    for (d in seq_len(ncol(coordinates))) {
      dimension_names <- dimnames(template)[[d]]

      if (is.null(dimension_names)) {
        labels <- as.character(coordinates[, d])
      } else {
        labels <- dimension_names[coordinates[, d]]
      }

      out[[paste0("dim", d)]] <- labels
    }
  }

  out
}

#' @title Pool a scalar estimate across multiple imputations
#'
#' @description
#' Pools the estimates and standard errors of one scalar parameter across
#' multiple imputed datasets using Rubin's rules.
#'
#' @param q Numeric vector containing the estimate of the same parameter
#'   from each imputed dataset.
#' @param se Numeric vector containing the corresponding standard error
#'   from each imputed dataset.
#' @param dfcom Degrees of freedom for the complete-data analysis. A
#'   finite value applies the Barnard-Rubin small-sample adjustment.
#'   The default, `Inf`, assumes large complete-data degrees of
#'   freedom.
#'
#' @returns A named numeric vector with:
#' \describe{
#'   \item{nimp}{Number of imputations.}
#'   \item{estimate}{Pooled estimate.}
#'   \item{ubar}{Mean within-imputation variance.}
#'   \item{b}{Between-imputation variance.}
#'   \item{t}{Total pooled variance.}
#'   \item{dfcom}{Complete-data degrees of freedom used.}
#'   \item{df}{Degrees of freedom for inference.}
#'   \item{riv}{Relative increase in variance due to missing data.}
#'   \item{lambda}{Proportion of total variance attributable to missing data.}
#'   \item{fmi}{Fraction of missing information.}
#' }
#'
#' @details
#' The total variance is calculated as
#' \deqn{t = \bar{U} + (1 + 1/nimp)B,}
#' where \eqn{\bar{U}} is the mean within-imputation variance and \eqn{B}
#' is the between-imputation variance. The degrees of freedom use Rubin's
#' large-sample formula when `dfcom = Inf`, and the Barnard-Rubin
#' adjustment when `dfcom` is finite.
#'
#' All imputations must estimate the same parameter, and each estimate
#' must have a corresponding valid standard error. Parameters with
#' non-finite estimates or standard errors, or zero within-imputation
#' variance, are returned as NA with a warning.
#'
#' @noRd
pool_rubin_scalar <- function(q, se, dfcom = Inf) {
  # check that estimates and standard errors are numeric vectors
  if (!is.numeric(q) || !is.null(dim(q)) || !is.numeric(se) || !is.null(dim(se))) {
    stop("`q` and `se` must be numeric vectors.", call. = FALSE)
  }

  # each estimate must have a matching standard error
  if (length(q) != length(se)) {
    stop("`q` and `se` must have the same length.", call. = FALSE)
  }

  nimp <- length(q) # number of imputations
  # at least two imputations are needed to estimate between-imputation variance
  if (nimp < 2L) {
    stop("Rubin pooling requires at least two imputations.", call. = FALSE)
  }

  # dfcom can be Inf, but otherwise must be a positive scalar.
  if (!is.numeric(dfcom) || length(dfcom) != 1L || is.na(dfcom) || dfcom <= 0) {
    stop("`dfcom` must be a positive number or `Inf`.", call. = FALSE)
  }

  # Result for parameters that cannot be pooled
  na_result <- c(nimp = nimp, estimate = NA_real_, ubar = NA_real_,
                 b = NA_real_, t = NA_real_, dfcom = dfcom, df = NA_real_,
                 riv = NA_real_, lambda = NA_real_, fmi = NA_real_)

  # failed estimates: return NA (warning is issued in pool_rubin())
  if (any(!is.finite(q)) || any(!is.finite(se))) return(na_result)

  # negative SEs indicate a programming error, not an estimation problem
  if (any(se < 0)) {
    stop("`se` must be non-negative.", call. = FALSE)
  }

  # average of the estimates across imputations as estimate
  estimate <- mean(q)

  # average squared standard error as within-imputation variance:
  ubar <- mean(se^2)

  # variability of the estimates across imputations as between-imputation variance
  b <- stats::var(q)

  # Total variance combines within- and between-imputation uncertainty.
  t <- ubar + (1 + 1 / nimp) * b

  if (ubar == 0) return(na_result)

  # relative increase in variance due to missing data
  riv <- (1 + 1 / nimp) * b / ubar

  # proportion of the total variance attributable to missing data
  lambda <- (1 + 1 / nimp) * b / t

  # Rubin's degrees of freedom under the large-sample assumption
  df_old <- if (riv == 0) {
    Inf
  } else {
    (nimp - 1) * (1 + 1 / riv)^2
  }

  # Observed-data degrees of freedom for the Barnard-Rubin adjustment.
  # When dfcom is infinite, this correction does not reduce df_old.
  df_obs <- if (is.infinite(dfcom)) {
    Inf
  } else {
    ((dfcom + 1) / (dfcom + 3)) * dfcom * (1 - lambda)
  }

  # Combine the two degrees-of-freedom components.
  df <- 1 / (1 / df_old + 1 / df_obs)

  # Fraction of missing information, including the df adjustment.
  fmi <- if (is.infinite(riv)) {
    1
  } else {
    (riv + 2 / (df + 3)) / (riv + 1)
  }

  # return pooled quantities
  c(
    nimp = nimp,
    estimate = estimate,
    ubar = ubar,
    b = b,
    t = t,
    dfcom = dfcom,
    df = df,
    riv = riv,
    lambda = lambda,
    fmi = fmi
  )
}

#' @title Average estimates across imputations
#'
#' @description
#' Computes the element-wise arithmetic mean of a list of numeric objects
#' with identical structure.
#'
#' @param x A list of numeric vectors, matrices, or arrays with identical
#'   dimensions.
#'
#' @returns A numeric object with the same structure as the elements of `x`,
#'   containing the element-wise mean across imputations.
#'
#' @noRd
pool_mean <- function(x) {
  Reduce(`+`, x) / length(x)
}

