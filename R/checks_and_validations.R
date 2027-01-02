#' @title Checker function to validate inputs
#'
#' @description
#' Central input validation for the functions of the package. Each check is
#' only performed if the corresponding arguments are passed via `...`, so the
#' function can be called several times with different subsets of arguments.
#' The arguments are never modified.
#'
#' @param called_from Optional character string identifying the calling
#'   context for checks that differ between functions: `"neighborhood"`,
#'   `"regularization"`, `"before_network_vars_check"`, or
#'   `"after_network_vars_check"`.
#' @param ... Named arguments to be checked.
#'
#' @returns `NULL` invisibly if all checks pass; otherwise an error is thrown.
#' @noRd
checker <- function(called_from = NULL, ...) {
  # Capture arguments
  args <- list(...)

  # This section deals with checking data and mat inputs
  if (all(c("data", "mat") %in% names(args))) {
    if (is.null(args$data) & is.null(args$mat)) {
      stop("Either 'data' or 'mat' must be provided.")
    }

    if (!is.null(args$data)) {
      if (!is.data.frame(args$data) & !is.matrix(args$data)) {
        stop("'data' must be a data frame or matrix.")
      }
    }

    if (!is.null(args$mat)) {
      if (!is.matrix(args$mat)) {
        stop("'mat' must be a matrix.")
      }
      if (!isSymmetric(args$mat)) {
        stop("'mat' must be a symmetric matrix.")
      }
      if (!is.numeric(args$mat)) {
        stop("All entries in 'mat' must be numeric.")
      }
      if (any(is.na(args$mat))) {
        stop("'mat' must not contain missing values.")
      }
      if (!is.null(rownames(args$mat)) & !is.null(colnames(args$mat))) {
        if (!identical(rownames(args$mat), colnames(args$mat))) {
          stop("Row and column names of 'mat' must be identical.")
        }
      }
    }

    if (!is.null(args$data) & !is.null(args$mat)) {
      if (ncol(args$data) != ncol(args$mat)) {
        stop("The number of columns used for network analysis in 'data' must match the number of columns in 'mat'.")
      }
      if (!is.null(colnames(args$data)) & !is.null(colnames(args$mat))) {
        if (!identical(colnames(args$data), colnames(args$mat))) {
          stop("Column names of 'data' and 'mat' must match and be in the same order.")
        }
      }
    }
  }

  if (!is.null(called_from)) {
    if (called_from == "neighborhood") {
      if ("ns" %in% names(args)) {
        if ("mat" %in% names(args)) {
          if (length(args$ns) != ncol(args$mat) & length(args$ns) != 1) {
            stop("'ns' must be either a single value or a vector with one entry per column used for network estimation in 'mat' (after optional selection via 'network_vars').")
          }
        }
        if ("data" %in% names(args)) {
          if (length(args$ns) != ncol(args$data) & length(args$ns) != 1) {
            stop("'ns' must be either a single value or a vector with one entry per column used for network estimation in 'data' (after optional selection via 'network_vars').")
          }
        }
      }
    }

    if (called_from == "regularization") {
      # This section deals with checking ns for multiple regression model
      if ("ns" %in% names(args)) {
        if ("mat" %in% names(args)) {
          if (!(length(args$ns) == 1 ||
                (is.matrix(args$ns) &&
                 nrow(args$ns) == ncol(args$mat) &&
                 ncol(args$ns) == ncol(args$mat)))) {
            stop("'ns' must be either a single value or a matrix with dimensions matching the matrix used for network estimation in 'mat' (after optional selection via 'network_vars').")
          }
        }
        if ("data" %in% names(args)) {
          if (!(length(args$ns) == 1 ||
                (is.matrix(args$ns) &&
                 nrow(args$ns) == ncol(args$data) &&
                 ncol(args$ns) == ncol(args$data)))) {
            stop("'ns' must be either a single value or a matrix with dimensions matching the matrix used for network estimation in 'data' (after optional selection via 'network_vars').")
          }
        }
      }
    }
  }

  # This section deals with checking n for a single regression model
  if ("n" %in% names(args)) {
    if (length(args$n) != 1) {
      stop("Length of 'n' must be 1.")
    } else if (!is.numeric(args$n) || args$n <= 0) {
      stop("'n' must be a positive numeric value.")
    }
  }

  # Check scalar counts
  count_args <- c("nimp", "maxit", "nperson", "nnode", "max_shrink_attempts", "window")
  for (name in intersect(count_args, names(args))) {
    x <- args[[name]]
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
        x < 1 || x != floor(x)) {
      stop("'", name, "' must be a single positive integer.")
    }
  }

  if ("conf_level" %in% names(args)) {
    validate_proportion(args$conf_level, "conf_level", inclusive = FALSE)
  }

  if ("dfcom" %in% names(args)) {
    x <- args$dfcom
    if (!is.numeric(x) || length(x) != 1L || is.na(x) || x <= 0) {
      stop("'dfcom' must be a single positive number or Inf.")
    }
  }

  # This section deals with selected network and auxiliary variables
  if (!is.null(called_from)) {
    if (called_from == "before_network_vars_check") {
      if (all(c("network_vars", "auxiliary_vars") %in% names(args))) {
        if (is.null(args$network_vars) & !is.null(args$auxiliary_vars)) {
          stop("'auxiliary_vars' can only be used when 'network_vars' is specified. If 'network_vars' is NULL, all variables are used for network estimation, so no separate auxiliary variables can be defined.")
        }
      }
    }

    if (called_from == "after_network_vars_check") {
      # Check duplicate selected variables
      if (!is.null(args$network_vars)) {
        if (anyDuplicated(args$network_vars)) {
          stop("'network_vars' must not contain duplicate variables.")
        }
      }

      if (!is.null(args$auxiliary_vars)) {
        if (anyDuplicated(args$auxiliary_vars)) {
          stop("'auxiliary_vars' must not contain duplicate variables.")
        }
      }

      # Check overlap between network and auxiliary variables
      if (!is.null(args$network_vars) && !is.null(args$auxiliary_vars)) {
        if (length(intersect(args$network_vars, args$auxiliary_vars)) > 0) {
          stop("'network_vars' and 'auxiliary_vars' must not contain overlapping variables.")
        }
      }

      if (!is.null(args$data) && !is.null(args$network_vars)) {
        if (!all(vapply(as.data.frame(args$data)[args$network_vars],
                        function(x) is.numeric(x) || is.ordered(x), logical(1)))) {
          stop(
            "All variables selected in 'network_vars' must be numeric or ordered ",
            "factors. Unordered categorical variables cannot be used as network ",
            "variables, because their internal factor codes have no meaningful order.",
            call. = FALSE
          )
        }
      }
    }
  }


  if (all(c("data", "network_vars", "auxiliary_vars", "missing_handling") %in% names(args)) &&
      length(args$auxiliary_vars) > 0L) {
    if (args$missing_handling %in% c("pairwise", "listwise")) {
      stop(
        "'auxiliary_vars' can only be used with 'two-step-em' or 'stacked-mi'.",
        call. = FALSE
      )
    }

    if (!anyNA(args$data[, args$network_vars, drop = FALSE])) {
      stop(
        "'auxiliary_vars' were supplied, but all selected network variables ",
        "are fully observed. Remove 'auxiliary_vars' to continue.",
        call. = FALSE
      )
    }

    if (args$missing_handling == "two-step-em" &&
        !all(vapply(as.data.frame(args$data)[args$auxiliary_vars],
                    function(x) is.numeric(x) || is.ordered(x), logical(1)))) {
      stop(
        "All variables selected in 'auxiliary_vars' must be numeric or ordered ",
        "factors when 'missing_handling' is 'two-step-em', because they are ",
        "included in the joint EM estimation as continuous variables. Use ",
        "'stacked-mi' for unordered categorical auxiliary variables.",
        call. = FALSE)
    }
  }

  # Check lambda to be varying if the penalty is glasso
  if (all(c("penalty", "vary") %in% names(args))) {
    if (args$penalty == "glasso" & args$vary != "lambda") {
      stop("For 'glasso' penalty, 'vary' must be set to 'lambda' as this is the only penalty parameter. If you want to provide your own lambda values you can do this in the corresponding argument 'lambda' but you still have to set 'vary' to 'lambda'.")
    }
  }

  # mlVAR functions: names are used in the model formulas of mlVAR
  if ("mlvar_names" %in% names(args) && is.character(args$mlvar_names)) {
    invalid <- args$mlvar_names[make.names(args$mlvar_names) != args$mlvar_names]
    if (length(invalid) > 0L) {
      stop("mlVAR requires syntactically valid names for 'network_vars' and ",
           "'idvar'. Please rename: ",
           paste(sprintf("'%s'", invalid), collapse = ", "), ".", call. = FALSE)
    }
  }

  # mlvar_simulate(): number of beeps per person
  if ("nbeep" %in% names(args)) {
    if (!is.numeric(args$nbeep) ||
        !(length(args$nbeep) %in% c(1L, args$nperson)) ||
        any(!is.finite(args$nbeep)) || any(args$nbeep < 1) ||
        any(args$nbeep != floor(args$nbeep))) {
      stop("nbeep must be a positive integer or one positive integer per person.")
    }
  }


  # Check that each supplied flag is a single TRUE or FALSE
  for (name in intersect(c("only_nets", "shrink_beta_fixed", "keep_temporal_models",
                           "random_lag_slopes", "keep_imputations",
                           "keep_fits", "verbose"), names(args))) {
    x <- args[[name]]
    if (!is.logical(x) || length(x) != 1L || is.na(x)) {
      stop(name, " must be TRUE or FALSE.")
    }
  }

  # mlvar_simulate(): temporal population network
  if ("beta_fixed" %in% names(args)) {
    validate_population_matrix(args$beta_fixed, "beta_fixed", args$nnode)

    if (is.null(args$beta_fixed)) {
      validate_proportion(args$temporal_sparsity, "temporal_sparsity")
      validate_proportion(args$temporal_prop_positive, "temporal_prop_positive")
    }
  }

  # Temporal random effects are generated even when beta_fixed is supplied.
  if ("beta_re_sd_range" %in% names(args)) {
    validate_sd_range(args$beta_re_sd_range, "beta_re_sd_range")
  }
  if ("beta_re_cor_sparsity" %in% names(args)) {
    validate_proportion(
      args$beta_re_cor_sparsity, "beta_re_cor_sparsity"
    )
  }

  # mlvar_simulate(): contemporaneous network
  if ("theta_fixed" %in% names(args)) {
    validate_population_matrix(
      args$theta_fixed, "theta_fixed", args$nnode, positive_definite = TRUE
    )

    if (args$contemporaneous == "random_ggm" && !is.null(args$theta_fixed)) {
      stop("theta_fixed cannot be specified with contemporaneous = 'random_ggm': ",
           "the population innovation covariance is computed from the ",
           "individual covariance matrices.")
    }

    if (is.null(args$theta_fixed)) {
      validate_proportion(args$contemporaneous_sparsity, "contemporaneous_sparsity")

      if (!is.numeric(args$theta_fixed_var) ||
          length(args$theta_fixed_var) != args$nnode ||
          any(!is.finite(args$theta_fixed_var)) || any(args$theta_fixed_var <= 0)) {
        stop("theta_fixed_var must contain one positive variance per node.")
      }
    }

    if (args$contemporaneous == "orthogonal_re") {
      validate_sd_range(
        args$theta_pcor_re_sd_range, "theta_pcor_re_sd_range"
      )
    }
  }

  # mlvar_simulate(): between-person network and node means
  if ("omega_mu_fixed" %in% names(args)) {
    validate_population_matrix(
      args$omega_mu_fixed, "omega_mu_fixed", args$nnode, positive_definite = TRUE
    )

    if (is.null(args$omega_mu_fixed)) {
      validate_proportion(args$between_sparsity, "between_sparsity")
      validate_sd_range(args$mu_re_sd_range, "mu_re_sd_range")
    }
  }

  if ("mu_fixed_sd" %in% names(args)) {
    if (!is.numeric(args$mu_fixed_sd) || length(args$mu_fixed_sd) != 1L ||
        !is.finite(args$mu_fixed_sd) || args$mu_fixed_sd < 0) {
      stop("mu_fixed_sd must be one finite, non-negative number.")
    }
  }

  # mlvar_simulate(): shrinkage factors
  shrink_args <- c(
    "shrink_beta_fixed_factor",
    "shrink_beta_re_factor",
    "shrink_theta_re_factor"
  )
  for (name in intersect(shrink_args, names(args))) {
    validate_proportion(args[[name]], name, inclusive = FALSE)
  }


  # mlVAR functions: long-format ESM data with person and beep identifiers
  if (all(c("data", "idvar", "beepvar", "network_vars") %in% names(args))) {
    data <- args$data

    # Only column names (no indices) are accepted for mlVAR functions
    if (!is.character(args$network_vars) || length(args$network_vars) == 0L) {
      stop("'network_vars' must be a character vector of column names.",
           call. = FALSE)
    }
    unknown <- setdiff(args$network_vars, names(data))
    if (length(unknown) > 0L) {
      stop("Unknown variable name(s) in 'network_vars': ",
           paste(unknown, collapse = ", "), call. = FALSE)
    }

    for (name in c("idvar", "beepvar")) {
      x <- args[[name]]
      if (!is.character(x) || length(x) != 1L || !x %in% names(data)) {
        stop("'", name, "' must be the name of one column in 'data'.",
             call. = FALSE)
      }
    }
    id_beep <- c(args$idvar, args$beepvar)
    if (args$idvar == args$beepvar || any(id_beep %in% args$network_vars)) {
      stop("'idvar' and 'beepvar' must be two different columns that are not ",
           "part of 'network_vars'.", call. = FALSE)
    }

    if (anyNA(data[[args$idvar]]) || anyNA(data[[args$beepvar]])) {
      stop("'idvar' and 'beepvar' must not contain missing values.",
           call. = FALSE)
    }
    beeps <- data[[args$beepvar]]
    if (!is.numeric(beeps) || any(beeps != round(beeps)) || any(beeps < 0)) {
      stop("'beepvar' must contain non-negative whole numbers.", call. = FALSE)
    }
    if (anyDuplicated(data[, id_beep])) {
      stop("Each combination of 'idvar' and 'beepvar' must occur only once.",
           call. = FALSE)
    }

    # Optional: planned measurement occasions
    if ("planned_beeps" %in% names(args) && !is.null(args$planned_beeps)) {
      if (!is.numeric(args$planned_beeps) || anyNA(args$planned_beeps) ||
          any(args$planned_beeps != round(args$planned_beeps)) ||
          any(args$planned_beeps < 0)) {
        stop("'planned_beeps' must be a vector of non-negative whole numbers ",
             "without missing values.", call. = FALSE)
      }
      if (any(diff(sort(unique(args$planned_beeps))) != 1)) {
        stop("'planned_beeps' must not contain gaps (e.g., use 1:5 instead of ",
             "c(1, 2, 3, 5)).", call. = FALSE)
      }
      if (!all(beeps %in% args$planned_beeps)) {
        stop("'data' contains beeps that are not part of 'planned_beeps'.",
             call. = FALSE)
      }
    }

    # Optional: time-invariant auxiliary variables
    if ("auxiliary_vars" %in% names(args) && !is.null(args$auxiliary_vars)) {
      if (!is.character(args$auxiliary_vars)) {
        stop("'auxiliary_vars' must be NULL or a character vector of column names.",
             call. = FALSE)
      }
      unknown <- setdiff(args$auxiliary_vars, names(data))
      if (length(unknown) > 0L) {
        stop("Unknown variable name(s) in 'auxiliary_vars': ",
             paste(unknown, collapse = ", "), call. = FALSE)
      }
      if (any(id_beep %in% args$auxiliary_vars)) {
        stop("'idvar' and 'beepvar' must not be part of 'auxiliary_vars'.",
             call. = FALSE)
      }

      # Must be observed for everyone and constant within persons.
      # Overlap with network_vars is reported by "after_network_vars_check".
      for (a in setdiff(args$auxiliary_vars, args$network_vars)) {
        per_person <- split(data[[a]], data[[args$idvar]])
        if (any(vapply(per_person, function(x) all(is.na(x)), logical(1)))) {
          stop("Auxiliary variable '", a, "' is missing for some persons.",
               call. = FALSE)
        }
        if (any(vapply(per_person, function(x) length(unique(x[!is.na(x)])),
                       integer(1)) > 1L)) {
          stop("Auxiliary variable '", a, "' is not constant within persons.",
               call. = FALSE)
        }
      }
    }
  }

  invisible(NULL)
}




#' Check that a single numeric value lies between 0 and 1
#'
#' @param x Value to check.
#' @param name Argument name used in the error message.
#' @param inclusive Logical; if `FALSE`, 0 and 1 are not allowed.
#' @noRd
validate_proportion <- function(x, name, inclusive = TRUE) {
  if (length(x) != 1L || !is.numeric(x) || !is.finite(x) ||
      x < 0 || x > 1) {
    stop(name, " must be a single number between 0 and 1.")
  }

  if (!inclusive && (x == 0 || x == 1)) {
    stop(name, " must be strictly between 0 and 1.")
  }
}

#' Check a range of two finite, non-negative SD bounds
#'
#' @param x Numeric vector `c(lower, upper)` with `0 <= lower <= upper`.
#' @param name Argument name used in the error message.
#' @noRd
validate_sd_range <- function(x, name) {
  if (length(x) != 2L || !is.numeric(x) || any(!is.finite(x)) ||
      any(x < 0) || x[1] > x[2]) {
    stop(name, " must be c(lower, upper), with 0 <= lower <= upper.")
  }
}

#' Check the dimensions and entries of an optional population matrix
#'
#' @param x Matrix to check, or `NULL` (no check).
#' @param name Argument name used in the error message.
#' @param size Required number of rows and columns (`nnode`).
#' @param positive_definite Logical; if `TRUE`, `x` must also be symmetric
#'   and positive definite.
#' @noRd
validate_population_matrix <- function(x, name, size, positive_definite = FALSE) {
  if (is.null(x)) return(invisible(NULL))

  if (!is.matrix(x) || !is.numeric(x) ||
      !identical(dim(x), c(as.integer(size), as.integer(size))) ||
      any(!is.finite(x))) {
    stop(name, " must be a finite numeric ", size, " x ", size, " matrix.")
  }

  if (positive_definite) {
    if (!isTRUE(all.equal(unname(x), unname(t(x)), tolerance = 1e-10))) {
      stop(name, " must be symmetric.")
    }

    eig <- eigen(x, symmetric = TRUE, only.values = TRUE)$values
    if (min(eig) <= max(eig) * 1e-12) {
      stop(name, " must be positive definite.")
    }
  }

  invisible(NULL)
}
