mlvar_mi <- function(
    data,
    idvar,
    beepvar,
    network_vars,
    nimp,
    maxit = 20,
    imp_format = c("long", "wide"),
    imp_method = NULL,
    auxiliary_vars = NULL,
    planned_beeps = NULL,
    window = 1L,
    random_lag_slopes = FALSE,
    seed = NULL,
    estimator = "lmer",
    AR = FALSE,
    temporal = c(
      "default", "correlated", "orthogonal", "fixed", "unique"
    ),
    contemporaneous = c(
      "default", "correlated", "orthogonal", "fixed", "unique"
    ),
    scale = FALSE,
    output_scale = c("standardized", "raw", "fitted"),
    conf_level = 0.95,
    dfcom = Inf,
    keep_imputations = FALSE,
    keep_fits = FALSE,
    mice_args = list(),
    mlvar_args = list()) {

  if (!identical(estimator, "lmer")) {
    stop("mlvar_mi() supports only estimator = 'lmer'.", call. = FALSE)
  }
  if (!identical(AR, FALSE)) {
    stop("mlvar_mi() supports only AR = FALSE.", call. = FALSE)
  }

  if (!requireNamespace("mice", quietly = TRUE)) {
    stop("Package 'mice' is required to use this function.", call. = FALSE)
  }
  if (!requireNamespace("mlVAR", quietly = TRUE)) {
    stop("Package 'mlVAR' is required to use this function.", call. = FALSE)
  }
  if (!requireNamespace("lme4", quietly = TRUE)) {
    stop("Package 'lme4' is required to use this function.", call. = FALSE)
  }

  imp_format <- match.arg(tolower(imp_format), choices = c("long", "wide"))
  output_scale <- match.arg(tolower(output_scale), choices = c("standardized", "raw", "fitted"))
  checker(conf_level = conf_level)

  imputations <- mlvar_impute(
    data = data,
    idvar = idvar,
    beepvar = beepvar,
    network_vars = network_vars,
    nimp = nimp,
    maxit = maxit,
    imp_format = imp_format,
    imp_method = imp_method,
    auxiliary_vars = auxiliary_vars,
    planned_beeps = planned_beeps,
    window = window,
    random_lag_slopes = random_lag_slopes,
    seed = seed,
    mice_args = mice_args
  )

  fits <- mlvar_fits(
    imputations = imputations,
    idvar = idvar,
    beepvar = beepvar,
    network_vars = network_vars,
    mlvar_args = mlvar_args,
    estimator = estimator,
    AR = AR,
    temporal = temporal,
    contemporaneous = contemporaneous,
    scale = scale
  )

  pooled <- mlvar_pool(
    fits = fits,
    conf_level = conf_level,
    dfcom = dfcom,
    output_scale = output_scale
  )

  out <- list(
    call = match.call(),
    results = pooled$results,
    output_scale = pooled$output_scale,
    scaled_fits = pooled$scaled_fits
  )

  if (keep_imputations) {
    out$imputations <- imputations
  }

  if (keep_fits) {
    out$fits <- fits
  }

  class(out) <- "mlvar_mi"
  out
}


mlvar_impute <- function(
    data,
    idvar,
    beepvar,
    network_vars,
    nimp,
    imp_format = c("long", "wide"),
    imp_method = NULL,
    auxiliary_vars = NULL,
    planned_beeps = NULL,
    window = 1L,
    random_lag_slopes = FALSE,
    seed = NULL,
    maxit = 20,
    mice_args = list()) {

  imp_format <- match.arg(tolower(imp_format), choices = c("long", "wide"))

  if (!requireNamespace("mice", quietly = TRUE)) {
    stop("Package 'mice' is required to use this function.", call. = FALSE)
  }

  if (!is.data.frame(data)) {
    stop("`data` must be a data frame.", call. = FALSE)
  }

  checker(nimp = nimp)

  # mlVAR-specific checks: column names only, person and beep identifiers
  checker(
    data = data,
    idvar = idvar,
    beepvar = beepvar,
    network_vars = network_vars,
    auxiliary_vars = auxiliary_vars,
    planned_beeps = planned_beeps
  )

  # Duplicates, overlap and variable types: same checks as cross-sectional
  checker(
    network_vars = network_vars,
    auxiliary_vars = auxiliary_vars,
    data = data,
    called_from = "after_network_vars_check"
  )

  if (imp_format == "wide") {
    checker(window = window)

    # FCS-1L-wide-MTW: one row per person, moving time window predictors
    shape <- mlvar_to_wide(
      data = data,
      idvar = idvar,
      beepvar = beepvar,
      network_vars = network_vars,
      auxiliary_vars = auxiliary_vars,
      planned_beeps = planned_beeps
    )
    fixed <- list(
      data = shape$wide,
      method = if (is.null(imp_method)) "norm" else imp_method,
      predictorMatrix = mlvar_mtw_predictors(shape, window = window)
    )
  } else {
    # FCS-2L: long format, random intercept per person, passive lag-1
    if (!requireNamespace("pan", quietly = TRUE)) {
      stop("Package 'pan' is required for imp_format = 'long'.",
           call. = FALSE)
    }
    checker(random_lag_slopes = random_lag_slopes)
    if (!is.null(imp_method)) {
      warning("`imp_method` is ignored for imp_format = 'long'; ",
              "network variables are imputed with '2l.pan'.", call. = FALSE)
    }

    shape <- mlvar_complete_grid(
      data = data,
      idvar = idvar,
      beepvar = beepvar,
      network_vars = network_vars,
      auxiliary_vars = auxiliary_vars,
      planned_beeps = planned_beeps
    )
    setup <- mlvar_2l_setup(shape, random_lag_slopes = random_lag_slopes)
    fixed <- list(
      data = setup$data,
      method = setup$method,
      predictorMatrix = setup$predictor_matrix,
      where = setup$where_mat
    )
  }

  fixed$m <- nimp
  fixed$maxit <- maxit
  fixed$printFlag <- FALSE
  # mice() expects seed = NA (not NULL) when no seed is set
  if (!is.null(seed)) {
    fixed$seed <- seed
  }

  args <- merge_args(
    fixed = fixed,
    extra = mice_args,
    arg_name = "mice_args"
  )

  mids <- do.call(mice::mice, args)
  datasets <- mice::complete(mids, action = "all")

  # Back to long format with the user's identifiers: one row per person
  # and planned occasion
  if (imp_format == "wide") {
    datasets <- lapply(datasets, mlvar_to_long, shape = shape)
  } else {
    datasets <- lapply(datasets, mlvar_from_2l, shape = shape)
  }

  list(
    datasets = datasets,
    mids = mids,
    nimp = nimp,
    imp_format = imp_format,
    imp_method = mids$method,
    predictor_matrix = mids$predictorMatrix,
    planned_beeps = shape$planned_beeps,
    window = if (imp_format == "wide") window else NULL,
    random_lag_slopes = if (imp_format == "long") random_lag_slopes else NULL,
    seed = seed,
    call = match.call()
  )
}


mlvar_fits <- function(
    imputations,
    network_vars,
    idvar,
    beepvar = NULL,
    lags = 1,
    AR = FALSE,
    estimator = "lmer",
    temporal = c(
      "default", "correlated", "orthogonal", "fixed", "unique"
    ),
    contemporaneous = c(
      "default", "correlated", "orthogonal", "fixed", "unique"
    ),
    scale = FALSE,
    mlvar_args = list()) {

  if (!requireNamespace("mlVAR", quietly = TRUE)) {
    stop("Package 'mlVAR' is required to use this function.", call. = FALSE)
  }

  if (!identical(estimator, "lmer")) {
    stop("mlvar_fits() supports only estimator = 'lmer'.", call. = FALSE)
  }

  if (!identical(AR, FALSE)) {
    stop("mlvar_fits() supports only AR = FALSE.", call. = FALSE)
  }

  temporal <- match.arg(temporal)
  contemporaneous <- match.arg(contemporaneous)

  fixed <- list(
    data = NULL,
    vars = network_vars,
    idvar = idvar,
    lags = lags,
    estimator = estimator,
    AR = AR,
    temporal = temporal,
    contemporaneous = contemporaneous,
    scale = scale,
    scaleWithin = FALSE
  )
  # mlVAR checks missing(beepvar); NULL must therefore not be passed on
  if (!is.null(beepvar)) {
    fixed$beepvar <- beepvar
  }

  args <- merge_args(
    fixed = fixed,
    extra = mlvar_args,
    arg_name = "mlvar_args"
  )

  fits <- lapply(imputations$datasets, function(dat) {
    args$data <- dat
    do.call(mlVAR::mlVAR, args)
  })

  names(fits) <- paste0("imp", seq_along(fits))

  result <- list(
    fits = fits,
    nimp = length(fits),
    call = match.call()
  )

  result
}




merge_args <- function(fixed, extra, arg_name) {
  if (length(extra) > 0L &&
      (is.null(names(extra)) || anyNA(names(extra)) || any(names(extra) == ""))) {
    stop("All entries in `", arg_name, "` must be named.", call. = FALSE)
  }

  duplicates <- intersect(names(extra), names(fixed))

  if (length(duplicates) > 0L) {
    warning(
      "Ignoring ", paste(sprintf("`%s`", duplicates), collapse = ", "),
      " in `", arg_name, "` because the wrapper already supplies ",
      "these arguments.",
      call. = FALSE
    )
    extra <- extra[!names(extra) %in% duplicates]
  }

  c(fixed, extra)
}




#' Reshape long-format ESM data to wide format for MTW imputation
#'
#' Creates one row per person and one column per network variable and
#' planned measurement occasion. Occasions in `planned_beeps` that have no
#' row in `data` become missing values and are imputed.
#' @noRd
mlvar_to_wide <- function(data, idvar, beepvar, network_vars,
                          auxiliary_vars = NULL, planned_beeps = NULL) {

  beeps <- data[[beepvar]]

  # Default grid: all beeps from the first to the last observed beep, so that
  # beeps without any observed row are also imputed
  if (is.null(planned_beeps)) {
    planned_beeps <- seq(min(beeps), max(beeps))
  }
  planned_beeps <- sort(unique(planned_beeps))

  ids <- sort(unique(data[[idvar]]))
  row_index <- match(data[[idvar]], ids)
  beep_index <- match(beeps, planned_beeps)
  n_person <- length(ids)
  n_beep <- length(planned_beeps)

  # Layout: which wide column holds which variable at which occasion.
  # They must be syntactic, because mice builds formulas from column names.
  layout <- data.frame(
    column = paste0(".mlvar_v", rep(seq_along(network_vars), each = n_beep),
                    "_beep", rep(planned_beeps, times = length(network_vars))),
    var = rep(network_vars, each = n_beep),
    beep = rep(planned_beeps, times = length(network_vars)),
    position = rep(seq_len(n_beep), times = length(network_vars)),
    stringsAsFactors = FALSE
  )

  wide <- matrix(NA_real_, nrow = n_person, ncol = nrow(layout),
                 dimnames = list(NULL, layout$column))
  for (v in network_vars) {
    cols <- layout$column[layout$var == v]
    wide[cbind(row_index, match(cols[beep_index], colnames(wide)))] <-
      as.numeric(data[[v]])
  }
  wide <- as.data.frame(wide)

  # Time-invariant auxiliary variables: first observed value per person.
  # Internal names, because mice fails for non-syntactic column names.
  auxiliary_cols <- if (length(auxiliary_vars) > 0L) {
    paste0(".mlvar_aux", seq_along(auxiliary_vars))
  } else {
    NULL
  }
  for (j in seq_along(auxiliary_vars)) {
    a <- data[[auxiliary_vars[j]]]
    observed <- !is.na(a)
    wide[[auxiliary_cols[j]]] <- a[observed][match(seq_len(n_person),
                                                   row_index[observed])]
  }

  list(
    wide = wide,
    layout = layout,
    ids = ids,
    idvar = idvar,
    beepvar = beepvar,
    planned_beeps = planned_beeps,
    network_vars = network_vars,
    auxiliary_vars = auxiliary_vars,
    auxiliary_cols = auxiliary_cols
  )
}


#' Predictor matrix for FCS with a moving time window
#'
#' Each network variable at occasion t is predicted by all network
#' variables at occasions t - window, ..., t + window (positions within
#' `planned_beeps`), except itself, and by all auxiliary variables.
#' @noRd
mlvar_mtw_predictors <- function(shape, window = 1L) {

  layout <- shape$layout
  columns <- names(shape$wide)
  pred <- matrix(0L, length(columns), length(columns),
                 dimnames = list(columns, columns))

  # Network columns: neighbours within the time window
  in_window <- abs(outer(layout$position, layout$position, "-")) <= window
  diag(in_window) <- FALSE
  pred[layout$column, layout$column] <- in_window * 1L

  # Auxiliary variables predict every network column; they are complete
  # and therefore never imputed themselves.
  if (length(shape$auxiliary_cols) > 0L) {
    pred[layout$column, shape$auxiliary_cols] <- 1L
  }

  pred
}


#' Reshape one imputed wide dataset back to long format
#'
#' Returns one row per person and planned occasion, sorted by person and
#' occasion, with `idvar`, `beepvar`, the network and auxiliary variables.
#' @noRd
mlvar_to_long <- function(wide, shape) {
  layout <- shape$layout
  n_person <- length(shape$ids)
  n_beep <- length(shape$planned_beeps)

  long <- data.frame(
    id = rep(shape$ids, each = n_beep),
    beep = rep(shape$planned_beeps, times = n_person)
  )
  names(long) <- c(shape$idvar, shape$beepvar)

  for (v in shape$network_vars) {
    cols <- layout$column[layout$var == v]   # ordered by occasion
    values <- as.matrix(wide[, cols, drop = FALSE])
    long[[v]] <- as.vector(t(values))        # person-major order
  }

  for (j in seq_along(shape$auxiliary_vars)) {
    long[[shape$auxiliary_vars[j]]] <- rep(wide[[shape$auxiliary_cols[j]]],
                                           each = n_beep)
  }

  long
}


#' Complete the person-by-occasion grid in long format
#'
#' Returns one row per person and planned occasion, sorted by person and
#' occasion. Occasions without a row in `data` are added with missing
#' network variables. Time-invariant auxiliary variables are filled in for
#' every row of a person. An integer person index `.mlvar_id` is added,
#' because multilevel imputation methods require an integer cluster variable.
#' @noRd
mlvar_complete_grid <- function(data, idvar, beepvar, network_vars,
                                auxiliary_vars = NULL, planned_beeps = NULL) {
  beeps <- data[[beepvar]]

  # Default grid: all beeps from the first to the last observed beep, so that
  # beeps without any observed row are also imputed
  if (is.null(planned_beeps)) {
    planned_beeps <- seq(min(beeps), max(beeps))
  }
  planned_beeps <- sort(unique(planned_beeps))

  ids <- sort(unique(data[[idvar]]))
  n_person <- length(ids)
  n_beep <- length(planned_beeps)

  grid <- data.frame(
    .mlvar_id = rep(seq_len(n_person), each = n_beep),
    .mlvar_beep = rep(planned_beeps, times = n_person)
  )

  # Position of each observed row within the complete grid
  row_index <- match(data[[idvar]], ids)
  grid_row <- (row_index - 1L) * n_beep + match(beeps, planned_beeps)

  # Internal column names: mice builds formulas from column names, which
  # fails for names that are not syntactic (e.g. containing spaces)
  network_cols <- paste0(".mlvar_v", seq_along(network_vars))
  auxiliary_cols <- if (length(auxiliary_vars) > 0L) {
    paste0(".mlvar_aux", seq_along(auxiliary_vars))
  } else {
    NULL
  }

  for (j in seq_along(network_vars)) {
    grid[[network_cols[j]]] <- NA_real_
    grid[[network_cols[j]]][grid_row] <- as.numeric(data[[network_vars[j]]])
  }

  # Time-invariant auxiliary variables: first observed value per person
  for (j in seq_along(auxiliary_vars)) {
    a <- data[[auxiliary_vars[j]]]
    observed <- !is.na(a)
    person_value <- a[observed][match(seq_len(n_person), row_index[observed])]
    grid[[auxiliary_cols[j]]] <- rep(person_value, each = n_beep)
  }

  list(
    grid = grid,
    ids = ids,
    idvar = idvar,
    beepvar = beepvar,
    planned_beeps = planned_beeps,
    network_vars = network_vars,
    auxiliary_vars = auxiliary_vars,
    network_cols = network_cols,
    auxiliary_cols = auxiliary_cols
  )
}


#' Set up FCS-2L imputation with passively updated lag-1 variables
#'
#' Adds one lag-1 column per network variable and returns the data,
#' imputation methods, predictor matrix and `where_mat` matrix for `mice()`.
#' Each network variable is imputed with `2l.pan` from the other network
#' variables at the same occasion, the lags of all network variables and
#' the auxiliary variables, with a random intercept per person. The lags
#' are recomputed from the current values after every iteration; at the
#' first occasion of a person the lag is the current person mean.
#' @noRd
mlvar_2l_setup <- function(shape, random_lag_slopes = FALSE) {
  data <- shape$grid
  network_vars <- shape$network_cols
  lag_vars <- paste0(".mlvar_v", seq_along(network_vars), "_lag1")

  # Initial lags from the observed values (recomputed during imputation)
  for (j in seq_along(network_vars)) {
    data[[lag_vars[j]]] <- stats::ave(
      data[[network_vars[j]]], data$.mlvar_id,
      FUN = function(z) c(NA, z[-length(z)])
    )
  }

  method <- stats::setNames(rep("", ncol(data)), names(data))
  method[network_vars] <- "2l.pan"

  # Passive imputation: lag of the current values within each person
  method[lag_vars] <- paste0(
    "~ I(stats::ave(", network_vars, ", .mlvar_id, ",
    "FUN = function(z) c(mean(z), z[-length(z)])))"
  )

  pred <- matrix(0L, ncol(data), ncol(data),
                 dimnames = list(names(data), names(data)))
  pred[network_vars, network_vars] <- 1L
  diag(pred[network_vars, network_vars]) <- 0L
  pred[network_vars, lag_vars] <- if (random_lag_slopes) 2L else 1L
  pred[network_vars, ".mlvar_id"] <- -2L
  if (length(shape$auxiliary_cols) > 0L) {
    pred[network_vars, shape$auxiliary_cols] <- 1L
  }

  # Missing network values are imputed; lags are recomputed in every row
  where_mat <- matrix(FALSE, nrow(data), ncol(data),
                  dimnames = list(NULL, names(data)))
  where_mat[, network_vars] <- is.na(data[, network_vars])
  where_mat[, lag_vars] <- TRUE

  list(
    data = data,
    method = method,
    predictor_matrix = pred,
    where_mat = where_mat,
    lag_vars = lag_vars
  )
}


#' Convert one completed FCS-2L dataset back to the user's format
#'
#' Removes the lag columns and restores the original person identifiers
#' and variable names.
#' @noRd
mlvar_from_2l <- function(completed, shape) {
  long <- data.frame(
    id = shape$ids[completed$.mlvar_id],
    beep = completed$.mlvar_beep
  )
  names(long) <- c(shape$idvar, shape$beepvar)

  for (j in seq_along(shape$network_vars)) {
    long[[shape$network_vars[j]]] <- completed[[shape$network_cols[j]]]
  }
  for (j in seq_along(shape$auxiliary_vars)) {
    long[[shape$auxiliary_vars[j]]] <- completed[[shape$auxiliary_cols[j]]]
  }

  long
}
