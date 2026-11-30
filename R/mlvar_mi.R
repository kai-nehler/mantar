mlvar_mi <- function(
    data,
    idvar,
    beepvar,
    network_vars,
    nimp,
    maxit,
    imp_format = c("long", "wide"),
    imp_method = NULL,
    aux_vars = NULL,
    planned_beeps = NULL,
    window = 1L,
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
    aux_vars = aux_vars,
    planned_beeps = planned_beeps,
    window = window,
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
    aux_vars = NULL,
    planned_beeps = NULL,
    window = 1L,
    seed = NULL,
    maxit = 5L,
    mice_args = list()) {

  imp_format <- match.arg(tolower(imp_format), choices = c("long", "wide"))

  if (!requireNamespace("mice", quietly = TRUE)) {
    stop("Package 'mice' is required to use this function.", call. = FALSE)
  }

  if (!is.data.frame(data)) {
    stop("`data` must be a data frame.", call. = FALSE)
  }

  checker(nimp = nimp)

  if (imp_format == "wide") {
    checker(window = window)

    # FCS-1L-wide-MTW: one row per person, moving time window predictors
    shape <- mlvar_to_wide(
      data = data,
      idvar = idvar,
      beepvar = beepvar,
      network_vars = network_vars,
      aux_vars = aux_vars,
      planned_beeps = planned_beeps
    )
    imp_data <- shape$wide
    predictor_matrix <- mlvar_mtw_predictors(shape, window = window)
  } else {
    # Placeholder until FCS-2L is implemented
    shape <- NULL
    imp_data <- data
    predictor_matrix <- NULL
  }

  fixed <- list(
    data = imp_data,
    m = nimp,
    method = imp_method,
    maxit = maxit,
    printFlag = FALSE
  )
  # mice() expects seed = NA (not NULL) when no seed is set
  if (!is.null(seed)) {
    fixed$seed <- seed
  }
  if (!is.null(predictor_matrix)) {
    fixed$predictorMatrix <- predictor_matrix
  }

  args <- merge_args(
    fixed = fixed,
    extra = mice_args,
    arg_name = "mice_args"
  )

  mids <- do.call(mice::mice, args)
  datasets <- mice::complete(mids, action = "all")

  if (imp_format == "wide") {
    # Back to long format: one row per person and planned occasion
    datasets <- lapply(datasets, mlvar_to_long, shape = shape)
  }

  list(
    datasets = datasets,
    mids = mids,
    nimp = nimp,
    imp_format = imp_format,
    imp_method = mids$method,
    predictor_matrix = predictor_matrix,
    planned_beeps = if (is.null(shape)) NULL else shape$planned_beeps,
    window = if (imp_format == "wide") window else NULL,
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
                          aux_vars = NULL, planned_beeps = NULL) {
  needed <- c(idvar, beepvar, network_vars, aux_vars)
  missing_cols <- setdiff(needed, names(data))
  if (length(missing_cols) > 0L) {
    stop("Columns not found in `data`: ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  if (anyNA(data[[idvar]]) || anyNA(data[[beepvar]])) {
    stop("`idvar` and `beepvar` must not contain missing values.",
         call. = FALSE)
  }

  beeps <- data[[beepvar]]
  if (!is.numeric(beeps) || any(beeps != round(beeps))) {
    stop("`beepvar` must contain whole numbers.", call. = FALSE)
  }
  if (anyDuplicated(data[, c(idvar, beepvar)])) {
    stop("Each combination of `idvar` and `beepvar` must occur only once.",
         call. = FALSE)
  }

  # Default grid: every beep that occurs for at least one person
  if (is.null(planned_beeps)) planned_beeps <- beeps
  if (!is.numeric(planned_beeps) || anyNA(planned_beeps)) {
    stop("`planned_beeps` must be a numeric vector without missing values.",
         call. = FALSE)
  }
  planned_beeps <- sort(unique(planned_beeps))
  if (!all(beeps %in% planned_beeps)) {
    stop("`data` contains beeps that are not part of `planned_beeps`.",
         call. = FALSE)
  }

  ids <- sort(unique(data[[idvar]]))
  row_index <- match(data[[idvar]], ids)
  beep_index <- match(beeps, planned_beeps)
  n_person <- length(ids)
  n_beep <- length(planned_beeps)

  # Layout: which wide column holds which variable at which occasion.
  # Internal column names avoid clashes with user variable names.
  layout <- data.frame(
    column = paste0(".mtw_", seq_len(length(network_vars) * n_beep)),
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

  # Time-invariant auxiliary variables: one value per person
  if (length(aux_vars) > 0L) {
    for (a in aux_vars) {
      values <- split(data[[a]], row_index)
      n_unique <- vapply(values, function(x) length(unique(x[!is.na(x)])),
                         integer(1))
      if (any(n_unique > 1L)) {
        stop("Auxiliary variable '", a, "' is not constant within persons.",
             call. = FALSE)
      }
      person_value <- vapply(values, function(x) {
        x <- x[!is.na(x)]
        if (length(x) == 0L) NA else x[1L]
      }, data[[a]][1L])
      if (anyNA(person_value)) {
        stop("Auxiliary variable '", a, "' is missing for some persons.",
             call. = FALSE)
      }
      wide[[a]] <- person_value
    }
  }

  list(
    wide = wide,
    layout = layout,
    ids = ids,
    idvar = idvar,
    beepvar = beepvar,
    planned_beeps = planned_beeps,
    network_vars = network_vars,
    aux_vars = aux_vars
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
  if (length(shape$aux_vars) > 0L) {
    pred[layout$column, shape$aux_vars] <- 1L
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

  for (a in shape$aux_vars) {
    long[[a]] <- rep(wide[[a]], each = n_beep)
  }

  long
}
