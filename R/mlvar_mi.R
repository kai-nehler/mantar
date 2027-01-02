#' @title Multiple imputation for multilevel VAR models
#'
#' @description
#' Estimates a multilevel graphical VAR(1) model with `mlVAR::mlVAR()` from
#' intensive longitudinal data with missing values. The missing values are
#' multiply imputed with `mice`, the model is estimated in each imputed data
#' set, and the results are pooled across imputations.
#'
#' @param data Data frame in long format with one row per person and
#'   measurement occasion.
#' @param idvar Name of the column in `data` that identifies the persons.
#'   The name must be syntactically valid in R (e.g., no spaces).
#' @param beepvar Name of the column in `data` that contains the measurement
#'   occasions as non-negative whole numbers. Each combination of `idvar` and
#'   `beepvar` must occur only once. Consecutive values are treated as
#'   consecutive occasions for the lag-1 effects. A day variable (`dayvar` in
#'   `mlVAR::mlVAR()`) is currently not supported, so occasions must be
#'   numbered across days, and the last occasion of a day and the first
#'   occasion of the next day are treated as consecutive if their numbers are.
#' @param network_vars Character vector with the names of the network
#'   variables. They must be numeric or ordered factors and are treated as
#'   continuous. Their names must be syntactically valid in R (e.g., no spaces).
#' @param nimp Number of imputations. Must be at least 2, as the results are
#'   pooled with Rubin's rules. Defaults to `20`.
#' @param maxit Number of iterations of `mice::mice()`. Defaults to `20`.
#' @param imp_format Character string specifying the imputation approach.
#'   One of `"long"` (default) or `"wide"`. See Details.
#' @param imp_method Imputation method of `mice` for the network variables.
#'   Only used for `imp_format = "wide"`; if `NULL` (default), `"norm"` is
#'   used. For `imp_format = "long"`, the network variables are always imputed
#'   with `"2l.pan"`, and a supplied `imp_method` is ignored with a warning.
#' @param auxiliary_vars Optional character vector with the names of
#'   time-invariant auxiliary variables (e.g., age). They can be numeric or
#'   categorical (factor or character). They are used as predictors in the
#'   imputation model but are not part of the network. They must be constant
#'   within persons, with at least one observed value per person.
#'   Defaults to `NULL`.
#' @param planned_beeps Optional vector with all planned measurement occasions
#'   (values of `beepvar`), which must not contain gaps (e.g., `1:50`). Planned
#'   occasions without a row in `data` are added and imputed. If `NULL`
#'   (default), all whole numbers from the smallest to the largest observed
#'   value of `beepvar` are used. The occasions apply to all persons, so
#'   shorter series are filled up. For `imp_format = "wide"`, occasions with
#'   missing values need at least two different observed values per network
#'   variable.
#' @param window Only used for `imp_format = "wide"`. Number of preceding and
#'   following occasions whose values are used as predictors in the
#'   imputation model. Defaults to `1`.
#' @param random_lag_slopes Only used for `imp_format = "long"`. Logical;
#'   whether the lag-1 predictors receive random slopes in the imputation
#'   model in addition to the random intercept. Defaults to `FALSE`.
#' @param seed Optional seed passed to `mice::mice()`. Defaults to `NULL`.
#' @param estimator Estimator of `mlVAR::mlVAR()`. Currently, only `"lmer"`
#'   is supported.
#' @param AR Logical; passed to `mlVAR::mlVAR()`. Currently, only
#'   `AR = FALSE` is supported.
#' @param temporal,contemporaneous Character strings specifying the random
#'   effects of the temporal and contemporaneous networks, passed to
#'   `mlVAR::mlVAR()`. One of `"default"` (default), `"correlated"`,
#'   `"orthogonal"`, `"fixed"`, or, only for `contemporaneous`, `"unique"`.
#'   See the documentation of `mlVAR::mlVAR()`.
#' @param scale Logical; whether `mlVAR::mlVAR()` standardizes the variables
#'   before estimation. Defaults to `FALSE`.
#' @param output_scale Character string specifying the scale of the pooled
#'   results:
#'   \describe{
#'   \item{`"standardized"`}{(default) Results refer to variables
#'   standardized with the SDs pooled across imputations (square root of the
#'   average variance), so that all imputations share one scale.}
#'   \item{`"raw"`}{Results refer to the original scale of the variables.}
#'   \item{`"fitted"`}{Results are pooled on the scale used in the estimation,
#'   i.e., standardized separately within each imputed data set if
#'   `scale = TRUE` and on the original scale otherwise.}
#'   }
#' @param conf_level Confidence level of the pooled confidence intervals.
#'   Defaults to `0.95`.
#' @param dfcom Degrees of freedom of the complete-data analysis, used for
#'   the degrees of freedom of the pooled estimates. A single positive number or
#'   `Inf`. Defaults to `Inf`.
#' @param keep_imputations Logical; whether the output of `mlvar_impute()` is
#'   returned. Defaults to `FALSE`.
#' @param keep_fits Logical; whether the output of `mlvar_fits()` is returned.
#'   Defaults to `FALSE`.
#' @param verbose Logical; if `FALSE` (default), a short message and, in
#'   interactive sessions, a progress bar are shown for the imputation and the
#'   estimation (the bars require \pkg{progressr} and, for the imputation,
#'   \pkg{mice} >= 3.20.0). If `TRUE`, the full iteration log of `mice::mice()`
#'   and the progress bars of `mlVAR::mlVAR()` are shown instead.
#' @param mice_args Named list with further arguments for `mice::mice()`.
#'   Arguments that are already set internally (e.g., `m`, `maxit`, `method`,
#'   or `predictorMatrix`) are ignored with a warning.
#' @param mlvar_args Named list with further arguments for `mlVAR::mlVAR()`.
#'   Arguments that are already set internally (e.g., `vars`, `idvar`, or
#'   `temporal`) are ignored with a warning.
#'
#' @returns An object of class `mantar_mlvar_mi`, which is a list with the elements:
#' \describe{
#'   \item{`call`}{The function call.}
#'   \item{`results`}{Pooled results in the structure of the `results`
#'   element of `mlVAR::mlVAR()`: `mu` (intercepts), `Beta` (temporal
#'   effects), `Gamma_Omega_mu` and `Omega_mu` (between-person network),
#'   `Theta` (contemporaneous network), and, if the contemporaneous network
#'   is estimated with random effects, `Gamma_Theta`. Pooled fixed effects
#'   contain the estimate (`mean`), `SE`, `lower`, `upper`, and `P`, and the
#'   additional element `pooling_info` with the pooling details of each
#'   parameter.}
#'   \item{`output_scale`}{Scale of the results.}
#'   \item{`scaled_fits`}{Logical; whether the variables were standardized in
#'   `mlVAR::mlVAR()`.}
#'   \item{`nperson`}{Number of persons.}
#'   \item{`nbeep`}{Number of planned measurement occasions per person.}
#'   \item{`args`}{List with the settings `nimp`, `imp_format`, `temporal`,
#'   `contemporaneous`, and `conf_level`.}
#'   \item{`imputations`}{Output of `mlvar_impute()`; only if
#'   `keep_imputations = TRUE`.}
#'   \item{`fits`}{Output of `mlvar_fits()`; only if `keep_fits = TRUE`.}
#' }
#'
#' @details
#' The function combines three steps, which are also available as separate
#' functions:
#'
#' \strong{1. Imputation} (`mlvar_impute()`): The missing values of the
#' network variables, including all planned occasions without a row in
#' `data`, are imputed with `mice` \insertCite{vanbuuren.2018}{mantar}.
#' Two approaches are available:
#' \itemize{
#'   \item `imp_format = "long"`: Two-level imputation in long format. Each
#'   network variable is imputed with `"2l.pan"` from the other network
#'   variables at the same occasion, the lag-1 values of all network
#'   variables, and the auxiliary variables, with a random intercept per
#'   person. The lag-1 values are updated after each iteration; at the
#'   first occasion of a person, the person mean is used. Requires the
#'   package `pan`.
#'   \item `imp_format = "wide"`: Imputation in wide format with one row per
#'   person and one column per variable and occasion. Each network variable
#'   at an occasion is imputed from all network variables within `window`
#'   occasions before and after it (moving time window) and the auxiliary
#'   variables.
#' }
#'
#' \strong{2. Estimation} (`mlvar_fits()`): A multilevel VAR(1) model is
#' estimated in each imputed data set with `mlVAR::mlVAR()`
#' \insertCite{epskamp.2018}{mantar}.
#'
#' \strong{3. Pooling} (`mlvar_pool()`): Fixed effects are pooled with
#' Rubin's rules \insertCite{rubin.1987}{mantar}, using the degrees of
#' freedom of \insertCite{barnard.1999;textual}{mantar}. Random-effect SDs
#' are pooled by averaging the variances across imputations, and
#' person-specific values are averaged. The between-person and
#' contemporaneous networks are then derived from the pooled parameters.
#'
#' The intercepts depend on the uncentered person means and therefore cannot
#' be rescaled. They are only pooled if no rescaling is needed
#' (`output_scale = "fitted"`, or `output_scale = "raw"` with
#' `scale = FALSE`); otherwise, they are returned as `NA`.
#'
#' @seealso [mantar_mlvar_methods] for the print, summary, and plot methods.
#'
#'
#' @references
#' \insertAllCited{}
#'
#' @export
mlvar_mi <- function(
    data,
    idvar,
    beepvar,
    network_vars,
    nimp = 20,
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
      "default", "correlated", "orthogonal", "fixed"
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
    verbose = FALSE,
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

  # Validate all options that are only used after the imputation here, so
  # that invalid input fails before the time-consuming imputation.
  imp_format <- match.arg(tolower(imp_format), choices = c("long", "wide"))
  output_scale <- match.arg(tolower(output_scale), choices = c("standardized", "raw", "fitted"))
  temporal <- match.arg(tolower(temporal),
                        choices = c("default", "correlated", "orthogonal", "fixed"))
  contemporaneous <- match.arg(tolower(contemporaneous),
                               choices = c("default", "correlated", "orthogonal", "fixed", "unique"))

  checker(nimp = nimp,
          conf_level = conf_level,
          dfcom = dfcom,
          keep_imputations = keep_imputations,
          keep_fits = keep_fits,
          verbose = verbose,
          mlvar_names = c(network_vars, idvar))
  if (nimp < 2) {
    stop("'nimp' must be at least 2 for pooling.", call. = FALSE)
  }

  # Step 1: Impute.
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
    verbose = verbose,
    mice_args = mice_args
  )

  # Step 2: Fit mlVAR to each imputed data set.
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
    scale = scale,
    keep_temporal_models = keep_fits,
    verbose = verbose
  )

  # Step 3: Pool the results.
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
    scaled_fits = pooled$scaled_fits,
    nperson = length(unique(data[[idvar]])),
    nbeep = length(imputations$planned_beeps),
    args = list(
      nimp = nimp,
      imp_format = imp_format,
      temporal = temporal,
      contemporaneous = contemporaneous,
      conf_level = conf_level
    )
  )

  if (keep_imputations) {
    out$imputations <- imputations
  }

  if (keep_fits) {
    out$fits <- fits
  }

  class(out) <- "mantar_mlvar_mi"
  out
}

#' @title Multiple imputation of intensive longitudinal data
#'
#' @description
#' Multiply imputes missing values in intensive longitudinal data for a
#' subsequent multilevel VAR(1) analysis. This is the first step of
#' [mlvar_mi()]; see its Details for the imputation approaches.
#'
#' @inheritParams mlvar_mi
#' @param nimp Number of imputations. `nimp = 1` is allowed, e.g., for quick
#' test runs, but not recommended for substantive analyses, as it amounts to
#' single imputation and underestimates the uncertainty due to missing data.
#' Defaults to `20`.
#'
#' @returns A list with the elements:
#' \describe{
#'   \item{`datasets`}{List of `nimp` imputed data frames in long format with
#'   one row per person and planned occasion, containing `idvar`, `beepvar`,
#'   the network variables, and the auxiliary variables.}
#'   \item{`mids`}{The `mids` object returned by `mice::mice()`.}
#'   \item{`nimp`}{Number of imputations.}
#'   \item{`imp_format`}{Imputation approach.}
#'   \item{`imp_method`, `predictor_matrix`}{Imputation methods and predictor
#'   matrix used by `mice::mice()` (with syntactically valid column names).}
#'   \item{`planned_beeps`}{Planned measurement occasions.}
#'   \item{`window`}{Size of the time window; `NULL` for
#'   `imp_format = "long"`.}
#'   \item{`random_lag_slopes`}{Whether random lag slopes were used; `NULL`
#'   for `imp_format = "wide"`.}
#'   \item{`seed`}{The seed.}
#'   \item{`call`}{The function call.}
#' }
#'
#' @export
mlvar_impute <- function(
    data,
    idvar,
    beepvar,
    network_vars,
    nimp = 20,
    maxit = 20,
    imp_format = c("long", "wide"),
    imp_method = NULL,
    auxiliary_vars = NULL,
    planned_beeps = NULL,
    window = 1L,
    random_lag_slopes = FALSE,
    seed = NULL,
    verbose = FALSE,
    mice_args = list()) {

  imp_format <- match.arg(tolower(imp_format), choices = c("long", "wide"))

  if (!requireNamespace("mice", quietly = TRUE)) {
    stop("Package 'mice' is required to use this function.", call. = FALSE)
  }

  if (!is.data.frame(data)) {
    stop("`data` must be a data frame.", call. = FALSE)
  }

  checker(nimp = nimp,
          verbose = verbose,
          maxit = maxit)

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

  # Store character variables (only possible for auxiliary variables) as factors,
  # otherwise mice treats them as constant and silently drops them as predictors
  chr_vars <- auxiliary_vars[vapply(data[auxiliary_vars], is.character, logical(1))]
  data[chr_vars] <- lapply(data[chr_vars], factor)

  if (imp_format == "wide") {
    checker(window = window)

    # Single-level FCS in wide format: one row per person and one column per
    # variable and occasion; predictors are restricted to a moving time window.
    shape <- mlvar_to_wide(
      data = data,
      idvar = idvar,
      beepvar = beepvar,
      network_vars = network_vars,
      auxiliary_vars = auxiliary_vars,
      planned_beeps = planned_beeps
    )

    # mice does not impute columns without variation in the observed values
    not_imputable <- vapply(shape$wide[shape$layout$column], function(x) {
      anyNA(x) && length(unique(x[!is.na(x)])) < 2L
    }, logical(1))
    if (any(not_imputable)) {
      stop("imp_format = 'wide' cannot impute occasions at which a network ",
           "variable has fewer than two different observed values. Affected ",
           "occasion(s): ",
           paste(unique(shape$layout$beep[not_imputable]), collapse = ", "),
           ". Use imp_format = 'long' instead.", call. = FALSE)
    }


    fixed <- list(
      data = shape$wide,
      method = if (is.null(imp_method)) "norm" else imp_method,
      predictorMatrix = mlvar_mtw_predictors(shape, window = window)
    )
  } else {
    # Two-level FCS in long format: random intercept per person and passively
    # updated lag-1 predictors.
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
  fixed$printFlag <- verbose
  # mice() expects seed = NA (not NULL) when no seed is set
  if (!is.null(seed)) {
    fixed$seed <- seed
  }

  args <- merge_args(
    fixed = fixed,
    extra = mice_args,
    arg_name = "mice_args"
  )

  mids <- run_with_progress(
    function() do.call(mice::mice, args),
    msg = paste0("Imputing missing values (", nimp, " imputations, ",
                 maxit, " iterations)"),
    verbose = verbose
  )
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

#' @title Fit multilevel VAR models to imputed data sets
#'
#' @description
#' Estimates a multilevel VAR model with `mlVAR::mlVAR()` in each imputed
#' data set. This is the second step of [mlvar_mi()]. Within-person
#' standardization (`scaleWithin`) is not supported.
#'
#' @inheritParams mlvar_mi
#' @param imputations Output of `mlvar_impute()`.
#' @param lags Lag order passed to `mlVAR::mlVAR()`. Defaults to `1`. Note
#'   that the imputation models of `mlvar_impute()` only account for lag-1
#'   dependencies.
#' @param keep_temporal_models Logical; whether the fitted `lmer` models of the
#'   temporal part (`output$temporal`) are kept in every fit. They are not
#'   needed for pooling and take up most of the memory. Defaults to `FALSE`.
#'
#' @returns A list with the elements `fits` (list of `mlVAR` objects, named
#' `imp1`, `imp2`, ...), `nimp` (number of fits), and `call` (the function
#' call).
#'
#' @export
mlvar_fits <- function(
    imputations,
    idvar,
    beepvar,
    network_vars,
    lags = 1,
    estimator = "lmer",
    AR = FALSE,
    temporal = c(
      "default", "correlated", "orthogonal", "fixed"
    ),
    contemporaneous = c(
      "default", "correlated", "orthogonal", "fixed", "unique"
    ),
    scale = FALSE,
    keep_temporal_models = FALSE,
    verbose = FALSE,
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

  temporal <- match.arg(tolower(temporal),
                        choices = c("default", "correlated", "orthogonal", "fixed"))
  contemporaneous <- match.arg(tolower(contemporaneous),
                               choices = c("default", "correlated", "orthogonal", "fixed", "unique"))
  checker(keep_temporal_models = keep_temporal_models,
          verbose = verbose,
          mlvar_names = c(network_vars, idvar))

  # scaleWithin = FALSE: pooling requires one common scale per variable
  # across imputations, which within-person standardization would violate.
  fixed <- list(
    data = NULL,
    vars = network_vars,
    idvar = idvar,
    beepvar = beepvar,
    lags = lags,
    estimator = estimator,
    AR = AR,
    temporal = temporal,
    contemporaneous = contemporaneous,
    scale = scale,
    scaleWithin = FALSE,
    verbose = verbose
  )

  args <- merge_args(
    fixed = fixed,
    extra = mlvar_args,
    arg_name = "mlvar_args"
  )

  fit_datasets <- function() {
    # Signal the progress after each data set (shown by run_with_progress())
    step <- function() NULL
    if (!verbose && requireNamespace("progressr", quietly = TRUE)) {
      step <- progressr::progressor(steps = length(imputations$datasets))
    }

    lapply(imputations$datasets, function(dat) {
      args$data <- dat
      fit <- do.call(mlVAR::mlVAR, args)
      # The temporal lmer models are summarized in fit$results and not needed
      # for pooling; dropping them reduces memory considerably.
      if (!keep_temporal_models) {
        fit$output$temporal <- NULL
      }
      step()
      fit
    })
  }

  fits <- run_with_progress(
    fit_datasets,
    msg = paste0("Estimating the models (", length(imputations$datasets), " data sets)"),
    verbose = verbose
  )

  names(fits) <- paste0("imp", seq_along(fits))

  result <- list(
    fits = fits,
    nimp = length(fits),
    call = match.call()
  )

  result
}

#' @title Merge fixed and user-supplied arguments
#'
#' @description
#' Combines internally set arguments with additional arguments supplied by
#' the user. Additional arguments that are already set internally are
#' dropped with a warning.
#'
#' @param fixed Named list with the internally set arguments.
#' @param extra Named list with additional arguments.
#' @param arg_name Name of the argument that contained `extra`, used in
#'   messages.
#'
#' @returns A named list with all arguments.
#' @noRd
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

#' @title Reshape long-format data to wide format for MTW imputation
#'
#' @description
#' Creates one row per person and one column per network variable and
#' planned measurement occasion. Occasions in `planned_beeps` that have no
#' row in `data` become missing values and are imputed.
#'
#' @inheritParams mlvar_mi
#'
#' @returns A list with the wide data (`wide`), the column `layout`, the
#' person identifiers (`ids`), the planned occasions, and the original and
#' internal variable names, used by `mlvar_mtw_predictors()` and
#' `mlvar_to_long()`.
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

  # Column names in the wide data. They must be syntactic and unique, because
  # mice builds formulas from column names.
  columns <- make.names(
    c(paste0(rep(network_vars, each = n_beep), "_beep",
             rep(planned_beeps, times = length(network_vars))),
      auxiliary_vars),
    unique = TRUE
  )
  n_network_cols <- length(network_vars) * n_beep

  # Layout: which wide column holds which variable at which occasion.
  layout <- data.frame(
    column = columns[seq_len(n_network_cols)],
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
  auxiliary_cols <- columns[-seq_len(n_network_cols)]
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

#' @title Predictor matrix for FCS with a moving time window
#'
#' @description
#' Each network variable at occasion t is predicted by all network
#' variables at occasions t - window, ..., t + window (positions within
#' `planned_beeps`), except itself, and by all auxiliary variables.
#'
#' @param shape Output of `mlvar_to_wide()`.
#' @param window Number of preceding and following occasions used as
#'   predictors. Defaults to `1`.
#'
#' @returns A square predictor matrix for `mice::mice()`.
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

#' @title Reshape one imputed wide data set back to long format
#'
#' @description
#' Returns one row per person and planned occasion, sorted by person and
#' occasion, with `idvar`, `beepvar`, the network and auxiliary variables.
#'
#' @param wide One completed data set in wide format.
#' @param shape Output of `mlvar_to_wide()`.
#'
#' @returns A data frame in long format.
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

#' @title Complete the person-by-occasion grid in long format
#'
#' @description
#' Returns one row per person and planned occasion, sorted by person and
#' occasion. Occasions without a row in `data` are added with missing
#' network variables. Time-invariant auxiliary variables are filled in for
#' every row of a person. An integer person index `.mlvar_id` is added,
#' because multilevel imputation methods require an integer cluster variable.
#'
#' @inheritParams mlvar_mi
#'
#' @returns A list with the completed grid (`grid`), the person identifiers
#' (`ids`), the planned occasions, and the original and internal variable
#' names.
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

  # Column names must be syntactic and unique, because mice builds formulas
  # from column names (e.g., names containing spaces are adjusted)
  columns <- make.names(c(network_vars, auxiliary_vars), unique = TRUE)
  network_cols <- columns[seq_along(network_vars)]
  auxiliary_cols <- columns[-seq_along(network_vars)]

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

#' @title Set up FCS-2L imputation with passively updated lag-1 variables
#'
#' @description
#' Adds one lag-1 column per network variable and returns the data,
#' imputation methods, predictor matrix and `where_mat` matrix for `mice()`.
#' Each network variable is imputed with `2l.pan` from the other network
#' variables at the same occasion, the lags of all network variables and
#' the auxiliary variables, with a random intercept per person. The lags
#' are recomputed from the current values after every iteration; at the
#' first occasion of a person the lag is the current person mean.
#'
#' @param shape Output of `mlvar_complete_grid()`.
#' @param random_lag_slopes Logical; whether the lag-1 predictors receive
#'   random slopes. Defaults to `FALSE`.
#'
#' @returns A list with `data`, `method`, `predictor_matrix`, `where_mat`,
#' and the names of the lag columns (`lag_vars`).
#' @noRd
mlvar_2l_setup <- function(shape, random_lag_slopes = FALSE) {
  data <- shape$grid
  network_vars <- shape$network_cols
  # make.unique() avoids clashes with existing columns (e.g., a variable "A_lag1")
  lag_vars <- make.unique(c(names(data), paste0(network_vars, "_lag1")))[-seq_along(data)]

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

  # Predictor codes of mice for 2l methods: -2 = cluster variable,
  # 1 = fixed effect, 2 = fixed and random effect.
  pred <- matrix(0L, ncol(data), ncol(data),
                 dimnames = list(names(data), names(data)))
  pred[network_vars, network_vars] <- 1L
  diag(pred[network_vars, network_vars]) <- 0L
  pred[network_vars, lag_vars] <- if (random_lag_slopes) 2L else 1L
  pred[network_vars, ".mlvar_id"] <- -2L
  if (length(shape$auxiliary_cols) > 0L) {
    pred[network_vars, shape$auxiliary_cols] <- 1L
  }

  # Missing network values are imputed. The lags are recomputed in every row,
  # including rows with observed values, because they depend on imputed values.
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

#' @title Convert one completed FCS-2L data set back to the user's format
#'
#' @description
#' Removes the lag columns and restores the original person identifiers
#' and variable names.
#'
#' @param completed One completed data set from `mice::complete()`.
#' @param shape Output of `mlvar_complete_grid()`.
#'
#' @returns A data frame in long format with `idvar`, `beepvar`, the network
#' and auxiliary variables.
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
