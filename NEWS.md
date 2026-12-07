# mantar (0.3.2.9000 - development version)

## Bug fixes
* `cor_calc()` ignored the `maxit` argument when using stacked multiple imputation and always used 10 iterations.
* With stacked multiple imputation, variables treated as ordered were silently analyzed with Pearson instead of polychoric/polyserial correlations when their names were not syntactically valid (e.g., contained spaces).
* The means used in the observed-data log-likelihood (`likelihood = "obs_based"` in `regularization_net()`) are now rescaled consistently with the data.
* With `n_calc = "max"` and a user-supplied `ns` matrix, `regularization_net()` included the variable-specific sample sizes on the diagonal of `ns`. It now uses only the pairwise sample sizes, consistent with the computation from `data` and with the documentation.
* The validation of `ns` was skipped in `neighborhood_net()` when both `data` and `mat` were provided.
* The validation of `n` was skipped in `regression_opt()` when `data` was provided.
* When varying `gamma` (`vary = "gamma"` or `"both"`) in `regularization_net()` with `penalty = "scad"`, `"mcp"`, or `"adapt"`, only a single gamma value was evaluated instead of `n_gamma` values, because the number of values was passed as the step size of the grid. The grid now contains `n_gamma` equally spaced values.
* The returned `cor_method` matrix contained auxiliary variables; it now only covers the network variables.
* With `pcor_merge_rule = "or"`, `neighborhood_net()` could drop or misassign edges that were selected in only one of the two nodewise regressions when the network contained four or more variables. Such edges are now correctly included.
* `summary()` of a `regression_opt()` result failed to print when the sample size was not a whole number (e.g., with `n_calc = "average"`).
* * The small-sample correction of the AICc (`ic_type = "aicc"` in `neighborhood_net()` and `regression_opt()`) was multiplied by the number of parameters, which penalized larger models too strongly. It now follows the documented definition.

## New defaults
* `imp_method` now defaults to `NULL` in `cor_calc()`, `neighborhood_net()`, `regularization_net()`, and `regression_opt()`, which uses the default methods of `mice` for each variable type. Numeric variables are still imputed with predictive mean matching, so results for numeric data are unchanged.
* `ordered` now only refers to the variables in `network_vars`. Supplying one entry per network and auxiliary variable still works but triggers a warning, and the entries for auxiliary variables are ignored.
* `regression_opt()` now uses `missing_handling = "two-step-em"` by default, consistent with `neighborhood_net()` and `regularization_net()`. To reproduce earlier results, set `missing_handling = "stacked-mi"` explicitly.
* When both `data` and `mat` are supplied to `regression_opt()`, `mat` is now used for the regression and `data` only to compute `n`, consistent with `neighborhood_net()` and `regularization_net()`.
* Auxiliary variables are no longer standardized before missing-data handling. This only affects the auxiliary variables in the returned imputed data, not the estimated correlations.

## New arguments and logic
* `imp_method` now accepts one imputation method per variable in `network_vars` and `auxiliary_vars`. Setting an entry to `"polr"` imputes a numeric variable as ordered categorical.
* `auxiliary_vars` can now only be used with `missing_handling = "two-step-em"` or `"stacked-mi"` and only when at least one network variable contains missing values.
* Added a validation of `nimp`.

## New features
* Unordered categorical variables (factors or character vectors) can now be used as auxiliary variables when using stacked multiple imputation.
* Ordered factors can now be used as network and auxiliary variables. They are converted to integer scores following the order of their levels.
* A warning is now issued for binary network variables, as partial correlation networks assume (latent) continuous variables.
* Added function `network_density()` to compute the density of undirected and directed networks. It is now also used by the `summary()` methods.

## Refinements
* The iteration log of `mice` is no longer printed during stacked multiple imputation.
* Improved several error messages.
* Arguments shared with `cor_calc()` are now documented once and inherited by `neighborhood_net()`, `regularization_net()`, and `regression_opt()`, which now refer to `cor_calc()` for details on missing-data handling.
* Added tests for auxiliary variables, ordered factors, imputation methods, and binary network variables.

# mantar 0.3.2

## Refinements
* Updated the vignette to gracefully handle unavailable external data, preventing errors during package checks.

# mantar 0.3.1

## Refinements
* Do not include the README in the installation.
* Numerical tolerances in unit tests adjusted to avoid platform-specific test failures.
* Regenerating documentation was with the current roxygen2 version.

# mantar 0.3.0

## Bug fixes
* Fixed issue where off-diagonal elements were counted twice when computing the average sample size.

## New defaults
* When both `mat` and `data` are provided, `mat` is used for network estimation, while `data` is only used for additional calculations (e.g., for compatibility with `bootnet`).
* `cor_calc()` now automatically scales raw data when no variables are treated as ordered. This was already the case when called indirectly, but now also applies when calling it directly. Only affects the returned means, not the estimated correlations.

## New arguments and logic
* Added `means` argument to `regularization_net()`. Not intended for typical use, but needed for integration with `bootnet`.
* `ns` no longer accepts vectors in `regularization_net()`, instead accepts a matrix.
* Added `network_vars` and `auxiliary_vars` arguments to `cor_calc()`, `neighborhood_net()`, and `regularization_net()`. These arguments accept both variable names and numeric indices referring to the provided data.

## New features
* Functions now return imputed data as a `mids` object when using stacked multiple imputation.
* With the new `network_vars` and `auxiliary_vars` arguments, users can now specify which variables are used for network estimation and which additional variables are included for correlation estimation in the presence of missing data.

## Refinements
* Using only a single value for one of the regularization parameters in nonconvex regularization now results in a message rather than a warning.
* Updated all dummy data sets, including the complete versions, and introduced varying amounts of missingness across variables in the incomplete data sets.

# mantar 0.2.0

## Change of argument names and input
* The argument `k`, which controlled the penalty term in information-criterion calculations, has been removed for security reasons. Instead, the penalty type is now specified via the argument `ic_type` (see the corresponding help pages).

## New defaults 
* Changed the default handling of the `ridge` penalty in the multiple-imputation `pmm` workflow when looking for donors through regressions (`mice`). Instead of forcing `ridge = 0`, the function now uses the default value defined by `mice`, ensuring consistent and method-appropriate regularization.

## New features
* Added function `reg_network()` for network estimation using regularization, supporting both convex and non-convex penalties as well as multiple options for computing the likelihood in the information criterion when missing values are present.
* Added function `ordered_suggest()`, a heuristic procedure for identifying variables that may be treated as ordered categorical based on their distribution and available information.
* Added dummy data sets `mantar_dummy_full_cat` and `mantar_dummy_mis_cat`, containing only ordered categorical variables (with and without missing values).
* Added dummy data sets `mantar_dummy_full_mix` and `mantar_dummy_mis_mix`, containing mixtures of ordered categorical and continuous variables (with and without missing values).

## Improvements
* Added support for treating variables as ordered categorical in the estimation of correlations.
* Renamed dummy data sets to `mantar_dummy_full_cont` and `mantar_dummy_mis_cont` to better reflect that they contain only continuous variables.
* Improved documentation for several functions and updated the README to reflect new functionality.

# mantar 0.1.0

* Initial release
