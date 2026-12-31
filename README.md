
<!-- README.md is generated from README.Rmd. Please edit that file -->

# mantar - Missingness Alleviation for NeTwork Analysis in R <img src="man/figures/sticker.png" align="right" height="138" alt="mantar sticker" />

<!-- badges: start -->

[![CRAN_Status_Badge](https://r-pkg.org/badges/version/mantar)](https://cran.r-project.org/package=mantar)
[![Download_Badge](https://cranlogs.r-pkg.org/badges/grand-total/mantar)](https://www.datasciencemeta.com/rpackages)
[![R-CMD-check](https://github.com/kai-nehler/mantar/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/kai-nehler/mantar/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

`mantar` provides several methods for estimating psychological networks
with and without missing data. For network estimation, two main
approaches are implemented:

- Neighborhood selection with information-criteria-based model selection
- Regularized network estimation (e.g., glasso) combined with
  information criteria

For missing data handling, the preferred two strategies are:

- stacked multiple imputation
- two-step EM algorithm

The workflow is designed to support typical use cases in psychological
research, including varying sample sizes, missingness levels, and
variable types.

## Installation

The current stable version is [available on
CRAN](https://cran.r-project.org/package=mantar) and can be installed
using the usual approach:

``` r
install.packages("mantar")
```

You can install the development version of `mantar` from
[GitHub](https://github.com/kai-nehler/mantar). To do so, you need the
`remotes` package.

``` r
# install.packages("remotes")
remotes::install_github("kai-nehler/mantar@develop")
```

The suffix `@develop` ensures you install the latest development version
with new features and updates.

## Basic Example

`mantar` offers a few dummy data sets for demonstration and testing
purposes. Here, we illustrate how to estimate a neighborhood selection
network on a continuous data set with missing values using stacked
multiple imputation.

``` r
library(mantar)
data(mantar_dummy_mis_cont)
```

Network analysis based on neighborhood selection can be performed using
the `neighborhood_net()` function. By default, it uses the Bayesian
Information Criterion (BIC) for model selection.

``` r
result <- neighborhood_net(mantar_dummy_mis_cont,
                           missing_handling = "stacked-mi",
                           seed = 1901)
summary(result)
#> The density of the estimated network is 0.321
#> 
#> Network was estimated using neighborhood selection on data with missing values.
#> Missing data were handled using 'stacked-mi'.
#> Stacked multiple imputation was performed with 20 imputations.
#> The information criterion was BIC and the 'and' rule was used for edge inclusion.
#> 
#> The sample sizes used for the nodewise regressions were as follows:
#> EmoReactivity     TendWorry    StressSens     SelfAware     Moodiness 
#>           360           362           363           360           248 
#>      Cautious ThoughtFuture RespCriticism 
#>           247           247           249
result$pcor
#>               EmoReactivity TendWorry StressSens SelfAware  Moodiness  Cautious
#> EmoReactivity     0.0000000 0.2182326  0.0000000 0.0000000  0.0000000 0.0000000
#> TendWorry         0.2182326 0.0000000  0.0000000 0.3733897  0.0000000 0.0000000
#> StressSens        0.0000000 0.0000000  0.0000000 0.0000000  0.1510218 0.0000000
#> SelfAware         0.0000000 0.3733897  0.0000000 0.0000000  0.0000000 0.0000000
#> Moodiness         0.0000000 0.0000000  0.1510218 0.0000000  0.0000000 0.4030985
#> Cautious          0.0000000 0.0000000  0.0000000 0.0000000  0.4030985 0.0000000
#> ThoughtFuture     0.0000000 0.0000000  0.2643775 0.0000000 -0.2550416 0.2461469
#> RespCriticism     0.0000000 0.0000000  0.0000000 0.0000000  0.4136281 0.0000000
#>               ThoughtFuture RespCriticism
#> EmoReactivity     0.0000000     0.0000000
#> TendWorry         0.0000000     0.0000000
#> StressSens        0.2643775     0.0000000
#> SelfAware         0.0000000     0.0000000
#> Moodiness        -0.2550416     0.4136281
#> Cautious          0.2461469     0.0000000
#> ThoughtFuture     0.0000000     0.1948084
#> RespCriticism     0.1948084     0.0000000
```

The summary shows the density of the estimated network and details about
the estimation procedure. The partial correlation matrix can be accessed
via `result$pcor`.

## Further Documentation

The package vignette (`vignette("mantar")`) provides:

- network estimation workflows
- missing-data recommendations
- examples for both estimation approaches

An overview of the print, summary, and plot methods is available via
`?mantar_cross_sectional_methods`.
