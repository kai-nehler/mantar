#### Tests for ordered_suggest() ----

test_that("ordered_suggest() treats continuous data as non-ordered and gives appropriate message", {
  expect_message(
    res <- ordered_suggest(mantar_dummy_full_cont, max_categories = 7),
    "Using the 'pearson' correlation method is advised because the number of distinct values suggests continuous variables.",
    fixed = TRUE
  )

  expect_false(any(res))
  expect_identical(names(res), colnames(mantar_dummy_full_cont))
})

test_that("ordered_suggest() treats ordered categorical data as ordered and gives appropriate message", {
  expect_message(
    res <- ordered_suggest(mantar_dummy_full_cat, max_categories = 7),
    "Using only 'polychoric' correlations is advised because all variables are ordered and there is sufficient information.",
    fixed = TRUE
  )

  expect_true(all(res))
  expect_identical(names(res), colnames(mantar_dummy_full_cat))
})

test_that("ordered_suggest() treats mixed data correctly and gives appropriate message", {
  ordered_vars <- c("StressSens", "SelfAware", "ThoughtFuture", "RespCriticism")

  expect_message(
    res <- ordered_suggest(mantar_dummy_full_mix, max_categories = 7),
    paste(
      "Using a mix of 'pearson', 'polychoric', and 'polyserial' correlations is advised because some variables are ordered but not all, and there is sufficient information. Ordered variables are",
      paste(ordered_vars, collapse = ", ")
    ),
    fixed = TRUE
  )

  expect_type(res, "logical")
  expect_identical(names(res), colnames(mantar_dummy_full_mix))
  expect_identical(names(res)[res], ordered_vars)
})

test_that("ordered_suggest() treats variables with more than max_categories values as continuous", {
  # The ordered variables have more than two categories
  expect_message(
    res <- ordered_suggest(mantar_dummy_full_cat, max_categories = 2),
    "Using the 'pearson' correlation method is advised because the number of distinct values suggests continuous variables.",
    fixed = TRUE
  )

  expect_false(any(res))
})

test_that("ordered_suggest() suggests pearson correlations if there is little information", {
  # 20 observations of 8 variables: 160 / 80 = 2 is smaller than the 28 correlations
  expect_message(
    res <- ordered_suggest(mantar_dummy_full_cat[1:20, ], max_categories = 7),
    "Using the 'pearson' correlation method is advised due to the small ratio of available information to estimated correlations.",
    fixed = TRUE
  )

  expect_false(any(res))
  expect_identical(names(res), colnames(mantar_dummy_full_cat))
})
