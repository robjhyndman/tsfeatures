test_that("tsfeatures() gives an error for unnamed features", {
  expect_error(
    tsfeatures(list(WWWusage), list(function(x) c(a = 1, 2))),
    "Some unnamed features"
  )
  expect_error(
    tsfeatures(list(WWWusage), "range"),
    "Function range not returning named feature vector"
  )
})

test_that("tsfeatures() renames features with conflicting names", {
  expect_warning(
    z <- tsfeatures(list(WWWusage), c("dist_features", "compengine")),
    "functions: dist_features and compengine"
  )
  expect_true(all(
    c("dist_features_histogram_mode_10", "compengine_histogram_mode_10") %in%
      names(z)
  ))
})
