test_that("tsfeatures() gives the same results with parallel = TRUE", {
  skip_if_not_installed("future")
  skip_if_not_installed("furrr")
  x <- list(WWWusage, USAccDeaths)
  expect_equal(
    tsfeatures(x, parallel = TRUE, multiprocess = future::sequential),
    tsfeatures(x)
  )
})
