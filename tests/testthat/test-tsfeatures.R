test_that("tsfeatures() gives the same results with parallel = TRUE", {
  skip_if_not_installed("future")
  skip_if_not_installed("future.apply")
  x <- list(WWWusage, USAccDeaths)
  expect_equal(
    tsfeatures(x, parallel = TRUE, multiprocess = future::sequential),
    tsfeatures(x)
  )
})

test_that("tsfeatures() with parallel = TRUE is reproducible after set.seed()", {
  skip_on_cran()
  skip_if_not_installed("future")
  skip_if_not_installed("future.apply")
  f <- function() {
    set.seed(1)
    tsfeatures(
      list(WWWusage, lynx),
      "station_features",
      parallel = TRUE,
      multiprocess = future::tweak(future::multisession, workers = 2)
    )
  }
  expect_equal(f(), f())
})
