# A unit tests for pacf_features() function

if (require(testthat)) {
  context("Tests on output")
  test_that("test for pacf_features() results on non-seasonal ts data", {
    z <- pacf_features(WWWusage)
    expect_equal(length(z), 3L)
    expect_gt(z[1], 1.03)
    expect_gt(z[2], 0.80)
    expect_gt(z[3], 0.22)
  })
  test_that("test for pacf_features() results on seasonal ts data", {
    z <- pacf_features(USAccDeaths)
    expect_equal(length(z), 4L)
    expect_gt(z[1], 0.63)
    expect_gt(z[2], 0.09)
    expect_gt(z[3], 0.38)
    expect_gt(z[4], 0.12)
  })
}

test_that("pacf_features() handles missing values", {
  x <- USAccDeaths
  x[10] <- NA
  expect_equal(
    pacf_features(x)[["x_pacf5"]],
    sum(pacf(x, lag.max = 12, plot = FALSE, na.action = na.pass)$acf[1:5]^2)
  )
  expect_false(anyNA(pacf_features(x)))
})

test_that("pacf_features() returns NA when missing values give invalid partial autocorrelations", {
  # The partial autocorrelation at lag 5 is -2.43
  x <- ts(c(8, 3, NA, 7, 3, 6, 5, 3, 8, 6, NA, 8, 1, NA), frequency = 4)
  z <- pacf_features(x)
  expect_identical(z[["x_pacf5"]], NA_real_)
  expect_equal(z[["seas_pacf"]], -0.7856, tolerance = 1e-4)
})
