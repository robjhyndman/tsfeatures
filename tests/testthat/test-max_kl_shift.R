# A unit test for max_kl_shift() function
if (require(testthat)) {
  context("Tests on output")
  test_that("test for max_kl_shift() results on a level shift", {
    x <- sin(1:120) + rep(c(0, 5), each = 60)
    expect_equal(max_kl_shift(x)[["time_kl_shift"]], 60)
    expect_equal(max_level_shift(x)[["time_level_shift"]], 60)
  })
  test_that("test for max_kl_shift() results with partial windows", {
    # Values from feasts::shift_kl_max(USAccDeaths, .size = 12)
    expect_equal(
      max_kl_shift(USAccDeaths),
      c(max_kl_shift = 0.61633073, time_kl_shift = 8),
      tolerance = 1e-6
    )
    expect_equal(
      max_kl_shift(USAccDeaths, partial = FALSE)[["time_kl_shift"]],
      43
    )
  })
}
