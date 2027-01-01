# A unit test for max_kl_shift() function
if (require(testthat)) {
  context("Tests on output")
  test_that("test for max_kl_shift() results on a level shift", {
    x <- sin(1:120) + rep(c(0, 5), each = 60)
    expect_equal(max_kl_shift(x)[["time_kl_shift"]], 60)
    expect_equal(max_level_shift(x)[["time_level_shift"]], 60)
  })
}
