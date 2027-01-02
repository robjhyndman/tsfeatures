# A unit test for compengine() function
if (require(testthat)) {
  context("Tests on input")
  test_that("tests for a non-vector object", {
    expect_that(suppressWarnings(compengine(matrix(0, 2, 2))), throws_error())
  })

  context("Tests on output")
  test_that("tests for compengine results on non-seasonal data", {
    z <- compengine(WWWusage)
    expect_equal(length(z), 16L)
    expect_equal(z[4], c(firstmin_ac = 21))
    expect_gt(z[5], 109.15)
    expect_gt(z[3], 0.27)
  })
  test_that("tests for compengine results on seasonal data", {
    z <- compengine(USAccDeaths)
    expect_that(length(z), equals(16L))
    expect_equal(z[4], c(firstmin_ac = 6))
    expect_gt(z[6], 1.83)
    expect_lt(z[3], -0.0647)
  })
  test_that("tests for compengine results on data with missing values", {
    y_WWWusage <- WWWusage
    y_WWWusage[c(16:17, 78)] <- NA
    z <- compengine(y_WWWusage)
    expect_equal(length(which(is.na(z))), 0)
    expect_gt(z[3], 0.2845)
    expect_equal(z[4], c(firstmin_ac = 21))
  })
}

test_that("motiftwo_entro3() uses the complete patterns of a series with missing values", {
  y <- c(1, 2, 5, 9, 1, 8, 2, 7, 7, 1, 3, 9)
  b <- c(0, 0, 1, 1, 0, 1, 0, 1, 1, 0, 0, 1)
  entropy <- function(b) {
    p <- prop.table(table(apply(na.omit(embed(b, 3)), 1, paste, collapse = "")))
    -sum(p * log(p))
  }
  expect_equal(motiftwo_entro3(y), entropy(b))

  y[5] <- NA
  b[5] <- NA
  expect_equal(motiftwo_entro3(y), entropy(b))
})

test_that("motiftwo_entro3() returns NA for series with fewer than three observations", {
  expect_warning(z1 <- motiftwo_entro3(1), "too short")
  expect_warning(z2 <- motiftwo_entro3(c(1, 2)), "too short")
  expect_identical(c(z1, z2), c(NA_real_, NA_real_))
})

test_that("sampenc() needs an embedding dimension of at least 2", {
  expect_error(sampenc(WWWusage, M = 1), "at least 2")
  expect_equal(sampenc(WWWusage, M = 2), sampenc(WWWusage, M = 6))
})

test_that("histogram_mode() averages the bins that share the highest count", {
  expect_equal(histogram_mode(c(1, 1, 2, 3, 3)), 2)
  expect_equal(histogram_mode(c(1, 1, 1, 2, 3, 3)), 1.1)
})

test_that("walker_propcross() counts the crossings after a missing value", {
  expect_equal(walker_propcross(c(1, 2, -1, -2, 1, 3)), 2 / 5)
  expect_equal(walker_propcross(c(1, NA, 2, -1, -2, NA, 1, 3)), 2 / 5)
})
