# Changelog

## tsfeatures (development version)

- [`histogram_mode()`](http://pkg.robjhyndman.com/tsfeatures/reference/histogram_mode.md)
  now averages the bin centres when several bins share the highest
  count. Previously it returned the first one. This also changes
  `histogram_mode_10` in
  [`compengine()`](http://pkg.robjhyndman.com/tsfeatures/reference/compengine.md)
  ([@SpiliosDimakopoulos](https://github.com/SpiliosDimakopoulos),
  [\#63](https://github.com/robjhyndman/tsfeatures/issues/63)).
- [`max_kl_shift()`](http://pkg.robjhyndman.com/tsfeatures/reference/max_level_shift.md)
  now returns the correct `time_kl_shift`. Previously it was `width` - 2
  too late
  ([@SpiliosDimakopoulos](https://github.com/SpiliosDimakopoulos),
  [\#62](https://github.com/robjhyndman/tsfeatures/issues/62)).
- [`max_kl_shift()`](http://pkg.robjhyndman.com/tsfeatures/reference/max_level_shift.md)
  now computes incomplete windows at the start of the series from the
  available observations, consistent with `feasts::shift_kl_max()`. This
  can change both `max_kl_shift` and `time_kl_shift`. Use
  `partial = FALSE` to omit these windows.
- [`pacf_features()`](http://pkg.robjhyndman.com/tsfeatures/reference/pacf_features.md)
  now handles missing values, returning `NA` for any feature that
  depends on an invalid partial autocorrelation. Previously it gave an
  error ([@CustomBooch](https://github.com/CustomBooch),
  [\#61](https://github.com/robjhyndman/tsfeatures/issues/61)).
- [`motiftwo_entro3()`](http://pkg.robjhyndman.com/tsfeatures/reference/motiftwo_entro3.md)
  now handles missing values. Previously it returned 0 for any series
  with missing values ([@CustomBooch](https://github.com/CustomBooch),
  [\#60](https://github.com/robjhyndman/tsfeatures/issues/60)).
- [`binarize_mean()`](http://pkg.robjhyndman.com/tsfeatures/reference/binarize_mean.md)
  now ignores missing values when computing the mean, and returns `NA`
  for them. Previously it returned all zeros for any series with missing
  values ([@CustomBooch](https://github.com/CustomBooch),
  [\#60](https://github.com/robjhyndman/tsfeatures/issues/60)).
- [`walker_propcross()`](http://pkg.robjhyndman.com/tsfeatures/reference/walker_propcross.md)
  now skips missing values. Previously it counted no crossings after the
  first missing value. This also changes `walker_propcross` in
  [`compengine()`](http://pkg.robjhyndman.com/tsfeatures/reference/compengine.md)
  ([@SpiliosDimakopoulos](https://github.com/SpiliosDimakopoulos),
  [\#64](https://github.com/robjhyndman/tsfeatures/issues/64)).
- [`yahoo_data()`](http://pkg.robjhyndman.com/tsfeatures/reference/yahoo_data.md)
  now fails gracefully (returning `NULL` with a message) if the data
  cannot be downloaded.

## tsfeatures 1.1.1

CRAN release: 2023-08-28

- Bug fixes
- Improved docs

## tsfeatures 1.1

CRAN release: 2022-10-08

- Added zero_proportion
- Replaced deprecated multiprocess
- Bug fixes and documentation improvements

## tsfeatures 1.0.2

CRAN release: 2020-06-07

- Better handling of perfect fits in
  [`arch_stat()`](http://pkg.robjhyndman.com/tsfeatures/reference/arch_stat.md)

## tsfeatures 1.0.1

CRAN release: 2019-04-16

- Bug fixes
- Documentation improvements

## tsfeatures 1.0.0

CRAN release: 2019-02-06

- First release
