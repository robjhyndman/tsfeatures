# tsfeatures (development version)

* `histogram_mode()` now averages the bin centres when several bins share the highest count. Previously it returned the first one. This also changes `histogram_mode_10` in `compengine()` (@SpiliosDimakopoulos, #63).
* `max_kl_shift()` now returns the correct `time_kl_shift`. Previously it was `width` - 2 too late (@SpiliosDimakopoulos, #62).
* `max_kl_shift()` now computes incomplete windows at the start of the series from the available observations, consistent with `feasts::shift_kl_max()`. This can change both `max_kl_shift` and `time_kl_shift`. Use `partial = FALSE` to omit these windows.
* `pacf_features()` now handles missing values, returning `NA` for any feature that depends on an invalid partial autocorrelation. Previously it gave an error (@CustomBooch, #61).
* `motiftwo_entro3()` now handles missing values. Previously it returned 0 for any series with missing values (@CustomBooch, #60).
* `binarize_mean()` now ignores missing values when computing the mean, and returns `NA` for them. Previously it returned all zeros for any series with missing values (@CustomBooch, #60).
* `walker_propcross()` now skips missing values. Previously it counted no crossings after the first missing value. This also changes `walker_propcross` in `compengine()` (@SpiliosDimakopoulos, #64).
* `yahoo_data()` now fails gracefully (returning `NULL` with a message) if the data cannot be downloaded.
* `tsfeatures()` with `parallel = TRUE` now gives reproducible results after `set.seed()` for features that use random numbers.
* The future package is now suggested rather than imported, and future.apply replaces furrr. They are only needed for `tsfeatures()` with `parallel = TRUE`.
* The purrr package is no longer needed.

# tsfeatures 1.1.1

* Bug fixes
* Improved docs

# tsfeatures 1.1

* Added zero_proportion
* Replaced deprecated multiprocess
* Bug fixes and documentation improvements

# tsfeatures 1.0.2

* Better handling of perfect fits in `arch_stat()`

# tsfeatures 1.0.1

* Bug fixes
* Documentation improvements

# tsfeatures 1.0.0

* First release
