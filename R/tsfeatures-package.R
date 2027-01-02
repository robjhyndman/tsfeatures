#' @importFrom stats as.ts bw.nrd0 coef dnorm embed fitted frequency lm spec.ar
#' @importFrom stats median na.contiguous na.pass residuals cor sd tsp "tsp<-" var
#' @importFrom stats quantile acf pacf stl pchisq ar Box.test poly start cmdscale
#' @importFrom purrr map map_dbl
#' @importFrom forecast mstl

#' @aliases tsfeatures-package
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
## usethis namespace: end
#' @useDynLib tsfeatures, .registration = TRUE
#' @importFrom Rcpp sourceCpp
NULL
