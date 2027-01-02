library(testthat)
library(faoutlier)

# The full set refits models for every case and takes several minutes, so it is
# skipped on CRAN. GitHub Actions and devtools::check() set NOT_CRAN=true.
if (identical(tolower(Sys.getenv("NOT_CRAN")), "true")) {
    test_check("faoutlier")
}
