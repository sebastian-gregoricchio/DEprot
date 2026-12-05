## Test environments
* local: Ubuntu 24.04, R 4.6.1

## R CMD check results

0 errors | 0 warnings | 2 notes

* This is a new release.

* Uses the non-portable package: 'MSnbase'.
  'MSnbase' is only in Suggests and it is used by `as.MSnSet()` to export the data. The function checks that the package is installed before using it.

## Optional dependencies outside CRAN/Bioconductor

* 'aPEAR' (in Suggests) has been archived on CRAN. It is used, when available, only to draw the pathway networks of the enrichment analyses. All the examples, tests and vignettes run without it, and the Description field reports how to install it from the CRAN archive.
