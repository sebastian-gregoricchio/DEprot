# .aPEAR.try

Internal. Runs a call to the optional package `aPEAR` (archived on CRAN,
listed in `Suggests`). When `aPEAR` is not installed the call is not
evaluated and `NULL` is returned, so the pathway networks are skipped
without stopping the analyses. A message reporting how to install
`aPEAR` from the CRAN archive is printed once per session. Errors thrown
by `aPEAR` itself are also turned into `NULL`.

## Usage

``` r
.aPEAR.try(expr)
```

## Arguments

- expr:

  A call to an `aPEAR` function, e.g. `aPEAR::enrichmentNetwork(...)`.
  It is evaluated only if `aPEAR` is available.

## Value

The value of `expr`, or `NULL` if `aPEAR` is not installed or the call
fails.

## Author

Sebastian Gregoricchio
