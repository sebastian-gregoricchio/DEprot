# estimate.dropout

Estimates one logistic dropout curve per set of columns (a group of
replicates or a single sample). The probability that a value is missing
is modelled as a function of the protein abundance, P(missing) =
plogis(intercept + slope \* abundance), where the abundance is the mean
of the values measured for that protein across the whole table. A
protein entirely absent from a group still contributes to the fit of
that group, which is what carries the information about the left tail.

## Usage

``` r
.estimate.dropout(counts, column.sets, min.missing = 20)
```

## Arguments

- counts:

  Numeric matrix of counts (proteins x samples), NAs included.

- column.sets:

  Named list of column indexes (or column names), one element per group
  or per sample.

- min.missing:

  Minimum number of missing values required in a set to attempt the fit.
  Default: `20`.

## Value

Named list, one element per column set, each a numeric vector with
`intercept` and `slope` (both `NA` when the curve could not be
estimated).
