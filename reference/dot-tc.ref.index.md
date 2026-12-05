# .tc.ref.index

Identifies the timepoint used as baseline for the log2(FC) computation,
and its position on the prediction grid.

## Usage

``` r
.tc.ref.index(time.grid, timepoints, reference.time = NULL)
```

## Arguments

- time.grid:

  Numeric vector of the grid positions (original time scale).

- timepoints:

  Numeric vector of the observed timepoints.

- reference.time:

  Numeric value indicating the baseline timepoint. Default: `NULL` (the
  earliest timepoint).

## Value

A list with the elements `time` and `index`.
