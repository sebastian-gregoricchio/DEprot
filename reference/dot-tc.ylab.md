# .tc.ylab

Builds the y-axis label matching the quantity plotted by the time-course
functions.

## Usage

``` r
.tc.ylab(values, ref.time = NULL, time.column = "time", fitted = FALSE)
```

## Arguments

- values:

  String, output of `.tc.check.values`.

- ref.time:

  Numeric value of the baseline timepoint (used only for log2FC).
  Default: `NULL`.

- time.column:

  String indicating the name of the time column. Default: `"time"`.

- fitted:

  Logic value indicating whether the values plotted are fitted rather
  than measured. Default: `FALSE`.

## Value

A string.
