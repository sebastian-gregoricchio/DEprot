# .tc.backtransform.time

Inverse of `.tc.transform.time`: brings the (transformed) prediction
grid back to the original time scale, so that the fitted curves can be
plotted against the real timepoints.

## Usage

``` r
.tc.backtransform.time(tt, time.transform)
```

## Arguments

- tt:

  Numeric vector of transformed time values.

- time.transform:

  String indicating the transformation that was applied.

## Value

A numeric vector on the original time scale.
