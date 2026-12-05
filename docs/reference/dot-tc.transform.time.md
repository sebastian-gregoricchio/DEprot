# .tc.transform.time

Applies a transformation to the numeric time vector. The log
transformations are computed as log(t + 1) so that time zero is allowed.

## Usage

``` r
.tc.transform.time(time, time.transform)
```

## Arguments

- time:

  Numeric vector of the timepoints.

- time.transform:

  String indicating the transformation. One among: 'none', 'log2',
  'log10', 'log1p', 'log', 'ln', 'sqrt'.

## Value

A numeric vector of the transformed timepoints.
