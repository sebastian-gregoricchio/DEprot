# .tc.descriptors

Computes the kinetic descriptors of each fitted trajectory: amplitude,
initial slope, time to half-maximum, time of maximal change and shape
class. These summarize a continuous curve into the numbers that a user
actually wants to read in a results table.

## Usage

``` r
.tc.descriptors(curves, grid.time, slope.window = 0.05, flat.tolerance = 0.001)
```

## Arguments

- curves:

  Numeric matrix (proteins x grid points) of the fitted trajectories.

- grid.time:

  Numeric vector of the grid positions, on the original time scale.

- slope.window:

  Numeric value indicating the fraction of the grid used to compute the
  initial slope. Default: `0.05`.

- flat.tolerance:

  Numeric value below which an amplitude is considered null. Default:
  `1e-3`.

## Value

A data.frame with the columns: amplitude, initial.slope, t.half,
peak.time, trend.shape.
