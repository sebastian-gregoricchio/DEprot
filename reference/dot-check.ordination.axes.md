# .check.ordination.axes

Internal. Verifies that the two axes requested exist in the ordination
and, for a PCoA, that they do not correspond to a negative eigenvalue
(which has no real representation).

## Usage

``` r
.check.ordination.axes(
  coordinates,
  axis.x,
  axis.y,
  axis.prefix = "PC",
  positive.axis = NULL
)
```

## Arguments

- coordinates:

  data.frame combining the ordination coordinates and the metadata.

- axis.x:

  Number of the axis displayed on the x-axis.

- axis.y:

  Number of the axis displayed on the y-axis.

- axis.prefix:

  String indicating the prefix of the coordinate columns ('PC' or
  'PCo').

- positive.axis:

  Logical vector indicating which axes correspond to a positive
  eigenvalue, or `NULL` (PCA).

## Value

Invisibly `TRUE`; it stops with an informative error otherwise.
