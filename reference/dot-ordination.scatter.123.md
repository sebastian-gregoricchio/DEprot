# .ordination.scatter.123

Internal. Builds the combined axis1-vs-axis2 / axis3-vs-axis2 scatters.
This is the shared body of [PC.scatter.123.plot](PC.scatter.123.plot.md)
and [PCoA.scatter.123.plot](PCoA.scatter.123.plot.md).

## Usage

``` r
.ordination.scatter.123(
  coordinates,
  metadata,
  importance,
  axis.prefix,
  color.column = "column.id",
  shape.column = NULL,
  label.column = NULL,
  dot.colors = NULL,
  title = NULL,
  plot.zero.line.y.12 = TRUE,
  plot.zero.line.x.12 = TRUE,
  plot.zero.line.y.23 = TRUE,
  plot.zero.line.x.23 = TRUE,
  positive.axis = NULL
)
```

## Arguments

- coordinates:

  data.frame combining the ordination coordinates and the metadata.

- metadata:

  metadata table of the samples used in the ordination.

- importance:

  importance/summary table of the ordination.

- axis.prefix:

  String indicating the prefix of the coordinate columns ('PC' or
  'PCo').

- color.column:

  String indicating the name of the column to use as factor for the dot
  colors.

- shape.column:

  String indicating the name of the column to use as factor for the dot
  shapes.

- label.column:

  String indicating the name of the column to use as label of the dots.

- dot.colors:

  Color-vector to use for the points, or `NULL` for automatic colors.

- title:

  String indicating the title of the combined plot (markdown supported),
  or `NULL`.

- plot.zero.line.y.12:

  Logical value for the y=0 line of the axis1-vs-axis2 plot.

- plot.zero.line.x.12:

  Logical value for the x=0 line of the axis1-vs-axis2 plot.

- plot.zero.line.y.23:

  Logical value for the y=0 line of the axis3-vs-axis2 plot.

- plot.zero.line.x.23:

  Logical value for the x=0 line of the axis3-vs-axis2 plot.

- positive.axis:

  Logical vector indicating which axes correspond to a positive
  eigenvalue, or `NULL`.

## Value

A patchwork object.
