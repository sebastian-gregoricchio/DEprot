# timecourse.protein.plot

Plots the temporal trend of one or more individual proteins: the
measured values (one point per sample), the mean +/- SEM at each
timepoint, and the trajectory fitted by `analyze.timecourse`.

## Usage

``` r
timecourse.protein.plot(
  DEprot.timecourse.object,
  protein.id,
  values = "counts",
  reference.time = NULL,
  color = "black",
  group.colors = NULL,
  show.points = TRUE,
  show.fit = TRUE,
  shape.column = NULL,
  log.x = FALSE,
  show.stats = TRUE,
  panel.border = TRUE,
  ncol = NULL,
  line.size = 0.8,
  point.size = 2,
  scale.expression = NULL
)
```

## Arguments

- DEprot.timecourse.object:

  An object of class `DEprot.timecourse`.

- protein.id:

  String (or vector of strings) indicating the proteins to plot. The
  identifiers must correspond to the full row.names of the counts table.

- values:

  String indicating the quantity displayed on the y-axis. One among:
  'counts' (the log2 values as they are), 'log2FC' (log2 fold change
  relative to `reference.time`; the counts being already in log2, this
  is a simple subtraction), 'zscore' (Z-score of the measured values,
  the fitted curve being centered/scaled with the same mean and SD so
  that curve and points remain comparable). Aliases are accepted ('fc',
  'foldchange', 'log2', 'z', ...). Default: `"counts"`.

- reference.time:

  Numeric value indicating the timepoint used as baseline when `values`
  is 'log2FC'. Default: `NULL` (the earliest timepoint).

- color:

  String indicating the color of the line and of the points. Used only
  when no `group.column` was defined in the analyses; with several
  groups use `group.colors` instead. Default: `"black"`.

- group.colors:

  Named vector of colors to use for the groups. Default: `NULL`
  (automatic).

- show.points:

  Logic value indicating whether the individual samples should be
  displayed. Default: `TRUE`.

- show.fit:

  Logic value indicating whether the fitted trajectory should be
  displayed. Default: `TRUE`.

- shape.column:

  String indicating a column from the metadata table to use as factor
  for the shape of the points (e.g., 'replicate'). The column name is
  used as title of the shape legend. Default: `NULL`.

- log.x:

  Logic value indicating whether the x-axis should use a log10(time + 1)
  scale, useful with log-spaced timepoints. Default: `FALSE`.

- show.stats:

  Logic value indicating whether padj, amplitude, shape, cluster and
  rank should be added as subtitle (single protein only). Default:
  `TRUE`.

- panel.border:

  Logic value indicating whether a border should be drawn around each
  panel. Default: `TRUE`.

- ncol:

  Numeric value indicating the number of columns of the facet grid when
  several proteins are plotted. Default: `NULL` (automatic).

- line.size:

  Numeric value indicating the thickness of the fitted line. Default:
  `0.8`.

- point.size:

  Numeric value indicating the size of the mean points. Default: `2`.

- scale.expression:

  Deprecated, kept for backward compatibility: `TRUE` is equivalent to
  `values = "zscore"`, `FALSE` to `values = "counts"`. Default: `NULL`.

## Value

A plot of class ggplot2, facetted by protein when several proteins are
provided.

## See also

[`analyze.timecourse`](analyze.timecourse.md),
[`timecourse.profiles.plot`](timecourse.profiles.plot.md)

## Author

Sebastian Gregoricchio
