# timecourse.profiles.plot

Plots the fitted trajectories of the trending proteins, one panel per
cluster. The lines are colored by cluster membership (c-means) and the
cluster centroid (trend line) is overlaid. With `values = "zscore"` this
reproduces the classical Mfuzz-like representation.

## Usage

``` r
timecourse.profiles.plot(
  DEprot.timecourse.object,
  clusters = NULL,
  top.n = NULL,
  values = "zscore",
  reference.time = NULL,
  free.y = NULL,
  line.color = NULL,
  membership.palette = c("#3B4CC0", "#7B9FF9", "#EDD1C2", "#E36C55", "#B40426"),
  centroid.color = "black",
  centroid.size = 1,
  line.alpha = 0.4,
  log.x = FALSE,
  panel.border = TRUE,
  ncol = NULL
)
```

## Arguments

- DEprot.timecourse.object:

  An object of class `DEprot.timecourse`.

- clusters:

  Numeric value (or vector) indicating the cluster(s) to plot. Default:
  `NULL` (all the clusters).

- top.n:

  Numeric value indicating how many best-ranked proteins of each cluster
  should be displayed. Default: `NULL` (all the proteins).

- values:

  String indicating the quantity displayed on the y-axis. One among:
  'zscore' (Z-score of each fitted trajectory: shape only, and the scale
  on which the clustering was actually performed), 'log2FC' (log2 fold
  change of the fitted curve relative to `reference.time`, which
  preserves the real amplitude of the response), 'counts' (the fitted
  log2 values as they are: absolute abundances, hence the clusters will
  overlap vertically). Aliases are accepted ('fc', 'foldchange', 'log2',
  'z', ...). Default: `"zscore"`.

- reference.time:

  Numeric value indicating the timepoint used as baseline when `values`
  is 'log2FC'. Default: `NULL` (the earliest timepoint).

- free.y:

  Logic value indicating whether each facet should have its own y-axis.
  Default: `NULL`, meaning `TRUE` when `values` is 'counts' and `FALSE`
  otherwise.

- line.color:

  String indicating a single color for the individual protein lines.
  When provided, it replaces the membership gradient. Default: `NULL`
  (the lines are colored by membership).

- membership.palette:

  Vector of colors used for the membership gradient, ignored when
  `line.color` is provided. Default:
  `c("#3B4CC0", "#7B9FF9", "#EDD1C2", "#E36C55", "#B40426")`.

- centroid.color:

  String indicating the color of the trend line, that is, of the cluster
  centroid. Default: `"black"`.

- centroid.size:

  Numeric value indicating the thickness of the trend line. Default:
  `1`.

- line.alpha:

  Numeric value indicating the transparency of the individual protein
  lines. Default: `0.4`.

- log.x:

  Logic value indicating whether the x-axis should use a log10(time + 1)
  scale. Default: `FALSE`.

- panel.border:

  Logic value indicating whether a border should be drawn around each
  panel. Default: `TRUE`.

- ncol:

  Numeric value indicating the number of columns of the facet grid.
  Default: `NULL` (automatic).

## Value

A plot of class ggplot2.

## See also

[`analyze.timecourse`](analyze.timecourse.md),
[`timecourse.protein.plot`](timecourse.protein.plot.md)

## Author

Sebastian Gregoricchio
