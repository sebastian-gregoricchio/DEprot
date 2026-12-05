# .cumulative.plot

Internal. Builds the barplot of the proportion of variance of each
ordination axis with the cumulative curve on top. This is the shared
body of [PC.cumulative.plot](PC.cumulative.plot.md) and
[PCoA.cumulative.plot](PCoA.cumulative.plot.md).

## Usage

``` r
.cumulative.plot(
  importance,
  axis.prefix = "PC",
  axis.title = "Principal Component (PC)",
  bar.color = "steelblue",
  line.color = "navyblue",
  title = NULL,
  broken.stick = FALSE,
  filter.positive = FALSE
)
```

## Arguments

- importance:

  importance/summary table of the ordination.

- axis.prefix:

  String indicating the prefix of the axes ('PC' or 'PCo').

- axis.title:

  String indicating the x-axis title.

- bar.color:

  String indicating the color of the bars.

- line.color:

  String indicating the color of the cumulative line and dots.

- title:

  String indicating the title of the plot (markdown supported), or
  `NULL`.

- broken.stick:

  Logical value indicating whether to add the broken-stick expectation
  as a dashed gray line. Requires a `Broken.stick` column in
  `importance`. Default: `FALSE`.

- filter.positive:

  Logical value indicating whether to keep only the axes with a positive
  eigenvalue. Requires a `Positive.eigenvalue` column in `importance`.
  Default: `FALSE`.

## Value

A ggplot object.
