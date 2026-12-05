# GSEA.plot

Function to plot GSEA results (see
[clusterprofiler](https://bioconductor.org/packages/release/bioc/html/clusterProfiler.html)).

## Usage

``` r
GSEA.plot(
  gsea.results,
  geneset.id = NULL,
  enrichment.geom = "line",
  enrichment.color = "green",
  enrichment.geom.size = 1,
  enrichment.plot.zero.line = TRUE,
  enrichment.zero.line.color = "gray",
  enrichment.zero.line.width = 0.5,
  enrichment.annotations.vjust.offset = 0,
  geneset.segments.width = 0.3,
  geneset.segments.color = "black",
  add.condition.labels = TRUE,
  condition.label.positive = NULL,
  condition.label.negative = NULL,
  rank.max.color = "indianred",
  ranking.color = "gray",
  gradient.colors = c("Reds", "Blues"),
  title.position = "center",
  title = NA,
  image.file.name = NULL,
  image.width = 7,
  image.height = 5,
  return.all.objects = FALSE
)
```

## Arguments

- gsea.results:

  Object of class `DEprot.enrichResult`, generated using
  [geneset.enrichment](geneset.enrichment.md), or `gseaResult`, generate
  by
  [clusterprofiler](https://bioconductor.org/packages/release/bioc/html/clusterProfiler.html).

- geneset.id:

  Numeric value or a string identifying the Nth geneSet (numeric) or a
  specific id (string) if geneSet in the result table. Default value:
  `NULL`, which returns the ordered list of available geneSets.

- enrichment.geom:

  String indicating the type of graph to use to plot the enrichment
  scores. Possible options: 'line', 'lines', 'dot', 'dots', 'point',
  'points' (case insensitive). Default: `'line'`.

- enrichment.color:

  String indicating any R-supported color to be used for the enrichment
  score plot. Default: `'green'`.

- enrichment.geom.size:

  Numeric value indicating the size of the line, or dots, used in the
  enrichment score plot. Default: `1`.

- enrichment.plot.zero.line:

  Logical value to indicated whether to plot an horizontal line at 0 in
  the enrichment score plot. Default: `TRUE`.

- enrichment.zero.line.color:

  String indicating any R-supported color to be used for the 0-line in
  the enrichment score plot (active when
  `enrichment.plot.zero.line = TRUE`). Default: `'gray'`.

- enrichment.zero.line.width:

  Numeric value indicating the line width of the 0-line in the
  enrichment score plot (active when
  `enrichment.plot.zero.line = TRUE`). Default: `0.5`.

- enrichment.annotations.vjust.offset:

  Numeric value to add to the vjust (vertical positioning) of the
  enrichment plot annotations (P, Padj, q, NES, set size). Positive
  values will shift-down the annotations. Default: `0` (base line).

- geneset.segments.width:

  Numeric value indicating the line width of the geneSet vertical
  segments. Default: `0.3`.

- geneset.segments.color:

  String indicating any R-supported color to be used for the geneSet
  segments. Default: `'black'`.

- add.condition.labels:

  Logic value indicating whether the labels of the conditions compared
  should be plotted. Ignored if the object is not of class
  `DEprot.enrichResult`. Default: `TRUE`.

- condition.label.positive:

  String indicating the label to use for the condition showing a
  positive ranking score (left side of the plot). Ignored if
  `add.condition.labels = FALSE`. Default: `NULL`, none or automatic.

- condition.label.negative:

  String indicating the label to use for the condition showing a
  negative ranking score (right side of the plot). Ignored if
  `add.condition.labels = FALSE`. Default: `NULL`, none or automatic.

- rank.max.color:

  String indicating any R-supported color to be used for the max rank
  dotted lines and annotation. Default: `'indianred'`.

- ranking.color:

  String indicating any R-supported color to be used for the ranked list
  plot (histogram). Default: `'gray'`.

- gradient.colors:

  Two-values string vector indicating the shadows of palettes to use for
  the geneset gradient. Possible values: 'Blues', 'Greens', 'Greys',
  'Oranges', 'Purples', 'Reds'. Default: `c('Reds', 'Blues')`.

- title.position:

  String indicating the position of the title: 'left', 'center',
  'right'. Default: `'center'`.

- title:

  String indicating the title to use. Default: `NA`, this will
  automatically use the geneset name chosen. Use `NULL` to do not plot
  the title.

- image.file.name:

  String indicating the full path for the export of a pdf file of the
  combined plot. Default: `NULL`, no plot will be exported.

- image.width:

  Numeric value to indicate the width (in inches) to use for the
  exported pdf file. Active only when `image.file.name` is not `NULL`.
  Default: `7`.

- image.height:

  Numeric value to indicate the height (in inches) t use for the
  exported pdf file. Active only when `image.file.name` is not `NULL`.
  Default: `5`.

- return.all.objects:

  Logical value to indicate whether the function should return only the
  combined plot (ggplot object), or all the different panels and the
  combined plot in a list. Default: `FALSE` (only combined plot).

## Value

Either a ggplot-object with the final combined plot, or a list with the
three panels separated and the combined plot:
`list(enrichment.panel, geneset.panel, rank.panel, combined.plot)`.

## See also

The internal function `gsInfo` is derived from the package
[enrichplot::gsInfo](https://github.com/YuLab-SMU/enrichplot/blob/bf86dcdc74316c7ee8d9e7f5fcac7e88392204e6/R/gseaplot.R#L86).

## Author

Sebastian Gregoricchio

## Examples

``` r
# \donttest{
GSEA.plot(gsea.results = DEprot::test.toolbox$gsea.results, geneset.id = 1)
#> Warning: In `margin()`, the argument `t` should have length 1, not length 4.
#> ℹ Argument get(s) truncated to length 1.
#> Warning: In `margin()`, the argument `t` should have length 1, not length 4.
#> ℹ Argument get(s) truncated to length 1.
#> Warning: In `margin()`, the argument `t` should have length 1, not length 4.
#> ℹ Argument get(s) truncated to length 1.
#> Warning: In `margin()`, the argument `t` should have length 1, not length 4.
#> ℹ Argument get(s) truncated to length 1.
#> Warning: Removed 2 rows containing missing values or values outside the scale range
#> (`geom_bar()`).

# }

```
