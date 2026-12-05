# DEprot.analyses plot-method

DEprot.analyses plot-method

## Usage

``` r
# S4 method for class 'DEprot.analyses,ANY'
plot(
  x,
  y,
  ...,
  plot.type = "volcano",
  label.top.n = NULL,
  ncol = NULL,
  nrow = NULL
)
```

## Arguments

- x:

  Object of class `DEprot.analyses`

- y:

  Not used.

- ...:

  Further arguments passed to
  [`patchwork::wrap_plots()`](https://patchwork.data-imaginist.com/reference/wrap_plots.html)
  (e.g. `guides`, `widths`, `heights`, `design`). They must be named,
  and they are used only when several contrasts are assembled.

- plot.type:

  String indicating which plots need to be summarized: 'volcano', 'MA',
  'correlation', 'PCA'. Default: `"volcano"`.

- label.top.n:

  Single integer value (or `NULL`) indicating the number of top
  differentially expressed proteins to label automatically. Differential
  proteins (up- or down-regulated) are ranked by
  `-log10(padj) * abs(log2FC)` and the top `N` are labeled; if fewer
  than `N` differential proteins are available, all of them are labeled.
  When `use.uncorrected.pvalue = TRUE`, the uncorrected p-value is used
  in the ranking instead of the adjusted one. Any IDs provided through
  `dot.labels` are added to the automatically selected ones, and
  `labels.in.boxes` together with the other label aesthetics apply to
  them as well. Default: `NULL` (no automatic labels).

- ncol, nrow:

  The dimensions of the grid to create - if both are NULL (default) it
  will use the same logic as
  [`facet_wrap()`](https://ggplot2.tidyverse.org/reference/facet_wrap.html)
  to set the dimensions.
