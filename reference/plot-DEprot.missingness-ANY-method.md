# DEprot.missingness plot-method

DEprot.missingness plot-method

## Usage

``` r
# S4 method for class 'DEprot.missingness,ANY'
plot(
  x,
  y,
  ...,
  plot.type = "summary",
  contrast = NULL,
  ncol = NULL,
  nrow = NULL
)
```

## Arguments

- x:

  Object of class `DEprot.missingness`.

- y:

  Not used.

- ...:

  Further arguments passed to
  [`patchwork::wrap_plots()`](https://patchwork.data-imaginist.com/reference/wrap_plots.html)
  (e.g. `guides`, `widths`, `heights`, `design`). They must be named,
  and they are used only when several contrasts are assembled.

- plot.type:

  String indicating which plot(s) should be returned: 'summary'
  (default, combination of the four main diagnostics), 'density',
  'dropout', 'heatmap', 'samples', 'frequency', 'classes', 'similarity',
  'upset', 'contrasts', 'all'.

- contrast:

  Index or name of a contrast (only when `plot.type = "contrasts"`).
  Default: `NULL` (all contrasts).

- ncol, nrow:

  The dimensions of the grid to create - if both are NULL (default) it
  will use the same logic as
  [`facet_wrap()`](https://ggplot2.tidyverse.org/reference/facet_wrap.html)
  to set the dimensions.
