# DEprot plot-method

DEprot plot-method

## Usage

``` r
# S4 method for class 'DEprot,ANY'
plot(x, y, ..., ncol = NULL, nrow = NULL)
```

## Arguments

- x:

  Object of class `DEprot`.

- y:

  Not used.

- ...:

  Further arguments passed to
  [`patchwork::wrap_plots()`](https://patchwork.data-imaginist.com/reference/wrap_plots.html)
  (e.g. `guides`, `widths`, `heights`, `design`). They must be named.

- ncol, nrow:

  The dimensions of the grid to create - if both are NULL (default) it
  will use the same logic as
  [`facet_wrap()`](https://ggplot2.tidyverse.org/reference/facet_wrap.html)
  to set the dimensions.
