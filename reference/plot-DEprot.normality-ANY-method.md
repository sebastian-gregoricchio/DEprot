# DEprot.normality plot-method

DEprot.normality plot-method

## Usage

``` r
# S4 method for class 'DEprot.normality,ANY'
plot(x, y, ..., n.samples = NULL)
```

## Arguments

- x:

  Object of class `DEprot.normality`

- y:

  Not used.

- ...:

  Further arguments passed to
  [`patchwork::wrap_plots()`](https://patchwork.data-imaginist.com/reference/wrap_plots.html)
  (e.g. `guides`, `widths`, `heights`, `design`). They must be named,
  and they are used only when several contrasts are assembled.

- n.samples:

  NUmber of samples to display (in order by metadata table). Default:
  `NULL` (all samples are shown).
