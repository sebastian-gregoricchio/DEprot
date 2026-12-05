# .missingness.render.check

Verifies that a plot can effectively be drawn. Some plots (in particular
the ones built by `ComplexUpset`) are evaluated only at printing time,
therefore a package-version incompatibility would raise an error when
the user prints the object rather than when the object is generated. The
plot is drawn on a null device and, if the rendering fails, `NULL` is
returned instead of a broken plot.

## Usage

``` r
.missingness.render.check(plot, plot.name = "plot")
```

## Arguments

- plot:

  A ggplot/patchwork object (or `NULL`).

- plot.name:

  String used in the warning message. Default: `"plot"`.

## Value

The input plot if it can be rendered, `NULL` otherwise.
