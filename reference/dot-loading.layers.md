# .loading.layers

Internal. Builds the ggplot layers (arrows and labels) used by the
biplots.

## Usage

``` r
.loading.layers(
  loadings.top,
  loading.color = "turquoise4",
  loading.arrow.size = 0.6,
  loading.label.size = 3,
  loading.alpha = 0.7
)
```

## Arguments

- loadings.top:

  data.frame of the top loadings, as returned by
  [.scale.loadings](dot-scale.loadings.md).

- loading.color:

  String indicating the color of the arrows and labels.

- loading.arrow.size:

  Numeric value indicating the linewidth of the arrows.

- loading.label.size:

  Numeric value indicating the font size of the labels.

- loading.alpha:

  Numeric value (0-1) indicating the transparency of arrows and labels.

## Value

A list of ggplot layers.
