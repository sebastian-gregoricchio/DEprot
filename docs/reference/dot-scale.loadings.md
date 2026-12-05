# .scale.loadings

Internal. Ranks the variables by their euclidean distance from the
origin in the selected 2D plane and rescales them so that the arrows fit
visually within the range of the sample scores. Shared by
[PC.biplot.plot](PC.biplot.plot.md) and
[PCoA.biplot.plot](PCoA.biplot.plot.md).

## Usage

``` r
.scale.loadings(
  loadings.df,
  scores.x,
  scores.y,
  n.loadings = 10,
  loading.scale = 0.8
)
```

## Arguments

- loadings.df:

  data.frame with at least the columns `variable`, `loading.x`,
  `loading.y`.

- scores.x:

  Numeric vector of the sample scores displayed on the x-axis.

- scores.y:

  Numeric vector of the sample scores displayed on the y-axis.

- n.loadings:

  Integer indicating the number of top variables to retain.

- loading.scale:

  Numeric multiplier to manually adjust the length of the arrows.

## Value

A list with the elements `loadings` (the full, scaled and ranked table),
`top` (the top `n.loadings` rows) and `scale.factor`.
