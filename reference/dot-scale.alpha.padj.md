# .scale.alpha.padj

Internal. Builds the ggplot2 transparency scale used to display the
adjusted p-values. The transparency is mapped on the `-log10` of the
adjusted p-value, hence the breaks are spaced logarithmically and the
most opaque bars correspond to the most significant genesets, but the
labels of the legend show the p-values themselves and not their
logarithm.

## Usage

``` r
.scale.alpha.padj(
  padj,
  alpha.range = c(0.3, 1),
  name = "P~adj~",
  max.breaks = 5
)
```

## Arguments

- padj:

  Numeric vector of the adjusted p-values displayed, used to define the
  breaks.

- alpha.range:

  Numeric vector of length 2 indicating minimum and maximum value for
  the transparency. Default: `c(0.3, 1)`.

- name:

  String indicating the title of the legend. Markdown is supported as
  long as the theme of the plot defines
  `legend.title = ggtext::element_markdown()`. Default: `"P~adj~"`.

- max.breaks:

  Numeric value indicating the maximum number of breaks displayed in the
  legend. Default: `5`.

## Value

A ggplot2 continuous alpha scale, to be combined with an
`aes(alpha = -log10(p.adjust))` mapping.
