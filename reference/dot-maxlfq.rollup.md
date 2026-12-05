# .maxlfq.rollup

Internal helper performing the MaxLFQ protein summarization of a
long-format report through the optional package `iq`.

## Usage

``` r
.maxlfq.rollup(
  tb,
  primary.id,
  secondary.id,
  sample.col,
  quantity.col,
  median.normalization = FALSE,
  install.missing = "ask",
  verbose = TRUE
)
```

## Arguments

- tb:

  A data.frame in long format.

- primary.id:

  String, protein-group column.

- secondary.id:

  Character vector of the columns defining a precursor/fragment.

- sample.col:

  String, run/sample column.

- quantity.col:

  String, intensity column.

- median.normalization:

  Logical, whether `iq` should median-normalize. Default `FALSE`.

- install.missing:

  One among `"ask"`, `"always"`, `"never"`.

- verbose:

  Logical.

## Value

A numeric matrix of log2 estimates (proteins x samples).
