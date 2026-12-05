# .read.msstats.tmt

Internal reader for the protein-level output of
`MSstatsTMT::proteinSummarization()`.

## Usage

``` r
.read.msstats.tmt(
  tb,
  protein.id,
  sample.id,
  sample.sep,
  annotation.columns,
  column.id,
  log.base
)
```

## Arguments

- tb:

  A data.frame.

- protein.id:

  String or `"auto"`.

- sample.id:

  Character vector or `"auto"`.

- sample.sep:

  String.

- annotation.columns:

  Character vector or `"auto"`.

- column.id:

  String.

- log.base:

  Numeric.

## Value

A list.
