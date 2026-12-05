# .read.msstats.lfq

Internal reader for the protein-level output of
`MSstats::dataProcess()`.

## Usage

``` r
.read.msstats.lfq(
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
