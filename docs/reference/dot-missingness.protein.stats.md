# .missingness.protein.stats

Builds the per-protein missingness table.

## Usage

``` r
.missingness.protein.stats(
  mat.log2,
  cell.class,
  meta,
  group.column,
  percentage.missing
)
```

## Arguments

- mat.log2:

  Numeric matrix of log2 counts.

- cell.class:

  Character matrix from
  [.missingness.cell.classes](dot-missingness.cell.classes.md).

- meta:

  Metadata data.frame.

- group.column:

  String indicating the grouping column.

- percentage.missing:

  Numeric threshold (percentage).

## Value

A data.frame.
