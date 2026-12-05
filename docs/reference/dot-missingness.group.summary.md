# .missingness.group.summary

Summarizes the missing values per group of replicates.

## Usage

``` r
.missingness.group.summary(
  cell.class,
  missing.matrix,
  meta,
  group.column,
  groups
)
```

## Arguments

- cell.class:

  Character matrix from
  [.missingness.cell.classes](dot-missingness.cell.classes.md).

- missing.matrix:

  Logical matrix of missing values.

- meta:

  Metadata data.frame.

- group.column:

  String indicating the grouping column.

- groups:

  Vector of group names.

## Value

A data.frame.
