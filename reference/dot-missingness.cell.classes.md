# .missingness.cell.classes

Classifies each cell of the counts matrix as 'detected', 'MNAR' or
'MCAR' following the `DEprot` double-imputation logic (group-wise
missingness threshold).

## Usage

``` r
.missingness.cell.classes(mat, meta, group.column, percentage.missing)
```

## Arguments

- mat:

  Numeric matrix of counts.

- meta:

  Metadata data.frame.

- group.column:

  String indicating the grouping column.

- percentage.missing:

  Numeric threshold (percentage).

## Value

A character matrix with the same dimensions of `mat`.
