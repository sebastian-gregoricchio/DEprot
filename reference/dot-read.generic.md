# .read.generic

Internal reader for any wide table, when the user provides the ID and
quantity columns.

## Usage

``` r
.read.generic(tb, id.column, sample.columns)
```

## Arguments

- tb:

  A data.frame.

- id.column:

  String, protein ID column.

- sample.columns:

  Character vector (optionally named) of the intensity columns.

## Value

A list.
