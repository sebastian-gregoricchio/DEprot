# .filter.long.report

Internal helper applying q-value and contaminant filters to a long
report.

## Usage

``` r
.filter.long.report(
  tb,
  id.col,
  precursor.q.col = NA,
  protein.q.col = NA,
  q.value = 0.01,
  pg.q.value = 0.01,
  remove.contaminants = TRUE,
  contaminant.pattern = NULL,
  verbose = TRUE
)
```

## Arguments

- tb:

  A data.frame.

- id.col:

  String, protein ID column.

- precursor.q.col:

  String (or NA), column of the precursor q-values.

- protein.q.col:

  String (or NA), column of the protein-group q-values.

- q.value:

  Numeric or NULL.

- pg.q.value:

  Numeric or NULL.

- remove.contaminants:

  Logical.

- contaminant.pattern:

  String or NULL.

- verbose:

  Logical.

## Value

A data.frame.
