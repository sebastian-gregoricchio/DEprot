# .read.maxquant

Internal reader for MaxQuant `proteinGroups.txt`.

## Usage

``` r
.read.maxquant(
  tb,
  quantity,
  protein.id,
  remove.contaminants,
  contaminant.pattern,
  verbose
)
```

## Arguments

- tb:

  A data.frame.

- quantity:

  String or `"auto"`.

- protein.id:

  String or `"auto"`.

- remove.contaminants:

  Logical.

- contaminant.pattern:

  String or NULL.

- verbose:

  Logical.

## Value

A list.
