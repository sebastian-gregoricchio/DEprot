# .read.spectronaut.pivot

Internal reader for Spectronaut pivot exports, i.e. one column per run
named `"[1] sample.raw.PG.Quantity"`.

## Usage

``` r
.read.spectronaut.pivot(
  tb,
  quantity,
  protein.id,
  remove.contaminants,
  contaminant.pattern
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

## Value

A list.
