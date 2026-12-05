# .read.proteome.discoverer

Internal reader for Proteome Discoverer protein-level exports
(R-friendly headers recommended).

## Usage

``` r
.read.proteome.discoverer(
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
