# .read.fragpipe

Internal reader for FragPipe `combined_protein.tsv` /
`combined_peptide.tsv`.

## Usage

``` r
.read.fragpipe(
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
