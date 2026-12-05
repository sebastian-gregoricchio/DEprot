# .read.diann.matrix

Internal reader for the DIA-NN `*_matrix.tsv` files (pg_matrix,
gg_matrix, pr_matrix, unique_genes_matrix).

## Usage

``` r
.read.diann.matrix(tb, protein.id, remove.contaminants, contaminant.pattern)
```

## Arguments

- tb:

  A data.frame.

- protein.id:

  String or `"auto"`.

- remove.contaminants:

  Logical.

- contaminant.pattern:

  String or NULL.

## Value

A list.
