# .wide.to.matrix

Internal helper extracting a proteins-by-samples matrix from an already
wide report (DIA-NN matrices, MaxQuant proteinGroups, FragPipe
combined_protein, Spectronaut pivot, ...).

## Usage

``` r
.wide.to.matrix(df, id.col, quant.cols)
```

## Arguments

- df:

  A data.frame.

- id.col:

  String, column holding the protein/feature ID.

- quant.cols:

  Named character vector: values are the intensity columns in `df`,
  names are the sample names to use in the output.

## Value

A numeric matrix.
