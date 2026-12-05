# .collect.assays

Internal helper collecting the count matrices of a `DEprot` object and
aligning them on the proteins and samples of the primary assay, as
required by the Bioconductor classes.

## Usage

``` r
.collect.assays(
  DEprot.object,
  counts.type = "auto",
  assays = "all",
  verbose = TRUE
)
```

## Arguments

- DEprot.object:

  An object of class `DEprot` or `DEprot.analyses`.

- counts.type:

  String, `"auto"` or one among `"raw"`, `"normalized"`, `"randomized"`,
  `"imputed"`.

- assays:

  String `"all"` or a character vector of assay names.

- verbose:

  Logical.

## Value

A list with the elements `assays` (named list of matrices, primary one
first) and `reference` (string).
