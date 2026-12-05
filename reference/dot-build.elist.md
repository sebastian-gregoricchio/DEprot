# .build.elist

Internal helper building a `limma::EList`. Since this class holds a
single expression matrix, only the primary assay is exported.

## Usage

``` r
.build.elist(assay.list, row.data, col.data, verbose = TRUE)
```

## Arguments

- assay.list:

  Named list of matrices sharing the same dimnames.

- row.data:

  A data.frame.

- col.data:

  A data.frame.

- verbose:

  Logical.

## Value

An `EList` object.
