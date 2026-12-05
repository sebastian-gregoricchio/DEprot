# .build.msnset

Internal helper building an `MSnSet`. Since this class holds a single
expression matrix, only the primary assay is exported.

## Usage

``` r
.build.msnset(
  assay.list,
  row.data,
  col.data,
  obj.metadata,
  install.missing = "ask",
  verbose = TRUE
)
```

## Arguments

- assay.list:

  Named list of matrices sharing the same dimnames.

- row.data:

  A data.frame.

- col.data:

  A data.frame.

- obj.metadata:

  A named list.

- install.missing:

  One among `"ask"`, `"always"`, `"never"`.

- verbose:

  Logical.

## Value

An `MSnSet` object.
