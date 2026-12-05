# .finalize.import

Internal helper shared by [import.external](import.external.md) and
[import.msstats](import.msstats.md): cleans the sample names, reconciles
the counts with the metadata, resolves the `data.type` and builds the
`DEprot` object through [load.counts2](load.counts2.md).

## Usage

``` r
.finalize.import(
  imported,
  metadata = NULL,
  column.id = "column.id",
  data.type = "auto",
  log.base = NULL,
  clean.sample.names = TRUE,
  subset.to.metadata = TRUE,
  verbose = TRUE
)
```

## Arguments

- imported:

  List returned by one of the internal readers, with the elements
  `counts`, `log.base`, `data.type`, `normalization.method`,
  `imputation.method`, `quantity`, `feature` and (optionally)
  `annotation`.

- metadata:

  A data.frame, a path to a table, or `NULL`.

- column.id:

  String indicating the metadata column matching the sample names.

- data.type:

  String, `"auto"` or one of the `load.counts2` types.

- log.base:

  Numeric or `NULL`: when provided it overrides the value proposed by
  the reader.

- clean.sample.names:

  Logical.

- subset.to.metadata:

  Logical.

- verbose:

  Logical.

## Value

A `DEprot` object.
