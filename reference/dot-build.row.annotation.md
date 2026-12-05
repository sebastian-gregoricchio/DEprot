# .build.row.annotation

Internal helper assembling the row annotation of the exported object
from the `protein.info` slot and, when available, from the differential
results.

## Usage

``` r
.build.row.annotation(
  DEprot.object,
  features,
  add.protein.info = TRUE,
  add.results = TRUE,
  contrast.subset = NULL,
  verbose = TRUE
)
```

## Arguments

- DEprot.object:

  An object of class `DEprot` or `DEprot.analyses`.

- features:

  Character vector of protein IDs (rownames of the primary assay).

- add.protein.info:

  Logical.

- add.results:

  Logical.

- contrast.subset:

  Numeric vector or NULL.

- verbose:

  Logical.

## Value

A data.frame with `length(features)` rows.
