# .build.col.annotation

Internal helper assembling the column annotation (sample metadata) of
the exported object, reordered to match the columns of the primary
assay.

## Usage

``` r
.build.col.annotation(DEprot.object, samples)
```

## Arguments

- DEprot.object:

  An object of class `DEprot` or `DEprot.analyses`.

- samples:

  Character vector of sample names (colnames of the primary assay).

## Value

A data.frame with `length(samples)` rows.
