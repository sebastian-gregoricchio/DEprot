# .build.export.metadata

Internal helper collecting the experimental parameters that have no
equivalent in the destination classes, stored in the metadata list of
the exported object.

## Usage

``` r
.build.export.metadata(DEprot.object, keep.object = FALSE)
```

## Arguments

- DEprot.object:

  An object of class `DEprot` or `DEprot.analyses`.

- keep.object:

  Logical, whether the original object should be stored as well.

## Value

A named list.
