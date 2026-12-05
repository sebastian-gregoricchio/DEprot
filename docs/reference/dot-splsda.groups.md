# .splsda.groups

Internal. Builds and validates the class vector used as response of the
sPLS-DA.

## Usage

``` r
.splsda.groups(metadata, group.column, reference.group = NULL)
```

## Arguments

- metadata:

  data.frame of the metadata of the samples analyzed.

- group.column:

  String indicating the metadata column holding the classes.

- reference.group:

  String indicating the class used to orient the components, or `NULL`.

## Value

A list with the elements `Y` (factor) and `reference.group`.
