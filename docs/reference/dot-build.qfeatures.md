# .build.qfeatures

Internal helper building a `QFeatures` object containing a single,
protein-level assay set.

## Usage

``` r
.build.qfeatures(
  assay.list,
  row.data,
  col.data,
  obj.metadata,
  assay.name = "proteins",
  install.missing = "ask"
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

- assay.name:

  String, name of the assay set.

- install.missing:

  One among `"ask"`, `"always"`, `"never"`.

## Value

A `QFeatures` object.
