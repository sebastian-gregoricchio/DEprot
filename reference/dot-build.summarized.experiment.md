# .build.summarized.experiment

Internal helper building a `SummarizedExperiment` from the collected
assays and annotations.

## Usage

``` r
.build.summarized.experiment(
  assay.list,
  row.data,
  col.data,
  obj.metadata,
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

- install.missing:

  One among `"ask"`, `"always"`, `"never"`.

## Value

A `SummarizedExperiment` object.
