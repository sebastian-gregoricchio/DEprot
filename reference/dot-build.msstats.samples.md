# .build.msstats.samples

Internal helper building the sample identifier and the annotation table
shared by the label-free and the TMT readers.

## Usage

``` r
.build.msstats.samples(
  tb,
  sample.id,
  default.id,
  sample.sep,
  annotation.columns,
  default.annotation,
  column.id
)
```

## Arguments

- tb:

  A data.frame.

- sample.id:

  Character vector or `"auto"`.

- default.id:

  Character vector of the columns to use when `sample.id = "auto"`.

- sample.sep:

  String separating the pasted components.

- annotation.columns:

  Character vector or `"auto"`.

- default.annotation:

  Character vector of the candidate annotation columns.

- column.id:

  String, name of the sample column in the output annotation table.

## Value

A list with the modified table (column `.sample.id`) and the annotation
data.frame.
