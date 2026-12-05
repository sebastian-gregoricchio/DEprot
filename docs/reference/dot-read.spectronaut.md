# .read.spectronaut

Internal reader for long-format Spectronaut reports.

## Usage

``` r
.read.spectronaut(
  tb,
  quantity,
  protein.id,
  sample.id,
  summarization,
  q.value,
  pg.q.value,
  remove.contaminants,
  contaminant.pattern,
  install.missing,
  verbose
)
```

## Arguments

- tb:

  A data.frame.

- quantity:

  String or `"auto"`.

- protein.id:

  String or `"auto"`.

- sample.id:

  String or `"auto"`.

- summarization:

  One among `"maxlfq"`, `"sum"`, `"median"`, `"none"`.

- q.value:

  Numeric or NULL.

- pg.q.value:

  Numeric or NULL.

- remove.contaminants:

  Logical.

- contaminant.pattern:

  String or NULL.

- install.missing:

  One among `"ask"`, `"always"`, `"never"`.

- verbose:

  Logical.

## Value

A list.
