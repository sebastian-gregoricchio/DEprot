# .read.table.any

Internal reader dispatching on the file extension: delimited text is
read with
[`data.table::fread`](https://rdrr.io/pkg/data.table/man/fread.html),
parquet with `nanoparquet` (or `arrow` if already installed).

## Usage

``` r
.read.table.any(file, install.missing = "ask")
```

## Arguments

- file:

  String, path to the file.

- install.missing:

  One among `"ask"`, `"always"`, `"never"`.

## Value

A `data.frame`.
