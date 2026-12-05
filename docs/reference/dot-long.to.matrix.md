# .long.to.matrix

Internal helper pivoting a long table (id / sample / quantity) into a
proteins-by-samples numeric matrix. Duplicated id-sample pairs are
aggregated with `FUN`. Zeros are converted to `NA`.

## Usage

``` r
.long.to.matrix(
  df,
  id.col,
  sample.col,
  quantity.col,
  FUN = function(x) {
     sum(x, na.rm = TRUE)
 },
  zero.to.na = TRUE
)
```

## Arguments

- df:

  A data.frame.

- id.col:

  String, column holding the protein/feature ID.

- sample.col:

  String, column holding the run/sample ID.

- quantity.col:

  String, column holding the intensity.

- FUN:

  Function used to aggregate duplicated entries. Default: sum ignoring
  NAs.

- zero.to.na:

  Logical, whether zeros must be converted to `NA`. `TRUE` (default) is
  correct for linear intensities, where a zero means "not measured". Set
  it to `FALSE` for already log-transformed values, where zero is a
  legitimate abundance.

## Value

A numeric matrix.
