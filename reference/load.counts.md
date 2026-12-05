# load.counts

Function used to generate a `DEprot` object starting from counts and
metadata. This function is deprecated use
[load.counts2](load.counts2.md) instead.

## Usage

``` r
load.counts(
  counts,
  metadata,
  log.base,
  imputation = NA,
  normalization.method = NA,
  column.id = "column.id",
  protein.info = NULL,
  protein.info.id.column = NULL
)
```

## Arguments

- counts:

  A data.frame or a matrix in which the rownames are the proteins and
  the columns the samples.

- metadata:

  A data.frame containing at least one column called `column.id` which
  corresponds to the colnames of `counts`. Any other column can be added
  and will correspond to a "feature"of each sample.

- log.base:

  Number indicating the base of the log used to transform the counts. If
  none transformation is applied, indicate the base `1`.

- imputation:

  A string indicating the imputation method used. If none, use the
  default value `NA`.

- normalization.method:

  String or list indicating the normalization method used. If none, use
  the default value `NA`.

- column.id:

  String indicating the name of the column to use as "column.id" from
  the metadata data.frame. This column must contain all the colnames of
  `counts`.

- protein.info:

  Optional `data.frame` (or `matrix`) with one row per protein and any
  number of annotation columns. The protein IDs must be provided as row
  names, in a column called `prot.id`, or in the column indicated by
  `protein.info.id.column`. Default: `NULL` (no annotation).

- protein.info.id.column:

  String indicating the name of the column of `protein.info` containing
  the protein IDs. If `NULL` (default), the row names are used.

## Value

A `DEprot` object (S4 vector).

## Author

Sebastian Gregoricchio

## Examples

``` r
# Raw counts
dpo <- load.counts(counts = DEprot::unimputed.counts,
                   metadata = DEprot::sample.config,
                   log.base = 2)
#> Warning: This fucntion is deprecated. Please use `load.counts2()` instead.
#> The counts matrix contained 295 rows with only NA values.
#> The latter have been removed from the matrix.

# Normalized counts
dpo <- load.counts(counts = DEprot::unimputed.counts,
                   metadata = DEprot::sample.config,
                   log.base = 2,
                   normalization.method = "MaxQuant automatic")
#> Warning: This fucntion is deprecated. Please use `load.counts2()` instead.
#> The counts matrix contained 295 rows with only NA values.
#> The latter have been removed from the matrix.

# Imputed counts
dpo <- load.counts(counts = DEprot::unimputed.counts,
                   metadata = DEprot::sample.config,
                   log.base = 2,
                   imputation = "missForest")
#> Warning: This fucntion is deprecated. Please use `load.counts2()` instead.
#> The counts matrix contained 295 rows with only NA values.
#> The latter have been removed from the matrix.


```
