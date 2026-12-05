# Example of metadata table

Dummy table for metadata corresponding to the sample configuration of
[unimputed.counts](unimputed.counts.md).

## Usage

``` r
data("sample.config")
```

## Format

A data frame with 12 rows and 6 columns:

- `column.id`:

  IDs of columns in the 'unimputed.counts'

- `sample.id`:

  Actual IDs of the samples

- `cell`:

  cell line ID

- `condition`:

  Culture and treatment conditions

- `combined.id`:

  ID combining cell and condition columns

- `replicate`:

  biological replicate ID

## Source

Simulated data

## Author

Sebastian Gregoricchio
