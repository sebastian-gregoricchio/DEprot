# dropout.weights

Builds the matrix of masking weights used to choose which values are
hidden in the test dataset. Each column receives the curve estimated for
the set it belongs to, hence samples with different detection
sensitivity (an IgG control and an IP, for instance) are masked at
different rates and in different regions of the intensity range. The
cells that are already missing get a null weight: they cannot be masked
because there would be no measured value to compare the imputation with.

## Usage

``` r
.dropout.weights(test.counts, abundance, fits, column.sets, flat = FALSE)
```

## Arguments

- test.counts:

  Numeric matrix of the test dataset (proteins x samples).

- abundance:

  Numeric vector of the abundance proxy of the proteins of
  `test.counts`, in the same order.

- fits:

  Named list of dropout curves, as returned by
  [`.estimate.dropout`](dot-estimate.dropout.md).

- column.sets:

  Named list of column indexes, with the same names as `fits`.

- flat:

  Logical value, when `TRUE` all the measured cells receive the same
  weight (MCAR masking). Default: `FALSE`.

## Value

Numeric matrix with the same dimensions as `test.counts`.
