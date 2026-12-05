# .splsda.error.table

Internal. Reshapes the classification error rates returned by
[`mixOmics::perf`](https://rdrr.io/pkg/mixOmics/man/perf.html) into a
long table.

## Usage

``` r
.splsda.error.table(perf.result)
```

## Arguments

- perf.result:

  Output of
  [`mixOmics::perf`](https://rdrr.io/pkg/mixOmics/man/perf.html).

## Value

A data.frame with the columns `component`, `distance`, `metric` and
`error.rate`, or `NULL`.
