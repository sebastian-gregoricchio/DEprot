# .splsda.auc

Internal. Reshapes the cross-validated AUC returned by
[`mixOmics::perf`](https://rdrr.io/pkg/mixOmics/man/perf.html) into a
long table.

## Usage

``` r
.splsda.auc(perf.result)
```

## Arguments

- perf.result:

  Output of
  [`mixOmics::perf`](https://rdrr.io/pkg/mixOmics/man/perf.html).

## Value

A data.frame with the columns `component`, `comparison`, `AUC` and
`AUC.sd`, or `NULL`.
