# .splsda.stability

Internal. Collects the selection frequency of each protein across the
cross-validation folds. A protein selected in every fold is a robust
marker; one selected in a third of them is an artifact of the particular
split.

## Usage

``` r
.splsda.stability(perf.result, ncomp)
```

## Arguments

- perf.result:

  Output of
  [`mixOmics::perf`](https://rdrr.io/pkg/mixOmics/man/perf.html).

- ncomp:

  Number of components.

## Value

A data.frame with the columns `prot.id`, `component` and `frequency`, or
`NULL`.
