# .splsda.contribution

Internal. Assigns each protein to the class showing its highest median
intensity. This is the same rule applied by
[`mixOmics::plotLoadings`](https://rdrr.io/pkg/mixOmics/man/plotLoadings.html)
and it is what makes a loading readable: a coefficient alone says how
much a protein weighs on a component, not in which group it is high.

## Usage

``` r
.splsda.contribution(mat, Y, proteins)
```

## Arguments

- mat:

  Counts matrix used for the model (proteins x samples, log2).

- Y:

  Factor of the classes, aligned to the columns of `mat`.

- proteins:

  Character vector of the proteins to annotate.

## Value

A character vector of class names, one per protein.
