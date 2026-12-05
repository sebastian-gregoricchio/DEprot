# .splsda.loadings

Internal. Reshapes the loading matrix of a mixOmics model into a long
table, applying the sign correction and annotating the class in which
each protein is the highest.

## Usage

``` r
.splsda.loadings(model, ncomp, signs, mat, Y, sparse = TRUE)
```

## Arguments

- model:

  A mixOmics model of class `mixo_splsda` or `mixo_plsda`.

- ncomp:

  Number of components.

- signs:

  Numeric vector of the sign corrections, one per component.

- mat:

  Counts matrix used for the model (proteins x samples, log2).

- Y:

  Factor of the classes.

- sparse:

  Logical value indicating whether the model is sparse (only the
  selected proteins are annotated).

## Value

A data.frame with the columns `prot.id`, `component`, `loading`,
`abs.loading`, `selected` and `contrib.group`.
