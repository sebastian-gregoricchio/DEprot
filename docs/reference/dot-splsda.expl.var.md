# .splsda.expl.var

Internal. Extracts the proportion of variance explained by each
component, for both the protein block (X) and the class block (Y).

## Usage

``` r
.splsda.expl.var(model, ncomp)
```

## Arguments

- model:

  A mixOmics model of class `mixo_splsda` or `mixo_plsda`.

- ncomp:

  Number of components.

## Value

A data.frame with one row per component.
