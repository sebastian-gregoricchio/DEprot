# .PCoA.axis.loadings

Internal. Computes the a-posteriori projection of the proteins onto the
principal coordinates, as the correlation between each protein profile
and each axis.

## Usage

``` r
.PCoA.axis.loadings(DEprot.object, which.data, coordinates, verbose = TRUE)
```

## Arguments

- DEprot.object:

  An object of class `DEprot` or `DEprot.analyses`.

- which.data:

  String indicating the count type to use.

- coordinates:

  data.frame of the principal coordinates (samples as rows).

- verbose:

  Logical value indicating whether messages should be printed.

## Value

A data.frame of protein-vs-axis correlations.
