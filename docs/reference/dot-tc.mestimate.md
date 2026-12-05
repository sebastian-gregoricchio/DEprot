# .tc.mestimate

Estimates the fuzzifier `m` of the c-means algorithm from the size and
the dimensionality of the data. The classical default (m = 2) makes the
memberships of high-dimensional data converge towards 1/k, collapsing
all the clusters onto the global centroid; this empirical relation keeps
the partition informative.

## Usage

``` r
.tc.mestimate(n, d)
```

## Arguments

- n:

  Numeric value indicating the number of objects (proteins) clustered.

- d:

  Numeric value indicating the number of dimensions (timepoints).

## Value

A numeric value, the estimated fuzzifier.

## References

Schwämmle V. & Jensen O.N. (2010). A simple and fast method to determine
the parameters for fuzzy c-means cluster analysis. *Bioinformatics*,
**26**(22), 2841-2848.
[doi:10.1093/bioinformatics/btq534](https://doi.org/10.1093/bioinformatics/btq534)
