# .lingoes.correction

Internal. Applies the Lingoes (1971) correction to a `dist` object, i.e.
`d_prime = sqrt(d^2 + 2*c)` for `i != j`, where `c` is the absolute
value of the most negative eigenvalue of the Gower-centered matrix. This
makes the dissimilarities euclidean-embeddable.

## Usage

``` r
.lingoes.correction(d)
```

## Arguments

- d:

  An object of class `dist`.

## Value

An object of class `dist`.
