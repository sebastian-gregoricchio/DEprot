# sample.idx

Wrapper of `sample` that returns an empty vector instead of an error
when there is nothing to draw, and that does not interpret a single
value as the upper limit of a sequence.

## Usage

``` r
.sample.idx(x, size, prob = NULL)
```

## Arguments

- x:

  Vector of indexes to sample from.

- size:

  Number of elements to draw.

- prob:

  Vector of weights, of the same length as `x`. Default: `NULL`,
  uniform.

## Value

Vector of indexes, of length lower than or equal to `size`.
