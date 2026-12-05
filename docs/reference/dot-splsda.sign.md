# .splsda.sign

Internal. Computes the sign to apply to each component so that the
reference class always sits on the positive side.

## Usage

``` r
.splsda.sign(variates, Y, reference.group)
```

## Arguments

- variates:

  Matrix of the sample scores (samples x components).

- Y:

  Factor of the classes.

- reference.group:

  String indicating the class placed on the positive side.

## Value

A numeric vector of 1 and -1, one value per component.
