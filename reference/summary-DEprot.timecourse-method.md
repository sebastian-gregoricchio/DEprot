# DEprot.timecourse summary-method

DEprot.timecourse summary-method

## Usage

``` r
# S4 method for class 'DEprot.timecourse'
summary(object, ...)
```

## Arguments

- object:

  An object of class `DEprot.timecourse`.

- ...:

  Not used.

## Value

A data.frame summarizing each cluster: size, dominant shape, median
amplitude, median time to half-maximum, median peak time and best-ranked
protein. The clusters are returned sorted by their median t.half,
meaning in the order in which they respond.
