# .tc.get.counts

Extracts the requested counts table from a DEprot object, accepting the
same aliases used elsewhere in the package.

## Usage

``` r
.tc.get.counts(DEprot.object, which.data)
```

## Arguments

- DEprot.object:

  An object of class `DEprot` or `DEprot.analyses`.

- which.data:

  String indicating which type of counts should be used. One among:
  'raw', 'normalized', 'norm', 'imputed', 'imp', 'randomized', 'random'.

## Value

A list with two elements: `mat` (the counts matrix) and `data.used` (the
normalized name of the table used).
