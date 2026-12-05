# .get.protein.ids

Extracts the protein IDs (row names) from the first available counts
table of a `DEprot`/`DEprot.analyses` object. All the counts tables of
an object share the same rows, hence the first available one is
representative of the whole object.

## Usage

``` r
.get.protein.ids(object)
```

## Arguments

- object:

  An object of class `DEprot` or `DEprot.analyses`.

## Value

A character vector, or `NULL` if no counts table is available.

## Author

Sebastian Gregoricchio
