# rescale.bait

Rescaling of the imputed counts based on the mean of a specific protein.
This is useful for comparing the enrichment of interactors in the RIME
experiments.

## Usage

``` r
rescale.bait(DEprot.object, bait.id)
```

## Arguments

- DEprot.object:

  An object of class `DEprot` or `DEprot.analyses` (must contain imputed
  counts).

- bait.id:

  String indicating the id of a protein of the dataset present in the
  DEprot object.

## Value

An object of class `DEprot` or `DEprot.analyses` (same class of the
input).

## Author

Sebastian Gregoricchio

## Examples

``` r
recaled_dpo <- rescale.bait(DEprot.object = DEprot::test.toolbox$dpo.imp, bait.id = "protein.29")
```
