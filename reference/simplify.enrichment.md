# simplify.enrichment

Perform Gene Set Enrichment Analyses (GSEA) or OverRepresentation
Analyses (ORA) on a proteomics differential analyses.

## Usage

``` r
simplify.enrichment(enrichment.results)
```

## Arguments

- enrichment.results:

  Object of class `DEprot.enrichResult` as generated using
  [geneset.enrichment](geneset.enrichment.md).

## Value

An object of class `DEprot.enrichResult`.

## Author

Sebastian Gregoricchio

## Examples

``` r
simplified.enrichment <- simplify.enrichment(enrichment.results = DEprot::test.toolbox$gsea.results)
#> Begin affinity propagation...
#> End affinity propagation...
#> Warning: showCategory (5) is larger than available items (2). Using 2
#> Scale for fill is already present.
#> Adding another scale for fill, which will replace the existing scale.
```
