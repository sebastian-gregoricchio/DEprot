# .filter.enrichment

Internal. Applies the significance thresholds to the results of an
enrichment discovery. The GSEA function of clusterProfiler does not
provide a 'qvalueCutoff' option and, depending on the version installed,
it does not always apply the 'pvalueCutoff' to the adjusted p-values
either. The thresholds are therefore re-applied here, so that the
results returned by DEprot do not depend on the version of
clusterProfiler used.

## Usage

``` r
.filter.enrichment(enrichment, pvalueCutoff = 0.05, qvalueCutoff = 0.05)
```

## Arguments

- enrichment:

  An object of class `gseaResult` or `enrichResult` (clusterProfiler),
  or `NULL` when the analyses could not be performed.

- pvalueCutoff:

  Numeric value indicating the threshold applied to both the uncorrected
  and the adjusted p-values. Default: `0.05`.

- qvalueCutoff:

  Numeric value indicating the threshold applied to the q-values.
  Default: `0.05`.

## Value

The input object with a filtered results table. Genesets for which the
q-value could not be estimated (NA) are kept, while `NULL` inputs are
returned as such.
