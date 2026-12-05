# geneset.enrichment

Perform Gene Set Enrichment Analyses (GSEA) or OverRepresentation
Analyses (ORA) on a proteomics differential analyses.

## Usage

``` r
geneset.enrichment(
  DEprot.analyses.object,
  contrast,
  TERM2GENE,
  enrichment.type,
  gsea.rank.method = "foldchange",
  diff.status.category = NULL,
  universe = NULL,
  gsub.pattern.prot.id = NULL,
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  dotplot.n = 10
)
```

## Arguments

- DEprot.analyses.object:

  An object of class `DEprot.analyses`.

- contrast:

  Number indicating the position of the contrast to use for the
  plotting.

- TERM2GENE:

  Data.frame containing two columns 'gs_name' (IDs of the gene sets) and
  'gene_symbol' (indicating the gene IDs). No default.

- enrichment.type:

  String indicating the type of analyses to perform. One among: GSEA,
  ORA. No default.

- gsea.rank.method:

  String indicating the type of gene ranking to use for GSEA analyses.
  Possible options: `"foldchange"` (log2FC value of the contrast),
  `"correlation"` (spearman's correlation coefficient of the imputed
  counts between the two groups in the contrast), `"statistic"`
  (statistic column of the results). Default: `"foldchange"`.

- diff.status.category:

  String indicating a diff.status among the ones present in the results
  table of the specific contrast. Used only one 'ORA' is performed.
  Default: `NULL`.

- universe:

  Character vector indicating the background gene list of the ORA.
  Default: `NULL`, meaning that all the unique proteins present in the
  counts used for the differential analyses are taken. This is almost
  always the correct background for a proteomics experiment, since only
  the quantified proteins could have been called as differential.
  Ignored when `enrichment.type = "GSEA"`.

- gsub.pattern.prot.id:

  String indicating a pattern to be passed to gsub and to remove from
  the prot.id. The same pattern is removed from the IDs of the
  `universe`. Default: `NULL` (non changes in the IDs).

- pvalueCutoff:

  Numeric value indicating the adjusted pvalue cutoff on enrichment
  tests to report. Default: `0.05`.

- qvalueCutoff:

  Numeric value indicating the qvalue cutoff on enrichment tests to
  report as significant. Tests must pass i) pvalueCutoff on unadjusted
  pvalues, ii) pvalueCutoff on adjusted pvalues and iii) qvalueCutoff on
  qvalues to be reported. The GSEA function of clusterProfiler does not
  provide a qvalue threshold and, depending on the version installed,
  does not always apply the pvalueCutoff to the adjusted pvalues: the
  three conditions are therefore verified by DEprot on the results of
  both ORA and GSEA. Genesets for which the qvalue could not be
  estimated (NA) are kept. Default: `0.05`.

- pAdjustMethod:

  String indicating the method to use for the p-value adjustment. One
  mong "holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr",
  "none". Default: `"BH"`.

- dotplot.n:

  Numeric value indicating the maximum number of categories to plot in
  the dotplot. Default: `10`.

## Value

An object of class `DEprot.enrichResult`.

## Author

Sebastian Gregoricchio

## Examples

``` r
# Perform Over-Representation Analyses (ORA)
ora.results <- geneset.enrichment(DEprot.analyses.object = DEprot::test.toolbox$diff.exp.limma,
                                  contrast = 1,
                                  TERM2GENE = DEprot::test.toolbox$geneset,
                                  enrichment.type = "ORA",
                                  diff.status.category = "FBS",
                                  pvalueCutoff = 1,
                                  qvalueCutoff = 1)
#> qvalue::qvalue() could not estimate q-values; the qvalue column is NA and p.adjust is unaffected. Reason: missing values and NaN's not allowed if 'na.rm' is FALSE
#> The package 'aPEAR' is not installed: the pathway networks will not be computed.
#> 'aPEAR' is archived on CRAN, it can be installed from the CRAN archive with:
#>   install.packages("https://cran.r-project.org/src/contrib/Archive/aPEAR/aPEAR_1.0.0.tar.gz", repos = NULL, type = "source")
#> Warning: qvalue could not be estimated for any term; qvalueCutoff = 1 was not applied. Filter on p.adjust instead.
#> Scale for fill is already present.
#> Adding another scale for fill, which will replace the existing scale.
#> Warning: qvalue could not be estimated for any term; qvalueCutoff = 1 was not applied. Filter on p.adjust instead.
#> Warning: showCategory (5) is larger than available items (1). Using 1
#> Warning: qvalue could not be estimated for any term; qvalueCutoff = 1 was not applied. Filter on p.adjust instead.
#> Warning: qvalue could not be estimated for any term; qvalueCutoff = 1 was not applied. Filter on p.adjust instead.
#> Warning: qvalue could not be estimated for any term; qvalueCutoff = 1 was not applied. Filter on p.adjust instead.
#> Scale for fill is already present.
#> Adding another scale for fill, which will replace the existing scale.


# Perform GeneSet Enrichment Analyses (GSEA)
gsea.results <- geneset.enrichment(DEprot.analyses.object = DEprot::test.toolbox$diff.exp.limma,
                                   contrast = 1,
                                   TERM2GENE = DEprot::test.toolbox$geneset,
                                   enrichment.type = "GSEA",
                                   gsea.rank.method = "foldchange",
                                   pvalueCutoff = 1,
                                   qvalueCutoff = 1)
#> Warning: showCategory (5) is larger than available items (3). Using 3
#> Scale for fill is already present.
#> Adding another scale for fill, which will replace the existing scale.

```
