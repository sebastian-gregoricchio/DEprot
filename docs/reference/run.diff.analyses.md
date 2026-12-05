# run.diff.analyses

Allows for the computation of differential analyses using multiple
t/Wilcox tests. Includes means, Fold Changes, and p-values.

## Usage

``` r
run.diff.analyses(
  DEprot.object,
  contrast.list,
  replicate.column = NULL,
  linear.FC.th = 2,
  linear.FC.unresp.range = c(1/1.1, 1.1),
  padj.th = 0.05,
  padj.method = "BH",
  stat.test = "t.test",
  paired.test = FALSE,
  up.color = "indianred",
  down.color = "steelblue",
  unresponsive.color = "purple",
  null.color = "gray",
  which.data = "imputed",
  overwrite.analyses = FALSE
)
```

## Arguments

- DEprot.object:

  An object of class `DEprot`.

- contrast.list:

  List of 3-elements vectors indicating (in order): metadata_column,
  variable_1, variable_2.

- replicate.column:

  String indicating the name of a column from the metadata table in
  which are stored the replicate IDs. This column is used only if
  `paired.test = TRUE`. Default: `NULL`.

- linear.FC.th:

  Number indicating the (absolute) fold change threshold (linear scale)
  to use to define differential proteins. Default: `2`.

- linear.FC.unresp.range:

  A numeric 2-elements vector indicating the range (linear scale) used
  to define the unresponsive fold changes. Default: `c(1/1.1, 1.1)`.

- padj.th:

  Numeric value indicating the p.adjusted threshold to apply to the
  differential analyses. Default: `0.05`.

- padj.method:

  String indicating the method to use to correct the p-values. One
  among: "holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr",
  "none". Default: `BH`.

- stat.test:

  String indicating the type of statistic test to use. One among:
  "t-test" and "wilcoxon". Default: `"t.test"`.

- paired.test:

  Logical value indicating whether paired statistical test should be
  performed. For each contrast it will be verified that replicate IDs
  are not repeated within a group and, that replicate number and the
  identifiers coincide between the two groups. Default: `FALSE`.

- up.color:

  String indicating the color to use for up-regulated proteins in the
  plots. Default: `"indianred"`.

- down.color:

  String indicating the color to use for up-regulated proteins in the
  plots. Default: `"steelblue"`.

- unresponsive.color:

  String indicating the color to use for unresponsive proteins in the
  plots. Default: `"purple"`.

- null.color:

  String indicating the color to use for null proteins in the plots.
  Default: `"gray"`.

- which.data:

  String indicating which type of counts should be used. One among:
  'raw', 'normalized', 'norm', 'randomized', 'random', 'imputed', 'imp'.
  Default: `"imputed"`.

- overwrite.analyses:

  Logical value to indicate whether overwrite analyses already
  generated. Default: `FALSE`.

## Value

An object of class `DEprot.analyses`

## Details

The `results` table reports, for each group, the standard deviation
(`sd.<group>`) and the standard error of the mean (`sem.<group>`) of the
log2 expression values, together with `lfcSE`, the standard error of the
log2(FoldChange). When `stat.test = "t.test"`, `lfcSE` is the standard
error used by the test itself, so that
`statistic = log2(FoldChange) / lfcSE`: for unpaired tests it
corresponds to the Welch standard error
(`sqrt(sem.groupA^2 + sem.groupB^2)`), while for paired tests it is the
standard error of the per-replicate differences and that identity does
not hold. When `stat.test = "wilcoxon"` the test is rank-based and no
standard error is associated to the fold change: `lfcSE` is `NA`.
Confidence intervals can be obtained as
`log2(FoldChange) +/- qt(0.975, df) * lfcSE`. Note that, when imputed
counts are used, the imputation compresses the variance and `sd`, `sem`
and `lfcSE` are consequently under-estimated.

## Author

Sebastian Gregoricchio

## Examples

``` r
# Basic Differential analyses with unpaired analyses
dpo <- run.diff.analyses(DEprot.object = DEprot::test.toolbox$dpo.imp,
                     contrast.list = list(c("condition", "FBS", "6h.DMSO"),
                                          c("condition", "6h.10nM.E2", "6h.DMSO")),
                     linear.FC.th = 1.5)


# Differential analyses with paired analyses
dpo <- run.diff.analyses(DEprot.object = DEprot::test.toolbox$dpo.imp,
                     contrast.list = list(c("condition", "FBS", "6h.DMSO"),
                                          c("condition", "6h.10nM.E2", "6h.DMSO")),
                     paired.test = TRUE,
                     replicate.column = "replicate",
                     linear.FC.th = 1.5)

```
