---
title: "changeLog"
---

# DEprot [<img src="https://sebastian-gregoricchio.github.io/DEprot/DEprot_logo.png" align="right" height = 150/>](https://sebastian-gregoricchio.github.io/DEprot)
![update](https://badges.pufler.dev/updated/sebastian-gregoricchio/DEprot)
[![forks](https://img.shields.io/github/forks/sebastian-gregoricchio/DEprot?style=social)](https://github.com/sebastian-gregoricchio/DEprot/fork)


<br>

# DEprot v3.0.0 - December 5<sup>th</sup> 2026
Changes needed for the CRAN submission. **This version breaks backward compatibility**: several exported functions have been renamed.

- the exported functions whose name started with `plot.`, `diff.`, `filter.` or `rename.` have been renamed. R takes them for S3 methods of `plot()`, `diff()`, `dplyr::filter()` and `dplyr::rename()`, and `R CMD check` reports them because their arguments do not match those of the generics. The old names are no longer available:
  - `plot.<name>()` is now `<name>.plot()`, e.g. `plot.volcano()` → `volcano.plot()`, `plot.PC.scatter.123()` → `PC.scatter.123.plot()`, `plot.sPLSDA.auroc()` → `sPLSDA.auroc.plot()`
  - `diff.analyses()`, `diff.analyses.limma()`, `diff.analyses.proDA()` and `diff.analyses.prolfqua()` are now `run.diff.analyses()`, `run.diff.analyses.limma()`, `run.diff.analyses.proDA()` and `run.diff.analyses.prolfqua()`
  - `filter.proteins()` → `proteins.filter()`, `filter.samples()` → `samples.filter()`, `rename.samples()` → `samples.rename()`
- `aPEAR` moved from `Imports` to `Suggests`, since it has been archived on CRAN. When it is not installed the `pathway.network` slot of the enrichment results is `NULL`, and a message (once per session) reports how to install `aPEAR` from the CRAN archive
- removed the check for new versions at loading, CRAN does not allow internet access when a package is loaded. The `DEprot.update_check` option is gone, and `rvcheck`, `curl` and `R.utils` are no longer dependencies
- `prolfqua` moved from `Imports` to `Suggests`. It is now distributed by Bioconductor, but only for R >= 4.6: `run.diff.analyses.prolfqua()` checks that it is installed and reports how to install it otherwise. The `Remotes` field has been removed from the DESCRIPTION
- `License` set to `GPL-3`; fixed the maintainer email in `Authors@R` and in the citation
- the citation file uses `bibentry()` and reports the DOI of the article (doi:10.1093/nargab/lqag015)
- the overview and time course vignettes have been moved to `vignettes/articles/`: they are now articles of the website only, and are not included in the package anymore (they take about 10 minutes to build and are larger than the size allowed by CRAN). Their address on the website does not change
- added a short vignette (`vignette("DEprot")`) going through the main steps of an analysis. On the website it is the *Get started* page
- `test.toolbox`, `dpo.imputed.counts` and `rime.dpo` are smaller: the plots they contain kept the environment of the function that built them, hence the whole analysis. Once serialized, `test.toolbox` goes from 363 to 85 MB and loads in 1.5 instead of 10 seconds; the data and the plots are unchanged. The new `inst/scripts/slim.datasets.R` is used by `mydataset.R` before saving the datasets
- the protein networks (`protein.network` slot) of `test.toolbox$gsea.results` and `test.toolbox$ora.results` have been rebuilt with the current `clusterProfiler::cnetplot()`. The old ones were built with `ggraph`, which is not a dependency of `DEprot`, and R-devel reports it when checking the datasets
- the examples of `run.diff.analyses.prolfqua()` run only if `prolfqua` is installed

<br>

# DEprot [v2.1.0](https://github.com/sebastian-gregoricchio/DEprot/releases/tag/2.1.0) - September 18<sup>th</sup> 2026
- added `estimate.power` function to compute sample size and power estimation
- updated overview vignette, manual and tests accordingly
- added `heatmap.counts.anno()`: the heatmap of `heatmap.counts()`, with the same data selection (`which.data`, `contrast`, `top.n`, `sample.subset`, `protein.subset`, `group.by.metadata.column`, `scale`), drawn with `ComplexHeatmap` instead of `ggplot2`. It returns the usual `DEprot.counts.heatmap` object, whose `heatmap` slot contains a `Heatmap` object, hence it can be customized, drawn and concatenated with the standard `ComplexHeatmap` syntax
- `ComplexHeatmap` and `circlize` added to the dependencies
- added function `generate.mm` to generate materials and methods paragraph
- `DEprot.analyses` is now defined as an extension of the `DEprot` class (`contains = "DEprot"`) instead of repeating its slot list: the two classes cannot drift apart anymore
- `analyses.result.list`, `contrasts` and `differential.analyses.params` are no longer slots of `DEprot`, where they were declared but never filled
- the functions accepting both classes test the input with `methods::is(x, "DEprot")`, which is satisfied by `DEprot.analyses` objects as well
- added an `updateObject()` method for `DEprot`: it removes the three unused slots from the objects restored from a `.rds` file written with a previous version
- added `perform.sPLSDA()`: sparse Partial Least Squares Discriminant Analysis (sPLS-DA) on a `DEprot` object. Differently from the PCA and the PCoA, which show the largest source of variability whatever its origin, it looks for the directions separating a set of classes given by the user and selects the proteins responsible for that separation
- the tuning of `keepX` and the estimation of the classification performances happen inside `perform.sPLSDA()`: neither of them changes as long as the model does not change. The tuning runs when `keepX = NULL`, the validation when `validate = TRUE`
- `ncomp` is raised to 3 when a lower value is requested, and the number of folds is capped to the size of the smallest class (leave-one-out below 3 samples per class)
- the sign of each component is fixed so that `reference.group` always sits on the positive side: the orientation returned by `mixOmics` is arbitrary and would change from one run to the next. The object stored in the `splsda` slot keeps the original mixOmics orientation
- alongside the sparse model, a plain PLS-DA is fitted on the same data: it involves no resampling, and its loading vector covers every protein of the matrix, which is what a GSEA needs. The sparse loadings are zero for every protein that was not selected, hence a ranking made mostly of ties
- added the `DEprot.sPLSDA` class, with its `show`, `summary` and `plot` methods
- added `get.sPLSDA.results()`, `get.sPLSDA.proteins()` and `get.sPLSDA.ranking()`
- added `sPLSDA.enrichment()`: GSEA on the complete ranking, over-representation on the selected proteins, using as background the proteins that entered the model. It returns the usual `DEprot.enrichResult` object, hence `NES.plot()`, `plot.GSEA()`, `simplify.enrichment()`, `combine.enrichments()` and `divergent.enrichment()` work on it unchanged
- added `plot.sPLSDA.scatter()`, `plot.sPLSDA.scatter.123()`, `plot.sPLSDA.cumulative()`, `plot.sPLSDA.biplot()`, `plot.sPLSDA.loadings()`, `plot.sPLSDA.tuning()`, `plot.sPLSDA.performance()`, `plot.sPLSDA.stability()` and `plot.sPLSDA.auroc()`
- `.ordination.slots()` accepts `DEprot.sPLSDA` objects
- added the internal `.append.protein.info()`, used by `get.sPLSDA.results()` to append the `protein.info` annotation
- `mixOmics` added to the dependencies
- `compare.imp.methods()` gains `masking`, which defines how the values of the test dataset are hidden. With `"MCAR"` (default, previous behaviour) every measured value has the same probability of being masked; with `"intensity"` the probability follows a logistic dropout curve estimated on the data, so that the masked values come from the low-intensity range at the rate at which the values are really lost
- one dropout curve is estimated for each group of replicates (`dropout.by = "group"`) or for each sample (`dropout.by = "sample"`): an IgG control and an IP do not have the same detection depth and cannot be masked with the same curve. The curves are fitted on the complete table, since the proteins absent from an entire group carry the information about the detection limit and cannot belong to the test dataset
- `max.NA.per.row` defines how many missing values a protein can already have to be usable in the test dataset. The error is computed only on the masked cells, hence a protein does not need to be complete: keeping only the complete ones restricted the comparison to the abundant proteins, which hold less than a fifth of the values of the bottom 3% of the distribution. `max.NA.fraction` caps the missingness reached after the masking, so that the table stays usable by `missForest` and by the other methods needing a minimum number of values per protein
- the number of missing values to introduce per group is now read from the names of the missingness table instead of the position in it: a group containing proteins missing in 0 and in all the replicates, without any of the intermediate cases, received 1 missing value where the pattern required all of them
- the proteins that do not have enough measured values left in a group are excluded from the candidates, and a value already missing can no longer be selected for the masking
- the settings and the estimated curves are stored in the new `masking` slot of the `DEprot.RMSE` objects
- the default parameters reproduce exactly the draw of the previous versions for a given `seed`
- in `load.counts*` the columns of the counts are now reordered to match the same order fo the metadata table
- in `impute.counts` the missForest mode was not using the seed provided by the user, now fixed
- `diff.analyses.prolfqua`: the counts are handed to `prolfqua` directly in log2 scale and flagged as already transformed. They were converted back to the linear scale (`2^x - 1`) before the fit and log2-transformed again by `prolfqua`: the round trip does not return the starting values, the distortion grows towards the bottom of the distribution and does not cancel out in the contrast, and a value at or below 1 fell on 0 or on a negative intensity, switching the conversion of the whole contrast. The `"logistf"` strategy has been removed: Firth's regression models the detection of a protein through a binary response and cannot return a fold change, while it was receiving the log2 abundances as response and its coefficients were reported as log2(FoldChange)
- now `heatmap.counts` keeps the order of samples/proteins provided for a subset (if no cluster is involved)
- `geneset.enrichment()` now applies `pvalueCutoff` and `qvalueCutoff` to the GSEA results as well: `clusterProfiler::GSEA()` does not provide a q-value threshold and, depending on the version installed, does not always filter on the adjusted p-values, hence genesets with an adjusted p-value and a q-value far above the thresholds requested were reported as significant. The three conditions (uncorrected p-value, adjusted p-value and q-value) are verified by DEprot itself on both ORA and GSEA results, and the genesets whose q-value could not be estimated (`NA`) are kept
- in `NES.plot()`, and in the NES plot returned by `geneset.enrichment()`, the transparency of the bars stays mapped on the `-log10` of the adjusted p-value, but the legend is now labelled with the p-values themselves: the breaks are spaced logarithmically and picked among round values (0.05, 0.01, 0.001, ...), so that the most opaque bars remain the most significant while the numbers displayed can be read directly. An adjusted p-value of 0 no longer results in an infinite transparency
- empty discoveries are handled: a warning is thrown when no geneset passes the thresholds, the plots built on the results are returned as `NULL` instead of interrupting the analyses, and `NES.plot()` stops with an explicit message
- `expression.boxplot()`: the Wilcoxon p-values follow the defaults of `wilcox.test()`, i.e. exact whenever they can be computed. The normal approximation (`exact = FALSE`) made the comparisons between few replicates look stronger than they are: two groups of 3 samples that do not overlap gave p = 0.081, and 0.0495 (one star) with `pairwise.test.type = "kruskal.test"`, which dropped the continuity correction as well, while the exact p-value cannot go below 0.1
- `expression.boxplot()` gains `paired.test` and `replicate.column`, which work as in `diff.analyses()`: the samples are matched between groups through their replicate ID, the t-tests become paired t-tests and the Wilcoxon test a signed-rank test. With more than two groups the global p-value comes from a repeated-measures ANOVA or from a Friedman test. `pairwise.test.type = "paired t-test"` was accepted, but it ran an unpaired t-test: it now performs the paired test and requires replicate.column
- in `expression.boxplot()` all the p-values, global label and significance symbols included, are computed by the function itself and drawn with `ggpubr::stat_pvalue_manual()`: they no longer depend on the ggpubr version installed (the compare_means() of ggpubr 0.6.2 sets `exact = FALSE` when it is not specified), and with `pairwise.include.ns = FALSE` the non-significant brackets are removed for both label styles. With several proteins the global label is placed above the brackets of its own panel
- updated overview vignette, manual and tests accordingly

<br>

# DEprot [v2.0.0](https://github.com/sebastian-gregoricchio/DEprot/releases/tag/2.0.0) - August 7<sup>th</sup> 2026
- added the protein.info slot to the DEprot and DEprot.analyses objects: an optional annotation table with one row per protein (gene symbol, description, number of peptides, etc.), kept row-by-row aligned with the counts
- `load.counts2()` (and `load.counts()`) accept a protein.info table at loading; the IDs can be given as row names, in a prot.id column or in any column indicated by protein.info.id.column. The table is re-ordered on the counts: unannotated proteins are filled with NA and annotations of proteins absent from the counts are discarded
- added `add.protein.info()` to attach, replace or remove the annotation of an object built previously
- added `get.protein.info()` to extract the annotation table from an object, in the same fashion as get.metadata()
- the annotation is propagated by `filter.proteins()`, `remove.undetected.proteins()`, `harmonize.batches()`, `filter.samples()` and by all the `diff.analyses*()` functions
- `get.results()` gains protein.info.columns and protein.info.prefix: the annotation is appended only on request, using the keywords "none" (default) and "all" or a vector of column names. The columns are bound to the results by protein ID (not by position) and colliding names are made unique
- `export.analyses()` writes the annotated results tables
- objects created with previous versions of the package remain usable: the missing slot is interpreted as an absent annotation
- added `missingness.diagnostic()`: classifies the missing values as MNAR-like or MCAR-like following the same rule of the double-imputation strategy, estimates the limit of detection by a logistic dropout model (`LOD50`), and returns the diagnostic plots (detection *vs* abundance densities, dropout curve, imputation map, Jaccard similarity of the detection patterns with dendrogram, per-sample and per-class summaries, UpSet of the MNAR-like patterns)
- the parameters of `randomize.missing.values` (`group.column`, `percentage.missing`, `tail.percentage`) are retrieved automatically when the randomization has already been run; the counts are selected at the lowest level available (raw > normalized > randomized > imputed)
- contrast-level diagnostics are computed when a `DEprot.analyses` object is provided, including the directional MNAR classification and the `testable` flag for the proteins missing in both groups
- added class `DEprot.missingness` with `show`, `summary` and `plot` methods
- fixed the `ComplexUpset` themes in `plot.upset()`, which were not valid anymore since `ggplot2` v4.0.0
- added time-course analyses: `analyze.timecourse()` returns an object of the new class `DEprot.timecourse` (with `show`, `summary` and `plot` methods). Time is handled as a **numeric** covariate: a natural-spline basis is fitted by `limma` and all the time coefficients are tested jointly by a moderated F-test, resulting in a single test per protein and therefore in no contrast to define
- `analyze.timecourse()`: the spline degrees of freedom are capped automatically at `n.timepoints - 2` (a saturated spline being equivalent to treating the time as a factor), and a linear trend is fitted below 4 timepoints; the `time.transform` option (`log2`, `log10`, `log1p`, `sqrt`) re-spaces log-spaced designs so that the last timepoint does not dominate the fit
- `analyze.timecourse()`: the results table reports the kinetic descriptors of each fitted trajectory (`amplitude`, `initial.slope`, `peak.time`, `trend.shape`: monotone/transient/complex) together with the cluster assignment, the membership and the ranking score
- `analyze.timecourse()`: the trending proteins are soft-clustered (c-means, or PAM) on the Z-scored **fitted** curves rather than on the raw timepoint means, which makes the clustering robust to unequal time spacing and to missing values; the fuzzifier and the number of clusters are estimated from the data when not provided
- added `rank.timecourse()` to re-rank the proteins, globally and within each cluster, without refitting the model, and `get.timecourse.results()` to retrieve the results with cluster/top-N subsetting
- added `plot.timecourse.protein()` (measured points, mean ± SEM and fitted trajectory of individual proteins) and `plot.timecourse.profiles()` (one panel per cluster, lines colored by membership). Both accept `values = "counts"`, `"log2FC"` (relative to `reference.time`) or `"zscore"`
- added `heatmap.timecourse()`: heatmap of the trending proteins with the rows split by cluster, sortable by `rank`, `membership`, `peak.time`, `amplitude` or `hclust`, and displaying either the measured means or the smooth fitted trajectories
- added `timecourse.enrichment()`: over-representation analyses run independently on each cluster, using all the quantified proteins as universe, returning an object of the new class `DEprot.timecourse.enrichment` (with `show` and `plot` methods). The dotplot shows the enrichment as dot size, the significance as color, and the number of proteins of the geneset written inside each dot
- `splines`, `e1071` and `cluster` added to the dependencies
- added `combine.enrichments()`: merges a named list of enrichments in a single dotplot, with the discoveries on the x-axis and the genesets on the y-axis; the dots are sized by fold enrichment or gene ratio, colored by significance, and carry the protein count inside
- added `divergent.enrichment()`: plots two enrichments back-to-back, the second one with the sign inverted, to show together the two sides of the same contrast (*e.g.* ORA of the up- and down-regulated proteins); bar length can be `FoldEnrichment`, `GeneRatio`, `Count`, `NES` or `padj`
- both functions accept a mix of `DEprot.enrichResult`, `DEprot.timecourse.enrichment`, `enrichResult`/`gseaResult` (clusterProfiler) objects and plain result tables; a `DEprot.timecourse.enrichment` is expanded into one discovery per cluster
- added the internal helpers `.parse.ratio()`, `.get.enrichment.table()` and `.collect.enrichments()`, which harmonize the columns of GSEA and ORA results (for a GSEA the leading edge is used as equivalent of the ORA `Count`); `timecourse.enrichment()` now uses the exported `.parse.ratio()` instead of its local copy
- added `export.external()`: converts a `DEprot`/`DEprot.analyses` object into a `SummarizedExperiment`, `QFeatures`, `MSnSet`, `limma::EList` or a plain list of tables, with the shortcuts `as.SummarizedExperiment()`, `as.QFeatures()` and `as.MSnSet()`
- all the count matrices available are exported as assays, the metadata become the column annotation, and `protein.info` together with the differential results become the row annotation
- the parameters that the destination classes cannot store (log base, normalization/imputation methods, contrasts, thresholds) are kept in the metadata of the exported object; `keep.object = TRUE` allows a lossless round-trip
- `SummarizedExperiment`, `QFeatures` and `MSnbase` are optional dependencies: requested only when needed and never installed without confirmation
- added `detect.outliers()`: automatic per-sample QC flagging combining median inter-sample correlation, robust Mahalanobis distance in PC space and missing rate; returns a `DEprot.outliers` object (with `show` and `plot` methods) whose `outliers` slot can be passed directly to `filter.samples()`
- added `diff.analyses.proDA()`: differential analyses on left-censored data using proDA. The missing values are not replaced but modelled as observations below the detection limit, so that the uncertainty on the undetected values propagates into lfcSE instead of being compressed by the imputation. It requires counts that still contain the missing values (which.data = "normalized") and it is the natural continuation of a strongly-MNAR verdict of missingness.diagnostic(), whose output can be passed directly through missingness.object
the results table of `diff.analyses.proDA()` keeps the columns of the other differential functions and adds n.detected.<group> and n.approx; each contrast stores a proDA.fit element with the fitted model and the per-sample dropout curves
- `filter.samples()` recognizes the new engine and re-runs the contrasts with the stored parameters
- `diff.analyses.limma()` now returns the lfdr column when padj.method = "fdrtool", as already stated in the manual proDA added to the dependencies
- updated overview vignette, manual and tests accordingly
- added time-course vignette

<br>

# DEprot [v1.3.1](https://github.com/sebastian-gregoricchio/DEprot/releases/tag/1.3.1) - August 3<sup>rd</sup> 2026
- added `import.external()`: builds a `DEprot` object directly from DIA-NN, Spectronaut, FragPipe, MaxQuant and Proteome Discoverer reports, with the shortcuts `read.diann()`, `read.diann.matrix()`, `read.spectronaut()`, `read.fragpipe()` and `read.maxquant()`
- added `import.msstats()` for the summarized objects of `MSstats` (label-free) and `MSstatsTMT` (isobaric); the metadata are reconstructed from the object annotation when not provided
- `iq` (MaxLFQ summarization) and `nanoparquet` (DIA-NN `.parquet` reports) are optional dependencies: they are requested only when needed and never installed without confirmation
- updated vignette and manual accordingly


<br>

# DEprot [v1.3.0](https://github.com/sebastian-gregoricchio/DEprot/releases/tag/1.3.0) - July 30<sup>th</sup> 2026
- `plot.volcano` and `plot.MA` can automatically plot the top N differential proteins
- `export.report` will plot the top.n proteins in the volcano
- updated vignette and manual accordingly
- added Principal Coordinate Analysis: `perform.PCoA()` with `plot.PCoA.scatter()`, `plot.PCoA.scatter.123()`, `plot.PCoA.cumulative()` and `plot.PCoA.biplot()`, computed from a `DEprot.correlation` object
- updated correlation class, now contains also a slot with the correlation method used
- re-arrangement of internal functions
- update vignette and manual


<br>

# DEprot [v1.2.0](https://github.com/sebastian-gregoricchio/DEprot/releases/tag/1.2.0) - July 12<sup>th</sup> 2026
- `expression.boxplot` function can now show pair-wise comparisons
- `diff.analyses.limma` can use `fdrtool` to adjust the p-values
- added `plot` method for objects of class `DEprot`, `DEprot.analyses`, `DEprot.normality`
- added function `filter.samples`
- added function `export.report` to export an HTML QC-report
- bug-fixed in `check.pvalues` when prolfqua tables are provided
- updated vignette and manual accordingly


<br>

# DEprot [v1.1.3](https://github.com/sebastian-gregoricchio/DEprot/releases/tag/1.1.3) - July 8<sup>th</sup> 2026
- `harmonize.batches()`: added `algorithm` (ComBat/limma), `ComBat.mode`, and `block`; limma helps on sparse designs where ComBat hits a singular matrix
- `harmonize.batches()`: drop uncorrectable proteins with a warning, error on an empty result, and fix the `algorithm`/`block` defaults
- `load.counts2` automatically converts the counts into log2 transformed.
- `diff.analyses`, `diff.analyses.limma` and `diff.analyses.prolfqua` now return, for each group, the standard deviation (`sd.<group>`) and standard error of the mean (`sem.<group>`) of the log2 expression values, plus `lfcSE`, the standard error of the log2(FoldChange). The new columns are appended at the end of the `results` table. `lfcSE` is `NA` when `stat.test = "wilcoxon"`
- updated manual and vignette accordingly to take into account for these exceptions and modifications

<br>

# DEprot [v1.1.2](https://github.com/sebastian-gregoricchio/DEprot/releases/tag/1.1.2) - June 16<sup>th</sup> 2026
- Update labeling of groups for `NES.plot` function
- Bug fixing for heatmap function for showing the dendrogram in the plots

<br>

# DEprot [v1.1.1](https://github.com/sebastian-gregoricchio/DEprot/releases/tag/1.1.1) - June 8<sup>th</sup> 2026
- Bug fixed in the PCA calculation, functions/objects concerned: `perform.PCA`, `diff.analyses*`, `plot.PC.buplot` and the `test.toolbox`, as well as the vignette and manual.

<br>

# DEprot [v1.1.0](https://github.com/sebastian-gregoricchio/DEprot/releases/tag/1.1.0) - May 31<sup>st</sup> 2026
- Added the function `plot.PC.biplot`.
- Added the function `SAINTq` and the `rime.dpo` and `rime.saintq` datasets.
- Updated `plot.PC.scatter` to allow for the separate plotting of x and y zero-lines.
- Updated the vignette to include the new functions.

<br>

# DEprot [v1.0.0](https://github.com/sebastian-gregoricchio/DEprot/releases/tag/1.0.0) - May 23<sup>rd</sup> 2026
- The result from `randomize.missing.values` is now included in a separate slot. Also the a new `boxplot.random` and `randomization.method` slots for the randomized scores have been added.
- In the DEprot.objects the slot `imputation` has been renamed into `imputation.method`. Many functions have been changed accordingly.
- Due to the addition of new slots, multiple functions have been adapted.
- In the differential result tables now degrees of freedom and test statistic columns have been added.
- For power calculation analyses, an estimation of the distribution of the statistics has been added in the results list. For this also the dependencies of the package have been updated.
- For GSEA, gene ranking can be based now also on the test statistic value. Accordingly, the `compare.ranking` function have been updated to compare all three methods.
- Update of the vignette to include the `compare.imp.methods` function and the new updates.
- Fixing a bug in handling single-sample groups for `randomize.missing.values` function.

<br>

# DEprot [v0.1.1](https://github.com/sebastian-gregoricchio/DEprot/releases/tag/0.1.1) - February 16<sup>th</sup> 2026
- Bug fixing on the `check.normality` function, which was inverting the evaluation of the AD's test p-value.
- Update of the vignette
- Update of the CITATION files

<br>

# DEprot [v0.1.0](https://github.com/sebastian-gregoricchio/DEprot/releases/tag/0.1.0) -  January 13<sup>th</sup> 2026
First release.



<br />
<br />

-----------------------------------------------------------------------

##### Contributors
[![contributors](https://badges.pufler.dev/contributors/sebastian-gregoricchio/DEprot?size=50&padding=5&bots=true)](https://sebastian-gregoricchio.github.io/)
