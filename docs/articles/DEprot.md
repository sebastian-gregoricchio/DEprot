# DEprot: quick start

`DEprot` (*D*ifferential *E*xpression *prot*eomics) covers the analyses
of label-free quantitation (LFQ) proteomics data: normalization,
imputation of the missing values, quality controls and differential
analyses.

This vignette goes through the main steps of a standard analysis on the
dataset included in the package. Every step has many more options than
the ones shown here. They are described in the complete documentation,
available on the package website:

- [Overview](https://sebastian-gregoricchio.github.io/DEprot/docs/articles/DEprot.overview.vignette.html):
  all the functions of the package, including batch correction,
  missingness diagnostics, comparison of the imputation methods, PCoA,
  sPLS-DA, geneset enrichment, power estimation and the export of the
  results;
- [Time
  course](https://sebastian-gregoricchio.github.io/DEprot/docs/articles/DEprot.timecourse.vignette.html):
  analyses of experiments with several time points.

If you use `DEprot` in your work please cite the article reported by
`citation("DEprot")`.

``` r

library(DEprot)
```

## Load the data

A `DEprot` object needs two tables:

- the *counts*: a matrix with the samples as columns and the proteins as
  rows, containing LFQ values (linear or log-transformed);
- the *metadata*: a data.frame with one row per sample and a `column.id`
  column matching the column names of the counts. Any other column
  (condition, replicate, batch, etc.) can be used later on to group the
  samples.

The dataset included in `DEprot` contains 12 samples of a breast cancer
cell line, cultured in full media (FBS) or in hormone-deprived media and
then treated for 6 hours with either DMSO or estradiol (E2). The counts
are log₂(LFQ) values, not imputed.

``` r

data("sample.config", package = "DEprot")
data("unimputed.counts", package = "DEprot")

head(sample.config)
#>   column.id           sample.id cell  condition    combined.id replicate
#> 1  Sample_A        BCa_FBS_rep1  BCa        FBS        BCa_FBS      rep1
#> 2  Sample_B    BCa_6h.DMSO_rep1  BCa    6h.DMSO    BCa_6h.DMSO      rep1
#> 3  Sample_C BCa_6h.10nM.E2_rep1  BCa 6h.10nM.E2 BCa_6h.10nM.E2      rep1
#> 4  Sample_D        BCa_FBS_rep2  BCa        FBS        BCa_FBS      rep2
#> 5  Sample_E    BCa_6h.DMSO_rep2  BCa    6h.DMSO    BCa_6h.DMSO      rep2
#> 6  Sample_F BCa_6h.10nM.E2_rep2  BCa 6h.10nM.E2 BCa_6h.10nM.E2      rep2

dpo <- load.counts2(counts = unimputed.counts,
                    metadata = sample.config,
                    log.base = 2,
                    data.type = "raw")
dpo
#> DEprot object:
#>            Samples:  12
#>           Proteins:  12944
#>   Counts available:  raw
#> Log transformation:  log2
#>   Metadata columns:  column.id, sample.id, cell, condition, combined.id, replicate
```

> The output of DIA-NN, Spectronaut, FragPipe and MaxQuant can be loaded
> directly with [`import.external()`](../reference/import.external.md).

## Normalization

``` r

dpo <- normalize.counts(DEprot.object = dpo,
                        NRI.RI.ratio.threshold = 0.5,
                        balancing.function = "median")
```

The `boxplot.norm` slot shows the distribution of the normalized values
of each sample.

``` r

dpo@boxplot.norm
```

![](DEprot_files/figure-html/normalization_boxplot-1.png)

## Imputation

The missing values can be imputed by
[`impute.counts()`](../reference/impute.counts.md) with several methods
(missForest, kNN, LLS, SVD, BPCA, etc.). The imputation of the whole
dataset takes several minutes, therefore here we load the object already
imputed and included in the package.

``` r

dpo <- impute.counts(DEprot.object = dpo,
                     method = "missForest",
                     which.data = "normalized",
                     missForest.max.iterations = 100,
                     seed = 1234)
```

``` r

data("dpo.imputed.counts", package = "DEprot")
dpo <- dpo.imputed.counts
```

## Sample similarity

``` r

PCA <- perform.PCA(DEprot.object = dpo,
                   which.data = "imputed")

PC.scatter.plot(DEprot.PCA.object = PCA,
                PC.x = 1,
                PC.y = 2,
                color.column = "condition",
                shape.column = "replicate")
```

![](DEprot_files/figure-html/pca-1.png)

## Differential analyses

Each contrast is defined by a vector of three elements: the metadata
column, the group of interest and the reference group. Here the
E2-treated samples are compared to the DMSO-treated ones with `limma`,
including the replicate in the model.

``` r

dpo_analyses <- run.diff.analyses.limma(DEprot.object = dpo,
                                        contrast.list = list(c("condition", "6h.10nM.E2", "6h.DMSO")),
                                        include.rep.model = TRUE,
                                        replicate.column = "replicate",
                                        linear.FC.th = 2,
                                        padj.th = 0.05,
                                        which.data = "imputed")
dpo_analyses
#> DEprot.analyses object:
#>           Counts used:  imputed
#> Fold Change threshold:  2 (linear)
#> FC unresponsive range:  [0.9090909,1.1] (linear)
#>        padj threshold:  0.05 (linear)
#>           padj method:  BH
#> 
#> 
#> Differential results summary:
#>   n.contrast                      contrast.id group.factor     group1  group2
#> 1          1 condition: 6h.10nM.E2 vs 6h.DMSO    condition 6h.10nM.E2 6h.DMSO
#> 2          1 condition: 6h.10nM.E2 vs 6h.DMSO    condition 6h.10nM.E2 6h.DMSO
#> 3          1 condition: 6h.10nM.E2 vs 6h.DMSO    condition 6h.10nM.E2 6h.DMSO
#> 4          1 condition: 6h.10nM.E2 vs 6h.DMSO    condition 6h.10nM.E2 6h.DMSO
#>   paired.test  diff.status    n median.FoldChange
#> 1        TRUE      6h.DMSO    3      -2.077230780
#> 2        TRUE   6h.10nM.E2    8       1.456115994
#> 3        TRUE unresponsive 8486       0.004313803
#> 4        TRUE         null 4447       0.149974797
```

``` r

volcano.plot(DEprot.analyses.object = dpo_analyses,
             contrast = 1,
             label.top.n = 10)
```

![](DEprot_files/figure-html/volcano-1.png)

The table with the results of a contrast can be extracted with
[`get.results()`](../reference/get.results.md).

``` r

results <- get.results(DEprot.analyses.object = dpo_analyses,
                       contrast = 1)
head(results)
#>     prot.id basemean.log2 log2.mean.6h.10nM.E2 log2.mean.6h.DMSO
#> 1 protein.1      18.85442             18.91504          18.79381
#> 2 protein.2      23.07808             23.08725          23.06891
#> 3 protein.3      15.68530             15.65794          15.71266
#> 4 protein.4      21.14521             21.09928          21.19115
#> 5 protein.5      19.56669             19.62716          19.50622
#> 6 protein.6      15.31225             15.32551          15.29900
#>   log2.Fold_6h.10nM.E2.vs.6h.DMSO   p.value      padj  statistic       df
#> 1                      0.12122665 0.5661243 0.9999372  0.5910837 11.27613
#> 2                      0.01834318 0.8944864 0.9999372  0.1356538 11.27613
#> 3                     -0.05472325 0.7593344 0.9999372 -0.3138911 11.27613
#> 4                     -0.09187164 0.2453022 0.9999372 -1.2256805 11.27613
#> 5                      0.12094040 0.3245835 0.9999372  1.0300304 11.27613
#> 6                      0.02650193 0.8344849 0.9999372  0.2138459 11.27613
#>    diff.status sd.6h.10nM.E2 sem.6h.10nM.E2 sd.6h.DMSO sem.6h.DMSO      lfcSE
#> 1 unresponsive    0.29128071     0.14564036 0.32088798  0.16044399 0.20509220
#> 2 unresponsive    0.05901450     0.02950725 0.16231514  0.08115757 0.13522054
#> 3 unresponsive    0.31437200     0.15718600 0.27778866  0.13889433 0.17433835
#> 4 unresponsive    0.07597963     0.03798982 0.07502564  0.03751282 0.07495562
#> 5 unresponsive    0.05540207     0.02770103 0.13366647  0.06683324 0.11741439
#> 6 unresponsive    0.12793203     0.06396602 0.18557737  0.09278869 0.12393002
```

The same analyses can be performed with
[`run.diff.analyses()`](../reference/run.diff.analyses.md) (t-test or
Wilcoxon test),
[`run.diff.analyses.proDA()`](../reference/run.diff.analyses.proDA.md)
(no imputation needed) and
[`run.diff.analyses.prolfqua()`](../reference/run.diff.analyses.prolfqua.md).
The complete list of functions, with examples, is available in the
[reference
page](https://sebastian-gregoricchio.github.io/DEprot/docs/reference/index.html)
of the website.

## Session info

``` r

sessionInfo()
#> R version 4.6.1 (2026-06-24)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 24.04.5 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.26.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C              
#>  [3] LC_TIME=en_US.UTF-8        LC_COLLATE=en_US.UTF-8    
#>  [5] LC_MONETARY=en_US.UTF-8    LC_MESSAGES=en_US.UTF-8   
#>  [7] LC_PAPER=en_US.UTF-8       LC_NAME=C                 
#>  [9] LC_ADDRESS=C               LC_TELEPHONE=C            
#> [11] LC_MEASUREMENT=en_US.UTF-8 LC_IDENTIFICATION=C       
#> 
#> time zone: Europe/Amsterdam
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] DEprot_3.0.0
#> 
#> loaded via a namespace (and not attached):
#>   [1] ggtext_0.2.0                fs_2.1.0                   
#>   [3] matrixStats_1.5.0           enrichplot_1.32.0          
#>   [5] lubridate_1.9.5             httr_1.4.9                 
#>   [7] RColorBrewer_1.1-3          doParallel_1.0.17          
#>   [9] tools_4.6.1                 doRNG_1.8.6.3              
#>  [11] backports_1.5.1             R6_2.6.1                   
#>  [13] nortest_1.0-4               lazyeval_0.2.3             
#>  [15] GetoptLong_1.1.1            litedown_0.11              
#>  [17] withr_3.0.3                 sp_2.2-3                   
#>  [19] prettyunits_1.2.0           gridExtra_2.3.1            
#>  [21] fdrtool_1.2.18              cli_3.6.6                  
#>  [23] Biobase_2.72.0              textshaping_1.1.0          
#>  [25] scatterpie_0.2.6            labeling_0.4.3             
#>  [27] sass_0.5.0                  S7_1.0.0                   
#>  [29] robustbase_0.99-7           randomForest_4.7-1.2       
#>  [31] proxy_0.4-29                ggridges_0.5.7             
#>  [33] pkgdown_2.2.1               commonmark_2.0.0           
#>  [35] systemfonts_1.3.5           yulab.utils_0.2.5          
#>  [37] gson_0.2.1                  DOSE_4.6.0                 
#>  [39] dichromat_2.0-1             itertools_0.1-3            
#>  [41] limma_3.68.5                rstudioapi_0.19.0          
#>  [43] RSQLite_3.53.3              generics_0.1.4             
#>  [45] gridGraphics_0.5-1          shape_1.4.6.1              
#>  [47] car_3.1-5                   dplyr_1.2.1                
#>  [49] GO.db_3.24.0                Matrix_1.7-6               
#>  [51] S4Vectors_0.52.1            abind_1.4-8                
#>  [53] lifecycle_1.0.5             yaml_2.3.12                
#>  [55] carData_3.0-6               SummarizedExperiment_1.44.0
#>  [57] SparseArray_1.12.3          qvalue_2.44.0              
#>  [59] grid_4.6.1                  blob_1.3.0                 
#>  [61] crayon_1.5.3                ggtangle_0.1.2             
#>  [63] lattice_0.23-1              ComplexUpset_1.3.3         
#>  [65] KEGGREST_1.54.0             pillar_1.11.1              
#>  [67] knitr_1.52                  ComplexHeatmap_2.28.0      
#>  [69] GenomicRanges_1.66.0        rjson_0.2.23               
#>  [71] boot_1.3-32                 xgboost_3.2.1.1            
#>  [73] corpcor_1.6.10              mixOmics_6.36.0            
#>  [75] codetools_0.2-20            glue_1.8.1                 
#>  [77] ggiraph_0.9.6               ggfun_0.2.1                
#>  [79] fontLiberation_0.1.0        pcaMethods_2.4.0           
#>  [81] data.table_1.18.6.1         vcd_1.4-14                 
#>  [83] vctrs_0.7.3                 png_0.1-9                  
#>  [85] treeio_1.36.1               Rdpack_2.6.6               
#>  [87] gtable_0.3.6                cachem_1.1.0               
#>  [89] xfun_0.63                   S4Arrays_1.14.0            
#>  [91] rbibutils_2.4.1             Seqinfo_1.2.0              
#>  [93] survival_3.8-6              aisdk_1.4.12               
#>  [95] iterators_1.0.14            statmod_1.5.2              
#>  [97] fitdistrplus_1.2-6          nlme_3.1-171               
#>  [99] ggtree_4.2.0                bit64_4.8.6                
#> [101] fontquiver_0.2.1            progress_1.2.3             
#> [103] bslib_0.12.0                otel_0.2.0                 
#> [105] colorspace_2.1-4            BiocGenerics_0.60.0        
#> [107] DBI_1.3.0                   nnet_7.3-21                
#> [109] proDA_1.26.0                tidyselect_1.2.1           
#> [111] processx_3.9.0              bit_4.6.0                  
#> [113] compiler_4.6.1              glmnet_5.0                 
#> [115] httr2_1.3.0                 xml2_1.6.0                 
#> [117] DelayedArray_0.38.2         desc_1.4.3                 
#> [119] ggdendro_0.2.0              fontBitstreamVera_0.1.1    
#> [121] scales_1.4.0                DEoptimR_1.2-1             
#> [123] lmtest_0.9-40               callr_3.8.0                
#> [125] HarmonizR_1.10.0            rappdirs_0.3.4             
#> [127] apcluster_1.4.14            stringr_1.6.0              
#> [129] digest_0.6.39               rmarkdown_2.32             
#> [131] XVector_0.52.0              htmltools_0.5.9            
#> [133] pkgconfig_2.0.3             MatrixGenerics_1.24.0      
#> [135] fastmap_1.2.0               rlang_1.3.0                
#> [137] GlobalOptions_0.1.4         htmlwidgets_1.6.4          
#> [139] farver_2.1.2                jquerylib_0.1.4            
#> [141] zoo_1.9-0                   jsonlite_2.0.0             
#> [143] BiocParallel_1.48.0         GOSemSim_2.38.3            
#> [145] magrittr_2.0.5              Formula_1.2-6              
#> [147] ggplotify_0.1.3             patchwork_1.3.2            
#> [149] Rcpp_1.1.2                  ape_5.8-1                  
#> [151] ggnewscale_0.5.2            viridis_0.6.5              
#> [153] gdtools_0.5.1               stringi_1.8.9              
#> [155] MASS_7.3-66                 plyr_1.8.9                 
#> [157] parallel_4.6.1              ggrepel_0.9.8              
#> [159] Biostrings_2.80.2           splines_4.6.1              
#> [161] gridtext_0.1.6              hms_1.1.4                  
#> [163] circlize_0.4.18             ps_1.9.3                   
#> [165] igraph_2.3.4                ggpubr_1.0.0               
#> [167] ranger_0.18.0               markdown_2.1               
#> [169] ggsignif_0.6.4              enrichit_0.2.1             
#> [171] rngtools_1.5.2              reshape2_1.4.5             
#> [173] stats4_4.6.1                legendry_0.3.0             
#> [175] evaluate_1.0.5              laeken_0.5.3               
#> [177] foreach_1.5.2               missForest_1.6.1           
#> [179] tweenr_2.0.3                VIM_7.3.1                  
#> [181] tidyr_1.3.2                 MBQN_2.24.0                
#> [183] purrr_1.2.2                 polyclip_1.10-7            
#> [185] clue_0.3-68                 ggplot2_4.0.5              
#> [187] BiocBaseUtils_1.14.2        ggforce_0.5.0              
#> [189] broom_1.0.13                e1071_1.7-17               
#> [191] RSpectra_0.16-2             tidytree_0.4.8             
#> [193] tidydr_0.0.7                rstatix_1.1.0              
#> [195] viridisLite_0.4.3           class_7.3-23               
#> [197] ragg_1.5.2                  rARPACK_0.11-0             
#> [199] tibble_3.3.1                clusterProfiler_4.20.0     
#> [201] aplot_0.3.1                 memoise_2.0.1              
#> [203] AnnotationDbi_1.76.1        ellipse_0.5.0              
#> [205] IRanges_2.48.0              cluster_2.1.8.3            
#> [207] timechange_0.4.0
```
