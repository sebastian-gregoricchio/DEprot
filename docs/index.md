# DEprot [![DEprot logo](https://sebastian-gregoricchio.github.io/DEprot/DEprot_logo.png)](https://sebastian-gregoricchio.github.io/DEprot)

R package to impute, normalize and perform differential analyses on
proteomics data (LFQ-based)

## Introduction

The concept behind `DEprot` (Differential Expression proteomics) is to
provide a toolkit that allows for the normalization, imputation and
analyses of the differential protein expression in proteomics data. The
data are assumed to be LFQ (label-free quantitation) values.

[![DEprot
workflow](https://github.com/sebastian-gregoricchio/DEprot/blob/main/resources/DEprot_workflow.png)](https://sebastian-gregoricchio.github.io/DEprot)

### Citation

If you use this package, please cite:

*DEprot*: a comprehensive R-package for the analyses of label-free
quantitation mass-spectrometry data.  
Eickhoff N., Hoekman L., Bleijerveld O., Bergman A.M., Zwart W.,
Gregoricchio S.  
*NAR Genomics and Bioinformatics* (2026)  
doi: [10.1093/nargab/lqag015](https://doi.org/10.1093/nargab/lqag015)

  

## Installation

### Developmental versions

``` r

## Install remotes from CRAN (if not already installed)
if (!require("remotes", quietly = TRUE)) {
  install.packages("remotes")
}

# Install the DEprot package
remotes::install_github("sebastian-gregoricchio/DEprot",
                        build_manual = TRUE,
                        build_vignettes = TRUE)
```

### Possible installation issues

#### External dependencies

The package [`aPEAR`](https://gitlab.com/vugene/aPEAR) ([Kerseviciute &
Gordevicius, Bioinformatics
2023](https://doi.org/10.1093/bioinformatics/btad672)) is optional: if
installed, it is used to compute the pathway networks of the ORA/GSEA
analyses. It has been archived on CRAN, but it can be installed from the
CRAN archive:

``` r

install.packages("https://cran.r-project.org/src/contrib/Archive/aPEAR/aPEAR_1.0.0.tar.gz",
                 repos = NULL, type = "source")
```

Another package possibly required, is
[`prolfqua`](https://bioconductor.org/packages/prolfqua/), available on
Bioconductor:

``` r

BiocManager::install("prolfqua")
```

Another package that might not be updated to the last version (\>=
1.3.6) is
[`ComplexUpset`](https://CRAN.R-project.org/package=ComplexUpset):

``` r

remotes::install_github("krassowski/complex-upset",
                        build_manual = FALSE,
                        build_vignettes = FALSE)
```

  

#### renv

In order to avoid possible issues, we provide also an renv for the
restoration of the packages required for `DEprot` to work.  
We uploaded multiple operative systems and R version builds on the
[Zenodo](https://doi.org/10.5281/zenodo.17472993) repository.  
Unzip the build of interest and install the `renv` package.

``` r

## Install renv from CRAN (if not already installed)
install.packages("renv")

## Restore the environment in the DEprot folder
renv::restore(project = "/path/to/DEprot_renv_folder")

## Install DEprot (if not already installed)
if (!require("DEprot", quietly = TRUE)) {
  remotes::install_github("sebastian-gregoricchio/DEprot",
                          build_manual = TRUE,
                          build_vignettes = TRUE)
}
```

  

## Documentation

With the package there are available:

- [web-manual](https://sebastian-gregoricchio.github.io/DEprot/docs/reference/index.html):
  technical manual of each function;
- [quick
  start](https://sebastian-gregoricchio.github.io/DEprot/docs/articles/DEprot.html):
  the main steps of a standard analysis;
- [overview
  vignette](https://sebastian-gregoricchio.github.io/DEprot/docs/articles/DEprot.overview.vignette.html):
  presents most of the tools and analyses workflow;
- [time-course
  vignette](https://sebastian-gregoricchio.github.io/DEprot/docs/articles/DEprot.timecourse.vignette.html):
  shows how to perform time-course analyses within `DEprot` using
  splines modelling.

Note that only the quick start is included in the package, and it can be
inspected on R by typing [`vignette("DEprot")`](articles/DEprot.md). The
overview and time-course vignettes are available on the website only.

Other examples of `DEprot` usage can be found on
[Zenodo](https://doi.org/10.5281/zenodo.17472993).

  

## Package history and releases

A list of all releases and respective description of changes applied
could be found
[here](https://sebastian-gregoricchio.github.io/DEprot/NEWS).

  

------------------------------------------------------------------------

## Contact

For any suggestion, bug fixing, commentary please report it in the
[issues](https://github.com/sebastian-gregoricchio/DEprot/issues)/[request](https://github.com/sebastian-gregoricchio/DEprot/pulls)
tab of this repository.

## License

This package is under a GNU General Public License (version 3).

  

#### Contributors

![contributors](https://badges.pufler.dev/contributors/sebastian-gregoricchio/DEprot?size=50&padding=5&bots=true)

contributors
