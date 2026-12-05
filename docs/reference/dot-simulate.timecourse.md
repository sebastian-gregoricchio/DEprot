# .simulate.timecourse

Generates a small synthetic time-course proteomics dataset, used by the
vignette and by the unit tests. A fraction of the proteins follows one
of five kinetic archetypes (monotone up, monotone down, early transient,
late transient, early drop with rebound), the remaining ones being flat
plus noise. A matching geneset annotation is produced as well, each
geneset being enriched in the proteins of one archetype, so that the
over-representation analyses have something to recover.

## Usage

``` r
.simulate.timecourse(
  n.proteins = 1000,
  timepoints = c(0, 1, 2, 6, 24),
  n.replicates = 3,
  groups = NULL,
  fraction.responsive = 0.3,
  amplitude.range = c(0.8, 3),
  baseline.mean = 22,
  baseline.sd = 2,
  noise.sd = 0.25,
  n.genesets.per.archetype = 2,
  geneset.size = 40,
  geneset.purity = 0.6,
  na.fraction = 0,
  seed = 1234
)
```

## Arguments

- n.proteins:

  Numeric value indicating the number of proteins to simulate. Default:
  `1000`.

- timepoints:

  Numeric vector of the timepoints of the design. Default:
  `c(0, 1, 2, 6, 24)`.

- n.replicates:

  Numeric value indicating the number of replicates per timepoint.
  Default: `3`.

- groups:

  Character vector indicating the group levels to simulate (e.g.,
  treatment and control). When more than one group is provided, only the
  first one shows the temporal response, the others staying flat.
  Default: `NULL` (a single group).

- fraction.responsive:

  Numeric value indicating the fraction of proteins showing a temporal
  trend. Default: `0.3`.

- amplitude.range:

  Numeric vector of two elements indicating the range of the response
  amplitudes, in log2 units. Default: `c(0.8, 3)`.

- baseline.mean:

  Numeric value indicating the mean log2 intensity of the proteins.
  Default: `22`.

- baseline.sd:

  Numeric value indicating the standard deviation of the baseline log2
  intensities. Default: `2`.

- noise.sd:

  Numeric value indicating the standard deviation of the technical noise
  added to each measure. Default: `0.25`.

- n.genesets.per.archetype:

  Numeric value indicating how many genesets are generated for each
  kinetic archetype. Default: `2`.

- geneset.size:

  Numeric value indicating the number of members of each geneset.
  Default: `40`.

- geneset.purity:

  Numeric value between 0 and 1 indicating the fraction of the members
  of a geneset that are drawn from the corresponding archetype, the rest
  being drawn at random. Default: `0.6`.

- na.fraction:

  Numeric value indicating the fraction of measures to be replaced by
  `NA`. Default: `0`.

- seed:

  Numeric value indicating the seed used for the simulation. Default:
  `1234`.

## Value

A list with four elements: `counts` (matrix of log2 intensities),
`metadata` (data.frame with the columns column.id, time.hours,
replicate, group and combined.id), `truth` (data.frame associating each
protein to its archetype and amplitude) and `TERM2GENE` (data.frame with
the columns gs_name and gene_symbol).
