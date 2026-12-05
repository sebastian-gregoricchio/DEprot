# protein.summary

Plots stacked-barplot recapitulating

## Usage

``` r
protein.summary(
  DEprot.object,
  group.column = "column.id",
  sample.subset = NULL,
  n.labels = NULL,
  label.color = "white",
  x.label.angle = 30,
  show.frequency = FALSE,
  colors = NULL,
  title = NULL,
  subtitle = NULL
)
```

## Arguments

- DEprot.object:

  An object of class `DEprot` or `DEprot.analyses`.

- group.column:

  String indicating a column among the ones in the metadata table.
  Default: `"column.id"` (no groups).

- sample.subset:

  String vector indicating the column names (samples) to keep in the
  counts table (the 'column.id' in the metadata table). If subset is
  applied, the proteins with all NAs will be removed (total number of
  proteins will be altered). Default: `NULL` (no subsetting).

- n.labels:

  String indicating the type of values to display on the barplot. One
  among: `NULL` (no labels), "frequency", "percentage", "counts".
  Default: `NULL` (no labels).

- label.color:

  String indicating the font-color to use for the barplot values labels.
  Default: `"white"`.

- x.label.angle:

  Numeric value indicating the rotation angle to use for the x-axis
  labels. Default: `30` (degrees).

- show.frequency:

  Logical value indicating whether the barplot should show the y-axis as
  frequency or as absolute counts. Default: `FALSE` (counts).

- colors:

  String-vector indicating the colors to use for the degrees of
  protein-presence. Default: `NULL` (colors will be assigned
  automatically).

- title:

  String indicating the title to use (markdown annotation supported).
  Default: `NULL`.

- subtitle:

  String indicating the subtitle to use (markdown annotation supported).
  Default: `NULL`.

## Value

A ggplot object.

## Author

Sebastian Gregoricchio

## Examples

``` r
dpo <- load.counts2(counts = DEprot::unimputed.counts,
                    metadata = DEprot::sample.config,
                    log.base = 2,
                    data.type = "raw")
#> The counts matrix contained 295 rows with only NA values.
#> The latter have been removed from the matrix.

protein.summary(DEprot.object = dpo,
                group.column = "combined.id",
                n.labels = "frequency",
                show.frequency = TRUE)
#> Raw data are used.


```
