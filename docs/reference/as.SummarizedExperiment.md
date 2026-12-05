# as.SummarizedExperiment

Shortcut for `export.external(..., format = "SummarizedExperiment")`.

## Usage

``` r
as.SummarizedExperiment(DEprot.object, ...)
```

## Arguments

- DEprot.object:

  An object of class `DEprot` or `DEprot.analyses`.

- ...:

  Any other parameter accepted by [export.external](export.external.md).

## Value

A `SummarizedExperiment` object.

## See also

[export.external](export.external.md)

## Author

Sebastian Gregoricchio

## Examples

``` r
if (FALSE) { # \dontrun{
se <- as.SummarizedExperiment(DEprot::test.toolbox$diff.exp.limma)
} # }
```
