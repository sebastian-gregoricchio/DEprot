# as.QFeatures

Shortcut for `export.external(..., format = "QFeatures")`.

## Usage

``` r
as.QFeatures(DEprot.object, ...)
```

## Arguments

- DEprot.object:

  An object of class `DEprot` or `DEprot.analyses`.

- ...:

  Any other parameter accepted by [export.external](export.external.md).

## Value

A `QFeatures` object.

## See also

[export.external](export.external.md)

## Author

Sebastian Gregoricchio

## Examples

``` r
if (FALSE) { # \dontrun{
qf <- as.QFeatures(dpo, assay.name = "proteins")
} # }
```
