# as.MSnSet

Shortcut for `export.external(..., format = "MSnSet")`.

## Usage

``` r
as.MSnSet(DEprot.object, ...)
```

## Arguments

- DEprot.object:

  An object of class `DEprot` or `DEprot.analyses`.

- ...:

  Any other parameter accepted by [export.external](export.external.md).

## Value

An `MSnSet` object.

## See also

[export.external](export.external.md)

## Author

Sebastian Gregoricchio

## Examples

``` r
if (FALSE) { # \dontrun{
ms <- as.MSnSet(dpo, counts.type = "imputed")
} # }
```
