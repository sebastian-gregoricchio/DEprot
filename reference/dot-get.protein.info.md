# .get.protein.info

Safe accessor for the `protein.info` slot. Returns `NULL` both when the
slot is empty and when the object was created with a version of `DEprot`
predating the introduction of the slot (backward compatibility).

## Usage

``` r
.get.protein.info(object)
```

## Arguments

- object:

  An object of class `DEprot` or `DEprot.analyses`.

## Value

A `data.frame` or `NULL`.

## Author

Sebastian Gregoricchio
