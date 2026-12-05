# .collect.enrichments

Internal. Loops `.get.enrichment.table` over a named list of enrichments
and combines the results in a single table. Objects of class
`DEprot.timecourse.enrichment` carry several discoveries at once: each
of their clusters is expanded into an independent discovery.

## Usage

``` r
.collect.enrichments(enrichment.list, string.pattern.to.remove = NULL)
```

## Arguments

- enrichment.list:

  Named list of enrichment objects.

- string.pattern.to.remove:

  String with a regular expression of a pattern to be removed from the
  geneset names. Default: `NULL` (no changes).

## Value

A data.frame in which the 'discovery' column is a factor following the
order of the input list.
