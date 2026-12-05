# .tc.descriptor.column

Retrieves a kinetic descriptor from the results table, whatever the
design. With a single group the columns carry no suffix; with several
groups every descriptor is suffixed by the group name, and the first
group level is then used as reference.

## Usage

``` r
.tc.descriptor.column(results, descriptor, group.levels = NULL)
```

## Arguments

- results:

  The results data.frame of a `DEprot.timecourse` object.

- descriptor:

  String indicating the descriptor to retrieve (e.g., 't.half',
  'peak.time', 'initial.slope').

- group.levels:

  Character vector of the group levels of the analysis. Default: `NULL`.

## Value

A numeric vector.
