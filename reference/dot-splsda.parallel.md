# .splsda.parallel

Internal. Calls a mixOmics function requesting several cores, falling
back to a serial run when the parallel back-end is not available. The
name of the argument controlling the parallelization changed along the
mixOmics versions, so a failure of the parallel call is not by itself
informative.

## Usage

``` r
.splsda.parallel(FUN, args, n.cores = 1)
```

## Arguments

- FUN:

  The mixOmics function to call.

- args:

  Named list of arguments passed to `FUN`.

- n.cores:

  Number of cores requested.

## Value

The output of `FUN`.
