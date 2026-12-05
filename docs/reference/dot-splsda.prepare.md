# .splsda.prepare

Internal. Extracts the counts, converts them to log2, applies the sample
subset and removes the proteins that cannot enter the model. Returns the
sample-by-protein matrix expected by mixOmics.

## Usage

``` r
.splsda.prepare(
  DEprot.object,
  which.data,
  sample.subset = NULL,
  scale.data = TRUE
)
```

## Arguments

- DEprot.object:

  An object of class `DEprot` or `DEprot.analyses`.

- which.data:

  String indicating which type of counts should be used.

- sample.subset:

  String vector indicating the samples to keep, or `NULL`.

- scale.data:

  Logical value indicating whether the data will be scaled by mixOmics.

## Value

A list with the elements: `mat` (proteins x samples, log2), `X` (samples
x proteins), `metadata` and `data.used`.
