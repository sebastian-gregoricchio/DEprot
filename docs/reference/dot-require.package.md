# .require.package

Internal helper checking for an optional (`Suggests`) dependency and, if
absent, offering to install it. It never installs silently: in
non-interactive sessions it always fails with an informative message
reporting the install command.

## Usage

``` r
.require.package(
  package,
  repo = "CRAN",
  install.missing = "ask",
  reason = NULL
)
```

## Arguments

- package:

  String, name of the package.

- repo:

  String indicating where to get the package from: `"CRAN"`,
  `"Bioconductor"`, or a GitHub slug such as `"tvpham/iq"`.

- install.missing:

  One among `"ask"` (default), `"always"`, `"never"`.

- reason:

  Optional string completing the sentence "\<package\> is required to
  \<reason\>".

## Value

Invisibly `TRUE` if the package is available after the call, otherwise
it stops.
