# .pick.column

Internal helper selecting a column: returns `user` when the user
provided one (checking that it exists), otherwise the first available
among `candidates`.

## Usage

``` r
.pick.column(user, candidates, columns, what = "column")
```

## Arguments

- user:

  String provided by the user, or `"auto"`.

- candidates:

  Character vector of candidate column names, in order of preference.

- columns:

  Character vector of the column names actually available.

- what:

  String used in the error message.

## Value

A string, or `NA_character_` if nothing matches.
