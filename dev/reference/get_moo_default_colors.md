# Get constructor-style default colors for a multiOmicDataSet column

Returns stored colors from `moo@analyses$colors[[colname]]` when
available; otherwise recreates the default colors that MOSuite
constructors assigned before the object class moved to MOObject.

## Usage

``` r
get_moo_default_colors(
  moo,
  colname,
  palette = mosuite_palette,
  color_values = NULL
)
```

## Arguments

- moo:

  `multiOmicDataSet` object

- colname:

  column name in `moo@sample_meta`

- palette:

  Character vector of colors to assign. Defaults to `mosuite_palette`.

- color_values:

  Optional color overrides. Matching group names override defaults; a
  positional palette is passed through unchanged.

## Value

Named character vector of colors, or `NULL` when `colname` is not
present in `moo@sample_meta`.
