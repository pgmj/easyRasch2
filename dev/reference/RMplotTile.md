# Tile plot of item response distributions

Draws a tile plot (heat map) of the responses over items and response
categories, with the count (or percentage) in each cell and low counts
highlighted. With `group`, it draws one panel per group, which shows
empty or sparse categories within groups before a DIF analysis, where
they can stop the model from being fitted in a group.

## Usage

``` r
RMplotTile(
  data,
  group = NULL,
  cutoff = 10,
  highlight = TRUE,
  percent = FALSE,
  text_color = "orange",
  text_size = 4,
  zero_fill = "white",
  item_labels = NULL,
  category_labels = NULL,
  group_labels = NULL,
  facet_ncol = NULL,
  output = c("ggplot", "dataframe")
)
```

## Arguments

- data:

  A data.frame in wide format containing only the item response columns.
  Each column is one item, each row is one person. All columns must be
  numeric (integer-valued). Response categories may be coded starting
  from 0 or 1. Do not include person IDs, grouping variables, or other
  non-item columns. Pass the grouping variable in `group`.

- group:

  Optional vector of length `nrow(data)` (factor, character, or numeric)
  defining a grouping variable. When provided, the plot is faceted by
  group and counts / percentages are computed within each group. Default
  `NULL` (no faceting). Persons with `NA` group are excluded, with a
  [`message()`](https://rdrr.io/r/base/message.html) reporting how many
  rows were dropped.

- cutoff:

  Integer. Cells with counts below this value are highlighted (when
  `highlight = TRUE`). Default `10`.

- highlight:

  Logical. If `TRUE` (default), cell labels with counts below `cutoff`
  are displayed in red and bold, so they stand out without colour too.
  This includes empty cells (`n = 0`), useful for identifying gaps in
  the response distribution.

- percent:

  Logical. If `TRUE`, cell labels show percentages instead of raw
  counts. Percentages are computed within item (and within group, when
  `group` is supplied). Default `FALSE`.

- text_color:

  Character. Colour for non-highlighted cell labels. Default `"orange"`.

- text_size:

  Numeric. Size of the cell labels (passed to
  [`ggplot2::geom_text()`](https://ggplot2.tidyverse.org/reference/geom_text.html)).
  Default `4`, matching
  [`RMitemCatProb()`](https://pgmj.github.io/easyRasch2/dev/reference/RMitemCatProb.md).

- zero_fill:

  Colour for cells with zero responses, or `NULL` to keep them on the
  fill scale. Default `"white"`, which shows empty cells unfilled with a
  light grey outline, so that no data reads as absence rather than as
  the darkest end of the colour scale, where `n = 0` is hard to tell
  from `n = 1`.

- item_labels:

  Optional character vector of descriptive labels for the items
  (y-axis), same length as `ncol(data)`. Default `NULL` uses the column
  names.

- category_labels:

  Optional character vector of labels for the response categories
  (x-axis), same length as the number of categories spanning `min` to
  `max` observed value. Default `NULL` uses the numeric category values.

- group_labels:

  Optional character vector of length `nlevels(as.factor(group))` to
  override the displayed facet labels. Order corresponds to
  `levels(as.factor(group))`.

- facet_ncol:

  Integer or `NULL`. Number of columns in the facet grid when `group` is
  supplied. Default `NULL` (ggplot2 chooses).

- output:

  Character. `"ggplot"` (default) for the plot, or `"dataframe"` for the
  counts per cell (one row per item and category, and group when given).

## Value

Either a `ggplot` object or a data.frame, depending on `output`.

## Details

Adapted from `easyRaschBayes::plot_tile()` and extended with the `group`
parameter for faceted display.

Items are placed on the y-axis (in the same order as the columns of
`data`, top to bottom) and response categories on the x-axis. Cell
shading represents the count of responses (darker = more responses).
Categories with zero responses are shown (`n = 0`), since finding such
gaps is a main purpose of the plot, especially before DIF analyses,
where a sparse category within a group can stop the model from being
fitted in that group.

When `group` is supplied, percentages and the highlight cutoff are
applied within each group, so a cell labelled "5" in the group-A facet
contains the count for group A only.

The caption gives the sample size in the form
`n = X of Y respondents (policy)`. Rows with a missing group are dropped
(counted in `Y` only), while missing responses are kept, and each cell
counts the responses to that item.

## See also

[`RMplotBar()`](https://pgmj.github.io/easyRasch2/dev/reference/RMplotBar.md),
[`RMplotStackedbar()`](https://pgmj.github.io/easyRasch2/dev/reference/RMplotStackedbar.md),
[`RMdifGamma()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifGamma.md)
and
[`RMdifAnchor()`](https://pgmj.github.io/easyRasch2/dev/reference/RMdifAnchor.md)
for DIF tests.

## Examples

``` r
# \donttest{
data(phq9)
items <- phq9[1:300, 2:5]  # 300 respondents, PHQ-9 items q2-q5 (0-3)
gender <- phq9$gender[1:300]

# Basic tile plot
RMplotTile(items)


# With percentages
RMplotTile(items, percent = TRUE)


# Faceted by an external grouping variable
RMplotTile(items, group = gender)
#> 10 row(s) with NA in `group` dropped.


# With custom labels and tighter cutoff
RMplotTile(items,
           group = gender,
           group_labels = c("Women", "Men"),
           cutoff = 5,
           facet_ncol = 2)
#> 10 row(s) with NA in `group` dropped.


# Underlying counts as a data.frame
RMplotTile(items, group = gender, output = "dataframe")
#> 10 row(s) with NA in `group` dropped.
#>     group item item_label category   n percentage
#> 1  Female   q2         q2        0  22       10.3
#> 2  Female   q2         q2        1  63       29.6
#> 3  Female   q2         q2        2  55       25.8
#> 4  Female   q2         q2        3  73       34.3
#> 5  Female   q3         q3        0  27       12.7
#> 6  Female   q3         q3        1  51       23.9
#> 7  Female   q3         q3        2  41       19.2
#> 8  Female   q3         q3        3  94       44.1
#> 9  Female   q4         q4        0   8        3.8
#> 10 Female   q4         q4        1  45       21.1
#> 11 Female   q4         q4        2  51       23.9
#> 12 Female   q4         q4        3 109       51.2
#> 13 Female   q5         q5        0  25       11.7
#> 14 Female   q5         q5        1  52       24.4
#> 15 Female   q5         q5        2  55       25.8
#> 16 Female   q5         q5        3  81       38.0
#> 17   Male   q2         q2        0   9       11.7
#> 18   Male   q2         q2        1  20       26.0
#> 19   Male   q2         q2        2  13       16.9
#> 20   Male   q2         q2        3  35       45.5
#> 21   Male   q3         q3        0   9       11.7
#> 22   Male   q3         q3        1  16       20.8
#> 23   Male   q3         q3        2  18       23.4
#> 24   Male   q3         q3        3  34       44.2
#> 25   Male   q4         q4        0   6        7.8
#> 26   Male   q4         q4        1  14       18.2
#> 27   Male   q4         q4        2  16       20.8
#> 28   Male   q4         q4        3  41       53.2
#> 29   Male   q5         q5        0  14       18.2
#> 30   Male   q5         q5        1  14       18.2
#> 31   Male   q5         q5        2  23       29.9
#> 32   Male   q5         q5        3  26       33.8
# }
```
