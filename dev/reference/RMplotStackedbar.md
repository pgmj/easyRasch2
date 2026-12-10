# Stacked bar chart of item response distributions

Draws one horizontal bar per item, divided into segments coloured by
response category, with the count in each segment. A descriptive plot
for use before any model is fitted.

## Usage

``` r
RMplotStackedbar(
  data,
  item_labels = NULL,
  category_labels = NULL,
  show_n = TRUE,
  show_percent = FALSE,
  text_color = "sienna1",
  text_size = 3,
  min_label_n = 0L,
  viridis_option = "D",
  viridis_end = 0.99,
  title = "Item responses"
)
```

## Arguments

- data:

  A data.frame in wide format containing only the item response columns.
  Each column is one item, each row is one person. All columns must be
  numeric (integer-valued). Response categories may be coded starting
  from 0 or 1. Do not include person IDs, grouping variables, or other
  non-item columns.

- item_labels:

  An optional character vector of descriptive labels for the items
  (y-axis). Must be the same length as `ncol(data)`. If `NULL` (the
  default), column names are used.

- category_labels:

  An optional character vector of labels for the response categories
  (legend). Must be the same length as the number of response categories
  spanning from the minimum to the maximum observed value, ordered from
  lowest to highest category. If `NULL` (the default), numeric category
  values are used.

- show_n:

  Logical. If `TRUE` (the default), the count of responses is displayed
  as a text label inside each bar segment.

- show_percent:

  Logical. Show the percentage of responses in each segment. With
  `show_n = TRUE` as well, the label is "n (p%)". Default `FALSE`.

- text_color:

  Character. Colour for the count/percentage labels. Default is
  `"sienna1"`.

- text_size:

  Numeric. Size of the count/percentage labels. Default is `3`.

- min_label_n:

  Integer. Minimum count required for a label to be displayed within a
  bar segment. Segments with fewer responses are left unlabelled to
  avoid clutter. Default is `0L` (all segments labelled).

- viridis_option:

  Character. Viridis palette option. One of `"A"` through `"H"`. Default
  is `"D"`.

- viridis_end:

  Numeric in \\\[0, 1\]\\. End point of the viridis colour scale.
  Default is `0.99`.

- title:

  Character. Plot title. Default is `"Item responses"`.

## Value

A [ggplot2::ggplot](https://ggplot2.tidyverse.org/reference/ggplot.html)
object.

## Details

Items are displayed on the y-axis in the same order as the columns in
`data` (first column at the top). Each bar is divided into segments
representing response categories, with the lowest category on the left
and the highest on the right. The total bar length equals the number of
non-missing responses for that item.

Categories with zero responses still appear in the legend but produce no
visible bar segment, which helps identify gaps in the response
distribution.

The caption gives the sample size in the form
`n = X respondents (policy)`. Missing responses are kept, and each bar
counts the responses to that item.

The data must have at least 2 numeric (integer-valued) columns and at
least 1 row.

## See also

[`RMplotBar()`](https://pgmj.github.io/easyRasch2/dev/reference/RMplotBar.md),
[`RMplotTile()`](https://pgmj.github.io/easyRasch2/dev/reference/RMplotTile.md)

## Examples

``` r
if (requireNamespace("ggplot2", quietly = TRUE)) {
  data(phq9)
  items <- phq9[1:300, 2:5]  # 300 respondents, PHQ-9 items q2-q5 (0-3)

  # Basic stacked bar chart
  RMplotStackedbar(items)

  # With custom item and category labels
  RMplotStackedbar(
    items,
    item_labels     = c("Mood", "Sleep", "Energy", "Appetite"),
    category_labels = c("Not at all", "Several days",
                        "More than half the days", "Nearly every day")
  )

  # Show percentages, suppress small segments
  RMplotStackedbar(
    items,
    show_percent = TRUE,
    show_n       = FALSE,
    min_label_n  = 5
  )
}

```
