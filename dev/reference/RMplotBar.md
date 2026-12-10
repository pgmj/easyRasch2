# Bar chart of item response distributions

Draws one panel per item with the response categories on the x-axis and
the percentage of responses on the y-axis, with the count on each bar. A
descriptive plot for use before any model is fitted.

## Usage

``` r
RMplotBar(
  data,
  item_labels = NULL,
  category_labels = NULL,
  ncol = 1L,
  label_wrap = 25L,
  text_y = 6,
  viridis_option = "A",
  viridis_end = 0.9,
  font = "sans"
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
  (facet strips). Must be the same length as `ncol(data)`. If `NULL`
  (the default), column names are used. Labels are displayed as
  `"column_name - label"`.

- category_labels:

  An optional character vector of labels for the response categories
  (x-axis). Must be the same length as the number of response categories
  spanning from the minimum to the maximum observed value. If `NULL`
  (the default), numeric category values are used.

- ncol:

  Integer. Number of columns in the faceted layout. Default is `1L`.

- label_wrap:

  Integer. Number of characters per line in facet strip labels before
  wrapping. Default is `25L`.

- text_y:

  Numeric. Vertical position (in percent units) for the count labels on
  each bar. Adjust upward if bars are tall. Default is `6`.

- viridis_option:

  Character. Viridis palette option for the count-text colour. One of
  `"A"` through `"H"`. Default is `"A"`.

- viridis_end:

  Numeric in \\\[0, 1\]\\. End point of the viridis colour scale for
  count text. Adjust if text is hard to read against the bar colours.
  Default is `0.9`.

- font:

  Character. Font family for all text. Default is `"sans"`.

## Value

A [ggplot2::ggplot](https://ggplot2.tidyverse.org/reference/ggplot.html)
object.

## Details

Each item is displayed as a separate facet panel with the item label in
the strip on the left side. Bars are coloured by response category using
the viridis palette. Each bar shows the count (`n = X`) as text.

The caption gives the sample size in the form
`n = X respondents (policy)`. Missing responses are kept, and each bar
counts the responses to that item.

The data must have at least 2 numeric (integer-valued) columns and at
least 1 row.

## See also

[`RMplotStackedbar()`](https://pgmj.github.io/easyRasch2/dev/reference/RMplotStackedbar.md),
[`RMplotTile()`](https://pgmj.github.io/easyRasch2/dev/reference/RMplotTile.md)

## Examples

``` r
if (requireNamespace("ggplot2", quietly = TRUE)) {
  data(phq9)
  items <- phq9[1:300, 2:5]  # 300 respondents, PHQ-9 items q2-q5 (0-3)

  # Basic response distribution plot
  RMplotBar(items)

  # With custom item labels
  RMplotBar(
    items,
    item_labels = c("Mood", "Sleep", "Energy", "Appetite")
  )

  # Two-column layout with wrapped labels
  RMplotBar(
    items,
    item_labels = c(
      "Feeling down, depressed, or hopeless",
      "Trouble falling or staying asleep, or sleeping too much",
      "Feeling tired or having little energy",
      "Poor appetite or overeating"
    ),
    ncol = 2, label_wrap = 20
  )

  # With custom category labels
  RMplotBar(
    items,
    category_labels = c("Not at all", "Several days",
                        "More than half the days", "Nearly every day")
  )
}

```
