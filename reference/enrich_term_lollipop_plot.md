# Lollipop plot of the enriched terms of a study

One row per enriched term, the term's significance on the x axis, the
size of each point its fold enrichment, and its colour and shape a
column of the report chosen by the caller. One chart per category of
term, because a GO biological process and a KEGG pathway are not
comparable on one axis.

## Usage

``` r
enrich_term_lollipop_plot(
  enricher,
  inference_details,
  group_column = "MARKER",
  sort_column = "SS_RANK",
  top = 50L,
  statistic_parameter = "",
  pvalue_column = "PVALUE_ADJ_ALL_BH",
  significance = TRUE,
  overwrite = FALSE,
  result_folder = NULL
)
```

## Arguments

- enricher:

  character. The enricher whose report to read, as its \`label\` appears
  in \`ssEnv\$key_enrichment_format\`.

- inference_details:

  data.frame. One row per request. One chart is drawn per row, per key
  and per category of term.

- group_column:

  character. Column of the report that gives each point its colour and
  shape, e.g. \`"MARKER"\`, \`"SS_CATEGORY"\`, \`"PHENOTYPE"\`. A column
  the report does not have is refused, with the available ones named.

- sort_column:

  character. Column the terms are ordered by before the top ones are
  kept, e.g. \`"SS_RANK"\`.

- top:

  integer. How many distinct terms to keep.

- statistic_parameter, pvalue_column, significance:

  As in the enrichment run that produced the report, because they are
  part of the name of the file to read.

- overwrite:

  logical. Redraw when the file exists.

- result_folder:

  character. The folder a previous \`semseeker()\` run wrote, to reopen
  its results in a new R session; the chart is written under its
  \`Chart/\` folder. \`NULL\` (the default) uses the session already
  open, as right after \`semseeker()\`. A folder without
  \`Log/session_info.rds\` is refused.

## Value

Invisibly a character vector of the files written, empty when no report
of that enricher was found.

## Details

It is the second door of the same family as \[enrich_circos_plot()\]:
both read the report the enrichment run wrote, both take the enricher as
a parameter and resolve its column names through
\`ssEnv\$key_enrichment_format\`, so neither knows anything about a
particular enricher.

## Through 0.99.6 this was \`enrich_lollipop_plot()\`, and it could not run

Measured on 2026-10-05, against a report of the shape the pipeline
actually writes, three defects, each sufficient on its own:

\* \`performance_category\` was used six times - for the colour, the
shape, both legend titles, a factor conversion and a level count - and
was never assigned, was not a parameter, and exists nowhere in the
package. The call ended in \`object 'performance_category' not found\`.
It is now \`group_column\`, a parameter, validated against the report.
\* the \`ggplot\` object was never assigned. The whole chart was built
as an expression statement inside a \`for\` loop, where a value is not
printed, and then \`ggsave()\` was called \*\*without\*\* a \`plot\`
argument, so it saved \`last_plot()\` - whatever had been displayed most
recently, which inside that loop is nothing or a chart belonging to
something else. \* the descriptions were starred with
\`data_to_plot\$by_keyword\`, a column produced only by
\`enrich_taxonomies_armonyser()\`, which has no callers. The report the
live pipeline writes has no such column, so after fixing the first
defect this one assigned a zero-length vector to a column of n rows. The
star is now drawn when the column is there and skipped when it is not,
because it is an optional annotation from a chain that is currently
dead.

## A p-value of exactly zero

An enricher that reports \`0\` is reporting "below what I can
represent", not "impossible". On a \`-log10\` axis that is an infinity,
which drops the point and silently removes the most significant term
from the chart. Zeroes are replaced by the smallest positive value in
the same report, so the term stays on the chart at the edge of what that
run could resolve. The substitution is a floor and not a measurement: it
says the term is at least this significant.

## Examples

``` r
# The chart reads an enrichment report, so it needs a result folder where an
# enrichment has already run. The enricher and the column that groups the
# points are its two choices:
inference_details <- data.frame(
  independent_variable = "Sample_Group",
  family_test          = "wilcoxon",
  transformation_y     = "none",
  aggregation          = "MEAN",
  scope                = "INSTANCE"
)
if (FALSE) { # \dontrun{
enrich_term_lollipop_plot(
  enricher          = "pathfindR",
  inference_details = inference_details,
  group_column      = "MARKER"
)
} # }
```
