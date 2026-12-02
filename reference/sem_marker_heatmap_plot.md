# Heatmap of a marker across samples and areas

One tile per (sample, area) pair: the value of the marker as the fill,
the areas along the x axis and the samples along the y, ordered so that
the phenotype groups are contiguous. It is the chart that answers
whether a pattern belongs to a group of samples or to a handful of them.

## Usage

``` r
sem_marker_heatmap_plot(
  marker,
  figure,
  area,
  subarea,
  phenotype_column,
  sample_sheet,
  areas_selection = NULL,
  aggregation = NULL,
  overwrite = FALSE,
  result_folder = NULL
)
```

## Arguments

- marker:

  character. Marker name, e.g. \`"MUTATIONS"\`, \`"DELTAS"\`.

- figure:

  character. \`"HYPER"\`, \`"HYPO"\` or \`"BOTH"\`.

- area, subarea:

  character. The region class, e.g. \`"GENE"\`, \`"WHOLE"\`.

- phenotype_column:

  character. Sample sheet column the rows are grouped by.

- sample_sheet:

  data.frame carrying \`Sample_ID\` and that column.

- areas_selection:

  character vector of instances to keep, \`NULL\` for all. A heatmap of
  every gene is a stripe, so naming the areas is the normal case.

- aggregation:

  character. The sixth coordinate of the pivot, as in
  \[sem_marker_value_per_area_plot()\].

- overwrite:

  logical. Redraw when the file exists.

- result_folder:

  character. The folder a previous \`semseeker()\` run wrote, to reopen
  its results in a new R session; the chart is written under its
  \`Chart/\` folder. \`NULL\` (the default) uses the session already
  open, as right after \`semseeker()\`. A folder without
  \`Log/session_info.rds\` is refused.

## Value

Invisibly the path of the file written, or \`NULL\` when there was
nothing to draw.

## Details

It reads through the same path as \[sem_marker_value_per_area_plot()\]
and shows the same numbers; that chart collapses the samples into a
cloud per area, this one keeps every sample on its own row. The first
answers "which areas", the second "which samples".

## Through 0.99.6 this was \`plot_create_heatmap()\`, and it was dead six times over

It had a manual page, no caller, and could not have run. Measured on
2026-10-05:

\* \`for (g in seq_len(sample_group_comb))\` where \`sample_group_comb\`
is the matrix \`combn()\` returns. On a character matrix \`seq_len\`
fails; on a numeric one it returns \`1\`, using the first element as the
length. Either way the loop never iterated over the pairs of sample
groups it was written to compare, and \`g\` was never read inside the
body. \* it called \`read_annotated_bed()\`, which does not exist in the
package. \* the body filtered on the whole \`sample_group_comb\` matrix
rather than on pair \`g\`, so it was not a pairwise comparison at all,
and the title and the file name pasted the entire matrix - which means
every iteration would have written the same file. \* the reshape cast on
\`SUBAREA\`, a column the line above had just set to a single constant,
so it produced one column; the guard three lines later requires more
than two columns and was therefore always false. \*\*The heatmap could
not be reached even with everything else fixed.\*\* \* \`width = 2480 /
ssEnv\$plot_resolution\`, and that field holds the string \`"print"\`.
\* the melt dropped \`SAMPLEID\` into the variables, poisoning the fill
column with sample names.

Its data source is gone as well: the per-marker annotated bed files it
read were replaced by the parquet pivots, so this is a rewrite on the
current storage rather than a repair.

## The fill scale follows the marker, not a fixed ramp

A diverging ramp centred on zero is right for a marker that can be
negative, which the deltas are, and misleading for one that cannot,
which the counts are not: on non-negative data it spends half its range
on values that do not occur and makes a small count look like a
mid-point. The scale is chosen from whether the values actually cross
zero.

## Why the samples are ordered by phenotype

A heatmap is read by looking for blocks. If the rows are in the order
the pivot happens to store them, a pattern that belongs entirely to one
group is scattered across the picture and invisible. The predecessor's
intent was a colour strip beside the rows; ordering achieves the same
reading without a second legend competing with the fill.

## Examples

``` r
# The chart reads a stored pivot, so it needs a result folder from a
# completed run. Its arguments are that pivot's coordinates plus the column
# the samples are grouped by:
sample_sheet <- data.frame(
  Sample_ID    = c("CASE_1", "CASE_2", "REF_1"),
  Sample_Group = c("Case", "Case", "Reference")
)
if (FALSE) { # \dontrun{
sem_marker_heatmap_plot(
  marker = "MUTATIONS", figure = "HYPER", area = "GENE", subarea = "WHOLE",
  phenotype_column = "Sample_Group", sample_sheet = sample_sheet,
  aggregation = "SUM", areas_selection = c("BRCA1", "TP53")
)
} # }
```
