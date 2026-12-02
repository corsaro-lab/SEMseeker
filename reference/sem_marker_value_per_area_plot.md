# Marker values per instance of a region class, coloured by phenotype

One point per sample per instance of the region class - one column of
points per gene, per island, per cytoband - with the points jittered so
overlapping samples stay visible and filled by the phenotype. It answers
"how is this marker distributed across the instances of this class, and
do the phenotypes sit differently within them", which is a description
and not a test: no p-value is computed or drawn.

## Usage

``` r
sem_marker_value_per_area_plot(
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

  character. SEM marker to plot, e.g. \`"MUTATIONS"\`, \`"DELTARP"\`,
  \`"SIGNAL"\`.

- figure:

  character. The figure of that marker: \`"HYPER"\` or \`"HYPO"\` for
  the epimutation markers, \`"BETA"\` or \`"MVALUE"\` for \`SIGNAL\`.

- area, subarea:

  character. The region class, e.g. \`"GENE"\` and \`"TSS1500"\`.

- phenotype_column:

  character. Sample sheet column the fill is taken from, e.g.
  \`"Sample_Group"\`.

- sample_sheet:

  data.frame. The sample sheet the phenotype is read from.

- areas_selection:

  character vector. Instances to keep, \`NULL\` for all.

- aggregation:

  character. How a block holding more than one position was reduced:
  \`"SUM"\`, \`"MEAN"\`, \`"MEDIAN"\`, \`"VARIANCE"\`, \`"IQR"\`,
  \`"MODELOW"\`, \`"MODEHIGH"\`, \`"VALUE"\`. It is the sixth coordinate
  of the pivot, so it is part of both the file read and the file
  written: two aggregations of the same class are two different charts
  and must not overwrite each other. It may be left \`NULL\` only where
  it resolves on its own, on the per-position area classes.

- overwrite:

  logical. Redraw when the file exists. \`FALSE\` by default, like the
  other charts.

- result_folder:

  character. The folder a previous \`semseeker()\` run wrote, to reopen
  its results in a new R session; the chart is written under its
  \`Chart/\` folder. \`NULL\` (the default) uses the session already
  open, as right after \`semseeker()\`. A folder without
  \`Log/session_info.rds\` is refused.

## Value

Invisibly the path of the file written, or \`NULL\` when there was
nothing to draw.

## It is not a Manhattan plot, and it used to be called one

Through 0.99.5 this was \`plot_manhattan_plot_per_area()\`. A Manhattan
plot puts genomic position on the x axis and a significance on the y;
this puts a categorical region-class instance on the x and a marker
value on the y, which is a different chart answering a different
question.

The two functions that did draw a Manhattan plot,
\`anno_manhattan_plot_marker_per_probe()\` and
\`sem_manhattan_plot_marker_per_sample()\`, could not run either, and
are gone: \[sem_marker_value_per_sample_plot()\] and
\[sem_marker_value_per_probe_plot()\] replace them over one shared
layout. The three doors name their x axis the same way: \`per_area\`,
\`per_sample\` and \`per_probe\` each say what one point is, and the
subject the chart holds fixed is an argument.

## What it could not do before

The old function could never draw anything, for reasons that compounded:

- it called \`io_pivot_to_long_format()\` with four arguments where six
  are required - \`phenotype_column\` and \`sample_sheet\` have no
  defaults and are used - so it stopped there, before any drawing;

- it read \`pivot_data\[, area\]\`, but the long frame names that column
  \`AREA\`, so with \`area = "GENE"\` the subscript was an undefined
  column;

- \`scale_fill_gradient()\` is continuous while a phenotype is usually
  categorical, which is \`Discrete value supplied to a continuous
  scale\`;

- \`color = as.numeric(pivot_data\[, area\])\` coerced gene symbols, so
  the colour was a vector of \`NA\`;

- its documentation promised a saved PNG and the body saved nothing, it
  returned the plot object - so the error surfaced only when something
  tried to render it, which is why calling it appeared to work;

- \`family\` and \`adjust_method\` were in the signature and never used,
  and \`only_significant_areas\` had an empty body.

## Two deliberate changes of behaviour

The scale of the fill now follows the TYPE of the phenotype: a discrete
scale for a factor or a character, a gradient for a number. A phenotype
in this package is usually a group, so the continuous scale was wrong
for the common case rather than the rare one.

And negative values are drawn where they are. The old body floored them
with \`ifelse(VALUE \< 0, 0, VALUE)\`, which is dead for every count and
delta marker because those are non-negative by construction - but
\`SIGNAL\` on the \`MVALUE\` figure is negative for about half its
range, and flooring drew all of that at zero.

\`only_significant_areas\` is gone rather than implemented. Restricting
to the significant instances means reading the inference file and
deciding which adjustment family defines significance, which is a
different piece of work; to look at a chosen set of instances, name them
in \`areas_selection\`.

## Examples

``` r
# The chart reads a stored pivot, so it needs a result folder from a
# completed run. Its arguments are the coordinates of that pivot plus the
# sample sheet the fill is taken from:
sample_sheet <- data.frame(
  Sample_ID    = c("CASE_1", "REF_1"),
  Sample_Group = c("Case", "Reference")
)
if (FALSE) { # \dontrun{
sem_marker_value_per_area_plot(
  marker = "MUTATIONS", figure = "HYPER", area = "GENE", subarea = "WHOLE",
  phenotype_column = "Sample_Group", sample_sheet = sample_sheet,
  aggregation = "SUM"
)
} # }
```
