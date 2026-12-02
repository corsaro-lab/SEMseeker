# Marker value of one probe across samples

One point per sample for a single probe: the value of the marker on the
y axis, the sample on the x, and the colour saying whether that sample
is a hyper-methylation event at this probe, a hypo-methylation event, a
reference sample or none of those.

## Usage

``` r
sem_marker_value_per_sample_plot(
  marker,
  figure,
  probe,
  sample_sheet,
  samples_selection = NULL,
  overwrite = FALSE,
  result_folder = NULL
)
```

## Arguments

- marker:

  character. Marker name, e.g. \`"MUTATIONS"\`, \`"DELTAS"\`.

- figure:

  character. The figure whose values go on the y axis.

- probe:

  character. The probe held fixed, by its position, as \`CHR_START\`
  (e.g. \`"11_2721619"\`), the AREA of the PROBE pivots. SEMseeker
  indexes its results by coordinates only; a probe id of a manufacturer
  (\`"cg..."\`) is refused.

- sample_sheet:

  data.frame carrying \`Sample_ID\` and \`Sample_Group\`.

- samples_selection:

  character vector of sample names, or \`NULL\` for all the samples the
  pivot carries.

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

It is the transpose of \[sem_marker_value_per_probe_plot()\], over the
same layout, and the pair is what the two halves of the old Manhattan
family were trying to be.

## Through 0.99.6 this was \`anno_manhattan_plot_marker_per_probe()\`

That function had a manual page and could not produce a chart. Measured
on 2026-10-04 it called \`core_init_env()\` from inside a chart and then
\`io_get_pivot_both()\`, where the cache path was a variable that
function never assigned, so the normal branch raised \`object not
found\` after completing all of its work. It also scanned every marker
to compute five probe statistics, wrote them to a CSV, and drew ten
charts per call, which is why asking it for one chart was not possible.
The statistics are now \[sem_probe_select_by_statistic()\] and the chart
draws the probe it is given: two calls instead of one, and a chart whose
subject is in its own arguments.

## The name says the axis

\`per_sample\` means one point per sample, which is the x axis, and the
probe is what the chart holds fixed. That is the opposite of what the
old name's \`per_probe\` meant, and it is the convention the rest of
this family uses: the axis is in the name, the fixed subject is in the
signature.

## Reference samples are a class, not a filter

A sample whose \`Sample_Group\` is \`Reference\` is drawn in its own
colour rather than removed. The thresholds this probe is judged against
were computed from those samples, so seeing where they sit is how a
reader judges whether an event is a real excursion or an artefact of a
narrow reference envelope. The class overrides the direction: a
reference sample is marked as a reference even where its own signal sits
outside the envelope it helped define.

## Examples

``` r
# One probe held fixed, a point per sample. Which probe is worth looking at
# is a separate question, answered by the cohort burden distribution rather
# than by this chart.
sample_sheet <- data.frame(
  Sample_ID    = c("CASE_1", "CASE_2", "REF_1"),
  Sample_Group = c("Case", "Case", "Reference")
)
if (FALSE) { # \dontrun{
sem_marker_value_per_sample_plot(
  marker = "DELTAS", figure = "BOTH", probe = "cg11680158",
  sample_sheet = sample_sheet
)
} # }
```
