# Marker value of one sample across probes

One point per probe for a single sample: the value of the marker on the
y axis, the probe on the x, and the colour saying whether that probe is
a hyper-methylation event, a hypo-methylation event or neither for this
sample.

## Usage

``` r
sem_marker_value_per_probe_plot(
  marker,
  figure,
  sample_name,
  probes_selection = NULL,
  overwrite = FALSE,
  result_folder = NULL
)
```

## Arguments

- marker:

  character. Marker name, e.g. \`"MUTATIONS"\`, \`"DELTAS"\`.

- figure:

  character. The figure whose values go on the y axis: \`"HYPER"\`,
  \`"HYPO"\` or \`"BOTH"\`.

- sample_name:

  character. The sample held fixed. Must be a column of the pivot.

- probes_selection:

  character vector of probe positions as \`CHR_START\` (e.g.
  \`"11_2721619"\`), or \`NULL\` for all. A probe id of a manufacturer
  (\`"cg..."\`) is refused: SEMseeker indexes its results by coordinates
  only.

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

## Through 0.99.6 this was \`sem_manhattan_plot_marker_per_sample()\`

That function was exported, documented, and could not run. Measured on
2026-10-04:

\* it called \`core_init_env()\` from inside a chart, asking the session
for a figure named \`BOTH\`, which the figure vocabulary refuses: the
call ended in \`Unrecognised argument(s) ... figures = BOTH\` before
anything was read. A chart does not re-initialise the session, and this
one takes the session as it finds it, which removes the failure rather
than working around it. \* past that it read pivots through
\`io_pivot_file_name()\`, the \`.csv\` variant. Nothing in the package
has written a CSV pivot since the move to parquet, so \`file.exists()\`
was false for every marker, every marker was dropped, and the function
would have returned having drawn nothing and said nothing. \* it dropped
markers with \`tempKeys \<- tempKeys\[-k\]\` while indexing a different
vector by \`k\`, so after the first removal it removed the wrong
entries. \* it read \`ssEnv\$color_palette\` on its third line, before
assigning \`ssEnv\` on its eighth. The name resolved to a stale object
reachable from the namespace, so the colours came from a frozen snapshot
and not from the session the caller had configured. \* it passed \`dpi =
as.numeric(ssEnv\$plot_resolution)\`, and that field holds \`"print"\`.
The resolution was \`NA\` on every save. The field with a number in it
is \`plot_resolution_ppi\`.

## The name says the axis

\`per_probe\` means one point per probe, which is the x axis, and the
sample is what the chart holds fixed - the opposite of what the old
name's \`per_sample\` meant. The convention is the one
\`sem_marker_value_per_area_plot()\` already uses, and the argument that
is held fixed is named in the signature, so the reading is in the call
and not only in the name.

## Which probes, and why not an index range

The old signature took \`probes_range = 1000:2000\`, positions in the
row order of a file. That is not a selection anyone can reproduce or
report: it changes with the order the pivot happens to be written in.
\`probes_selection\` names the probes instead. \`NULL\` draws all of
them, which is the normal case for a Manhattan-style chart, and the
drawing drops the axis text once the names stop being readable.

## How the direction of each event is decided

The class of a probe comes from the \`HYPER\` and \`HYPO\` pivots, which
are what define a direction: a non-zero value for this sample in
\`HYPER\` is a hyper-methylation event at that probe. The value drawn
comes from \`figure\`, so the figure chooses what is on the y axis and
the direction is read from the data either way. Where neither pivot
carries a non-zero value the probe is a non-outlier and its value is
drawn at zero, because a marker value with no event behind it is not an
event.

## Examples

``` r
# One sample held fixed, a point per probe. The chart reads the probe pivots
# of the marker, so it needs a result folder from a completed run.
probes_of_interest <- c("cg11680158", "cg00000029")
if (FALSE) { # \dontrun{
sem_marker_value_per_probe_plot(
  marker = "DELTAS", figure = "BOTH", sample_name = "CASE_1",
  probes_selection = probes_of_interest
)
} # }
```
