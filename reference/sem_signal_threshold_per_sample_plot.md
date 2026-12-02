# Signal of one probe against the reference envelope, across samples

One point per sample for a single probe: the raw signal on the y axis,
the sample on the x, the reference envelope of that probe drawn as
horizontal lines, and each excursion labelled with how far outside it
fell.

## Usage

``` r
sem_signal_threshold_per_sample_plot(
  probe,
  sample_sheet,
  samples_selection = NULL,
  show_labels = TRUE,
  label_font_size = 3,
  overwrite = FALSE,
  result_folder = NULL
)
```

## Arguments

- probe:

  character. The probe held fixed, by its position, as \`CHR_START\`
  (e.g. \`"11_2721619"\`), the AREA of the PROBE pivots. SEMseeker
  indexes its results by coordinates only; a probe id of a manufacturer
  (\`"cg..."\`) is refused.

- sample_sheet:

  data.frame carrying \`Sample_ID\` and \`Sample_Group\`.

- samples_selection:

  character vector of sample names, or \`NULL\` for all.

- show_labels:

  logical. Draw the names of the envelope lines. The deltas are drawn
  either way: they are the content, not a decoration.

- label_font_size:

  numeric. Size of the delta labels.

- overwrite:

  logical. Redraw when the file exists.

- result_folder:

  character. The folder a previous \`semseeker()\` run wrote, to reopen
  its results in a new R session; the chart is written under its
  \`Chart/\` folder. \`NULL\` (the default) uses the session already
  open, as right after \`semseeker()\`. A folder without
  \`Log/session_info.rds\` is refused.

## Value

Invisibly the path of the file written, or \`NULL\` when the signal
pivot or the thresholds of that probe are not there.

## Details

This is the chart that says \*why\* a sample is an event at a probe,
where \[sem_marker_value_per_sample_plot()\] says \*that\* it is one.
They are two questions and therefore two doors, over the same layout.

## The labels that had never been drawn

Through 0.99.6 the delta annotation of this chart was built with
\`ifelse(delta_label_value, "")\`, a two-argument call. It raises
nothing: the character vector coerces to \`NA\`, \`ifelse\` returns
\`NA\`, and \`geom_text\` draws nothing. So the distance of each
excursion - the only quantitative content of the chart, and the reason
it carries a \`label_font_size\` parameter - had never appeared on a
single image, and no error anywhere said so. A defect that raises is
found the first time the code runs; this one needed someone to notice
that a label was missing from a picture.

## Where the segment starts

At the threshold the point crossed, not at zero. The length of the
segment is then the excursion itself, which is what the chart is about,
and it is the same number the label states. A sample inside the envelope
gets a segment of zero length rather than a line down to the axis,
because it has no excursion to show.

## Examples

``` r
# The raw signal of one probe against the envelope computed from the
# reference samples. The envelope is read from the study, never recomputed:
# a threshold recomputed on the samples at hand is a different threshold.
sample_sheet <- data.frame(
  Sample_ID    = c("CASE_1", "CASE_2", "REF_1"),
  Sample_Group = c("Case", "Case", "Reference")
)
if (FALSE) { # \dontrun{
sem_signal_threshold_per_sample_plot(
  probe = "cg11680158", sample_sheet = sample_sheet
)
} # }
```
