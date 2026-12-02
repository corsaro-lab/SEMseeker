# Circos plot of an enrichment result: the genes of each term, and where they sit

Draws one circular plot per key of the study: the genome as an ideogram,
the genes an enrichment implicated as labels around it, the enriched
terms laid out on a pseudo-chromosome, and a link from each gene to the
term it belongs to. Which enrichment is read is a parameter, the way it
is for \[enrichment_analysis()\], so one door covers every enricher
whose report declares where its genes are.

## Usage

``` r
enrich_circos_plot(
  enricher,
  inference_details,
  terms_selection = NULL,
  statistic_parameter = "",
  pvalue_column = "PVALUE_ADJ_ALL_BH",
  significance = TRUE,
  overwrite = FALSE,
  result_folder = NULL
)
```

## Arguments

- enricher:

  character. The enricher to read, as its \`label\` appears in
  \`ssEnv\$key_enrichment_format\`, e.g. \`"pathfindR"\`.

- inference_details:

  data.frame. One row per request, the same shape
  \[association_analysis()\] takes. One chart is drawn per row and per
  key.

- terms_selection:

  character vector of term identifiers to keep, or \`NULL\` for all of
  them. A whole-genome circos of every enriched term is unreadable, so
  naming the terms is the normal case rather than the exception.

- statistic_parameter:

  character. As in the enrichment run that produced the report, because
  it is part of the name of the file to read.

- pvalue_column:

  character. Likewise.

- significance:

  logical. Likewise.

- overwrite:

  logical. Redraw when the file exists.

- result_folder:

  character. The folder a previous \`semseeker()\` run wrote, to reopen
  its results in a new R session; the chart is written under its
  \`Chart/\` folder. \`NULL\` (the default) uses the session already
  open, as right after \`semseeker()\`. A folder without
  \`Log/session_info.rds\` is refused.

## Value

Invisibly a character vector of the files written, which is empty when
no report of that enricher was found.

## What this replaces, and why one door and not two

Through 0.99.6 the circos drawing existed twice.
\`enrich_pathfindR_circlize()\` read a pathfindR report, built the
gene-to-term pairs and drew; \`plot_area_plot_circlize()\` held the same
thirteen drawing lines and nothing else - it was an extraction of that
drawing left half done, and the frame it drew its links from,
\`results\`, was never assigned and was never a parameter, so it raised
\`object 'results' not found\` on the line that chose the link colours.
There was no second chart, only a second copy of one.

Both also drew the ideogram of the wrong genome whenever a study was not
hg19: they called \`circlize::read.cytoband()\` with no species, and the
session has recorded \`genome_build\` all along.

## The enricher is dispatched through the rules table

\`ssEnv\$key_enrichment_format\` already says, per enricher, which
column of its report holds the identifier, the description, the adjusted
p-value and the enrichment. It did not say which column holds the
\*\*genes\*\*, which is the one thing a circos needs, because nothing in
the package had ever read a gene list out of any report except
pathfindR's. The table now carries \`column_of_genes\`, \`+\`-separated
when an enricher splits its genes across more than one column, as
pathfindR does with \`Up_regulated\` and \`Down_regulated\`.

Six of the seven enrichers have that field empty, and this function
\*\*refuses\*\* them by name rather than drawing an empty circle.
Filling one in is a single table entry, and it should be filled by
someone looking at that enricher's report rather than guessed from its
documentation: a chart drawn from a column that does not exist is a
chart of nothing, and an empty circos looks exactly like a study with no
enrichment.

## Examples

``` r
# The chart reads an enrichment report, so it needs a result folder where an
# enrichment has already run. Its first argument is the enricher, named as
# the rules table names it:
inference_details <- data.frame(
  independent_variable = "Sample_Group",
  family_test          = "wilcoxon",
  transformation_y     = "none",
  aggregation          = "MEAN",
  scope                = "INSTANCE"
)
if (FALSE) { # \dontrun{
enrich_circos_plot(
  enricher          = "pathfindR",
  inference_details = inference_details,
  terms_selection   = c("hsa04110", "hsa04151")
)
} # }
```
