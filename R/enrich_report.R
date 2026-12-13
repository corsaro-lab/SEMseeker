# The report with the four columns the chart needs under fixed names, taken from
# the rules row of the enricher. The report on disk carries the enricher's own
# names: `highest_p` for pathfindR, `FDR` for WebGestalt, `Score` for
# phenolyzer. Renaming once here is what lets the drawing below know nothing
# about which enricher it is drawing.
.enrich_report_canonical_get <- function(report, rules) {

  wanted <- c(ID = as.character(rules$column_of_id),
              Description = as.character(rules$column_of_description),
              P_Value = as.character(rules$column_of_adj_pvalue),
              Enrichment = as.character(rules$column_of_enrichment))

  absent <- wanted[!(wanted %in% colnames(report))]
  if (length(absent) > 0L)
    stop("the ", as.character(rules$label), " report does not have the ",
         "column(s) its format declares: ",
         paste(sprintf("%s (for %s)", absent, names(absent)),
               collapse = ", "),
         ". Columns present: ", paste(colnames(report), collapse = ", "))

  for (canonical_name in names(wanted))
    colnames(report)[colnames(report) == wanted[[canonical_name]]] <-
      canonical_name

  if (nrow(report) == 0L)
    return(NULL)

  # A category is needed to split the charts. A report without one is one
  # category, which is true and keeps the chart drawable.
  if (!("SS_CATEGORY" %in% colnames(report)))
    report$SS_CATEGORY <- "ALL"

  report
}
