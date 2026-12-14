# The rules row of one enricher, or a refusal naming what is available. Reading
# the enricher from the table is what makes one function serve all of them.
#
# This is the lookup ONLY. The requirement that an enricher declare its gene
# column belongs to the chart that draws links and not to every chart that reads
# a report: a lollipop of enriched terms needs no genes, so checking here would
# refuse six enrichers a chart that can draw all seven.
.enrich_rules_get <- function(enricher, ssEnv) {

  formats <- as.data.frame(ssEnv$key_enrichment_format)
  row_index <- which(tolower(as.character(formats$label)) == tolower(enricher))

  if (length(row_index) == 0L)
    stop("unknown enricher '", enricher, "'. Known: ",
         paste(formats$label, collapse = ", "))

  formats[row_index[1], ]
}

# The gene columns of an enricher, or a refusal. Only a chart that links genes
# to terms needs this, which is why it is not part of the lookup above.
.enrich_rules_gene_columns_get <- function(rules, ssEnv) {

  gene_columns <- trimws(as.character(rules$column_of_genes))

  if (length(gene_columns) == 0L || is.na(gene_columns) ||
      !nzchar(gene_columns)) {
    formats <- as.data.frame(ssEnv$key_enrichment_format)
    declared <- formats$label[nzchar(as.character(formats$column_of_genes))]
    stop("enricher '", as.character(rules$label), "' does not declare which ",
         "column of its report holds the genes, so there is nothing to link. ",
         "Add column_of_genes for it in the enrichment format table. ",
         "Enrichers that declare it: ", paste(declared, collapse = ", "))
  }

  util_string_split_clean(gene_columns)
}
