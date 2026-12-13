# The pseudo-chromosome the enriched terms are laid out on. A name rather than a
# literal in three places, because it has to be the same string in the cytoband
# and in the links or the links land on a sector that does not exist.
.ENRICH_CIRCOS_TERM_SECTOR <- "term"

#' Circos plot of an enrichment result: the genes of each term, and where they sit
#'
#' Draws one circular plot per key of the study: the genome as an ideogram, the
#' genes an enrichment implicated as labels around it, the enriched terms laid
#' out on a pseudo-chromosome, and a link from each gene to the term it belongs
#' to. Which enrichment is read is a parameter, the way it is for
#' [enrichment_analysis()], so one door covers every enricher whose report
#' declares where its genes are.
#'
#' @section What this replaces, and why one door and not two:
#' Through 0.99.6 the circos drawing existed twice.
#' `enrich_pathfindR_circlize()` read a pathfindR report, built the gene-to-term
#' pairs and drew; `plot_area_plot_circlize()` held the same thirteen drawing
#' lines and nothing else - it was an extraction of that drawing left half done,
#' and the frame it drew its links from, `results`, was never assigned and was
#' never a parameter, so it raised `object 'results' not found` on the line that
#' chose the link colours. There was no second chart, only a second copy of one.
#'
#' Both also drew the ideogram of the wrong genome whenever a study was not
#' hg19: they called `circlize::read.cytoband()` with no species, and the
#' session has recorded `genome_build` all along.
#'
#' @section The enricher is dispatched through the rules table:
#' `ssEnv$key_enrichment_format` already says, per enricher, which column of its
#' report holds the identifier, the description, the adjusted p-value and the
#' enrichment. It did not say which column holds the **genes**, which is the one
#' thing a circos needs, because nothing in the package had ever read a gene
#' list out of any report except pathfindR's. The table now carries
#' `column_of_genes`, `+`-separated when an enricher splits its genes across
#' more than one column, as pathfindR does with `Up_regulated` and
#' `Down_regulated`.
#'
#' Six of the seven enrichers have that field empty, and this function
#' **refuses** them by name rather than drawing an empty circle. Filling one in
#' is a single table entry, and it should be filled by someone looking at that
#' enricher's report rather than guessed from its documentation: a chart drawn
#' from a column that does not exist is a chart of nothing, and an empty circos
#' looks exactly like a study with no enrichment.
#'
#' @param enricher character. The enricher to read, as its `label` appears in
#'   `ssEnv$key_enrichment_format`, e.g. `"pathfindR"`.
#' @param inference_details data.frame. One row per request, the same shape
#'   [association_analysis()] takes. One chart is drawn per row and per key.
#' @param terms_selection character vector of term identifiers to keep, or
#'   `NULL` for all of them. A whole-genome circos of every enriched term is
#'   unreadable, so naming the terms is the normal case rather than the
#'   exception.
#' @param statistic_parameter character. As in the enrichment run that produced
#'   the report, because it is part of the name of the file to read.
#' @param pvalue_column character. Likewise.
#' @param significance logical. Likewise.
#' @param overwrite logical. Redraw when the file exists.
#' @param result_folder character. The folder a previous `semseeker()` run
#'   wrote, to reopen its results in a new R session; the chart is written
#'   under its `Chart/` folder. `NULL` (the default) uses the session already
#'   open, as right after `semseeker()`. A folder without
#'   `Log/session_info.rds` is refused.
#'
#' @return Invisibly a character vector of the files written, which is empty
#'   when no report of that enricher was found.
#'
#' @examples
#' # The chart reads an enrichment report, so it needs a result folder where an
#' # enrichment has already run. Its first argument is the enricher, named as
#' # the rules table names it:
#' inference_details <- data.frame(
#'   independent_variable = "Sample_Group",
#'   family_test          = "wilcoxon",
#'   transformation_y     = "none",
#'   aggregation          = "MEAN",
#'   scope                = "INSTANCE"
#' )
#' \dontrun{
#' enrich_circos_plot(
#'   enricher          = "pathfindR",
#'   inference_details = inference_details,
#'   terms_selection   = c("hsa04110", "hsa04151")
#' )
#' }
#' @export
enrich_circos_plot <- function(enricher, inference_details,
                               terms_selection = NULL,
                               statistic_parameter = "",
                               pvalue_column = "PVALUE_ADJ_ALL_BH",
                               significance = TRUE,
                               overwrite = FALSE,
                               result_folder = NULL) {

  if (core_result_folder_open(result_folder))
    on.exit(core_env_close(), add = TRUE)
  ssEnv <- core_env_get()
  rules <- .enrich_rules_get(enricher, ssEnv)
  # Checked here, before any file is read: an enricher whose genes are not
  # declared cannot produce a link, and the refusal belongs at the door.
  .enrich_rules_gene_columns_get(rules, ssEnv)

  keys <- unique(ssEnv$keys_for_pathway)
  written <- character(0)

  for (request_index in seq_len(nrow(inference_details))) {
    inference_detail <- inference_details[request_index, ]

    for (key_index in seq_len(nrow(keys))) {
      key <- keys[key_index, ]
      suffix <- if (identical(statistic_parameter, "")) "without_signal_" else ""
      analysis_name <- enrich_analysis_name_compose(
        inference_detail, key, prefix = "", suffix = suffix,
        pvalue_column, ssEnv$alpha, significance)

      report_path <- io_file_path_build(
        io_folder_enrichment_get(inference_detail, enricher), analysis_name, "csv")
      if (!file.exists(report_path))
        next

      chart_folder <- io_folder_create(ssEnv$result_folderChart,
                                              c("CIRCOS", enricher))
      chart_path <- io_file_path_build(chart_folder, analysis_name,
                                       ssEnv$plot_format)
      if (file.exists(chart_path) && !overwrite) {
        core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
                  " chart already exists, skipped: ", chart_path)
        written <- c(written, chart_path)
        next
      }

      report <- utils::read.csv2(report_path, header = TRUE,
                                 stringsAsFactors = FALSE)
      circos_data <- .enrich_circos_data_build(report, rules, terms_selection,
                                               ssEnv$tech)
      if (is.null(circos_data)) {
        core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
                  " no gene-to-term pair survived for ", enricher, " / ",
                  analysis_name, ": nothing drawn.")
        next
      }

      .plot_circos_build(
        labels = circos_data$labels,
        links_from = circos_data$links_from,
        links_to = circos_data$links_to,
        genome_build = ssEnv$genome_build,
        plot_path = chart_path, plot_format = ssEnv$plot_format,
        resolution_ppi = ssEnv$plot_resolution_ppi,
        extra_sector = .ENRICH_CIRCOS_TERM_SECTOR)
      written <- c(written, chart_path)
    }
  }

  invisible(written)
}

#' Gene-to-term pairs out of an enrichment report
#'
#' Reads the columns the rules row names and returns one row per (term, gene)
#' pair. Pure: it takes the report as a data.frame and knows nothing about where
#' it came from, which is what lets the pairs be asserted on directly.
#'
#' @section Why a declared column that is absent is a refusal:
#' A report whose gene column is missing produces no pairs, and no pairs draws a
#' circle with an ideogram and nothing on it - which is indistinguishable from a
#' study where the enrichment found nothing. The two have to be told apart, so a
#' missing column stops here and names itself.
#'
#' @param report data.frame. The enrichment report as read from disk.
#' @param rules one row of `ssEnv$key_enrichment_format`.
#' @param terms_selection character vector of term identifiers to keep, or
#'   `NULL` for all.
#' @param genes_separator character. Separator inside a gene column.
#'
#' @return data.frame with `TERM`, `TERM_LABEL` and `GENE`, or `NULL` when the
#'   selection leaves nothing.
#'
#' @keywords internal
#' @noRd
.enrich_circos_pairs_build <- function(report, rules, terms_selection = NULL,
                                       genes_separator = ",") {

  column_of_id <- as.character(rules$column_of_id)
  column_of_description <- as.character(rules$column_of_description)
  gene_columns <- util_string_split_clean(as.character(rules$column_of_genes))

  declared <- c(column_of_id, column_of_description, gene_columns)
  absent <- setdiff(declared, colnames(report))
  if (length(absent) > 0L)
    stop("the ", as.character(rules$label), " report does not have the ",
         "column(s) its format declares: ", paste(absent, collapse = ", "),
         ". Columns present: ", paste(colnames(report), collapse = ", "))

  if (!is.null(terms_selection))
    report <- report[as.character(report[[column_of_id]]) %in%
                       as.character(terms_selection), , drop = FALSE]
  if (nrow(report) == 0L)
    return(NULL)

  pairs <- do.call(rbind, lapply(seq_len(nrow(report)), function(i) {
    genes <- unlist(lapply(gene_columns, function(column) {
      cell <- report[i, column]
      if (length(cell) == 0L || is.na(cell) || !nzchar(trimws(cell)))
        return(character(0))
      trimws(strsplit(gsub(" ", "", as.character(cell)),
                      genes_separator, fixed = TRUE)[[1]])
    }))
    genes <- unique(genes[nzchar(genes)])
    if (length(genes) == 0L)
      return(NULL)
    data.frame(TERM = as.character(report[i, column_of_id]),
               TERM_LABEL = as.character(report[i, column_of_description]),
               GENE = genes, stringsAsFactors = FALSE)
  }))

  if (is.null(pairs) || nrow(pairs) == 0L) NULL else unique(pairs)
}

#' Lay the terms on a pseudo-chromosome and turn the pairs into links
#'
#' Each term gets an equal slice of the pseudo-sector, in the order the terms
#' first appear, and each pair becomes a link from the gene's interval to its
#' term's slice. Pure, so the arithmetic of the layout can be asserted without
#' a device.
#'
#' @section Equal slices, and the alternative that was rejected:
#' Slices could have been sized by the enrichment or by the gene count, which
#' would put more information in the picture. They are equal because a circos
#' already encodes a quantity in the position of every gene, and a second
#' quantity encoded as arc length reads as a genomic extent that does not exist.
#' A term is not a region.
#'
#' @param pairs data.frame from [.enrich_circos_pairs_build()].
#' @param gene_coordinates data.frame with `GENE`, `CHR`, `START`, `END`: one
#'   row per gene. A gene with no coordinates is dropped and counted, because a
#'   link needs two ends.
#' @param sector_name character. Name of the pseudo-chromosome.
#' @param sector_width numeric. Its length.
#'
#' @return A list of `labels`, `links_from` and `links_to`, or `NULL` when no
#'   pair has coordinates on both ends.
#'
#' @keywords internal
#' @noRd
.enrich_circos_layout_build <- function(pairs, gene_coordinates,
                                        sector_name = "term",
                                        sector_width = 2e8) {

  located <- merge(pairs, gene_coordinates, by = "GENE")
  if (nrow(located) == 0L)
    return(NULL)

  dropped <- length(setdiff(unique(pairs$GENE), unique(located$GENE)))
  if (dropped > 0L)
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
              " ", dropped, " of ", length(unique(pairs$GENE)),
              " genes have no coordinates in the annotation and carry no link.")

  # The order of the terms around the sector comes from the REPORT, not from the
  # merge above: a merge reorders, and an enrichment report is normally sorted
  # by significance, so taking its order makes the picture reproducible and puts
  # the strongest terms together instead of scattering them arbitrarily.
  terms <- unique(pairs$TERM)
  terms <- terms[terms %in% located$TERM]

  # The slice boundaries are computed as boundaries rather than as a start plus
  # a width: starting at 1 and adding the width n times ends at sector_width + 1,
  # one past the pseudo-chromosome, and circlize answers that with a warning
  # about regions past the end of the chromosome rather than an error.
  boundaries <- seq(from = 1, to = sector_width, length.out = length(terms) + 1L)
  term_layout <- data.frame(
    TERM = terms,
    TERM_START = boundaries[seq_len(length(terms))],
    TERM_END = boundaries[seq_len(length(terms)) + 1L],
    stringsAsFactors = FALSE)
  term_layout$TERM_LABEL <- located$TERM_LABEL[match(terms, located$TERM)]

  located <- merge(located, term_layout[, c("TERM", "TERM_START", "TERM_END")],
                   by = "TERM")

  gene_labels <- unique(located[, c("CHR", "START", "END", "GENE")])
  colnames(gene_labels) <- c("CHR", "START", "END", "LABEL")
  term_labels <- data.frame(CHR = sector_name,
                            START = term_layout$TERM_START,
                            END = term_layout$TERM_END,
                            LABEL = term_layout$TERM_LABEL,
                            stringsAsFactors = FALSE)

  list(
    labels = unique(rbind(gene_labels, term_labels)),
    links_from = data.frame(CHR = located$CHR, START = located$START,
                            END = located$END, stringsAsFactors = FALSE),
    links_to = data.frame(CHR = sector_name, START = located$TERM_START,
                          END = located$TERM_END, stringsAsFactors = FALSE))
}

#' From a report to everything the circos drawing needs
#'
#' Chains the three steps that have to happen in this order: the pairs out of
#' the report, the gene symbols normalised so they can be matched against the
#' annotation, and the coordinates of each gene. Each step is its own function
#' so that the one that can be wrong about the data is testable without a
#' device and without an annotation package.
#'
#' @param report data.frame. The enrichment report.
#' @param rules one row of `ssEnv$key_enrichment_format`.
#' @param terms_selection character vector or `NULL`.
#' @param tech character. Array technology, passed to the annotation builder.
#' @param sector_name,sector_width passed to [.enrich_circos_layout_build()].
#'
#' @return The list [.enrich_circos_layout_build()] returns, or `NULL`.
#'
#' @keywords internal
#' @noRd
.enrich_circos_data_build <- function(report, rules, terms_selection, tech,
                                      sector_name = "term",
                                      sector_width = 2e8) {

  pairs <- .enrich_circos_pairs_build(report, rules, terms_selection)
  if (is.null(pairs))
    return(NULL)

  pairs$GENE <- .enrich_gene_symbols_official_get(pairs$GENE)
  pairs <- unique(pairs[!is.na(pairs$GENE), , drop = FALSE])
  if (nrow(pairs) == 0L)
    return(NULL)

  coordinates <- .enrich_gene_coordinates_get(unique(pairs$GENE), tech)
  if (is.null(coordinates))
    return(NULL)

  .enrich_circos_layout_build(pairs, coordinates, sector_name, sector_width)
}
