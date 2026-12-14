#' Aliases to official symbols
#'
#' An enrichment report names genes however its source named them, and the probe
#' annotation names them officially. Without this step a gene whose report entry
#' is an alias has no coordinates and silently loses its link, which looks like a
#' gene the array does not cover.
#'
#' When the annotation packages are not installed the names are returned
#' unchanged rather than the chart refusing: the aliases are a minority, the
#' packages are suggested, and a chart of the genes that did match is still a
#' true chart of those genes. The count that could not be normalised is logged.
#'
#' @param genes character vector.
#' @return character vector of the same length, `NA` where nothing matched.
#'
#' @keywords internal
#' @noRd
.enrich_gene_symbols_official_get <- function(genes) {

  symbol_package <- anno_organism_get()$symbol_db
  if (!requireNamespace("AnnotationDbi", quietly = TRUE) ||
      !requireNamespace(symbol_package, quietly = TRUE)) {
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
              " AnnotationDbi or ", symbol_package, " is not installed: gene aliases",
              " are not normalised to official symbols, so a gene named by an",
              " alias in the report will carry no link.")
    return(genes)
  }

  entrez <- suppressMessages(AnnotationDbi::mapIds(
    anno_symbol_db_get(), keys = as.character(genes),
    column = "ENTREZID", keytype = "ALIAS", multiVals = "first"))

  resolvable <- !is.na(entrez)
  official <- as.character(genes)
  if (any(resolvable)) {
    symbols <- suppressMessages(AnnotationDbi::mapIds(
      anno_symbol_db_get(), keys = as.character(entrez[resolvable]),
      column = "SYMBOL", keytype = "ENTREZID", multiVals = "first"))
    official[resolvable] <- as.character(symbols)
  }
  if (any(!resolvable))
    core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
              " ", sum(!resolvable), " of ", length(genes),
              " gene names did not resolve to an official symbol and are kept",
              " as the report wrote them.")
  official
}

#' The interval a gene occupies, from the probe annotation
#'
#' The widest span of the probes annotated to that gene: the smallest start and
#' the largest end. A gene is not one position and the annotation does not carry
#' gene bounds, so this is the extent the array actually interrogates, which is
#' also the honest thing for a chart drawn from array data to show.
#'
#' The `chr` prefix is added here. The annotation stores the chromosome without
#' it and the cytoband expects it; getting that wrong produces no error, only a
#' circos with every link missing.
#'
#' @param genes character vector of official symbols.
#' @param tech character. Array technology.
#' @return data.frame with `GENE`, `CHR`, `START`, `END`, or `NULL`.
#'
#' @keywords internal
#' @noRd
.enrich_gene_coordinates_get <- function(genes, tech) {

  # GENE_WHOLE is a manifest column only where the manifest labels regions;
  # elsewhere it is built on the assembly by the area getter.
  probe_annotation <- if (tech %in% .ANNO_AREAS_FROM_ASSEMBLY) anno_probe_features_get("GENE_WHOLE") else anno_probe_annotation_build(tech)
  if (is.null(probe_annotation) || nrow(probe_annotation) == 0L)
    return(NULL)

  on_gene <- probe_annotation[
    as.character(probe_annotation$GENE_WHOLE) %in% as.character(genes),
    c("CHR", "START", "END", "GENE_WHOLE"), drop = FALSE]
  if (nrow(on_gene) == 0L)
    return(NULL)

  colnames(on_gene)[colnames(on_gene) == "GENE_WHOLE"] <- "GENE"
  starts <- stats::aggregate(START ~ GENE, data = on_gene, FUN = min)
  ends   <- stats::aggregate(END ~ GENE, data = on_gene, FUN = max)
  chromosome <- unique(on_gene[, c("GENE", "CHR")])
  # A gene appearing on more than one chromosome in the annotation cannot be one
  # interval; the first is taken and the rest counted, rather than producing two
  # links for one gene.
  duplicated_gene <- duplicated(chromosome$GENE)
  if (any(duplicated_gene))
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
              " ", sum(duplicated_gene), " gene(s) are annotated on more than",
              " one chromosome; the first is used.")
  chromosome <- chromosome[!duplicated_gene, , drop = FALSE]

  coordinates <- merge(merge(chromosome, starts, by = "GENE"), ends,
                       by = "GENE")
  coordinates$CHR <- paste0("chr", gsub("^chr", "", as.character(coordinates$CHR)))
  coordinates[, c("GENE", "CHR", "START", "END")]
}
