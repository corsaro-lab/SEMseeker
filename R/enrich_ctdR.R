#' Chemical-gene enrichment of the association results through CTD (ctdR)
#'
#' The CTDbase backend of enrichment_analysis(): for every pathway key and every
#' association request it asks ctdR whether the genes below alpha are
#' over-represented among the genes a chemical interacts with, against the
#' background of the genes that were tested. A result already on disk is reused
#' and rewritten in the current format instead of being recomputed.
#'
#' @param study character, name of the study; flags the chemicals whose name
#'   contains it (see enrich_result_save()).
#' @param statistic_parameter character, a result column to carry; `""` (the
#'   default) means none and adds the `without_signal_` suffix to the file
#'   name. An over-representation test does not use it.
#' @param adjust_per_area,adjust_globally logical, kept for the common signature
#'   of the backends; unused here.
#' @param adjustment_method character, the adjustment method passed to
#'   assoc_result_read().
#' @param pvalue_column character, the result column whose p-values select the
#'   genes below alpha.
#' @param inference_detail data.frame of association requests, one row each.
#' @param significance logical, part of the result file name.
#' @return `NULL`, invisibly; the results are written to the enrichment folder.
#'
#' @keywords internal
#' @noRd
#' @importFrom doRNG %dorng%
#' @importFrom doFuture %dofuture%
enrich_ctdR_run <- function(study,
  statistic_parameter="",
  adjust_per_area = FALSE, adjust_globally = FALSE,adjustment_method = "BH", pvalue_column="PVALUE_ADJ_ALL_BH",
  inference_detail, significance = TRUE)
{

  # what an enrichment can be about is declared once, not written
  # out again here. A pathway is a set of genes, so the input is one row
  # per gene (SCOPE = INSTANCE) of the GENE region class.
  .enrich_in <- enrich_input_invariant_get()

  #
  tmp <- tempdir()
  tempFolder <- paste(tmp,"/semseeker/",stringi::stri_rand_strings(1, 7, pattern = "[A-Za-z0-9]"),sep="")
  pvalue_column <- core_name_clean(pvalue_column)

  # start_fresh <- FALSE
  # ssEnv <- core_env_init(result_folder =  result_folder, maxResources =  maxResources, parallel_strategy  =  parallel_strategy, start_fresh = start_fresh, ...)
  ssEnv <- core_env_get()
  keys <- unique(ssEnv$keys_for_pathway)

  #check if optional package is installed
  if(!requireNamespace("ctdR", quietly = TRUE))
  {
    core_log_event_write("ERROR:", format(Sys.time(), "%a %b %d %X %Y"),"ctdR package is not installed. Please install ctdR package to use this function.")
    return()
  }

  total_progress <- nrow(keys)*nrow(inference_detail)
  progress <- 0

  if(ssEnv$showprogress)
    progress_bar <- progressr::progressor(along = seq_len(total_progress))
  else
    progress_bar <- ""


  for(id in seq_len(nrow(inference_detail)))
  {
    # one request at a time, under its own name: the loop used to overwrite
    # inference_detail with its own row, so the second request read a row of a
    # one-row table and the loop broke after the first.
    request <- inference_detail[id,]
    # foreach::foreach(i = 1:nrow(keys)) %dorng%
    for(i in seq_len(nrow(keys)))
    {
      progress <- progress + 1

      if(ssEnv$showprogress)
        progress_bar(sprintf("Searching for pathway using ctdR for %s",keys[i,]$COMBINED))

      key <- paste(keys[i,]$AREA,keys[i,]$SUBAREA,keys[i,]$MARKER,keys[i,]$FIGURE, sep="_")

      suffix <- ""
      if(statistic_parameter=="")
        suffix <- "without_signal_"

      enrich_analysis_name_compose <- enrich_analysis_name_compose(request, keys[i,],prefix ="", suffix= suffix , pvalue_column, ssEnv$alpha, significance)
      path <- io_folder_enrichment_get(request, "ctdR")
      pathway_report_path <- io_file_path_build(path,enrich_analysis_name_compose,"csv")

      if(file.exists(pathway_report_path))
      {
        pp <- utils::read.csv2(pathway_report_path,stringsAsFactors = FALSE)
        if(nrow(pp)==0)
          next
        enrich_result_save(pp, pathway_report_path, "ctdR", study = study)
        next
      }

      # the whole table of tested genes, not only the significant ones: the
      # genes that were tested are the background of the over-representation
      # test, and ctdR selects the significant ones itself from alpha. Reading
      # only the significant genes made them the whole input, and the background
      # fell back on every gene in CTD, so the test measured how much of CTD the
      # platform covers.
      results_inference <- assoc_result_read(
        inference_detail =  request,
        # enrichment happens for genes and nothing else - a pathway is a set
        # of genes. And it needs a p-value PER gene, so a collapsed artefact (one
        # number per sample) has nothing to list. Two coordinates, both invariant.
        area  = .enrich_in$area,
        scope = .enrich_in$scope,
        marker = keys[i,"MARKER"],
        pvalue_column=  pvalue_column,
        adjustment_method = adjustment_method,
        significance = NULL)

      ctd_input <- .enrich_ctdR_input_build(results_inference, keys[i,], pvalue_column)
      if (is.null(ctd_input))
        next

      selected_count <- sum(ctd_input$PValue < as.numeric(ssEnv$alpha))
      core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"), " ctdR input for ", key, ": ", nrow(ctd_input),
        " tested genes, ", selected_count, " below alpha.")
      if (selected_count < 5)
        next

      core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"), " Started ctdR analysis")
      result_pathway <- as.data.frame(ctdR::enrichment_CTD(ctd_input, method = "ORA", gene_id_type = "entrez",
        alpha = as.numeric(ssEnv$alpha), alpha_column = "PValue"))
      core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"), " Done ctdR analysis")

      if(nrow(result_pathway)==0)
        next

      result_pathway$key <- key
      result_pathway$source <- "ctdR"
      enrich_result_save(result_pathway, pathway_report_path, "ctdR", study = study)
    }
  }
}

#' The table ctdR tests: one row per tested gene, Entrez identifier and p-value
#'
#' Kept apart from the loop so that what reaches ctdR can be checked without a
#' CTD download: the region and figure of the key, every tested gene and not only
#' the significant ones, one p-value per gene. The columns are those
#' `ctdR::enrichment_CTD()` requires for an over-representation test: it stops on
#' a table without `EntrezID`.
#'
#' A gene tested in several subareas (ALL_SUBAREAS) or in both figures
#' (HYPER_HYPO) carries several p-values; it enters once, with their mean, as the
#' backend has always done.
#'
#' @param results_inference data.frame from `assoc_result_read()`, with columns
#'   `ENTREZID`, `SUBAREA`, `FIGURE` and `pvalue_column`. May be empty.
#' @param key_row one row of `keys_for_pathway`: its `SUBAREA` (a subarea or
#'   `"ALL_SUBAREAS"`, meaning every subarea but `WHOLE`) and its `FIGURE` (a
#'   figure or `"HYPER_HYPO"`) select the rows.
#' @param pvalue_column character, name of the p-value column to pass on.
#' @return data.frame with columns `EntrezID` (character) and `PValue`
#'   (numeric), sorted by p-value; `NULL` when no tested gene has an Entrez
#'   identifier.
#'
#' @keywords internal
#' @noRd
.enrich_ctdR_input_build <- function(results_inference, key_row, pvalue_column) {
  if (nrow(results_inference) == 0L || !("ENTREZID" %in% colnames(results_inference)))
    return(NULL)
  gene_set <- results_inference[!is.na(results_inference$ENTREZID), , drop = FALSE]

  # the two filters are chained: the figure filter used to start again from
  # results_inference and threw the subarea filter away.
  if (key_row$SUBAREA == "ALL_SUBAREAS")
    gene_set <- gene_set[gene_set$SUBAREA != "WHOLE", , drop = FALSE]
  else
    gene_set <- gene_set[gene_set$SUBAREA == key_row$SUBAREA, , drop = FALSE]

  if (key_row$FIGURE == "HYPER_HYPO")
    gene_set <- gene_set[gene_set$FIGURE %in% c("HYPER", "HYPO"), , drop = FALSE]
  else
    gene_set <- gene_set[gene_set$FIGURE == key_row$FIGURE, , drop = FALSE]

  gene_set <- gene_set[!is.na(gene_set[, pvalue_column]), , drop = FALSE]
  if (nrow(gene_set) == 0L)
    return(NULL)

  ctd_input <- stats::aggregate(gene_set[, pvalue_column], by = list(EntrezID = as.character(gene_set$ENTREZID)), FUN = mean)
  colnames(ctd_input) <- c("EntrezID", "PValue")
  ctd_input <- ctd_input[order(ctd_input$PValue), , drop = FALSE]
  rownames(ctd_input) <- NULL
  ctd_input
}
