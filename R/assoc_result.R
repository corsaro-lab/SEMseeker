assoc_result_save <- function(results=NULL,fileNameResults, family_test, filter_p_value, append=FALSE ){

  if(nrow(results)==0)
    return()

  ssEnv <- core_env_get()

  # C-06: stamp provenance columns so any downstream CSV stack retains build+tech
  genome_build_val <- if (!is.null(ssEnv$genome_build) && nzchar(ssEnv$genome_build))
    as.character(ssEnv$genome_build) else "hg19"
  tech_val <- if (!is.null(ssEnv$tech) && nzchar(ssEnv$tech))
    as.character(ssEnv$tech) else ""
  results$GENOME_BUILD <- genome_build_val
  results$TECH         <- tech_val

  utils::write.csv2(.assoc_result_key_first(results), fileNameResults, row.names = FALSE)
  multiple_test_adj <- core_name_clean(ssEnv$multiple_test_adj)
  # there is a bug which mantain more family test in the same results file
  # so we need to filter the results
  #
  colnames(results) <- core_name_clean(colnames(results))
  results <- results[which(results$FAMILY_TEST == as.character(family_test)), , drop = FALSE]

  # check if results is empty
  if(is.null(results))
    return()

  if(nrow(results)==0)
    return()

  if (!append)
  {
    results <- results[,!grepl("SAMPLES_SQL_CONDITION", colnames(results))]
    results <- unique(results)

    pvalue_columns <- colnames(results)[grepl("PVALUE", colnames(results)) & !grepl("_ADJ", colnames(results))]

    # drop every adjusted column of a previous pass before recomputing.
    # `PVALUE_ADJ` is in the list because it is the name the three levels
    # replaced: a file written before this release carries it, and leaving it
    # there would put a column whose family nobody can name next to three that
    # say theirs.
    stale_adj <- grepl("_ADJ_KEY_|_ADJ_SCOPE_|_ADJ_ALL_|^PI0_", colnames(results)) |
      colnames(results) == "PVALUE_ADJ"
    results <- unique(results[, !stale_adj, drop = FALSE])

    # the FDR is controlled over three nested families, and each column
    # says which one it belongs to. See .assoc_pvalue_adjust_levels() for why there are
    # three and not one.
    results <- .assoc_pvalue_adjust_levels(results, method = ssEnv$multiple_test_adj,
                                    method_label = multiple_test_adj,
                                    alpha = ssEnv$alpha)

    if (exists("results") & length(pvalue_columns)>0)
    {
      for (p in seq_along(pvalue_columns))
      {
        col_p <- core_name_clean(paste0(pvalue_columns[p], "_ADJ_ALL_", multiple_test_adj))
        adjusted <- .assoc_pvalue_adjust_vector(results[, pvalue_columns[p]],
                                         method = ssEnv$multiple_test_adj,
                                         alpha = ssEnv$alpha,
                                         what = col_p)
        results[, col_p] <- as.numeric(adjusted)
        if (identical(pvalue_columns[p], "PVALUE") && !is.null(attr(adjusted, "pi0"))) {
          results[, .assoc_pvalue_pi0_colname(col_p)] <- attr(adjusted, "pi0")
          .assoc_pvalue_pi0_fallback_warn(col_p, as.integer(isTRUE(attr(adjusted, "pi0_fallback"))), 1L)
        }
        colnames(results) <- core_name_clean(colnames(results))
      }

      # order by the widest level, named outright. It used to be
      # `grepl(multiple_test_adj, colnames)[1]` - the first column whose name
      # merely CONTAINS the method - which with three adjusted levels picks
      # whichever one happens to come first in the frame.
      pvalue_adj_colname <- core_name_clean(paste0("PVALUE_ADJ_ALL_", multiple_test_adj))

      if (nrow(results)>0 && pvalue_adj_colname %in% colnames(results))
        results <- results[order(results[,pvalue_adj_colname]),]

    }

    if(nrow(results)==0)
      return()

    # DEPTH is not stamped any more. It was a number standing in for
    # what SCOPE, AREA and SUBAREA now say outright, and it stood in badly: the
    # 1/2/3 ladder projected a partial order onto a line, and its rung 2 marked
    # rows produced by composing aggregates - a quantity that no longer exists.
    # Nothing reads it to decide anything, so writing it would only invite
    # someone to start.
    #
    # Gone with it: `results[is.na(results$SUBAREA), "SUBAREA"] <- "TOTAL"`.
    # TOTAL was the label of that synthesis, and it is not a value of the
    # SUBAREA vocabulary - filling a missing coordinate with an invented one
    # hides the defect inside the key instead of showing it.
    # replace empty with NA
    results[results == ""] <- NA
    results[results == " "] <- NA
    # remove columns where all rows are NA, except the adjusted p-values: an
    # adjusted column that is entirely NA says the correction was attempted and
    # could not be computed, and dropping it made that indistinguishable from a
    # run that never asked for one.
    keep_column <- colSums(is.na(results)) < nrow(results) | grepl("_ADJ_|^PI0_", colnames(results))
    results <- results[, keep_column, drop = FALSE]

    # check if exists at least a column with PVALUE
    if(!any(grepl("PVALUE", colnames(results))))
      return()
  }

  # select the columns by name, not by `grepl(method, colnames)`.
  # That predicate matched every column whose name merely CONTAINS the method
  # string, so adding PVALUE_ADJ_KEY_BH and PVALUE_ADJ_SCOPE_BH next to
  # PVALUE_ADJ_ALL_BH would silently turn this flag into "significant at all
  # three levels at once" - a change of meaning invisible in the diff, and one
  # nobody asked for. The flag answers for the widest family, and now says so.
  results$SIGNIFICATIVE_ADJ_ALL <- .assoc_pvalue_all_below(
    results, .assoc_result_level_column_list(results, "ALL", multiple_test_adj), ssEnv$alpha)
  results$SIGNIFICATIVE <- .assoc_pvalue_all_below(
    results, colnames(results)[grepl("PVALUE", colnames(results)) &
                                 !grepl("_ADJ", colnames(results))], ssEnv$alpha)

  # this used to read SIGNIFICATIVE_ADJ, a column this function never
  # creates - it is built by assoc_result_read() on the way out, not on the way
  # in. `filter_p_value` defaults to TRUE (assoc_analysis.R:124-125), so the
  # filter either stopped the run or was never reached. It filters on the flag
  # that exists here.
  if(filter_p_value && "SIGNIFICATIVE_ADJ_ALL" %in% colnames(results))
    results <- results[which(results$SIGNIFICATIVE_ADJ_ALL), , drop = FALSE]

  # remove duplicates based on MARKER   FIGURE  AREA    SUBAREA AREA_OF_TEST    FAMILY_TEST TRANSFORMATION_Y    PVALUE  R_MODEL
  # calculating the max of all others columns
  # C-06: include provenance columns in the grouping key so summarise() preserves them
  # AGGREGATION is part of the identity. Without it the summarise(max)
  # below would fuse the median and the mean of the same scope into one row.
  # SCOPE belongs here too. Without it the collapsed row and the
  # per-instance row of the same region class would be fused by the summarise
  # below - the very thing the aggregation axis was added to prevent, one
  # coordinate further along.
  group_column <- c("MARKER", "FIGURE", "SCOPE", "AGGREGATION", "AREA", "SUBAREA", "AREA_OF_TEST", "FAMILY_TEST",
                    "TRANSFORMATION_Y", "R_MODEL", "TRANSFORMATION_X",
                    "INDEPENDENT_VARIABLE", "COVARIATES",
                    "GENOME_BUILD", "TECH")
  group_column <- group_column[group_column %in% colnames(results)]

  if(ncol(results[,!colnames(results) %in% group_column])>2)
  {
    # 2026-06-09: use base |> pipe (R 4.1+) instead of %>%.
    # The %>% reference was unresolved at runtime (no @importFrom magrittr)
    # and caused "could not find function %>%" mid-association on ewas v31.
    results <- results |>
      dplyr::group_by(dplyr::across(dplyr::all_of(group_column))) |>
      dplyr::summarise(dplyr::across(dplyr::everything(),
                                     .assoc_max_or_na),
                       .groups = 'drop')

    utils::write.csv2(.assoc_result_key_first(results), fileNameResults, row.names = FALSE)
  }
}

#' The adjusted columns of one level (internal)
#'
#' `PVALUE_ADJ_ALL_BH` and `I_AGE_PVALUE_ADJ_ALL_BH` both belong to the
#' ALL level; `PVALUE_ADJ_KEY_BH` does not. Selecting them by the level's own
#' infix is what keeps a new level from being swept into an existing flag.
#'
#' @param results the results data.frame.
#' @param level `"KEY"`, `"SCOPE"` or `"ALL"`.
#' @param method_label the method as it appears in column names.
#' @return the names of the matching columns, possibly none.
#' @keywords internal
#' @noRd
.assoc_result_level_column_list <- function(results, level, method_label) {
  infix <- core_name_clean(paste0("_ADJ_", level, "_", method_label))
  colnames(results)[endsWith(colnames(results), infix)]
}

#' Put the taxonomy key first, and refuse a key with a hole in it (internal)
#'
#' The six coordinates plus `AREA_OF_TEST` - the instance within the
#' artefact - are the identity of a result row, so they lead the file. A reader
#' opening the CSV sees what the row *is* before seeing what was measured on it,
#' and the column order stops depending on the order in which the models happened
#' to add their fields.
#'
#' The NA check is the other half. Filling a missing coordinate used to be normal
#' here - `results[is.na(results$SUBAREA), "SUBAREA"] <- "TOTAL"` invented a
#' value that is not in the SUBAREA vocabulary - and that is exactly how a defect
#' hides inside a key: two rows that cannot be told apart, and nothing to show
#' for it. With every coordinate composed by one function there is no legitimate
#' NA left, so an NA means something upstream did not set what it was supposed
#' to, and it stops here rather than travelling into a dedup or a join.
#'
#' @param results the results data.frame.
#' @return `results` with the key columns first.
#' @keywords internal
#' @noRd
.assoc_result_key_first <- function(results) {

  if (is.null(results) || nrow(results) == 0)
    return(results)

  key_cols <- c("MARKER", "FIGURE", "SCOPE", "AREA", "SUBAREA", "AGGREGATION",
                "AREA_OF_TEST")
  present <- intersect(key_cols, colnames(results))
  if (length(present) == 0)
    return(results)

  # An empty SUBAREA has always meant "the whole area" - the same normalisation
  # io_file_name_pivot_compose() applies. Settle it before the check, so the convention
  # is honoured and what remains missing is genuinely missing.
  if ("SUBAREA" %in% present) {
    blank <- is.na(results$SUBAREA) | !nzchar(trimws(as.character(results$SUBAREA)))
    if (any(blank)) results$SUBAREA[blank] <- "WHOLE"
  }

  holed <- present[vapply(present, function(cl)
    any(is.na(results[[cl]]) | !nzchar(trimws(as.character(results[[cl]])))),
    logical(1))]
  if (length(holed) > 0)
    stop("the taxonomy key of a result row is incomplete: ",
         paste(holed, collapse = ", "),
         " carries missing values. The key is the identity of the row - two ",
         "rows with a hole in the same place cannot be told apart - so this is ",
         "a coordinate that was never set upstream, not a value to fill in.",
         call. = FALSE)

  results[, c(present, setdiff(colnames(results), present)), drop = FALSE]
}

# NOTE: naming convention - `adjustment_method` (singular) is used in internal
# helpers and result-retrieval functions where a single method string is expected.
# High-level public functions (e.g. enrichment_analysis()) use `adjustment_methods`
# (plural) because they accept a vector to iterate over multiple corrections.
#
# `area` and `scope` have no defaults. `area = "GENE"` used to be one,
# and a default is the wrong shape for this: which region class a caller wants is
# never obvious from the outside, and a caller that forgot to say got the genes
# and no indication that it had chosen anything. Every call site now declares
# what it reads. The enrichment does not call this directly at all - it goes
# through enrich_gene_set_get(), where GENE and INSTANCE are invariants rather
# than arguments.
#
# `adjust_per_area` and `adjust_globally` are gone. They re-ran
# p.adjust() at READ time, on top of a column that is already adjusted -
# `pvalue_column` defaults to PVALUE_ADJ_ALL_BH, so switching one on meant BH
# over BH. No call site in the package ever passed TRUE. `adjust_per_area`
# additionally reused the name `area` as its loop counter, shadowing the
# parameter, so the final `subset(AREA == area)` filtered on the last area of
# the loop instead of the requested one - the function would have returned a
# different region class than the one asked for.
assoc_result_read <- function (inference_detail, marker,
  pvalue_column="PVALUE_ADJ_ALL_BH", adjustment_method = "BH", area, scope,
  omit_na = TRUE, significance = NULL)
{

  if (missing(area) || is.null(area) || !nzchar(as.character(area)))
    stop("assoc_result_read(): 'area' is required - name the region class to ",
         "read (e.g. \"GENE\"). It used to default to GENE, which is how a ",
         "caller could read one class while meaning another.", call. = FALSE)
  if (missing(scope) || is.null(scope) || !nzchar(as.character(scope)))
    stop("assoc_result_read(): 'scope' is required - \"INSTANCE\" for one row ",
         "per gene, island or probe, \"SAMPLE\" for the collapsed artefact. ",
         "The two are different quantities and no default can pick between ",
         "them.", call. = FALSE)

  ssEnv <- core_env_get()
  resultFolder <- ssEnv$result_folderInference

  inferenceFile <- io_file_name_inference_compose(inference_detail, marker, ssEnv$result_folderInference)

  if(!file.exists(inferenceFile))
  {
    core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),  " Inference file does not exist: ", inferenceFile)
    return(data.frame())
  }

  results_inference <- utils::read.csv2(inferenceFile, row.names = NULL, header = TRUE, stringsAsFactors = FALSE)
  colnames(results_inference) <- core_name_clean(colnames(results_inference))
  pvalue_column <- core_name_clean(pvalue_column)

  # pvalue_columns in the user setup is a single vector applied to
  # every (inference_detail × marker) combination, but inference CSVs are
  # per-IV: a setup with IVs {TUMOUR_STAGE_N, BIOLOGICAL_RANK} writes
  # 'I_TUMOUR_STAGE_N_..._PVALUE_ADJ_ALL_FDR' to one CSV and
  # 'I_BIOLOGICAL_RANK_..._PVALUE_ADJ_ALL_FDR' to the other. Stopping the
  # whole run when one column happens to belong to the wrong IV kills the
  # entire enrichment pipeline on the first irrelevant lookup. Return an
  # empty result instead so the for-pvalue_columns loop in
  # enrichment_analysis() just skips this combination and keeps going.
  if((!pvalue_column %in% colnames(results_inference)))
  {
    core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
              " ", pvalue_column,
              " column does not exist in inference file (skipping): ",
              inferenceFile)
    return(data.frame())
  }

  # remove rows ehere pvalue_column is inf or -inf
  results_inference <- results_inference[!is.infinite(results_inference[,pvalue_column]),]

  # sem_metric_name_collect() removed from here. Its body is commented
  # out in full, so the call did nothing - but what it used to do is the reason
  # it does not belong on a read path: it wrote a metrics registry to disk while
  # a consumer was reading. A reader reads.
  multiple_test_adj <- core_name_clean(ssEnv$multiple_test_adj)
  # this reader is free - it returns the artefacts the caller asks for.
  # It replaces `subset(DEPTH == 3)`, which said "per instance" through a number
  # whose meaning had to be remembered, with the coordinates that say it.
  #
  # `area` was declared as a parameter but never filtered a single row: it was
  # used only to rewrite AREA_OF_TEST a few lines below, so every caller got the
  # AREA_OF_TEST of every other class as well. Writing the predicate out is what
  # made that visible.
  #
  # The invariant SCOPE = INSTANCE & AREA = GENE belongs to enrichment, and is
  # enforced where enrichment enters - not here, where the cross-study overlaps
  # legitimately iterate over every area of the registry.
  results_inference <- results_inference[which(results_inference$AREA == area), , drop = FALSE]
  if (!is.null(scope) && "SCOPE" %in% colnames(results_inference))
    results_inference <- results_inference[which(results_inference$SCOPE == scope), , drop = FALSE]
  # name the level instead of matching the method string. `grepl("BH",
  # colnames)` caught every adjusted column at once, so the flag silently became
  # an AND across levels the moment a second one existed. SIGNIFICATIVE_ADJ
  # answers for the widest family, the same one `pvalue_column` defaults to.
  results_inference$SIGNIFICATIVE_ADJ <- .assoc_pvalue_all_below(
    results_inference,
    .assoc_result_level_column_list(results_inference, "ALL", multiple_test_adj),
    ssEnv$alpha)
  results_inference$SIGNIFICATIVE <- .assoc_pvalue_all_below(
    results_inference,
    colnames(results_inference)[grepl("PVALUE", colnames(results_inference)) &
                                  !grepl("_ADJ", colnames(results_inference))],
    ssEnv$alpha)
  # results_inference <- results_inference[,c("AREA","SUBAREA","MARKER","FIGURE","AREA_OF_TEST","STATISTIC_PARAMETER",pvalue_column,"PVALUE","DEPTH")]

  results_inference[results_inference$AREA==area,"AREA_OF_TEST"] <- gsub(results_inference[results_inference$AREA==area,"AREA_OF_TEST"] , pattern="_", replacement="-")

  # the re-adjustment at read time is gone, and with it the second
  # `subset(AREA == area)` that used to follow it - the first one, above, is the
  # filter, and repeating it here only mattered because the loop in between had
  # overwritten `area`.

  # preserve only subareas selected
  results_inference <- results_inference[results_inference$SUBAREA %in% unique(ssEnv$keys_areas_subareas$SUBAREA),]
  if(!is.null(significance))
  {
    if (significance)
      results_inference <- subset(results_inference, results_inference[,pvalue_column] < as.numeric(ssEnv$alpha))
    else
      results_inference <- subset(results_inference, results_inference[,pvalue_column] >= as.numeric(ssEnv$alpha))
  }

  # remove where pvalue_column is NA
  results_inference <- results_inference[!is.na(results_inference[,pvalue_column]),]
  # remove where pvalue_column is -Inf or +Inf
  results_inference <- results_inference[results_inference[,pvalue_column] != -Inf,]
  results_inference <- results_inference[results_inference[,pvalue_column] != Inf,]

  # if(omit_na)
  #   results_inference <- na.omit(results_inference)

  results_inference <- assoc_data_sql_filter(inference_detail$areas_sql_condition, results_inference)

  if(nrow(results_inference) == 0)
    return(data.frame())

  entrez_ids <- assoc_result_entrez_get(results_inference$AREA_OF_TEST)

  results_inference$ENTREZID <- entrez_ids
  #
  entrez_ids_not_na <- entrez_ids[!is.na(entrez_ids)]
  if ((length(entrez_ids_not_na) != length(results_inference$AREA_OF_TEST)))
  {
    lost_gene <- unique(results_inference$AREA_OF_TEST[is.na(entrez_ids)])
  }

  results_inference <- assoc_data_sql_filter(inference_detail$association_results_sql_condition, results_inference)

  core_log_event_write("DEBUG: ",format(Sys.time(), "%a %b %d %X %Y")," inference file loaded:", inferenceFile)
  return(results_inference)
}

# Symmetric counterpart to assoc_result_read(): writes an
# association inference CSV to the canonical path computed by
# io_file_name_inference_compose().
#
# Kept deliberately thin (no p-adjust, no SQL filtering, no annotation
# enrichment) - those belong in upstream analyzers, not in the save
# step. Call sites that currently do
#   utils::write.csv2(results_inference,
#                     io_file_name_inference_compose(inference_detail, marker, folder),
#                     row.names = FALSE)
# can switch to a one-line
#   assoc_result_inference_save(results_inference, inference_detail, marker, folder)
# without behaviour change.
#
# @param results_inference data.frame to write
# @param inference_detail   inference metadata row (used to derive file name)
# @param marker             marker identifier (used in the file name)
# @param folder             output folder; if NULL falls back to
#                           ssEnv$result_folderInference
# @keywords internal
assoc_result_inference_save <- function(results_inference, inference_detail, marker,
                                     folder = NULL) {
  if (is.null(folder)) {
    ssEnv <- core_env_get()
    folder <- ssEnv$result_folderInference
  }
  file_name <- io_file_name_inference_compose(inference_detail, marker, folder)
  utils::write.csv2(results_inference, file_name, row.names = FALSE)
  invisible(file_name)
}

#' Final per-job save with TRANSFORMATION_X annotation
#'
#' Extracted from association_analysis() (was inline at lines 436-444).
#' Adds the TRANSFORMATION_X column to the last marker's results and
#' performs the final CSV save; then emits the JOURNAL closing entry.
#'
#' @param results data.frame from the last marker iteration (may be empty).
#' @param inference_detail single-row data.frame.
#' @param family_test character.
#' @param filter_p_value logical.
#' @param fileNameResults character. Path of the output CSV.
#' @param start_time POSIXct. Job start.
#' @param processed_items integer. Total items processed in this job.
#' @return Invisibly NULL.
#' @keywords internal
assoc_result_job_finalize <- function(results, inference_detail, family_test,
                                  filter_p_value, fileNameResults,
                                  start_time, processed_items) {
  if (!is.null(results) && nrow(results) != 0) {
    results$TRANSFORMATION_X <- inference_detail$transformation_x
    results$COVARIATES_TRANSFORMATION <- if (!is.null(inference_detail$covariates_transformation))
      as.character(inference_detail$covariates_transformation) else NA_character_
    # A guessed order and a declared one read the same in a result, and the
    # order decides which comparisons are consecutive and which level is the
    # reference. Recording it is what makes a direction reported downstream
    # something a reader can check rather than take on trust.
    results$INDEPENDENT_VARIABLE_ORDER <- if (!is.null(inference_detail$independent_variable_order))
      as.character(inference_detail$independent_variable_order) else NA_character_
    assoc_result_save(results, fileNameResults, family_test, filter_p_value)
  }
  total_time <- difftime(Sys.time(), start_time, units = "mins")
  core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
    " Finished processing association analysis for ", processed_items,
    " items in ", total_time, " minutes.")
  core_log_event_write("JOURNAL:", format(Sys.time(), "%a %b %d %X %Y"),
    " Association Analysis finished in ", total_time,
    " minutes. \n ####################################################")
  invisible(NULL)
}

#' Entrez identifiers for the gene names of an association result
#'
#' Every enrichment backend asks for genes by Entrez identifier, while the
#' result names them as the probe annotation did, and array manifests are older
#' than the gene nomenclature: on a 450K manifest about one name in seven is no
#' longer an official symbol. Matching on the official symbol alone drops those
#' genes from every enrichment without a word, and the dropped ones are not a
#' random sample (renamed genes are the better studied ones).
#'
#' A name is looked up first as an official symbol; a name that is not one is
#' looked up among the aliases, and kept only when the alias points to exactly
#' one gene. An ambiguous alias is left unresolved rather than given to one of
#' its genes at random.
#'
#' @param gene_names character vector of gene names, as they appear in
#'   `AREA_OF_TEST`. `NA` and names that are not genes (coordinates, probe ids)
#'   simply resolve to `NA`.
#' @return character vector of the same length, the Entrez identifier or `NA`.
#'   All `NA` when the annotation packages are not installed.
#'
#' @keywords internal
#' @noRd
assoc_result_entrez_get <- function(gene_names) {
  entrez_ids <- rep(NA_character_, length(gene_names))
  if (length(gene_names) == 0L) return(entrez_ids)
  lookup_keys <- unique(as.character(gene_names[!is.na(gene_names)]))
  if (length(lookup_keys) == 0L) return(entrez_ids)

  entrez_by_name <- tryCatch({
    symbol_db <- anno_symbol_db_get()
    # mapIds() stops when none of the keys is valid, so only valid keys are
    # asked: a table of coordinates, or of aliases only, must resolve to NA,
    # not fail as a whole.
    by_symbol <- stats::setNames(rep(NA_character_, length(lookup_keys)), lookup_keys)
    symbol_names <- intersect(lookup_keys, AnnotationDbi::keys(symbol_db, keytype = "SYMBOL"))
    if (length(symbol_names) > 0L)
      by_symbol[symbol_names] <- as.character(suppressMessages(AnnotationDbi::mapIds(symbol_db, keys = symbol_names,
        column = "ENTREZID", keytype = "SYMBOL", multiVals = "first")))
    unresolved_names <- names(by_symbol)[is.na(by_symbol)]
    unresolved_names <- intersect(unresolved_names, AnnotationDbi::keys(symbol_db, keytype = "ALIAS"))
    if (length(unresolved_names) > 0L) {
      by_alias <- suppressMessages(AnnotationDbi::mapIds(symbol_db, keys = unresolved_names,
        column = "ENTREZID", keytype = "ALIAS", multiVals = "list"))
      alias_is_unique <- vapply(by_alias, function(candidates) length(unique(stats::na.omit(candidates))) == 1L, logical(1))
      by_symbol[names(by_alias)[alias_is_unique]] <- vapply(by_alias[alias_is_unique], function(candidates) unique(stats::na.omit(candidates)), character(1))
    }
    by_symbol
  }, error = function(e) NULL)

  if (is.null(entrez_by_name)) return(entrez_ids)
  matched <- !is.na(gene_names)
  entrez_ids[matched] <- unname(as.character(entrez_by_name[as.character(gene_names[matched])]))
  entrez_ids
}
