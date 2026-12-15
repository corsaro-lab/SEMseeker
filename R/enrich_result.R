enrich_result_category_add <- function(source, data)
{

  if(nrow(data)==0)
    return(data)

  ssEnv <- core_env_get()
  #TO DO: normalize naming of differente data sources
  if(source=="phenolyzer")
    return(data)

  data$SS_CATEGORY <- NA
  if(any(source %in% c("WebGestalt","Phenolyzer_WebGestalt")))
  {
    #
    data$type <- toupper(data$type)
    data[data$type=='BP',"SS_CATEGORY"] <- "GO-BP"
    data[data$type=='CC',"SS_CATEGORY"] <- "GO-CC"
    data[data$type=='MF',"SS_CATEGORY"] <- "GO-MF"
  }
  if(source=="ctdR")
  {
    data$source <- toupper(data$source)
    data[,"SS_CATEGORY"] <- "CHEMICAL"
  }

  if(source=="pathfindR")
  {
    #
    data$source <- toupper(data$source)
    data[data$source=='GO-BP',"SS_CATEGORY"] <- "GO-BP"
    data[data$source=='GO-MF',"SS_CATEGORY"] <- "GO-MF"
    data[data$source=='KEGG',"SS_CATEGORY"] <- "KEGG-NTA"
    data[data$source=='REACTOME',"SS_CATEGORY"] <- "REACTOME-NTA"
    data$PVALUE_ADJ_ALL_FDR <-stats::p.adjust(data[,"highest_p"], method = "fdr")
  }

  if(any(source %in% c("STRINGdb","Phenolyzer_STRINGdb")))
  {
    data$category <- toupper(data$category)
    data$SS_CATEGORY <- data$category
    data[data$category=='PROCESS',"SS_CATEGORY"] <- "GO-BP"
    data[data$category=='FUNCTION',"SS_CATEGORY"] <- "GO-MF"
    data[data$category=='COMPONENT',"SS_CATEGORY"] <- "GO-CC"
    data[data$category=='KEGG',"SS_CATEGORY"] <- "KEGG-ORA"
  }

  with_category <- data[!is.na(data$SS_CATEGORY),]
  categories <- na.omit(unique(with_category$SS_CATEGORY))

  key_enrichment_format <- ssEnv$key_enrichment_format


  # Normalization functions
  # sem_metric_minimize_normalize <- function(x) (max(x) - x) / (max(x) - min(x))
  # sem_metric_maximize_normalize <- function(x) (x - min(x)) / (max(x) - min(x))

  # rank per SS_CATEGORY
  data <- data[is.na(data$SS_CATEGORY),]
  for (c in categories)
  {
    if(!any(c %in% with_category$SS_CATEGORY))
      next
    to_rank <- with_category[with_category$SS_CATEGORY==c,]
    if(nrow(to_rank)==0)
      next
    # fdr
    column_to_rank <- key_enrichment_format[key_enrichment_format$label==source,"column_of_adj_pvalue"]
    if (!any(column_to_rank %in% colnames(to_rank))) next
    if(max(to_rank[,column_to_rank], na.rm=TRUE) == min(to_rank[,column_to_rank], na.rm=TRUE))
      to_rank$SS_RANK_FDR <- 1
    else
    {
      to_rank$SS_RANK_FDR <- sem_metric_minimize_normalize(to_rank[,column_to_rank])
      to_rank$SS_RANK_FDR <- rank(-to_rank$SS_RANK_FDR, ties.method = "min")
    }
    to_rank$SIGNIFICATIVE <- (to_rank[,column_to_rank] < as.numeric(ssEnv$alpha))
    # get max rank of column_of_adj_pvalue when is lower than alpha
    max_rank_pvalue <- max(to_rank$SS_RANK_FDR[to_rank[,column_to_rank] < as.numeric(ssEnv$alpha)], na.rm = TRUE)
    # replace for all values of SS_RANK_FDR that are higher than alpha
    to_rank$SS_RANK_FDR[to_rank[,column_to_rank] >= as.numeric(ssEnv$alpha)] <- max_rank_pvalue + 1

    column_to_rank <- key_enrichment_format[key_enrichment_format$label==source,"column_of_enrichment"]
    if (!any(column_to_rank %in% colnames(to_rank))) next
    if(max(to_rank[,column_to_rank], na.rm=TRUE) == min(to_rank[,column_to_rank], na.rm=TRUE))
      to_rank$SS_RANK_ENRICHMENT <- 1
    else
    {
      to_rank$SS_RANK_ENRICHMENT <- sem_metric_maximize_normalize(to_rank[,column_to_rank])
      to_rank$SS_RANK_ENRICHMENT <- rank(-to_rank$SS_RANK_ENRICHMENT, ties.method = "min")
    }

    # do a total score
    to_rank$SS_RANK <- to_rank$SS_RANK_FDR + to_rank$SS_RANK_ENRICHMENT

    to_rank$SS_RANK <- rank(-to_rank$SS_RANK, ties.method = "min")
    data <- plyr::rbind.fill(data,to_rank)
  }

  data$SS_RANK <- round(data$SS_RANK,2)

  return(data)


}

enrich_result_save <- function(result_pathway, pathway_report_path, pathway_package, study)
{
  ssEnv <- core_env_get()
  if(nrow(result_pathway)!=0)
  {
    result_pathway <- enrich_result_category_add(pathway_package,result_pathway)
    pvalue_column_adj <- ssEnv$key_enrichment_format[ssEnv$key_enrichment_format$label==pathway_package,"column_of_pvalue"]
    description_column <- ssEnv$key_enrichment_format[ssEnv$key_enrichment_format$label==pathway_package,"column_of_description"]
    # result_pathway <- result_pathway[, !(grepl("PVALUE_ADJ_", colnames(result_pathway))]
    col_p <- core_name_clean(paste0("PVALUE_ADJ_", ssEnv$multiple_test_adj))
    tryCatch({
      if(ssEnv$multiple_test_adj=="q")
        result_pathway[,col_p] <- qvalue::qvalue(result_pathway[,pvalue_column_adj], fdr.level = ssEnv$alpha, pi0.method="bootstrap", na.rm=TRUE)$qvalues
      else
        result_pathway[,col_p] <- stats::p.adjust(result_pathway[,pvalue_column_adj],method  =  ssEnv$multiple_test_adj)
      # sort by col_p
      result_pathway <- result_pathway[order(result_pathway[,col_p]),]
    }, error = function(e) {

    })
    # study arrives as an argument. It used to be read as a bare name, which
    # only works under dynamic scoping: every caller happens to have a
    # parameter called study, but R resolves names lexically, so this line
    # failed with "object 'study' not found" on every single call.
    result_pathway$PHENOTYPE <- grepl(study,result_pathway[,description_column], ignore.case = TRUE)
    # REMOVE COLUMNS with NAMES X, X.1 and X.2
    result_pathway <- result_pathway[,!grepl("^X$|^X\\.[0-9]+$", colnames(result_pathway))]
    utils::write.csv2(result_pathway, pathway_report_path, row.names = FALSE)
    rm(result_pathway)
  }
}

# Symmetric counterpart to enrich_result_save(): reads a single
# pathway result CSV from disk and applies optional row filters.
#
# Architectural rule: a `*_get` helper is
# read + filter only. Transforms (p-adjust, category enrichment,
# PHENOTYPE flag, annotation join) belong in a separate pipeline
# step, NOT here. enrich_result_save() currently does mix transform
# with write - that violation is still to be cleaned up, and
# kept as-is for now to avoid behaviour drift.
#
# The only label-aware read tweak is `dec = "."` for phenolyzer
# output, which writes US-locale CSV while other backends use the
# European default.
#
# @param file_name           path to a pathway result CSV
# @param label               backend tag from
#                            ssEnv$key_enrichment_format[, "label"]
#                            ("WebGestalt", "pathfindR", "phenolyzer",
#                            "ctdR"). Drives the decimal separator.
# @param significance_column optional column name to filter rows on
# @param alpha               numeric: rows kept when
#                            significance_column < alpha
# @param top                 integer: after sorting by significance_column
#                            ascending, keep only the top N rows
# @param required_columns    character vector: rows where any of these
#                            columns is missing from the CSV are
#                            rejected (returns empty data.frame).
# @return data.frame with the (optionally filtered) CSV contents, or
#         an empty data.frame when the file does not exist, the
#         required columns are missing, or every row was filtered out.
# @keywords internal
enrich_result_read <- function(file_name,
                                label = "default",
                                significance_column = NULL,
                                alpha = NULL,
                                top = NULL,
                                required_columns = NULL) {
  if (!file.exists(file_name))
    return(data.frame())

  df <- if (label == "phenolyzer")
    utils::read.csv2(file_name, dec = ".")
  else
    utils::read.csv2(file_name)

  if (!is.null(required_columns) &&
      !all(required_columns %in% colnames(df)))
    return(data.frame())

  if (!is.null(significance_column) && !is.null(alpha) &&
      significance_column %in% colnames(df))
    df <- df[df[, significance_column] < alpha, , drop = FALSE]

  if (!is.null(top) && !is.null(significance_column) &&
      significance_column %in% colnames(df) &&
      nrow(df) > 0) {
    df <- df[order(df[, significance_column]), , drop = FALSE]
    df <- utils::head(df, as.integer(top))
  }

  df
}
