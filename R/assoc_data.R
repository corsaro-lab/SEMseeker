assoc_data_extract <- function(inference_details,destination_folder="", result_folder="", ...)
{

  arguments <- list(...)
  areas_selection <- c()
  if(!is.null(arguments[["areas_selection"]]))
  {
    areas_selection <-arguments$areas_selection
    arguments[["areas_selection"]] <- NULL
  }

  if(result_folder!="")
    ssEnv <- core_env_init( result_folder =  result_folder, start_fresh = FALSE, ...)
  else
    ssEnv <- core_env_get()

  localKeys <- ssEnv$keys_markers_figures
  markers <- unique(localKeys$MARKER)
  final_results <- data.frame()
  for(z in seq_len(nrow(inference_details)))
  {
    start_time <- Sys.time()
    inference_detail <- inference_details[z,]
    for (a in seq_along(markers) )
    {
      if (exists("results_inference"))
        rm(results_inference)

      keys <- localKeys[localKeys$MARKER==markers[a],]
      keys <- unique(keys)
      fileNameResults <- io_file_name_inference_compose(inference_detail, markers[a], ssEnv$result_folderInference)
      if (file.exists(fileNameResults))
      {
        results_inference <- utils::read.csv2(fileNameResults, header  =  TRUE)
        results_inference <- results_inference[which(results_inference$FIGURE %in% keys$FIGURE), , drop = FALSE]
        results_inference <- assoc_data_sql_filter(inference_detail$areas_sql_condition, results_inference)

        # remove any column with name containg SAMPLES_SQL_CONDITION
        results_inference <- results_inference[,!grepl("SAMPLES_SQL_CONDITION", colnames(results_inference))]

        # this function used to write the filtered frame back over
        # `fileNameResults` - the very file it had just read. Extracting was
        # therefore destructive: the three filters above (the figures of the
        # marker, the areas_sql_condition of the request, the dropped
        # SAMPLES_SQL_CONDITION columns) were applied to the canonical inference
        # result and the rows that did not pass were gone from disk. Two
        # consequences, both silent: a narrow `areas_sql_condition` permanently
        # reduced the result of the run, and the next iteration of this same loop
        # read a file that a previous iteration had already truncated.
        #
        # A consumer reads. `destination_folder` below is where an extraction is
        # allowed to write, and it writes a copy under a name of its own.

        if(util_condition_is_given(inference_detail$samples_sql_condition))
          results_inference$SAMPLES_SQL_CONDITION <- inference_detail$samples_sql_condition

        final_results <- plyr::rbind.fill(final_results, results_inference)
        # core_log_event_write("DEBUG: ",format(Sys.time(), "%a %b %d %X %Y")," sql executed:", areas_sql_condition)
        filePathResults <- file.path(destination_folder, paste0(inference_detail$family_test, "_", markers[a], ".csv"))
        if(destination_folder != "")
          utils::write.csv2(results_inference, filePathResults, row.names = FALSE)
      }
    }
  }
  return(final_results)
}

#' Keep the rows of a data frame that satisfy SQL WHERE conditions.
#'
#' Users select samples, areas and results with a WHERE fragment written in
#' their own inference details, so the filter speaks SQL rather than R. The
#' fragment runs in DuckDB, the data engine of the package. It ran in SQLite
#' through sqldf up to 0.99.5; sqldf brought tcltk, and with it XQuartz on
#' macOS, for nothing else.
#'
#' The dialect is DuckDB's, and three things differ from SQLite: double quotes
#' name a column instead of delimiting a string, LIKE is case-sensitive (ILIKE
#' is not), and dividing two integers gives a fractional result. The first is
#' refused at the door, because a string in double quotes would otherwise be
#' read as a column and fail with a message about a missing column.
#'
#' @param sql_conditions character vector of WHERE fragments, applied one after
#'   the other; an empty vector, NA or "" leaves the data unchanged. A fragment
#'   may hold a sub-statement on the same data, written FROM TABLE.
#' @param data_frame data.frame to filter. Columns whose names differ only by
#'   case are reduced to the first, because SQL does not tell them apart.
#' @return the rows of data_frame satisfying every condition, in their input
#'   order, with the column types of the input.
#' @noRd
assoc_data_sql_filter <- function(sql_conditions, data_frame)
{

  # check if sql_conditions is am empty string
  if (length(sql_conditions) == 0 )
    return(data_frame)

  for ( s in seq_along(sql_conditions))
  {
    sql_condition <- as.character(sql_conditions[s])
    sql_condition <- trimws(sql_condition)
    if(!is.na(sql_condition))
      if(!is.null(sql_condition))
        if (sql_condition != "")
        {
          # sql_condition <- toupper(sql_condition)
          sql_condition <- gsub("  ", " ", sql_condition)
          # In DuckDB a double-quoted word is a column name. SQLite accepted it
          # as a string, so conditions written for sqldf would now fail, or
          # compare two columns, without saying why.
          if (grepl("\"", sql_condition, fixed = TRUE))
            stop("The SQL condition '", sql_condition, "' contains double quotes. ",
                 "Write strings in single quotes, e.g. Sample_Group = 'Case'.", call. = FALSE)
          if (grepl("FROM", sql_condition))
          {
            if (!grepl("FROM TABLE", sql_condition))
            {
              core_log_event_write("ERROR: ",format(Sys.time(), "%a %b %d %X %Y")," the only allowed table placeholder with sub statement is TABLE!")
              stop()
            }
          }
          columns <- toupper(colnames(data_frame))
          # drop duplicates columns
          data_frame <- data_frame[, !duplicated(columns), drop = FALSE]
          data_frame <- assoc_data_sql_filter_run(sql_condition, data_frame)
          core_log_event_write("DEBUG:", format(Sys.time(), "%a %b %d %X %Y"), " Executed sql: " , sql_condition)
        }
  }
  return(data_frame)
}

#' Run one WHERE fragment on a data frame in the data engine.
#'
#' Kept apart from assoc_data_sql_filter() so that the registration of the table
#' and its removal sit in one frame, with on.exit() guaranteeing the removal
#' when the query fails.
#'
#' The table gets a row ordinal of its own, and the query sorts on it, because
#' a sub-statement is planned as a join and joins do not keep row order. The
#' ordinal is dropped from the result with EXCLUDE.
#'
#' @param sql_condition one WHERE fragment, already checked by the caller;
#'   TABLE stands for the data itself.
#' @param data_frame data.frame without columns differing only by case.
#' @return the matching rows as a data.frame, in input order.
#' @noRd
assoc_data_sql_filter_run <- function(sql_condition, data_frame)
{
  connection <- io_engine_connection_get()
  view_name <- paste0("filter_", gsub("[^A-Za-z0-9]", "", basename(tempfile(""))))
  ordinal_column <- paste0(view_name, "_row")

  registered_frame <- as.data.frame(data_frame)
  registered_frame[[ordinal_column]] <- seq_len(nrow(registered_frame))
  duckdb::duckdb_register(connection, view_name, registered_frame)
  on.exit(duckdb::duckdb_unregister(connection, view_name), add = TRUE)

  # TABLE is the placeholder users write for a sub-statement on the same data.
  sql_condition <- gsub("FROM TABLE", paste("FROM", view_name), sql_condition, fixed = TRUE)
  sql <- sprintf("SELECT * EXCLUDE (%s) FROM %s WHERE %s ORDER BY %s",
                 ordinal_column, view_name, sql_condition, ordinal_column)
  result <- DBI::dbGetQuery(connection, sql)
  rownames(result) <- NULL
  result
}

#--- assoc_data_empty_cell_fill ---------------------------------------------------------
# The one rule for an empty cell in a pivot that reaches a model.
#
# For every marker SEMseeker counts or derives from a deviation (MUTATIONS,
# LESIONS, DELTAS, DELTAR and the quantised DELTAP, DELTAQ, DELTARP, DELTARQ) an
# empty cell means that nothing was found there: it is a zero. The derived
# pivots are empty exactly where DELTAS is 0, and the per-sample path writes a
# position only where some sample has a value.
#
# For SIGNAL an empty cell is a missing measurement, and a beta of 0 is an
# extreme value, not an absence: the gap is refused, never filled.
#
# Only pivot values pass through here. Sample-sheet columns (the independent
# variable, the covariates) keep their NA: a missing age is not an age of 0.
#
# @param values matrix or data.frame of pivot values only, no key columns.
# @param marker the marker the values belong to.
# @return values with NA replaced by 0.
# @keywords internal
assoc_data_empty_cell_fill <- function(values, marker) {
  if (!anyNA(values))
    return(values)
  if (identical(toupper(as.character(marker)), "SIGNAL"))
    stop("The SIGNAL pivot has missing values: a ",
         "missing measurement cannot be read as 0. Impute the signal (inpute) ",
         "or remove the missing positions before the association.",
         call. = FALSE)
  values[is.na(values)] <- 0
  values
}
