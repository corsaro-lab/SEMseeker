#' Whether a request carries a SQL condition
#'
#' The SQL conditions of a request (`samples_sql_condition`,
#' `areas_sql_condition`) are optional. The schema validator fills an absent
#' optional column with NA, and the code that names folders after the condition
#' tested only its length, which is 1 for NA: a request without a samples
#' condition wrote its results under a folder called `NA`, and the extractor
#' compared NA with "" inside an if(), which stops. The filter itself already
#' skipped NA (assoc_filter_sql()); this gives every other reader the same
#' answer.
#'
#' @param sql_condition the field as read from one request row: may be NULL,
#'   a zero-length vector, NA, an empty or blank string, or a condition such as
#'   "Sample_Group = 'Case'". Only the first element is read.
#' @return `TRUE` when there is a condition to apply or to name a folder
#'   after, `FALSE` otherwise.
#' @keywords internal
#' @noRd
util_condition_given <- function(sql_condition) {
  if (length(sql_condition) == 0 || is.na(sql_condition[1]))
    return(FALSE)
  nzchar(trimws(as.character(sql_condition[1])))
}
