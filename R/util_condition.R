#' Folder segment for an optional sql condition
#'
#' Result paths carry the sql conditions of a request as folder names, so that
#' the results of a subset do not overwrite those of the whole cohort. The
#' conditions are optional and an absent one reaches the code as `NA` (the
#' schema validator fills absent optional columns with `NA`), and
#' `core_name_clean(NA)` is `NA`, which `file.path()` writes as a folder
#' called `NA`. An absent condition must add no segment at all: the results of
#' the whole cohort live in the parent folder.
#'
#' @param sql_condition the condition as the request carries it: a string,
#'   `NA`, `""` or `NULL`. Only the first element is read.
#' @return the cleaned condition, ready to be a path component, or
#'   `character(0)` when no condition was given, so that `c()` drops the
#'   segment. Pass it inside `c()`, as `io_dir_check_and_create()` callers do:
#'   given directly to `file.path()`, a `character(0)` argument makes the
#'   whole result `character(0)`.
#' @keywords internal
#' @noRd
util_condition_folder_get <- function(sql_condition) {
    if (!util_condition_is_given(sql_condition))
        return(character(0))
    core_name_clean(as.character(sql_condition[1]))
}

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
util_condition_is_given <- function(sql_condition) {
  if (length(sql_condition) == 0 || is.na(sql_condition[1]))
    return(FALSE)
  nzchar(trimws(as.character(sql_condition[1])))
}
