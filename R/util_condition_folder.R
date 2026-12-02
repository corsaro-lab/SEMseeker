#' Folder segment for an optional sql condition
#'
#' Result paths carry the sql conditions of a request as folder names, so that
#' the results of a subset do not overwrite those of the whole cohort. The
#' conditions are optional and an absent one reaches the code as `NA` (the
#' schema validator fills absent optional columns with `NA`), and
#' `core_name_cleaning(NA)` is `NA`, which `file.path()` writes as a folder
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
util_condition_folder <- function(sql_condition) {
    if (!util_condition_given(sql_condition))
        return(character(0))
    core_name_cleaning(as.character(sql_condition[1]))
}
