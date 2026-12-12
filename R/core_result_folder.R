#' Assembly recorded by a result folder
#'
#' A result folder works on one assembly for its whole life: the first run
#' records it in the session, and every position written there is a coordinate
#' of that assembly.
#'
#' @param result_folder a folder that may hold the results of a previous run.
#' @return The recorded assembly, or \code{NULL} when the folder holds no
#'   session or the session records none.
#' @keywords internal
core_result_folder_genome_build_get <- function(result_folder) {
  if (is.null(result_folder) || !core_result_folder_is_own(result_folder))
    return(NULL)
  recorded <- readRDS(file.path(result_folder, "Log", "session_info.rds"))$genome_build
  if (is.null(recorded) || !nzchar(recorded)) NULL else as.character(recorded)
}

# core_folder_delete - the only way SEMseeker removes a folder of the user.
#
# start_fresh = TRUE used to call unlink(result_folder, recursive = TRUE) on
# whatever path the user passed: a typo, the home directory or a folder holding
# other work was deleted without a question. A package may delete only what it
# created, so every removal of a result folder, or of a folder inside one, goes
# through this guard.
#
# A folder is SEMseeker's own when it holds the session file that
# core_env_init() writes, Log/session_info.rds. Deleting is allowed when the
# folder is empty or missing (nothing can be lost), or when it lies inside a
# result folder that carries that marker. Everything else is refused before
# anything is touched, because a refusal that stops the run is recoverable and
# a deletion is not.

#' Whether a folder is a SEMseeker result folder.
#'
#' @param result_folder path of the folder to look at
#' @return TRUE when the folder holds Log/session_info.rds, the file
#'   core_env_init() writes into every result folder it creates
#' @noRd
core_result_folder_is_own <- function(result_folder) {
  file.exists(file.path(result_folder, "Log", "session_info.rds"))
}

#' Open the session of an existing result folder for a chart or a reader.
#'
#' The charts and readers take the session as they find it, so they used to
#' work only in the R session that had just run semseeker(): in a new one they
#' stopped with "called without result folder!", and results could not be
#' reopened the next day. Naming the folder opens its session from the file
#' the run wrote. core_env_init() rebuilds every sub-folder path from the
#' folder it is given, so a folder that was moved or copied works where it now
#' is, and an option set by the run is kept because an option is only set
#' while it is still empty.
#'
#' A folder without Log/session_info.rds is refused: opening it would create
#' an empty session there, and a mistyped path would end in an empty chart
#' rather than an error.
#'
#' @param result_folder character path of a folder written by semseeker(), or
#'   NULL to use the session already open. A folder whose session is already
#'   open is not opened again.
#' @return TRUE when this call opened the session, so the caller closes it on
#'   exit; FALSE when it used the one already open.
#' @noRd
core_result_folder_open <- function(result_folder)
{
  if (is.null(result_folder))
    return(FALSE)

  open_session <- tryCatch(core_env_get(), error = function(e) NULL)
  if (length(open_session) > 0 && !is.null(open_session$result_folder) &&
      .core_folder_is_same(open_session$result_folder, result_folder))
    return(FALSE)

  if (!core_result_folder_is_own(result_folder))
    stop("'", result_folder, "' is not a SEMseeker result folder: it holds no ",
         "Log/session_info.rds. Name the folder given to semseeker().",
         call. = FALSE)

  core_env_init(result_folder = result_folder)
  TRUE
}
