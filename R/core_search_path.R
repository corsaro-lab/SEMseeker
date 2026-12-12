#--- core_search_path ----------------------------------------------------------
# A package must leave the search path of the session that calls it as it found
# it. SEMseeker attaches nothing itself, but its parallel loops do: a sequential
# future is evaluated in the calling process and future attaches the packages
# of the backend there, and foreach's sequential backend attaches the packages
# of the loop with library(); %dorng% adds doRNG, which brings rngtools and
# foreach. After association_analysis() with parallel_strategy = "sequential"
# the user's session had five packages it never asked for, and R CMD check
# stopped when it tried to detach them after an example. The path is recorded
# when a session opens and restored when it closes.

#' Record the search path when a session opens
#'
#' Called by core_env_init(). The first open of a run records it; a nested open
#' (a function that opens the session again while one is open) keeps the
#' earlier record, so the restore goes back to what the caller had. The record
#' lives in the package environment and not in the session, because the session
#' is also written to disk and read back by later runs, and a search path read
#' from another process would be meaningless.
#'
#' @return Invisibly, the recorded search path (character vector).
#' @keywords internal
#' @noRd
.core_search_path_record <- function() {
  if (is.null(.pkgglobalenv$search_path_at_open))
    assign("search_path_at_open", search(), envir = .pkgglobalenv)
  invisible(.pkgglobalenv$search_path_at_open)
}

#' Detach the packages attached while the session was open
#'
#' Called by core_env_close(). Only entries of the form "package:<name>" that
#' were not on the path at open are detached, the most recently attached first:
#' detaching in the other order stops on a package another one still requires
#' (rngtools is required by doRNG). A package that cannot be detached is left
#' in place and logged, because a failure to tidy up must not turn a finished
#' analysis into an error. The record is cleared, so the next open records
#' afresh.
#'
#' @return Invisibly, the entries that were detached (character vector).
#' @keywords internal
#' @noRd
.core_search_path_restore <- function() {
  at_open <- .pkgglobalenv$search_path_at_open
  assign("search_path_at_open", NULL, envir = .pkgglobalenv)
  if (is.null(at_open))
    return(invisible(character(0)))

  # search() lists the most recently attached entry first, after .GlobalEnv.
  attached_since_open <- setdiff(search(), at_open)
  attached_since_open <- attached_since_open[startsWith(attached_since_open, "package:")]
  detached <- character(0)
  for (search_entry in attached_since_open) {
    outcome <- tryCatch({
      detach(search_entry, character.only = TRUE)
      TRUE
    }, error = function(e) {
      core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
                     " Could not detach ", search_entry,
                     ", attached during the run: ", conditionMessage(e))
      FALSE
    })
    if (outcome)
      detached <- c(detached, search_entry)
  }
  invisible(detached)
}
