core_folder_empty_remove <- function(path) {
  files <- list.files(path, full.names = TRUE)

  for (file in files) {
    if (file.info(file)$isdir) {
      core_folder_empty_remove(file)  # Recursively check subdirectories

      # After the check, remove the directory if empty
      if (length(list.files(file)) == 0) {
        unlink(file, recursive = TRUE)
        # cat("Removed empty directory:", file, "\n")
      }
    }
  }
}

# Two paths name the same folder when they differ only by a trailing separator,
# by "." components, or by being one relative and one absolute.
.core_folder_is_same <- function(a, b)
{
  tidy <- function(p) sub("[/\\\\]+$", "",
                          normalizePath(as.character(p), winslash = "/", mustWork = FALSE))
  identical(tidy(a), tidy(b))
}

#' Whether one path is the same as another or lies inside it.
#'
#' @param outer_path an absolute, normalised path
#' @param inner_path an absolute, normalised path
#' @return TRUE when inner_path equals outer_path or is below it
#' @noRd
core_folder_contains_path <- function(outer_path, inner_path) {
  outer_prefix <- if (endsWith(outer_path, "/")) outer_path else paste0(outer_path, "/")
  identical(outer_path, inner_path) || startsWith(inner_path, outer_prefix)
}

#' Delete a folder of the user, but only one SEMseeker is entitled to delete.
#'
#' Refuses, without touching anything, a folder that is or contains the home
#' directory, the working directory or the root; and a non-empty folder that
#' does not lie inside a result folder carrying SEMseeker's session file.
#'
#' @param folder the folder to delete
#' @param result_folder the result folder that must contain `folder` and carry
#'   the session file; by default `folder` itself, which is the case of
#'   start_fresh on a whole result folder
#' @return TRUE, invisibly, when a folder was deleted; FALSE when there was
#'   nothing to delete
#' @noRd
core_folder_delete <- function(folder, result_folder = folder) {
  if (!dir.exists(folder))
    return(invisible(FALSE))

  folder_path <- normalizePath(folder, winslash = "/", mustWork = TRUE)
  protected_paths <- unique(normalizePath(c(path.expand("~"), getwd(), "/"), winslash = "/", mustWork = FALSE))
  for (protected_path in protected_paths) {
    if (core_folder_contains_path(folder_path, protected_path))
      stop("SEMseeker: refusing to delete '", folder_path, "': it is or contains '", protected_path,
           "'. Choose a result folder of its own.", call. = FALSE)
  }

  if (length(list.files(folder_path, all.files = TRUE, no.. = TRUE)) > 0L) {
    result_path <- normalizePath(result_folder, winslash = "/", mustWork = FALSE)
    if (!core_folder_contains_path(result_path, folder_path) || !core_result_folder_is_own(result_path))
      stop("SEMseeker: refusing to delete '", folder_path, "': it is not empty and it is not a SEMseeker result folder ",
           "(no Log/session_info.rds in '", result_path, "'). Empty it yourself or choose another result_folder.", call. = FALSE)
  }

  unlink(folder_path, recursive = TRUE, force = TRUE)
  invisible(TRUE)
}
