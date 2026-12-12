#' The folder an enrichment result of a given enricher lives in
#'
#' The same four-part convention was written out at eight call sites, differing
#' only in the label. It is one place now, which is what lets a reader in
#' another study's folder be named without rebuilding the convention: the defect
#' that pattern produces is a path that agrees with nothing and finds no files,
#' which looks like an empty result rather than a mistake.
#'
#' @param inference_detail One row of the inference specification. Its three sql
#'   conditions are the last three components of the path.
#' @param label The enricher's label, as it appears in
#'   \code{ssEnv$key_enrichment_format$label}.
#' @param base The folder the convention hangs off. Defaults to the current
#'   session's enrichment folder; pass another study's to name a file there, or
#'   the phenotype folder for the phenotype side.
#' @param skip_dir_create \code{TRUE} returns the path without creating
#'   anything, for callers that want the name and must not touch the filesystem.
#'
#' @return The folder path.
#'
#' @keywords internal
#' @noRd
io_folder_enrichment_get <- function(inference_detail, label, base = NULL,
                                 skip_dir_create = FALSE)
{
  if (is.null(base)) {
    ssEnv <- core_env_get()
    base <- ssEnv$result_folderEnrichment
  }
  parts <- c(as.character(label),
             util_condition_folder_get(inference_detail$areas_sql_condition),
             util_condition_folder_get(inference_detail$samples_sql_condition),
             util_condition_folder_get(inference_detail$association_results_sql_condition))
  if (skip_dir_create) do.call(file.path, as.list(c(base, parts)))
  else io_folder_create(base, parts)
}

#' Create a directory path, building any missing intermediate directories
#'
#' Splits \code{baseFolder} into its path components, appends \code{subFolders},
#' and creates each directory level that does not yet exist.  Equivalent to
#' \code{dir.create(path, recursive = TRUE)} but also returns the final
#' normalised absolute path.
#'
#' @param baseFolder Character scalar: root directory path (need not exist yet).
#' @param subFolders Character vector: one or more subdirectory names to append
#'   below \code{baseFolder}.  Each element becomes one level of the hierarchy.
#'
#' @return Character scalar: the normalised absolute path of the deepest
#'   directory created (or already existing).
#'
io_folder_create <- function(baseFolder, subFolders)
{
  subFolders <- as.vector(vapply(subFolders, as.character, character(1)))
  path <- do.call(file.path, c(list(as.character(baseFolder)), as.list(subFolders)))
  if (!dir.exists(path))
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  normalizePath(path, mustWork = FALSE)
}
