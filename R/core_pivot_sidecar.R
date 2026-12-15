#' Write a pivot sidecar metadata file
#'
#' Writes a small JSON file alongside a pivot file (parquet or csv.gz) that
#' records the \code{genome_build}, its organism and the \code{tech} of the session that created
#' it.  The sidecar path is constructed by appending \code{_meta.json} to the
#' pivot base name (before the extension).
#'
#' @param pivot_path character. Full path of the pivot file
#'   (e.g. \code{.../Pivots/MUTATIONS/MUTATIONS_HYPER_GENE_TSS1500_hg19.parquet}).
#'
#' @return Invisibly \code{NULL}.
#' @keywords internal
core_pivot_sidecar_write <- function(pivot_path) {
  ssEnv <- core_env_get()

  genome_build <- if (!is.null(ssEnv$genome_build) && nzchar(ssEnv$genome_build))
    as.character(ssEnv$genome_build) else "hg19"
  tech <- if (!is.null(ssEnv$tech) && nzchar(ssEnv$tech))
    as.character(ssEnv$tech) else ""

  # Build sidecar path: strip last extension, append _meta.json
  # e.g. foo_hg19.parquet  →  foo_hg19_meta.json
  base_no_ext <- sub("\\.[^.]+$", "", pivot_path)
  sidecar_path <- paste0(base_no_ext, "_meta.json")

  meta <- list(
    genome_build      = genome_build,
    organism          = anno_organism_get(genome_build)$name,
    tech              = tech,
    semseeker_version = as.character(utils::packageVersion("SEMseeker")),
    pivot_file        = basename(pivot_path),
    created           = format(Sys.time(), "%Y-%m-%dT%H:%M:%S")
  )
  writeLines(jsonlite::toJSON(meta, auto_unbox = TRUE, pretty = TRUE), sidecar_path)
  invisible(NULL)
}

#' Ensure every pivot parquet has its JSON sidecar
#'
#' Walks the \code{Pivots/} subtree under \code{data_root} (or any directory
#' tree containing \code{*.parquet} files) and writes a sidecar
#' \code{<base>_meta.json} for every parquet that is missing one. The sidecar
#' content is produced by \code{\link{core_pivot_sidecar_write}} from the current
#' \code{ssEnv} (genome_build, tech, semseeker_version, timestamp).
#'
#' Single point of responsibility for sidecar materialisation: callers that
#' write pivots (\code{anno_position_pivot_create}, \code{io_pivot_read},
#' \code{sem_pipeline_run}, \code{core_analysis_recover}, ...) do not need
#' to write sidecars themselves - they simply call this function once at the
#' end of their work and let it scan for parquets without a sidecar.
#'
#' @param data_root character. Root folder to scan recursively. Defaults to
#'   \code{ssEnv$result_folderData} (i.e. the \code{Data/} folder of the
#'   current session).
#'
#' @return Invisibly, the character vector of sidecar paths that were written
#'   (possibly empty).
#'
#' @keywords internal
#' @noRd
core_pivot_sidecars_ensure <- function(data_root = NULL) {

  if (is.null(data_root)) {
    ssEnv <- core_env_get()
    data_root <- ssEnv$result_folderData
  }
  if (!dir.exists(data_root)) return(invisible(character(0)))

  parquets <- list.files(data_root, pattern = "\\.parquet$",
                         recursive = TRUE, full.names = TRUE)
  if (length(parquets) == 0L) return(invisible(character(0)))

  written <- character(0)
  for (p in parquets) {
    sidecar <- paste0(sub("\\.parquet$", "", p), "_meta.json")
    if (!file.exists(sidecar)) {
      core_pivot_sidecar_write(p)
      written <- c(written, sidecar)
    }
  }

  if (length(written) > 0L)
    core_log_event_write("INFO: ", Sys.time(),
              " core_pivot_sidecars_ensure wrote ", length(written),
              " missing sidecar(s) under ", data_root)

  invisible(written)
}
