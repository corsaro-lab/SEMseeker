#' Core SEMseeker pipeline (internal)
#'
#' Internal entry point used by the public \code{\link{semseeker}} dispatcher.
#' Accepts already-normalised signal data (matrix or data frame with probe-ID
#' rownames) and runs the full SEM analysis. Users should call
#' \code{\link{semseeker}} instead, which handles input normalisation,
#' M-value conversion, and tech/genome_build validation.
#'
#' @param sample_sheet Data frame (or list of data frames) with a \code{Sample_ID} column.
#' @param signal_data Methylation matrix or data frame with probe-ID rownames
#'   (or list of such objects, one per batch).
#' @param result_folder Output directory.
#'
#' @return Invisibly NULL; writes output files to \code{result_folder}.
#' @keywords internal
#' @importFrom doRNG %dorng%
sem_pipeline_run <- function(sample_sheet,
  signal_data,
  result_folder) {

  # core_env_init() is called by semseeker() before we get here.
  ssEnv <- core_env_get()
  core_log_event_write("BANNER:", format(Sys.time(), "%a %b %d %X %Y"), " SEMseeker will search MARKERS for project \n in ", ssEnv$result_folderData)

  # check if the input is a list of data frames
  if(!is.list(sample_sheet) | is.data.frame(sample_sheet))
    sample_sheet <- list(sample_sheet)
  if(!is.list(signal_data) | is.data.frame(signal_data))
    signal_data <- list(signal_data)

  batch_id <- 1
  ssEnv$batch_count <- length(sample_sheet)
  ssEnv <- core_env_update(ssEnv)

  # C-06: write session provenance metadata (genome_build, tech, version, ...)
  total_sample_n <- sum(vapply(sample_sheet, nrow, integer(1)))
  core_session_metadata_write(result_folder, sample_n = total_sample_n)
  # the organism is a key of the mapping, as the assembly is: it fixes the gene
  # symbol database and the organism codes of the enrichment services.
  core_log_event_write("JOURNAL: assembly ", ssEnv$genome_build, ", organism ", anno_organism_get(ssEnv$genome_build)$name, ".")

  for(batch_id in seq_along(sample_sheet))
  {
    start_time <- Sys.time()
    ssEnv$running_batch_id <- batch_id
    ssEnv <- core_env_update(ssEnv)
    sample_sheet_local <- io_source_data_get(sample_sheet[[batch_id]])
    # single normalisation point for the sheet side. The signal side is
    # normalised inside sem_batch_analyze(), where the matrix is materialised
    # (keeping it there avoids holding a second reference to a multi-GB object
    # alive in this frame for the whole batch).
    sample_sheet_local <- core_sample_ids_normalize(sample_sheet_local)$sample_sheet
    utils::write.csv2(sample_sheet_local, file = io_file_path_build(ssEnv$result_folderData, paste0(batch_id,"_sample_sheet_original"),"csv",FALSE))
    sem_batch_analyze(io_source_data_get(signal_data[[batch_id]]), sample_sheet_local)
    anno_position_pivot_create(sample_sheet_local,ssEnv$keys_markers_figures)
    core_log_event_write("BANNER: ", format(Sys.time(), "%a %b %d %X %Y"), "Batch Executed in:", difftime(time1 = Sys.time(), time2= start_time,units = "mins") , " minutes.")
  }

  sem_deltax_get()
  sem_study_summary_total_get()
  # per-sample statistics sibling (burden + signal descriptors),
  # written next to the sample sheet and joined back on Sample_ID by
  # sem_study_summary_get().
  sem_sample_stats_build()
  anno_position_pivot_annotate()

  # Single point of sidecar materialisation.
  core_pivot_sidecars_ensure(ssEnv$result_folderData)

  core_log_event_write("BANNER: ", format(Sys.time(), "%a %b %d %X %Y"), " Saving Sample Sheet with Results! ")

  core_env_close()
}
