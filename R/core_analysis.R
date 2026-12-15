core_analysis_recover <- function(result_folder, maxResources = 90,
  parallel_strategy  = "multisession",start_fresh = FALSE, ...)
{

  arguments <- list(...)
  areas_selection <- c()
  if(!is.null(arguments[["areas_selection"]]))
  {
    areas_selection <-arguments$areas_selection
    arguments[["areas_selection"]] <- NULL
  }

  ssEnv <- core_env_init( result_folder =  result_folder, maxResources =  maxResources, parallel_strategy  =  parallel_strategy, start_fresh = FALSE, ...)
  core_log_event_write("BANNER: ", format(Sys.time(), "%a %b %d %X %Y"), " SEMseeker will try to core_analysis_recover the analysys for project \n in ", ssEnv$result_folderData)

  study_summary <-   sem_study_summary_get()

  anno_position_pivot_create(study_summary,ssEnv$keys_markers_figures)
  sem_deltax_get()
  sem_study_summary_total_get()
  anno_position_pivot_annotate()

  # Single point of sidecar materialisation.
  core_pivot_sidecars_ensure(ssEnv$result_folderData)
}
