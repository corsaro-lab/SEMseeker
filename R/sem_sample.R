#' sem_sample_analyze
#'
#' @param values values of methylation
#' @param thresholds threshold to use for comparison
#' @param sample_detail details of the sample to analyze
#' @param figure which figure of sample will be analysed: HYPO or HYPER
#' @return list of lesion count and probe_features count
#'
#' @importFrom doRNG %dorng%
sem_sample_analyze <- function(values, thresholds, figure, sample_detail) {

  ssEnv <- core_env_get()
  core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"),  "sem_sample_analyze:", ssEnv$result_folderData)

  mutation_annotated_sorted <- sem_mutation_get(values, figure,thresholds, sample_detail$Sample_ID)
  mutation_annotated_sorted_to_save <- subset(mutation_annotated_sorted, mutation_annotated_sorted$MUTATIONS == 1)[, c("CHR", "START", "END")]
  if (nrow(mutation_annotated_sorted_to_save) != 0)
    mutation_annotated_sorted_to_save$VALUE <- 1

  folder_to_save <- io_folder_create(ssEnv$result_folderData,c(as.character(sample_detail$Sample_Group),paste0("MUTATIONS","_", figure, sep = "")))
  core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"),  "sem_sample_analyze:",folder_to_save)
  io_bed_sample_write(
    data_to_dump = mutation_annotated_sorted_to_save,
    fileName = io_file_path_build(folder_to_save,c(sample_detail$Sample_ID,"MUTATIONS",figure),"bed", add_gz=TRUE)
  )

  lesionWeighted <- sem_lesion_get(grouping_column = "CHR", mutation_annotated_sorted = mutation_annotated_sorted)
  if(nrow(lesionWeighted) != 0)
    lesionWeighted$VALUE <- 1

  folder_to_save <- io_folder_create(ssEnv$result_folderData,c(as.character(sample_detail$Sample_Group),paste0("LESIONS","_", figure, sep = "")))
  io_bed_sample_write(
    data_to_dump = lesionWeighted,
    fileName = io_file_path_build(folder_to_save,c(sample_detail$Sample_ID,"LESIONS",figure),"bed", add_gz=TRUE)
  )

}

sem_sample_both_analyze <- function( sample_detail, marker) {

  ssEnv <- core_env_get()
  start_time_single_sample <- Sys.time()
  # message(sample_detail$Sample_ID, " ", "SingleSampleBoth Sample analysis warmingUP ", Sys.time())
  result <- ""
  result <- result[-1]

  data_to_save <- data.frame("CHR"="", "START"="", "END"="")
  data_to_save <- data_to_save[-1,]
  marker <- as.character(marker)
  figures <- c("HYPER","HYPO")

  for( i in seq_along(figures))
  {
    figure <- figures[i]
    folder_to_save <- io_folder_create(ssEnv$result_folderData,c(as.character(sample_detail$Sample_Group),paste0(marker,"_", figure, sep = "")))
    fileName <- io_file_path_build(folder_to_save,c(sample_detail$Sample_ID,marker,figure),"bed")
    if(file.exists(fileName))
    {
      data_to_saveTemp <- utils::read.table(fileName, sep="\t", col.names =c("CHR", "START", "END") )
      data_to_saveTemp$CHR <- anno_chr_normalize(data_to_saveTemp$CHR, "internal")
      data_to_save <- rbind(data_to_save, data_to_saveTemp )
    }
  }

  figure <- "BOTH"
  folder_to_save <- io_folder_create(ssEnv$result_folderData,c(as.character(sample_detail$Sample_Group),paste0(marker,"_", figure, sep = "")))
  fileName <- io_file_path_build(folder_to_save,c(sample_detail$Sample_ID,marker,figure),"bed")

  io_bed_sample_write(
    data_to_dump = data_to_save,
    fileName = fileName
  )

  result <- data.frame(var_name = if (!is.null(data_to_save)) nrow(data_to_save) else 0)

  end_time_single_sample <- Sys.time()
  time_taken <- end_time_single_sample - start_time_single_sample
  # message(sample_detail$Sample_ID, " ", "Completed sample ", time_taken)

  return(result)
}

#' sem_sample_delta_compute
#'
#' @param values data.frame of methylation values with columns CHR, START, END and signal value in column 4
#' @param thresholds data.frame of signal thresholds (from sem_threshold_range_get) with columns CHR, START, END,
#'   signal_superior_thresholds, signal_inferior_thresholds, signal_median_values
#' @param sample_detail named list/row with at least Sample_ID and Sample_Group fields
#' @return invisibly NULL; HYPER and HYPO delta results are written as bedgraph.gz files.
#'   Only positions present in both \code{values} and \code{thresholds} are processed
#'   (inner join on CHR, START, END via \code{sem_threshold_value_join}).
#'   Returns \code{invisible(NULL)} early if there is no positional overlap.
#'
sem_sample_delta_compute <- function(values, thresholds, sample_detail) {

  ssEnv <- core_env_get()

  # Polars inner join on (CHR, START, END) - replaces sort-then-positional-zip.
  # sem_threshold_value_join() handles type coercion and is shared with
  # sem_mutation_get() and sem_sample_deltar_compute().
  joined <- sem_threshold_value_join(values, thresholds)

  if (nrow(joined) == 0L) {
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
      " [sem_sample_delta_compute] No overlapping positions - skipping delta",
      " for sample=", sample_detail$Sample_ID)
    return(invisible(NULL))
  }

  high_thresholds <- joined$signal_superior_thresholds
  low_thresholds  <- joined$signal_inferior_thresholds

  if (any(high_thresholds < low_thresholds))
    stop("Some high thresholds have values less than low thresholds!")

  ### get deltas HYPER ###########################################################
  deltas_hyper <- data.frame(
    CHR   = joined$CHR,
    START = joined$START,
    END   = joined$END,
    DELTA = joined$VALUE - high_thresholds,
    stringsAsFactors = FALSE
  )
  deltas_hyper <- anno_chr_start_sort(deltas_hyper)
  deltas_hyper <- subset(deltas_hyper, deltas_hyper$DELTA > 0)[, c("CHR", "START", "END", "DELTA")]

  folder_to_save <- io_folder_create(ssEnv$result_folderData,
    c(as.character(sample_detail$Sample_Group), "DELTAS_HYPER"))
  io_bed_sample_write(
    data_to_dump = deltas_hyper,
    fileName     = io_file_path_build(folder_to_save,
                     c(as.character(sample_detail$Sample_ID), "DELTAS", "HYPER"),
                     "bedgraph", add_gz = TRUE)
  )

  ### get deltas HYPO ############################################################
  deltas_hypo <- data.frame(
    CHR   = joined$CHR,
    START = joined$START,
    END   = joined$END,
    DELTA = low_thresholds - joined$VALUE,
    stringsAsFactors = FALSE
  )
  deltas_hypo <- anno_chr_start_sort(deltas_hypo)
  deltas_hypo <- subset(deltas_hypo, deltas_hypo$DELTA > 0)[, c("CHR", "START", "END", "DELTA")]

  folder_to_save <- io_folder_create(ssEnv$result_folderData,
    c(as.character(sample_detail$Sample_Group), "DELTAS_HYPO"))
  io_bed_sample_write(
    data_to_dump = deltas_hypo,
    fileName     = io_file_path_build(folder_to_save,
                     c(as.character(sample_detail$Sample_ID), "DELTAS", "HYPO"),
                     "bedgraph", add_gz = TRUE)
  )

  deltas_to_check <- c(deltas_hypo$DELTA, deltas_hyper$DELTA)
  if (length(deltas_to_check) > 0)
    if (min(deltas_to_check) < 0)
      stop("Deltas have negative values!")
}

#' sem_sample_deltar_compute
#'
#' @param values data.frame of methylation values with columns CHR, START, END and signal value in column 4
#' @param thresholds data.frame of signal thresholds (from sem_threshold_range_get) with columns CHR, START, END,
#'   signal_superior_thresholds, signal_inferior_thresholds, signal_median_values
#' @param sample_detail named list/row with at least Sample_ID and Sample_Group fields
#' @return invisibly NULL; HYPER and HYPO relative-delta results are written as bedgraph.gz files.
#'   Only positions present in both \code{values} and \code{thresholds} are processed
#'   (inner join on CHR, START, END via \code{sem_threshold_value_join}).
#'   Returns \code{invisible(NULL)} early if there is no positional overlap.
#'
sem_sample_deltar_compute <- function(values, thresholds, sample_detail) {

  ssEnv <- core_env_get()

  # Polars inner join on (CHR, START, END) - replaces sort-then-positional-zip.
  # sem_threshold_value_join() handles type coercion and is shared with
  # sem_mutation_get() and sem_sample_delta_compute().
  joined <- sem_threshold_value_join(values, thresholds)

  if (nrow(joined) == 0L) {
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
      " [sem_sample_deltar_compute] No overlapping positions - skipping deltar",
      " for sample=", sample_detail$Sample_ID)
    return(invisible(NULL))
  }

  high_thresholds <- joined$signal_superior_thresholds
  low_thresholds  <- joined$signal_inferior_thresholds

  if (any(is.na(high_thresholds)) || any(is.na(low_thresholds))) {
    # NAs present - logged but not fatal; downstream subset(DELTA > 0) handles them
  }

  dividend <- high_thresholds - low_thresholds

  if (any(is.na(dividend)) || any(dividend < 0))
    stop("Dividend has NA or negative values!")

  # Avoid division by zero
  dividend[dividend == 0] <- 0.000000001

  ### get deltar HYPER ###########################################################
  deltar_hyper <- data.frame(
    CHR   = joined$CHR,
    START = joined$START,
    END   = joined$END,
    DELTA = (joined$VALUE - high_thresholds) / dividend,
    stringsAsFactors = FALSE
  )
  deltar_hyper <- anno_chr_start_sort(deltar_hyper)
  deltar_hyper <- subset(deltar_hyper, deltar_hyper$DELTA > 0)[, c("CHR", "START", "END", "DELTA")]

  folder_to_save <- io_folder_create(ssEnv$result_folderData,
    c(as.character(sample_detail$Sample_Group), "DELTAR_HYPER"))
  io_bed_sample_write(
    data_to_dump = deltar_hyper,
    fileName     = io_file_path_build(folder_to_save,
                     c(as.character(sample_detail$Sample_ID), "DELTAR", "HYPER"),
                     "bedgraph", add_gz = TRUE)
  )

  ### get deltar HYPO ############################################################
  deltar_hypo <- data.frame(
    CHR   = joined$CHR,
    START = joined$START,
    END   = joined$END,
    DELTA = (low_thresholds - joined$VALUE) / dividend,
    stringsAsFactors = FALSE
  )
  deltar_hypo <- anno_chr_start_sort(deltar_hypo)
  deltar_hypo <- subset(deltar_hypo, deltar_hypo$DELTA > 0)[, c("CHR", "START", "END", "DELTA")]

  folder_to_save <- io_folder_create(ssEnv$result_folderData,
    c(as.character(sample_detail$Sample_Group), "DELTAR_HYPO"))
  io_bed_sample_write(
    data_to_dump = deltar_hypo,
    fileName     = io_file_path_build(folder_to_save,
                     c(as.character(sample_detail$Sample_ID), "DELTAR", "HYPO"),
                     "bedgraph", add_gz = TRUE)
  )

  deltar_to_check <- c(deltar_hypo$DELTA, deltar_hyper$DELTA)
  if (length(deltar_to_check) > 0)
    if (min(deltar_to_check) < 0) {
      core_log_event_write(min(deltar_hypo$DELTA))
      core_log_event_write(min(deltar_hyper$DELTA))
      stop("Deltar have negative values!")
    }
}

#' sem_sample_signal_save
#'
#' @param values signal values
#' @param sample_detail detais of sample
#' @param probe_features annotation probe
#'
#' @return signal mean
#'
sem_sample_signal_save <- function(values,sample_detail,probe_features)
{
  ssEnv <- core_env_get()

  # the per-sample folder is named after the (marker, figure) key, and
  # the figure of SIGNAL is the scale - it must agree with io_file_name_bed_compose()
  # and with io_bed_files_marker_figure_list(), which rebuild the same name.
  folder_to_save <- io_folder_create(ssEnv$result_folderData, c(sample_detail$Sample_Group ,paste0("SIGNAL","_", io_signal_figure_get(), sep = "")))
  # DEBUG (2026-06-09): right before the data.frame() that has
  # been exploding with "arguments imply differing number of rows" since
  # v35. Inspect:
  #   length(values), nrow(probe_features), class(values)
  #   head(names(values)), head(probe_features$PROBE)
  #   is.null(names(values)), all(probe_features$PROBE %in% names(values))
 
  signal_values_annotated <- data.frame(as.data.frame(probe_features), "VALUE" = values, row.names = probe_features$PROBE)[, c("CHR", "START", "END","VALUE")]
  io_bed_sample_write(
    data_to_dump = signal_values_annotated,
    fileName = io_file_path_build(baseFolder =  folder_to_save, detailsFilename =  c(sample_detail$Sample_ID,"SIGNAL", io_signal_figure_get()), extension = "bedgraph", add_gz=TRUE)
  )
}
