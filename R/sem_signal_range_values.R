#--- sem_signal_range_values ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------#
#' calculate the range of signal values to define the outlier
#' @param populationMatrix matrix of methylation for the population under calculation (probes × samples)
#' @param batch_id character string identifying the batch; used to name the cached parquet output file
#' @param probe_features data.frame of probe annotations (from anno_probe_features_get) with columns PROBE, CHR, START, END
#' @param left_out_ids character vector of the two-role samples of a run with
#'   reference_mode = "leave_one_out" (empty otherwise, the default). For each
#'   of them the thresholds are computed again on the reference without it and
#'   added as the columns named by sem_thresholds_columns(); the cache then has
#'   its own name, so a run of the other mode never reads it.
#'
#' @return data.frame of per-probe thresholds with columns signal_inferior_thresholds,
#'   signal_superior_thresholds, signal_median_values, iqr, q1, q3, CHR, START, END
#'   and the annotation columns; the probe id is used for the join and not kept,
#'   because results are indexed by coordinates only
#' @importFrom doRNG %dorng%

sem_signal_range_values <- function(populationMatrix, batch_id, probe_features, left_out_ids = character(0)) {

  ssEnv <- core_get_session_info()
  core_log_event("INFO: ", format(Sys.time(), "%a %b %d %X %Y"), " Starting signal thresholds calculation.")
  cache_name <- if (length(left_out_ids) > 0L) c(batch_id, "signal_thresholds", "leave_one_out") else c(batch_id, "signal_thresholds")
  thresholds_file_name <- io_file_path_build(ssEnv$result_folderData, cache_name, "parquet")
  if(file.exists(thresholds_file_name))
  {
    result <- io_read_parquet_frame(thresholds_file_name)
    return(result)
  }
  if (sum(is.na(populationMatrix)) > 0)
  {
    msg <- paste0("ERROR:", format(Sys.time(), "%a %b %d %X %Y"), " There are missing values in the population matrix, apply the parameter inpute or remove the missing values.")
    core_log_event(msg)
    stop(msg)
  }

  iqr_times <- as.numeric(ssEnv$iqrTimes)
  core_log_event("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
            " Computing thresholds for ", nrow(populationMatrix), " positions x ",
            ncol(populationMatrix), " samples (vectorized).")
  result <- sem_thresholds_compute(populationMatrix, iqr_times = iqr_times,
                                   beta_scale = identical(io_signal_figure(), "BETA"))
  gc()

  #
  colnames(result) <- c("signal_inferior_thresholds","signal_superior_thresholds", "signal_median_values","iqr","q1","q3")
  result$PROBE <- rownames(populationMatrix)
  if(nrow(result) != nrow(populationMatrix))
    stop("I'M STOPPING HERE, No thresholds defined for the population.")

  # Leave-one-out: the same calculator, once per two-role sample, on the
  # reference without its column. Exact by construction; the rows keep the
  # order of populationMatrix, so the columns line up with PROBE.
  for (left_out_id in left_out_ids) {
    without_sample <- populationMatrix[, colnames(populationMatrix) != left_out_id, drop = FALSE]
    subject_thresholds <- sem_thresholds_compute(without_sample, iqr_times = iqr_times,
                                                 beta_scale = identical(io_signal_figure(), "BETA"))
    subject_columns <- sem_thresholds_columns(left_out_id, left_out_ids)
    result[[subject_columns[["low"]]]]  <- subject_thresholds$signal_inferior_thresholds
    result[[subject_columns[["high"]]]] <- subject_thresholds$signal_superior_thresholds
  }
  if (length(left_out_ids) > 0L)
    core_log_event("INFO: ", format(Sys.time(), "%a %b %d %X %Y"), " Thresholds without each of ",
                   length(left_out_ids), " two-role samples computed.")

  # The thresholds take the probe coordinates and annotation by joining on
  # PROBE: the annotation columns first, then the thresholds, sorted on CHR,
  # START and END with CHR as text. Factors are passed as text, because the
  # data engine would sort a factor by its levels and not lexically.
  as_text <- function(frame) {
    # frame: a data.frame; returns it with every factor column as character
    factor_columns <- vapply(frame, is.factor, logical(1))
    frame[factor_columns] <- lapply(frame[factor_columns], as.character)
    frame
  }
  # PROBE_WHOLE is the canonical (AREA, SUBAREA) name of the probe-level
  # baseline, kept on probe_features for the association lookups; it is a
  # 1:1 alias of PROBE and is not persisted with the thresholds.
  probe_features <- probe_features[, setdiff(colnames(probe_features), "PROBE_WHOLE"), drop = FALSE]
  connection <- io_engine_connection()
  annotation_lazy <- io_register_frame(as_text(probe_features))
  thresholds_lazy <- io_register_frame(as_text(result))
  # The probe id joins the two and is then dropped: what SEMseeker writes is
  # indexed by coordinates, never by the name a manufacturer gave the probe.
  result <- DBI::dbGetQuery(connection, sprintf('SELECT * EXCLUDE (PROBE) FROM (%s) AS annotation JOIN (%s) AS thresholds USING (PROBE) ORDER BY CHR, START, "END"',
                                                dbplyr::sql_render(annotation_lazy), dbplyr::sql_render(thresholds_lazy)))
  io_write_frame_parquet(result, thresholds_file_name)

  core_log_event("INFO: ", format(Sys.time(), "%a %b %d %X %Y"), " Thresholds defined for: ", nrow(result), " probe_features.")
  gc()
  return(result)
}


#' Tukey fences of a reference matrix, and nothing else
#'
#' The rule that defines an outlier, kept apart from where the thresholds are
#' cached, annotated and read: the thresholds with a subject left out call it
#' once per subject on a different matrix, and a cache inside it would hand
#' every subject the thresholds of the first.
#'
#' @param reference_matrix numeric matrix (or data frame coercible to one) of
#'   the reference samples, positions in rows (probe ids or position ids as
#'   row names), samples in columns. No missing values.
#' @param iqr_times numeric, the k of the fences Q1 - k IQR and Q3 + k IQR
#'   (the session's iqrTimes, 3 by default).
#' @param beta_scale logical, TRUE when the values are beta values: the fences
#'   are then truncated to [0, 1], the range a proportion can take. M-values
#'   are unbounded and left as they are.
#' @return data.frame with one row per position, in the order of the rows of
#'   reference_matrix and with its row names, and the columns
#'   signal_inferior_thresholds, signal_superior_thresholds,
#'   signal_median_values, iqr, q1 and q3. Quartiles are of type 7.
#' @keywords internal
#' @noRd
sem_thresholds_compute <- function(reference_matrix, iqr_times, beta_scale) {
  # Vectorized via matrixStats (C level, about 10 times faster than a row-wise
  # apply); it scales to whole-genome inputs. as.matrix() is a no-op on a matrix.
  values <- if (is.matrix(reference_matrix)) reference_matrix else as.matrix(reference_matrix)

  q1  <- matrixStats::rowQuantiles(values, probs = 0.25, na.rm = TRUE)
  med <- matrixStats::rowMedians(values, na.rm = TRUE)
  q3  <- matrixStats::rowQuantiles(values, probs = 0.75, na.rm = TRUE)
  iqr <- q3 - q1

  # Tukey's fences, and nothing tighter. They used to be clamped to the minimum
  # and maximum the Reference observed: with a small Reference that extreme is
  # tighter than the fence on nearly every probe (all 25 KCNQ1OT1 probes with
  # six controls), so a sample barely below every control was an epimutation.
  # The clamp kept the thresholds inside [0, 1] only as a side effect.
  signal_inferior <- q1 - iqr_times * iqr
  signal_superior <- q3 + iqr_times * iqr

  # A beta value is a proportion: a fence outside [0, 1] is outside what can be
  # measured, and would inflate the high - low width DELTAR divides by.
  if (isTRUE(beta_scale)) {
    signal_inferior <- pmax(signal_inferior, 0)
    signal_superior <- pmin(signal_superior, 1)
  }

  data.frame(
    signal_inferior_thresholds = signal_inferior,
    signal_superior_thresholds = signal_superior,
    signal_median_values       = med,
    iqr                        = iqr,
    q1                         = q1,
    q3                         = q3,
    row.names                  = rownames(values)
  )
}


#' The threshold columns that judge a sample
#'
#' The one place that knows how the thresholds of a sample are named: the
#' consumers ask here instead of reading a column by name, so that a run with
#' per-sample thresholds and a run with common ones are read the same way.
#'
#' @param sample_id character, the Sample_ID of the sample being judged.
#' @param left_out_ids character vector of the samples that have thresholds of
#'   their own (the two-role samples of a leave_one_out run; empty otherwise).
#' @return Named character vector with elements low and high: the columns of
#'   the thresholds table with the inferior and the superior threshold of
#'   sample_id. A sample without thresholds of its own reads the common ones.
#' @keywords internal
#' @noRd
sem_thresholds_columns <- function(sample_id, left_out_ids = character(0)) {
  if (sample_id %in% left_out_ids)
    return(c(low  = paste0("signal_inferior_thresholds_without_", sample_id),
             high = paste0("signal_superior_thresholds_without_", sample_id)))
  c(low = "signal_inferior_thresholds", high = "signal_superior_thresholds")
}
