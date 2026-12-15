#--- sem_threshold_range_get ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------#
#' calculate the range of signal values to define the outlier
#' @param populationMatrix matrix of methylation for the population under calculation (probes × samples)
#' @param batch_id character string identifying the batch; used to name the cached parquet output file
#' @param probe_features data.frame of probe annotations (from anno_probe_features_get) with columns PROBE, CHR, START, END
#' @param left_out_ids character vector of the two-role samples of a run with
#'   reference_mode = "leave_one_out" (empty otherwise, the default). For each
#'   of them the thresholds are computed again on the reference without it and
#'   added as the columns named by sem_threshold_column_list(); the cache then has
#'   its own name, so a run of the other mode never reads it.
#'
#' @return data.frame of per-probe thresholds with columns signal_inferior_thresholds,
#'   signal_superior_thresholds, signal_median_values, iqr, q1, q3, CHR, START, END
#'   and the annotation columns; the probe id is used for the join and not kept,
#'   because results are indexed by coordinates only
#' @importFrom doRNG %dorng%

sem_threshold_range_get <- function(populationMatrix, batch_id, probe_features, left_out_ids = character(0)) {

  ssEnv <- core_env_get()
  core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"), " Starting signal thresholds calculation.")
  thresholds_file_name <- .sem_threshold_cache_path(ssEnv$result_folderData, batch_id, leave_one_out = length(left_out_ids) > 0L)
  # What these thresholds are computed from. A cache is reused only when it
  # was computed from the same things: the name of the file says the mode, but
  # not which samples made the Reference or were left out, nor the k of the
  # fences, and a resumed run with a different Reference would otherwise judge
  # its samples on the thresholds of the previous one without saying so.
  identity <- sem_threshold_identity_get(reference_ids  = colnames(populationMatrix),
                                      left_out_ids   = left_out_ids,
                                      reference_mode = .sem_threshold_session_mode_get(ssEnv),
                                      iqr_times      = ssEnv$iqrTimes,
                                      signal_figure  = io_signal_figure_get())
  if(file.exists(thresholds_file_name))
  {
    .sem_threshold_identity_check(thresholds_file_name, identity)
    result <- io_engine_parquet_read(thresholds_file_name)
    return(result)
  }
  if (sum(is.na(populationMatrix)) > 0)
  {
    msg <- paste0("ERROR:", format(Sys.time(), "%a %b %d %X %Y"), " There are missing values in the population matrix, apply the parameter inpute or remove the missing values.")
    core_log_event_write(msg)
    stop(msg)
  }

  iqr_times <- as.numeric(ssEnv$iqrTimes)
  core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
            " Computing thresholds for ", nrow(populationMatrix), " positions x ",
            ncol(populationMatrix), " samples (vectorized).")
  result <- sem_threshold_compute(populationMatrix, iqr_times = iqr_times,
                                   beta_scale = identical(io_signal_figure_get(), "BETA"))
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
    subject_thresholds <- sem_threshold_compute(without_sample, iqr_times = iqr_times,
                                                 beta_scale = identical(io_signal_figure_get(), "BETA"))
    subject_columns <- sem_threshold_column_list(left_out_id, left_out_ids)
    result[[subject_columns[["low"]]]]  <- subject_thresholds$signal_inferior_thresholds
    result[[subject_columns[["high"]]]] <- subject_thresholds$signal_superior_thresholds
  }
  if (length(left_out_ids) > 0L)
    core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"), " Thresholds without each of ",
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
  connection <- io_engine_connection_get()
  annotation_lazy <- io_engine_frame_register(as_text(probe_features))
  thresholds_lazy <- io_engine_frame_register(as_text(result))
  # The probe id joins the two and is then dropped: what SEMseeker writes is
  # indexed by coordinates, never by the name a manufacturer gave the probe.
  result <- DBI::dbGetQuery(connection, sprintf('SELECT * EXCLUDE (PROBE) FROM (%s) AS annotation JOIN (%s) AS thresholds USING (PROBE) ORDER BY CHR, START, "END"',
                                                dbplyr::sql_render(annotation_lazy), dbplyr::sql_render(thresholds_lazy)))
  io_engine_frame_parquet_write(result, thresholds_file_name)
  .sem_threshold_identity_write(identity, thresholds_file_name)

  core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"), " Thresholds defined for: ", nrow(result), " probe_features.")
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
sem_threshold_compute <- function(reference_matrix, iqr_times, beta_scale) {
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
sem_threshold_column_list <- function(sample_id, left_out_ids = character(0)) {
  if (sample_id %in% left_out_ids)
    return(c(low  = paste0("signal_inferior_thresholds_without_", sample_id),
             high = paste0("signal_superior_thresholds_without_", sample_id)))
  c(low = "signal_inferior_thresholds", high = "signal_superior_thresholds")
}

#' The thresholds that judge one sample, under the names every consumer reads
#'
#' A sample left out of the Reference is judged on thresholds of its own,
#' stored in columns of their own; every other sample on the common ones. The
#' consumers read signal_inferior_thresholds and signal_superior_thresholds
#' and nothing else, so the choice of the pair is made here, once, and not in
#' each of them.
#'
#' @param thresholds data.frame of thresholds as written by
#'   sem_threshold_range_get(): CHR, START, END, the common pair and, for a
#'   leave_one_out run, the pair of each left-out sample.
#' @param sample_id character, the Sample_ID of the sample being judged.
#' @param left_out_ids character vector of the samples with thresholds of their
#'   own (empty, the default, when the run has none).
#' @return thresholds itself for a sample without thresholds of its own;
#'   otherwise a data.frame with CHR, START, END, the sample's own pair under
#'   the names signal_inferior_thresholds and signal_superior_thresholds, and
#'   signal_median_values, iqr, q1 and q3 when present, which describe the
#'   whole Reference and not the Reference without the sample.
#' @keywords internal
#' @noRd
sem_threshold_sample_get <- function(thresholds, sample_id, left_out_ids = character(0)) {
  if (!(sample_id %in% left_out_ids))
    return(thresholds)
  own_columns <- sem_threshold_column_list(sample_id, left_out_ids)
  if (!all(own_columns %in% colnames(thresholds)))
    stop("The thresholds table has no thresholds computed without ", sample_id, ".", call. = FALSE)
  descriptive_columns <- intersect(c("CHR", "START", "END", "signal_median_values", "iqr", "q1", "q3"), colnames(thresholds))
  sample_thresholds <- thresholds[, descriptive_columns, drop = FALSE]
  sample_thresholds$signal_inferior_thresholds <- thresholds[[own_columns[["low"]]]]
  sample_thresholds$signal_superior_thresholds <- thresholds[[own_columns[["high"]]]]
  sample_thresholds
}

#' Open the thresholds of a run, with the samples that have their own
#'
#' The one reader of the thresholds cache for whoever comes after the
#' population analysis (the charts, a reopened result folder). It opens the
#' cache of the run's reference_mode and takes the left-out samples from what
#' the cache records, never from its column names.
#'
#' @param batch_id the batch whose thresholds are read; 1, the default, is the
#'   batch of a run that was not split.
#' @return NULL when the folder has no thresholds; otherwise a list with
#'   thresholds (the data.frame) and left_out_ids (character vector, empty
#'   when no sample has thresholds of its own).
#' @keywords internal
#' @noRd
sem_threshold_read <- function(batch_id = 1) {
  ssEnv <- core_env_get()
  reference_mode <- .sem_threshold_session_mode_get(ssEnv)
  # A leave_one_out run without two-role samples writes the common file.
  candidate_paths <- c(if (identical(reference_mode, "leave_one_out"))
                         .sem_threshold_cache_path(ssEnv$result_folderData, batch_id, leave_one_out = TRUE),
                       .sem_threshold_cache_path(ssEnv$result_folderData, batch_id, leave_one_out = FALSE))
  cache_path <- candidate_paths[file.exists(candidate_paths)][1]
  if (is.na(cache_path))
    return(NULL)
  recorded <- .sem_threshold_identity_read(cache_path)
  if (!is.null(recorded) && !identical(recorded$reference_mode, reference_mode))
    stop("The thresholds in ", cache_path, " were computed with reference_mode = '", recorded$reference_mode,
         "', and this session has '", reference_mode, "'.", call. = FALSE)
  list(thresholds   = io_engine_parquet_read(cache_path),
       left_out_ids = if (is.null(recorded)) character(0) else recorded$left_out_ids)
}

#' What a thresholds table is computed from
#'
#' @param reference_ids character vector, the Sample_ID of the columns of the
#'   reference matrix.
#' @param left_out_ids character vector, the samples with thresholds of their
#'   own (empty when none).
#' @param reference_mode "all" or "leave_one_out", the mode of the run.
#' @param iqr_times numeric, the k of the fences (the session's iqrTimes).
#' @param signal_figure character, the scale of the signal ("BETA" or "M").
#' @return A list with the five fields, the two id vectors sorted, so two
#'   identities compare equal when they describe the same computation.
#' @keywords internal
#' @noRd
sem_threshold_identity_get <- function(reference_ids, left_out_ids, reference_mode, iqr_times, signal_figure) {
  list(reference_mode = as.character(reference_mode),
       reference_ids  = sort(as.character(reference_ids)),
       left_out_ids   = sort(as.character(left_out_ids)),
       iqr_times      = as.numeric(iqr_times),
       signal_figure  = as.character(signal_figure))
}

# The reference_mode of the open session; a session opened before the mode
# existed computed its thresholds on the whole Reference. session_env: the
# session environment of core_env_get().
.sem_threshold_session_mode_get <- function(session_env) {
  if (is.null(session_env$reference_mode)) "all" else as.character(session_env$reference_mode)
}

# The parquet file of the thresholds of a batch. data_folder: the Data folder
# of the result folder; batch_id: the batch; leave_one_out: TRUE for the file
# that also carries the thresholds of the left-out samples.
.sem_threshold_cache_path <- function(data_folder, batch_id, leave_one_out) {
  cache_name <- if (isTRUE(leave_one_out)) c(batch_id, "signal_thresholds", "leave_one_out") else c(batch_id, "signal_thresholds")
  io_file_path_build(data_folder, cache_name, "parquet")
}

# The identity file beside a thresholds cache. cache_path: the parquet file.
.sem_threshold_identity_path <- function(cache_path) {
  sub("\\.parquet$", "_IDENTITY.json", cache_path)
}

# Writes the identity next to its cache. identity: the list of
# sem_threshold_identity_get(); cache_path: the parquet file.
.sem_threshold_identity_write <- function(identity, cache_path) {
  jsonlite::write_json(identity, .sem_threshold_identity_path(cache_path), auto_unbox = TRUE, digits = NA, pretty = TRUE)
  invisible(NULL)
}

# The identity recorded next to a cache, or NULL for a cache written before
# identities existed. cache_path: the parquet file.
.sem_threshold_identity_read <- function(cache_path) {
  identity_path <- .sem_threshold_identity_path(cache_path)
  if (!file.exists(identity_path))
    return(NULL)
  recorded <- jsonlite::read_json(identity_path, simplifyVector = TRUE)
  # An empty JSON array comes back as an empty list: the ids are character.
  for (id_field in c("reference_ids", "left_out_ids"))
    recorded[[id_field]] <- as.character(unlist(recorded[[id_field]]))
  sem_threshold_identity_get(recorded$reference_ids, recorded$left_out_ids, recorded$reference_mode,
                          recorded$iqr_times, recorded$signal_figure)
}

# Stops when a cache was computed from something else than this run asks for.
# A cache without an identity was written before identities existed: it is
# kept, as before, and given this run's identity, with a warning in the log.
# cache_path: the parquet file; identity: the identity of this run.
.sem_threshold_identity_check <- function(cache_path, identity) {
  recorded <- .sem_threshold_identity_read(cache_path)
  if (is.null(recorded)) {
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"), " The thresholds in ", cache_path,
                   " record nothing about how they were computed; they are reused as before and this run's ",
                   "Reference, left-out samples, iqrTimes and scale are recorded for them.")
    .sem_threshold_identity_write(identity, cache_path)
    return(invisible(NULL))
  }
  differing_fields <- names(identity)[!vapply(names(identity), function(field) identical(recorded[[field]], identity[[field]]), logical(1))]
  if (length(differing_fields) > 0L) {
    describe <- function(value) if (length(value) == 0L) "none" else paste(value, collapse = ", ")
    details <- vapply(differing_fields, function(field)
      paste0(field, ": cached ", describe(recorded[[field]]), "; this run ", describe(identity[[field]])), character(1))
    stop("The thresholds in ", cache_path, " were computed from something else than this run asks for (",
         paste(details, collapse = "; "), "). The results in this folder were judged on them: use another ",
         "result folder, or start_fresh = TRUE.", call. = FALSE)
  }
  invisible(NULL)
}

# sem_threshold_value_join
#
# Private helper - inner-join a per-sample values data.frame to a thresholds
# data.frame on (CHR, START, END) in the data engine.
#
# This is the canonical join used by sem_mutation_get(), sem_sample_delta_compute(),
# and sem_sample_deltar_compute() - all three need the same intersection.
#
# WHY THE DATA ENGINE:
#   Nanopore bedmethyl files can have 28M+ rows.  Base-R merge()/match()
#   is too slow at that scale.  The join runs in DuckDB, and the rows keep
#   the order of `values`, as the polars join did.
#
# WHY INNER JOIN (not positional zip):
#   The old sort-then-zip assumed values and thresholds had identical position
#   sets. Cross-run analysis (e.g. Nanopore sample vs Illumina reference batch
#   passed via populationControlRangeBetaValues) breaks that assumption silently.
#   An inner join is correct regardless of overlap.
#
# @param values     data.frame: CHR, START, END, VALUE (col 4)
# @param thresholds data.frame: CHR, START, END + threshold columns
#                   (signal_inferior_thresholds, signal_superior_thresholds,
#                    signal_median_values, iqr, q1, q3 - any subset is fine)
# @return data.frame - inner join result; columns CHR, START, END, VALUE plus
#         whichever threshold columns were present in the input.
#         Returns 0-row data.frame if there is no positional overlap.
sem_threshold_value_join <- function(values, thresholds) {

  # E-13: Normalise CHR - strip "chr" prefix so bed-file values (chr1) match
  # threshold values (1). io_bed_sample_write() prepends "chr" when writing
  # bed files, but signal_thresholds retains bare chromosome numbers from the
  # probe annotation. Without this normalisation the inner join returns 0 rows.
  strip_chr <- function(x) sub("^chr", "", as.character(x), ignore.case = TRUE)

  vals <- data.frame(
    CHR   = strip_chr(values$CHR),
    START = as.integer(values$START),
    END   = as.integer(values$END),
    VALUE = values[, 4L],
    stringsAsFactors = FALSE
  )

  # Select only positional key + known threshold columns - avoids carrying
  # large probe-annotation columns (GENE_*, ISLAND_*, ...) through the join.
  keep_cols <- intersect(
    c("CHR", "START", "END",
      "signal_inferior_thresholds", "signal_superior_thresholds",
      "signal_median_values", "iqr", "q1", "q3"),
    colnames(thresholds)
  )
  thr <- thresholds[, keep_cols, drop = FALSE]
  thr$CHR   <- strip_chr(thr$CHR)
  thr$START <- as.integer(thr$START)
  thr$END   <- as.integer(thr$END)

  vals$VALUES_ORDER <- seq_len(nrow(vals))
  connection <- io_engine_connection_get()
  vals_view <- paste0("values_", gsub("[^A-Za-z0-9]", "", basename(tempfile(""))))
  thr_view  <- paste0(vals_view, "_thresholds")
  duckdb::duckdb_register(connection, vals_view, vals)
  duckdb::duckdb_register(connection, thr_view, thr)
  on.exit({
    duckdb::duckdb_unregister(connection, vals_view)
    duckdb::duckdb_unregister(connection, thr_view)
  }, add = TRUE)

  joined <- DBI::dbGetQuery(connection, sprintf('SELECT * FROM %s JOIN %s USING (CHR, START, "END") ORDER BY VALUES_ORDER',
                                                vals_view, thr_view))
  joined$VALUES_ORDER <- NULL
  joined
}
