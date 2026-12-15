#--- sem_reference_role_get -------------------------------------------------------
# Who builds the thresholds and who is judged by them is said by the rows of the
# sample sheet, and what to do with a subject that does both is said by
# reference_mode. A sample in the Reference and in a study group is judged on
# thresholds it helped build: with six reference samples it loses most of its
# calls, and with four or fewer it can have none at all. The rows make the two
# roles visible; the parameter makes the choice explicit, so that no existing
# sheet changes its results unless someone asks.

#' The roles of the samples of one sample sheet
#'
#' @param sample_sheet data.frame with the columns Sample_ID and Sample_Group,
#'   identifiers already normalised as sem_pipeline_run() normalises them.
#' @return A list with reference_ids (the unique Sample_ID of the Reference
#'   rows), two_role_ids (in the Reference and in another group),
#'   pure_reference_ids (only in the Reference) and study_only_ids (only in
#'   groups other than the Reference).
#' @keywords internal
#' @noRd
sem_reference_role_get <- function(sample_sheet) {
  is_reference <- sample_sheet$Sample_Group == "Reference"
  reference_ids <- unique(sample_sheet$Sample_ID[is_reference])
  study_ids <- unique(sample_sheet$Sample_ID[!is_reference])
  list(reference_ids      = reference_ids,
       two_role_ids       = intersect(reference_ids, study_ids),
       pure_reference_ids = setdiff(reference_ids, study_ids),
       study_only_ids     = setdiff(study_ids, reference_ids))
}

#' Refuse a sample sheet whose reference cannot be used as declared
#'
#' Called by semseeker() before the session or any folder exists, so that a
#' refused run writes nothing. A sheet with two-role samples needs
#' reference_mode, because the choice changes their calls and must be visible;
#' the same sample twice in the Reference, or in two groups other than the
#' Reference, is ambiguous; the only minimum is the statistical one, two values
#' to compute the quartiles, on the effective size (the reference minus the
#' sample itself when it is left out); the per-sample engine does not implement
#' leave_one_out in this version.
#'
#' @param sample_sheet the sample_sheet of semseeker(): a data.frame, a path,
#'   or a list of them, one per batch.
#' @param reference_mode NULL, "leave_one_out" or "all", as passed to
#'   semseeker().
#' @param bulk_population the bulk_population passed to semseeker(), or NULL
#'   when it was not passed (the bulk engine is the default).
#' @return The mode of the run: reference_mode when given, "all" when the sheet
#'   has no two-role sample and no mode was given (the two modes then give the
#'   same thresholds to every sample).
#' @keywords internal
#' @noRd
sem_reference_mode_resolve <- function(sample_sheet, reference_mode = NULL, bulk_population = NULL) {
  allowed_modes <- c("leave_one_out", "all")
  if (!is.null(reference_mode) &&
      !(is.character(reference_mode) && length(reference_mode) == 1L && reference_mode %in% allowed_modes))
    stop("reference_mode must be one of ", paste0("'", allowed_modes, "'", collapse = ", "), "; got '",
         paste(reference_mode, collapse = "', '"), "'.", call. = FALSE)

  sheets <- if (is.list(sample_sheet) && !is.data.frame(sample_sheet)) sample_sheet else list(sample_sheet)
  any_two_roles <- FALSE
  for (sheet in sheets) {
    if (is.character(sheet))
      sheet <- io_source_data_get(sheet)
    sheet <- core_sample_ids_normalize(as.data.frame(sheet))$sample_sheet
    is_reference <- sheet$Sample_Group == "Reference"

    repeated_reference <- unique(sheet$Sample_ID[is_reference][duplicated(sheet$Sample_ID[is_reference])])
    if (length(repeated_reference) > 0L)
      stop("The sample sheet lists ", paste(repeated_reference, collapse = ", "),
           " more than once in the Reference: a reference sample is one row.", call. = FALSE)

    study_rows <- unique(sheet[!is_reference, c("Sample_ID", "Sample_Group")])
    in_two_groups <- unique(study_rows$Sample_ID[duplicated(study_rows$Sample_ID)])
    if (length(in_two_groups) > 0L)
      stop("The sample sheet puts ", paste(in_two_groups, collapse = ", "),
           " in more than one group other than the Reference: a sample is compared in one group.", call. = FALSE)

    roles <- sem_reference_role_get(sheet)
    two_roles <- length(roles$two_role_ids) > 0L
    any_two_roles <- any_two_roles || two_roles

    if (two_roles && is.null(reference_mode))
      stop("The sample sheet has samples with two roles, in the Reference and in a group compared with it (",
           paste(roles$two_role_ids, collapse = ", "), "). Declare reference_mode: 'leave_one_out' judges each of ",
           "them on thresholds computed without it; 'all' judges them on thresholds they helped build, as ",
           "SEMseeker did before this option existed, and reduces their calls.", call. = FALSE)

    n_reference <- length(roles$reference_ids)
    effective_size <- if (two_roles && identical(reference_mode, "leave_one_out")) n_reference - 1L else n_reference
    if (effective_size < 2L)
      stop("The reference has an effective size of ", effective_size, " (", n_reference, " reference samples",
           if (effective_size < n_reference) ", one left out for each two-role sample" else "",
           "): the thresholds need at least two values to compute the quartiles.", call. = FALSE)
  }

  if (identical(reference_mode, "leave_one_out") && isFALSE(bulk_population))
    stop("reference_mode = 'leave_one_out' is implemented in the bulk engine only; the per-sample engine ",
         "(bulk_population = FALSE) would judge two-role samples on the whole reference. Use the default ",
         "bulk_population = TRUE.", call. = FALSE)

  if (is.null(reference_mode)) "all" else reference_mode
}

#' Keep the reference mode of a result folder
#'
#' A run that resumes in a folder reuses the pivots already written there, so a
#' run with the other mode would mix thresholds of two kinds without saying so.
#' The first run writes its mode; a later one with a different mode stops.
#'
#' @param data_folder the Data folder of the result folder (the session's
#'   result_folderData).
#' @param reference_mode the resolved mode of this run, "leave_one_out" or
#'   "all".
#' @return Invisibly, the path of the file that records the mode.
#' @keywords internal
#' @noRd
sem_reference_mode_record <- function(data_folder, reference_mode) {
  mode_file <- file.path(data_folder, "REFERENCE_MODE.txt")
  # A folder written before the mode existed has pivots and no record: its
  # thresholds were computed on the whole reference.
  earlier_pivots <- length(list.files(file.path(data_folder, "Pivots"), pattern = "\\.parquet$", recursive = TRUE)) > 0L
  recorded_mode <- if (file.exists(mode_file)) trimws(readLines(mode_file, n = 1L, warn = FALSE))
                   else if (earlier_pivots) "all" else NULL
  if (!is.null(recorded_mode)) {
    if (!identical(recorded_mode, reference_mode))
      stop("This result folder holds results computed with reference_mode = '", recorded_mode,
           "'; this run asks for '", reference_mode, "'. Use another folder, or start_fresh = TRUE.",
           call. = FALSE)
  }
  if (!file.exists(mode_file)) {
    dir.create(data_folder, recursive = TRUE, showWarnings = FALSE)
    writeLines(reference_mode, mode_file)
  }
  invisible(mode_file)
}

#' Report the calls a two-role sample loses on the whole reference
#'
#' The bias of judging a sample on thresholds it helped build is shown, not
#' guessed: for every two-role sample the calls are counted with the thresholds
#' computed without it and with those of the whole reference, both available
#' from the same reference matrix. The report goes to the console and to the
#' log in both modes; under "all" it states the loss the run is accepting.
#'
#' @param reference_matrix numeric matrix of the reference samples, positions
#'   in rows and Sample_ID in the columns (the two-role samples are among them).
#' @param two_role_ids character vector of the two-role samples.
#' @param reference_mode "leave_one_out" or "all", the mode of the run.
#' @param iqr_times numeric, the k of the fences (the session's iqrTimes).
#' @param beta_scale logical, TRUE when the values are beta values.
#' @return Invisibly, a data.frame with one row per two-role sample and the
#'   columns Sample_ID, CALLS_WITHOUT_SAMPLE and CALLS_WHOLE_REFERENCE; NULL
#'   when there is no two-role sample.
#' @keywords internal
#' @noRd
sem_reference_bias_report <- function(reference_matrix, two_role_ids, reference_mode, iqr_times, beta_scale) {
  two_role_ids <- intersect(two_role_ids, colnames(reference_matrix))
  if (length(two_role_ids) == 0L)
    return(invisible(NULL))
  values <- if (is.matrix(reference_matrix)) reference_matrix else as.matrix(reference_matrix)
  whole <- sem_threshold_compute(values, iqr_times = iqr_times, beta_scale = beta_scale)
  count_calls <- function(sample_values, thresholds)
    sum(sample_values > thresholds$signal_superior_thresholds | sample_values < thresholds$signal_inferior_thresholds,
        na.rm = TRUE)
  counts <- do.call(rbind, lapply(two_role_ids, function(sample_id) {
    without_sample <- sem_threshold_compute(values[, colnames(values) != sample_id, drop = FALSE],
                                             iqr_times = iqr_times, beta_scale = beta_scale)
    data.frame(Sample_ID             = sample_id,
               CALLS_WITHOUT_SAMPLE  = count_calls(values[, sample_id], without_sample),
               CALLS_WHOLE_REFERENCE = count_calls(values[, sample_id], whole),
               stringsAsFactors = FALSE)
  }))

  n_reference <- ncol(values)
  with_calls <- counts$CALLS_WITHOUT_SAMPLE > 0
  lost_share <- if (any(with_calls))
    stats::median((counts$CALLS_WITHOUT_SAMPLE[with_calls] - counts$CALLS_WHOLE_REFERENCE[with_calls]) /
                    counts$CALLS_WITHOUT_SAMPLE[with_calls])
  else NA_real_
  per_sample <- paste0(counts$Sample_ID, " ", counts$CALLS_WITHOUT_SAMPLE, " against ",
                       counts$CALLS_WHOLE_REFERENCE, collapse = ", ")
  report <- paste0(
    "Reference samples with two roles: ", nrow(counts), " of ", n_reference,
    " (effective size ", n_reference - 1L, " when each is left out). ",
    "Calls with the thresholds without the sample against the whole reference: ", per_sample, ". ",
    if (is.na(lost_share)) "No two-role sample has calls with either thresholds."
    else paste0("Median share of calls lost with the whole reference: ", round(100 * lost_share), "%."),
    if (identical(reference_mode, "all"))
      " reference_mode = 'all' judges them on the whole reference and accepts this loss." else "",
    if (n_reference <= 4L && iqr_times >= 3)
      paste0(" With ", n_reference, " reference samples and fences at ", iqr_times, " IQR, a sample judged on ",
             "thresholds it helped build can never be called: Q3 interpolates its value and the distance ",
             "to it never exceeds ", iqr_times, " IQR.") else "")
  message(report)
  core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"), " ", report)
  invisible(counts)
}
