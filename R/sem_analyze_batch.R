# 2026-06-09: lazy passthrough for the resume path. The legacy
# behaviour materialised the SIGNAL pivot into a ~12 GB R data.frame even
# in resume mode (where io_signal_save would just early-return), then doubled
# that with an R-side match+sort to align signal_data with probe_features.
# Peak ~24 GB R-side + Polars residuo on 367k × 4013 → macOS silent jetsam
# kill on 64 GB Macs (v18, v21 confirmed). This refactor:
#
#   - In RESUME mode (POSITION pivot in cache): keep signal_data as a
#     lazy table of the data engine end-to-end. Extract schema (colnames, nrow) lazily.
#     Reference population thresholds use a lazy column subset materialised
#     ONLY for the ~10% reference samples → 1-2 GB peak instead of 12.
#     io_signal_save call is skipped entirely (would have early-returned).
#     sem_analyze_population_bulk reads the pivot lazily from disk and ignores
#     the signal_data arg.
#
#   - In FRESH mode (pivot must be built): keep R-side materialisation
#     for sem_inpute_missing_values (median needs row-wise access) and for the
#     io_signal_save fresh-path write. BUT skip the R-side probe_features
#     match+sort - io_signal_save's per-chr chunked sort is the canonical
#     sort gate (see `single-sort-gate-at-pivot-save` memory) so the input
#     row order doesn't matter.
#
# Sort gate policy: there is exactly ONE canonical sort in the pipeline,
# inside `io_signal_save()`, by chromosome, START and END. Every
# downstream consumer reads from disk and trusts that order. No re-sort.

#' Run the SEM detection on one batch: thresholds from the Reference, then
#' every population against them
#'
#' The entry point of the batch for sem_core(). It saves the signal pivots
#' when they do not exist yet (fresh mode) or reads them back lazily when
#' they do (resume mode), as the header of this file explains.
#'
#' @param signal_data data.frame of signal values, probes in the rows and
#'   samples in the columns; used in fresh mode only
#' @param sample_sheet data.frame with Sample_ID and Sample_Group; the
#'   Reference group defines the thresholds
#' @return NULL, invisibly; the side effects are the pivots and bed files
#' @keywords internal
#' @noRd
sem_analyze_batch <- function(signal_data, sample_sheet)
{

 
  ssEnv <- core_env_get()
  batch_id <- ssEnv$running_batch_id
  # idempotent - sem_core() already normalised the sheet, but
  # sem_analyze_batch() is also called directly (tests, resume tooling).
  sample_sheet <- core_sample_ids_normalize(sample_sheet)$sample_sheet

  # read via unified dispatcher. CASE 2 (streaming merge) lets
  # the SEM step pick up raw bed/bedgraph files when the SIGNAL
  # pivot has not been materialised yet.
  signal_pivot_path <- io_pivot_ensure("SIGNAL", io_signal_figure_get(), "POSITION", "WHOLE")
  resume_mode  <- !is.null(signal_pivot_path)

  if (resume_mode) {
    # ----------------------------------------------------------------
    # RESUME PATH - lazy passthrough
    # ----------------------------------------------------------------
    # Columns and row count come from the parquet footer of the POSITION
    # pivot, before the join with the probe annotation: the sample columns
    # are the same on both sides of the join, and counting after it would
    # run the join.
    connection <- io_engine_connection_get()
    pivot_source <- sprintf("read_parquet(%s)", DBI::dbQuoteString(connection, signal_pivot_path))
    schema_cols_position <- DBI::dbGetQuery(connection, paste("DESCRIBE SELECT * FROM", pivot_source))$column_name
    n_probes <- as.integer(DBI::dbGetQuery(connection, paste("SELECT count(*) AS row_count FROM", pivot_source))$row_count)
    sample_cols <- setdiff(schema_cols_position,
                           c("CHR", "START", "END", "PROBE"))

    signal_pivot <- io_engine_parquet_scan(signal_pivot_path)
    if ("CHR" %in% schema_cols_position) {
      signal_lazy <- anno_position_pivot_to_probe(signal_pivot)
    } else {
      signal_lazy <- signal_pivot
    }
    rm(signal_pivot)

    core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
              " working on batch:", batch_id, " of ", n_probes,
              " rows and ", length(sample_cols), " samples (resume mode, lazy).")

    # Tech detection: in resume mode we MUST trust ssEnv$tech (set at
    # core_env_init time or pre-declared). Auto-detection requires reading
    # probe IDs + a sample of values which would materialise rows we
    # don't otherwise need. If ssEnv$tech is missing, we can fall back
    # to a tiny lazy collect of first 10k rows + 1 column.
    if (is.null(ssEnv$tech) || !nzchar(ssEnv$tech)) {
      probe_ids <- as.character(
        dplyr::collect(utils::head(dplyr::select(signal_lazy, "PROBE"), 10000L))$PROBE
      )
      tech_signal <- data.frame(
        PROBE = probe_ids,
        stringsAsFactors = FALSE
      )
      rownames(tech_signal) <- probe_ids
      ssEnv <- core_meth_tech_get(tech_signal)
      ssEnv <- core_env_get()
    } else {
      core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
                " technology pre-declared as '", ssEnv$tech,
                "'; using ssEnv$tech in resume mode.")
    }

    core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
              " I will work on:", n_probes, " PROBES.")

    # Build probe_features by reading ONLY the PROBE column (tiny).
    core_log_event_write("DEBUG_MEM: ", format(Sys.time(), "%a %b %d %X %Y"),
              " pre-probe_ids_collect mem_MB=", round(sum(gc()[, "(Mb)"]), 1))
    probe_ids_vec <- as.character(
      dplyr::collect(dplyr::select(signal_lazy, "PROBE"))$PROBE
    )
    core_log_event_write("DEBUG_MEM: ", format(Sys.time(), "%a %b %d %X %Y"),
              " post-probe_ids_collect mem_MB=", round(sum(gc()[, "(Mb)"]), 1),
              " n_probe_ids=", length(probe_ids_vec))

    # the gate applies to the resume path too - resuming from a SIGNAL
    # pivot still runs the SEM detection downstream.
    sem_coverage_gate(probe_ids_vec)

    if (ssEnv$tech %in% c("WGBS", "LONGREAD")) {
      probe_features <- io_coord_probe_features_build(probe_ids_vec)
    } else {
      probe_features <- anno_probe_features_get("PROBE")
      core_log_event_write("DEBUG_MEM: ", format(Sys.time(), "%a %b %d %X %Y"),
                " post-anno_probe_features_get mem_MB=", round(sum(gc()[, "(Mb)"]), 1),
                " n_rows=", nrow(probe_features))
      probe_features <- probe_features[probe_features$PROBE %in% probe_ids_vec, ]
    }
    core_log_event_write("DEBUG_MEM: ", format(Sys.time(), "%a %b %d %X %Y"),
              " post-probe_features_filter mem_MB=", round(sum(gc()[, "(Mb)"]), 1),
              " n_rows=", nrow(probe_features))
    # NO anno_sort_by_chr_and_start - sort gate is io_signal_save (already written).
    # NO signal_data row reorder - pivot rows are already canonical.

    # sem_sample_group_check expects something with colnames(signal_data) →
    # pass a zero-row placeholder with the right sample-column names.
    signal_data_check <- as.data.frame(matrix(numeric(0),
                                              nrow = 0, ncol = length(sample_cols)))
    colnames(signal_data_check) <- sample_cols
    sample_group_checkResult <- sem_sample_group_check(sample_sheet, signal_data_check)
    if (!is.null(sample_group_checkResult)) stop(sample_group_checkResult)
    rm(signal_data_check)

    # io_signal_save would early-return (POSITION pivot exists). Skip the
    # call entirely - saves a function frame and the misleading log line.
    core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
              " Signal data already saved (resume mode); skipping signal_save.")

    # Reference population thresholds: lazy select reference sample
    # columns only, then collect into a small R matrix (~10% of full
    # width). For ewas (4013 sample) reference ~ 400 sample → 1.5 GB
    # instead of 12 GB peak.
    referencePopulationSampleSheet <- sample_sheet[sample_sheet$Sample_Group == "Reference", ]
    ref_sample_ids <- intersect(sample_cols, referencePopulationSampleSheet$Sample_ID)
    if (length(ref_sample_ids) < 1L) {
      core_log_event_write("ERROR: ", format(Sys.time(), "%a %b %d %X %Y"),
                " No Reference sample columns found in SIGNAL pivot.")
      stop()
    }
    core_log_event_write("DEBUG_MEM: ", format(Sys.time(), "%a %b %d %X %Y"),
              " pre-ref-collect mem_MB=", round(sum(gc()[, "(Mb)"]), 1),
              " n_ref=", length(ref_sample_ids))
    referencePopulationMatrix <- as.data.frame(
      dplyr::collect(dplyr::select(signal_lazy, dplyr::all_of(c("PROBE", ref_sample_ids))))
    )
    rownames(referencePopulationMatrix) <- referencePopulationMatrix$PROBE
    referencePopulationMatrix$PROBE     <- NULL
    core_log_event_write("DEBUG_MEM: ", format(Sys.time(), "%a %b %d %X %Y"),
              " post-ref-collect mem_MB=", round(sum(gc()[, "(Mb)"]), 1),
              " dim=", nrow(referencePopulationMatrix), "x", ncol(referencePopulationMatrix))

    left_out_ids <- .sem_batch_left_out_ids(sample_sheet, colnames(referencePopulationMatrix))
    populationControlRangeBetaValues <- as.data.frame(
      sem_signal_range_values(referencePopulationMatrix, batch_id, probe_features, left_out_ids)
    )
    .sem_batch_bias_report(sample_sheet, referencePopulationMatrix)
    rm(referencePopulationMatrix); gc()
    core_log_event_write("DEBUG_MEM: ", format(Sys.time(), "%a %b %d %X %Y"),
              " post-thresholds mem_MB=", round(sum(gc()[, "(Mb)"]), 1))

    # Sample-sheet cleanup (drop duplicates between Reference and other).
    referenceSamples <- sample_sheet[sample_sheet$Sample_Group == "Reference", ]
    otherSamples     <- sample_sheet[sample_sheet$Sample_Group != "Reference", ]
    referenceSamples <- referenceSamples[!(referenceSamples$Sample_ID %in% otherSamples$Sample_ID), ]
    sample_sheet     <- rbind(otherSamples, referenceSamples)
    core_log_event_write("DEBUG_MEM: ", format(Sys.time(), "%a %b %d %X %Y"),
              " post-sample_sheet_rbind mem_MB=", round(sum(gc()[, "(Mb)"]), 1),
              " n_sample_sheet_rows=", nrow(sample_sheet))

    # bulk_population path: sem_analyze_population_bulk reads the pivot
    # lazily from disk and ignores the signal_data argument. Pass NULL
    # explicitly to avoid the caller assuming an R data.frame.
    if (isTRUE(ssEnv$bulk_population)) {
      core_log_event_write("DEBUG_MEM: ", format(Sys.time(), "%a %b %d %X %Y"),
                " pre-apb_call mem_MB=", round(sum(gc()[, "(Mb)"]), 1))
      sem_analyze_population_bulk(
        signal_data       = NULL,
        sample_sheet      = sample_sheet,
        signal_thresholds = populationControlRangeBetaValues,
        probe_features    = probe_features,
        left_out_ids      = left_out_ids
      )
      # 2026-06-09: release the thresholds R data.frame after
      # the bulk pass - sem_analyze_population_bulk registered the data with
      # the data engine and rm()'d its own local binding, but R
      # would otherwise keep this parent-frame reference alive for the
      # rest of sem_analyze_batch's body (which we are about to return from
      # anyway, but make the intent explicit so future edits don't
      # accidentally rely on this binding).
      rm(populationControlRangeBetaValues)
      invisible(gc(verbose = FALSE))
      core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
                " Batch completed (bulk mode, lazy resume):", batch_id)
      return(invisible(NULL))
    }

    # Non-bulk path: per-population subset is computed via lazy select +
    # collect on demand. Each population sees its own materialisation,
    # bounded by population size.
    for (i in seq_along(ssEnv$keys_sample_groups[, 1])) {
      sample_group <- ssEnv$keys_sample_groups[i, 1]
      # After the cleanup the Reference holds only pure reference samples:
      # they build the thresholds and are not judged by them.
      if (identical(as.character(sample_group), "Reference")) next
      populationSampleSheet <- sample_sheet[sample_sheet$Sample_Group == sample_group, ]
      populationMatrixColumns <- intersect(sample_cols, populationSampleSheet$Sample_ID)

      if (length(populationMatrixColumns) == 0L) {
        core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
                  " Population ", sample_group,
                  " is empty in resume mode; samples may be in another group.")
        next
      }
      core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
                " Working on population ", sample_group, " with ",
                n_probes, " probes (lazy resume).")
      population_signal <- as.data.frame(
        dplyr::collect(dplyr::select(signal_lazy, dplyr::all_of(c("PROBE", populationMatrixColumns))))
      )
      rownames(population_signal) <- population_signal$PROBE
      population_signal$PROBE     <- NULL
      sem_analyze_population(
        signal_data       = population_signal,
        sample_sheet      = populationSampleSheet,
        signal_thresholds = populationControlRangeBetaValues,
        probe_features    = probe_features,
        left_out_ids      = left_out_ids
      )
      rm(population_signal); gc()
    }

    core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
              " Batch completed (lazy resume):", batch_id)
    return(invisible(NULL))
  }

  # ------------------------------------------------------------------
  # FRESH PATH - R-side materialisation required for inpute + io_signal_save
  # ------------------------------------------------------------------
  core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
            " working on batch:", batch_id, " of ", nrow(signal_data),
            " rows and ", ncol(signal_data), " samples (fresh mode).")
  # normalise the signal columns with the SAME function used on the
  # sheet identifiers, so the name-based subsetting below cannot silently miss.
  signal_data <- core_sample_ids_normalize(sample_sheet = NULL,
                                           signal_data = signal_data)$signal_data

  # Transparent conversion: WGBS/LONGREAD coordinate input → synthetic probe IDs
  signal_data <- io_signal_input_normalize(signal_data)
  signal_data <- util_infinite_values_replace(signal_data)
  signal_data <- sem_inpute_missing_values(signal_data)
  signal_data <- as.data.frame(signal_data)
  ssEnv <- core_meth_tech_get(signal_data)
  ssEnv <- core_env_get()
  # after the detection, which reads the replicate suffixes as evidence of the
  # array: one value per locus from here on (see anno_replicates_collapse()).
  collapse_keys <- if (ssEnv$tech %in% .ANNO_AREAS_FROM_ASSEMBLY) anno_probe_collapse_keys(ssEnv$tech) else NULL
  signal_data <- anno_replicates_collapse(signal_data, collapse_keys)
  if (attr(signal_data, "replicates_collapsed") > 0L)
    core_log_event_write("JOURNAL: ", attr(signal_data, "replicates_collapsed"), " replicate probe rows collapsed by mean onto ",
                   nrow(signal_data), " loci (one per coordinate of the manifest).")

  core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
            " I will work on:", nrow(signal_data), " PROBES.")

  # mandatory coverage gate - charts are produced on every run and the
  # run stops when the input barely overlaps the reference annotation.
  sem_coverage_gate(rownames(signal_data))

  # 2026-06-09: single source of truth for input → annotation
  # alignment. sem_prepare_batch_signal() centralises:
  #   - tech-specific probe_features build (manifest for Illumina,
  #     io_coord_probe_features_build for WGBS / LONGREAD)
  #   - duplicate-PROBE collapse
  #   - intersection with input rownames
  #   - uniform sex-chromosome removal across all techs
  #   - signal_data ⇔ probe_features alignment with strict invariant
  #     nrow(signal_data) == nrow(probe_features) and matching row order
  # Replaces the ~50 lines of scattered annotation/filter/align logic
  # that previously lived here and was the source of the v35-v43 silent
  # drift between signal_data and probe_features.
  signal_data <- sem_prepare_batch_signal(
    signal_data           = signal_data,
    tech                  = ssEnv$tech,
    sex_chromosome_remove = isTRUE(ssEnv$sex_chromosome_remove)
  )
  probe_features <- attr(signal_data, "probe_features")
  core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
            " prepared batch signal: ", nrow(signal_data),
            " probes after sex-chr + manifest alignment (tech=",
            attr(signal_data, "tech"), ").")

  sample_group_checkResult <- sem_sample_group_check(sample_sheet, signal_data)
  if (!is.null(sample_group_checkResult)) {
    stop(sample_group_checkResult)
  }

  # last gate before every name-based column subset below
  # (io_signal_save, reference matrix, per-population matrices). Fails with the
  # offending identifiers instead of R's opaque "undefined columns selected".
  core_sample_ids_normalize(sample_sheet, signal_data, require_all_ids = TRUE)

  io_signal_save(signal_data, sample_sheet, batch_id, probe_features = probe_features)
  core_log_event_write("DEBUG_MEM: ", format(Sys.time(), "%a %b %d %X %Y"),
            " post-io_signal_save  mem_MB=", round(sum(gc()[, "(Mb)"]), 1))

  # Reference population subset and thresholds. probe IDs are kept as
  # rownames (preserved by data.frame column subsetting). NO extra
  # PROBE column wrapper - sem_signal_range_values reads probe IDs from
  # rownames.
  referencePopulationSampleSheet <- sample_sheet[sample_sheet$Sample_Group == "Reference", ]
  core_log_event_write("DEBUG_MEM: ", format(Sys.time(), "%a %b %d %X %Y"),
            " pre-subset       mem_MB=", round(sum(gc()[, "(Mb)"]), 1),
            " n_ref=", nrow(referencePopulationSampleSheet))
  referencePopulationMatrix <- signal_data[, referencePopulationSampleSheet$Sample_ID, drop = FALSE]
  core_log_event_write("DEBUG_MEM: ", format(Sys.time(), "%a %b %d %X %Y"),
            " post-subset      mem_MB=", round(sum(gc()[, "(Mb)"]), 1),
            " dim=", nrow(referencePopulationMatrix), "x", ncol(referencePopulationMatrix))

  if (plyr::empty(referencePopulationMatrix) || ncol(referencePopulationMatrix) < 1) {
    core_log_event_write("ERROR: ", format(Sys.time(), "%a %b %d %X %Y"),
              " Empty signal_data ",
              format(Sys.time(), "%a %b %d %X %Y"))
    stop()
  }

  core_log_event_write("DEBUG_MEM: ", format(Sys.time(), "%a %b %d %X %Y"),
            " pre-thresholds   mem_MB=", round(sum(gc()[, "(Mb)"]), 1))
  left_out_ids <- .sem_batch_left_out_ids(sample_sheet, colnames(referencePopulationMatrix))
  populationControlRangeBetaValues <- as.data.frame(
    sem_signal_range_values(referencePopulationMatrix, batch_id, probe_features, left_out_ids))
  .sem_batch_bias_report(sample_sheet, referencePopulationMatrix)
  core_log_event_write("DEBUG_MEM: ", format(Sys.time(), "%a %b %d %X %Y"),
            " post-thresholds  mem_MB=", round(sum(gc()[, "(Mb)"]), 1))
  rm(referencePopulationMatrix); gc()

  # Sample-sheet cleanup (drop duplicates between Reference and other).
  referenceSamples <- sample_sheet[sample_sheet$Sample_Group == "Reference", ]
  otherSamples     <- sample_sheet[sample_sheet$Sample_Group != "Reference", ]
  referenceSamples <- referenceSamples[!(referenceSamples$Sample_ID %in% otherSamples$Sample_ID), ]
  sample_sheet     <- rbind(otherSamples, referenceSamples)

  # bulk_population path skips the per-sample loop entirely.
  if (isTRUE(ssEnv$bulk_population)) {
    sem_analyze_population_bulk(
      signal_data       = signal_data,
      sample_sheet      = sample_sheet,
      signal_thresholds = populationControlRangeBetaValues,
      probe_features    = probe_features,
      left_out_ids      = left_out_ids
    )
    core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
              " Batch completed (bulk mode):", batch_id)
    return(invisible(NULL))
  }

  i <- 0
  for (i in seq_along(ssEnv$keys_sample_groups[, 1])) {
    sample_group <- ssEnv$keys_sample_groups[i, 1]
    # After the cleanup the Reference holds only pure reference samples:
    # they build the thresholds and are not judged by them.
    if (identical(as.character(sample_group), "Reference")) next
    populationSampleSheet <- sample_sheet[sample_sheet$Sample_Group == sample_group, ]
    populationMatrixColumns <- intersect(colnames(signal_data), populationSampleSheet$Sample_ID)

    if (length(populationMatrixColumns) == 0) {
      core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
                " Population ", sample_group, " is empty.")
    } else {
      core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
                " Working on population ", sample_group, " with ",
                nrow(signal_data), " probes.")
      population_signal <- signal_data[, populationMatrixColumns, drop = FALSE]
      sem_analyze_population(
        signal_data       = population_signal,
        sample_sheet      = populationSampleSheet,
        signal_thresholds = populationControlRangeBetaValues,
        probe_features    = probe_features,
        left_out_ids      = left_out_ids
      )
      rm(population_signal); gc()
    }
  }
  if (exists("signal_data", envir = environment(), inherits = FALSE)) {
    rm("signal_data", envir = environment())
  }
  core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
            " Batch completed:", batch_id)
}


#' The two-role samples that get thresholds of their own in this batch
#'
#' @param sample_sheet the batch's sample sheet before the cleanup that drops
#'   the Reference rows of two-role samples (both rows are needed to see the
#'   two roles).
#' @param reference_columns the Sample_ID columns of the reference matrix.
#' @return character vector: the two-role samples of the batch when the
#'   session's reference_mode is "leave_one_out", empty otherwise.
#' @keywords internal
#' @noRd
.sem_batch_left_out_ids <- function(sample_sheet, reference_columns) {
  ssEnv <- core_env_get()
  if (!identical(ssEnv$reference_mode, "leave_one_out"))
    return(character(0))
  intersect(sem_reference_roles(sample_sheet)$two_role_ids, reference_columns)
}

#' Report the bias of the whole reference for the two-role samples of a batch
#'
#' @param sample_sheet the batch's sample sheet before the cleanup.
#' @param reference_matrix the reference matrix of the batch, Sample_ID in the
#'   columns.
#' @return Invisibly, what sem_reference_bias_report() returns.
#' @keywords internal
#' @noRd
.sem_batch_bias_report <- function(sample_sheet, reference_matrix) {
  ssEnv <- core_env_get()
  two_role_ids <- sem_reference_roles(sample_sheet)$two_role_ids
  sem_reference_bias_report(reference_matrix, two_role_ids,
                            reference_mode = if (is.null(ssEnv$reference_mode)) "all" else ssEnv$reference_mode,
                            iqr_times = as.numeric(ssEnv$iqrTimes),
                            beta_scale = identical(io_signal_figure_get(), "BETA"))
}
