#' Transparently normalise signal input for any technology.
#'
#' If the input data frame has CHR/START columns (WGBS or long-read format),
#' it is converted to the probe-ID-indexed format expected by SEMseeker.
#' Illumina matrices (rownames = probe IDs) are returned unchanged.
#'
#' Called inside \code{sem_analyze_batch()} before \code{core_meth_tech_get()}.
#'
#' @param signal_data A data frame (probe-indexed or coordinate-based).
#' @return A data frame with rownames = probe IDs (real or synthetic).
io_signal_input_normalize <- function(signal_data) {
  if (io_coord_is_format(signal_data)) {
    # Logging is done by the caller (sem_analyze_batch) which has an active session.
    signal_data <- io_coord_semseeker_convert(signal_data)
  }
  signal_data
}

#' The FIGURE of the SIGNAL marker for this session (internal)
#'
#' `SIGNAL` used to carry the figure `MEAN`, which was a **placeholder**
#' that made the key unique - not a statement about the data. It described (badly)
#' a way of aggregating the signal, and now that aggregation has an axis of its
#' own the placeholder has to go.
#'
#' The figure of `SIGNAL` is the **scale** of the value: `BETA` for a bounded
#' proportion in [0,1] - an array beta value, or a methylation fraction from
#' reads, which is the same scale - and `MVALUE` for the logit-transformed one.
#' The scale is already detected once per session by `core_meth_tech_get()`.
#'
#' The technology (`ssEnv$tech`) deliberately does **not** enter here: WGBS,
#' ONT and PacBio produce fractions in [0,1] and are `BETA` like an array is.
#' The package compares array and sequencing on purpose - see
#' `test-e2e_cross_format_convergence.R` - and giving the same scale two different
#' labels would misalign exactly those comparisons. Provenance is recorded
#' elsewhere (`ssEnv$tech`, the `TECH` column stamped on results).
#'
#' @param beta logical, defaults to the scale of the current session.
#' @return `"BETA"` or `"MVALUE"`.
#' @keywords internal
#' @noRd
io_signal_figure_get <- function(beta = NULL) {
  if (is.null(beta)) {
    ssEnv <- core_env_get()
    beta <- ssEnv$beta
  }
  # An unset scale means the session has not seen the data yet; the bounded
  # scale is the package default (core_meth_tech_get sets it on first read).
  if (is.null(beta) || length(beta) != 1L || is.na(beta))
    beta <- TRUE

  if (isTRUE(beta)) "BETA" else "MVALUE"
}

#' Save the signal matrix as the SIGNAL pivots, by probe and by position
#'
#' Every later step reads the signal from these two parquet files and not
#' from the matrix in memory. Both are indexed by coordinates: the POSITION
#' pivot by CHR, START and END, the PROBE pivot by the position id
#' CHR_START, the AREA every marker pivot at PROBE level carries. The probe
#' ids of the input are used to place each row and are not written, so the
#' results do not depend on how a manufacturer names its probes. The
#' POSITION pivot is sorted by chromosome in natural order (1, 2, ..., 22,
#' X, Y, M) and then by START and END, so each chromosome is one contiguous
#' block: the per-chromosome model fit relies on it. Nothing is written when
#' the POSITION pivot already exists.
#'
#' @param signal_data data.frame of signal values, probes in the rows (probe
#'   ids as row names) and samples in the columns
#' @param sample_sheet data.frame with a Sample_ID column; only its samples
#'   are saved, in its order
#' @param batch_id identifier of the batch; kept for the callers, not used
#' @param probe_features data.frame with PROBE, CHR, START and END, the
#'   coordinates of the probes; NULL takes the attribute "probe_features" of
#'   signal_data and, failing that, the annotation of the technology
#' @return NULL, invisibly; the side effect is the two parquet files
#' @keywords internal
#' @noRd
io_signal_save <- function(signal_data, sample_sheet, batch_id,
                        probe_features = NULL)
{
  ssEnv <- core_env_get()
  # Resolve probe_features in priority order: explicit arg > attribute
  # attached by sem_prepare_batch_signal() > legacy anno_probe_features_get() refetch.
  # In the normal pipeline sem_analyze_batch() routes signal_data through
  # sem_prepare_batch_signal() so attr(., "probe_features") is set and the
  # third branch is never taken.
  if (is.null(probe_features))
    probe_features <- attr(signal_data, "probe_features")
  core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"), "Saving signal data.")
  pivot_file_name_pos <- io_file_name_pivot_parquet_compose("SIGNAL", io_signal_figure_get(), "POSITION", "WHOLE")
  if (file.exists(pivot_file_name_pos)) {
    core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"), "Signal data already saved.")
    return()
  }

  # normalise both sides and fail with the offending identifiers rather
  # than with R's "undefined columns selected" on the subset below.
  .normalized <- core_sample_ids_normalize(sample_sheet, signal_data,
                                           require_all_ids = TRUE)
  sample_sheet <- .normalized$sample_sheet
  signal_data  <- .normalized$signal_data
  rm(.normalized)

  signal_data <- signal_data[, unique(sample_sheet$Sample_ID), drop = FALSE]

  # ------------------------------------------------------------------
  # WGBS / LONGREAD path - coordinates are encoded in synthetic probe IDs.
  # No Bioconductor annotation join is needed.
  # ------------------------------------------------------------------
  if (ssEnv$tech %in% c("WGBS", "LONGREAD")) {
    core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
              "Saving signal data for ", ssEnv$tech,
              " (extracting coordinates from synthetic probe IDs).")

    # Save probe-indexed parquet (synthetic IDs as AREA column)
    signal_probe           <- signal_data
    signal_probe$AREA      <- rownames(signal_data)
    signal_probe           <- signal_probe[, c(ncol(signal_probe),
                                               seq_len(ncol(signal_probe) - 1))]
    pivot_file_name_probe  <- io_file_name_pivot_parquet_compose("SIGNAL", io_signal_figure_get(), "PROBE", "WHOLE")
    io_engine_frame_parquet_write(signal_probe, pivot_file_name_probe)
    rm(signal_probe)

    # Build position-indexed parquet directly from synthetic probe IDs
    coords       <- io_coord_probe_id_parse(rownames(signal_data))
    signal_pos   <- data.frame(
      CHR   = coords$CHR,
      START = coords$START,
      END   = coords$END,
      signal_data,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
    # Sort by chromosome (natural order) then position
    chr_order    <- order(
      suppressWarnings(as.integer(signal_pos$CHR)),   # numeric chrs first
      nchar(signal_pos$CHR),                          # X/Y/M after
      signal_pos$CHR,
      signal_pos$START
    )
    signal_pos   <- signal_pos[chr_order, ]
    io_engine_frame_parquet_write(signal_pos, pivot_file_name_pos)
    core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"), "Saved signal data (", ssEnv$tech, ").")
    gc()
    return()
  }

  # ------------------------------------------------------------------
  # Illumina path - join with Bioconductor annotation to get CHR/START/END
  # ------------------------------------------------------------------
  signal_data$AREA <- rownames(signal_data)
  signal_data      <- signal_data[, c(ncol(signal_data), seq_len(ncol(signal_data) - 1))]

  # The matrix keyed by probe id is only the input of the join that places
  # each row on its coordinates, so it goes to the temporary folder.
  pivot_file_name_probe <- io_file_name_pivot_parquet_compose("SIGNAL", io_signal_figure_get(), "PROBE", "WHOLE")
  staging_folder <- if (!is.null(ssEnv$temp_folder)) ssEnv$temp_folder else tempdir()
  dir.create(staging_folder, recursive = TRUE, showWarnings = FALSE)
  probe_id_staging <- tempfile("signal_by_probe_id_", tmpdir = staging_folder, fileext = ".parquet")
  on.exit(unlink(probe_id_staging), add = TRUE)
  io_engine_frame_parquet_write(signal_data, probe_id_staging)
  core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"), "Signal data staged by probe id.")

  rm(signal_data)
  gc()
  core_log_event_write("DEBUG_MEM_SS: ", format(Sys.time(), "%a %b %d %X %Y"), " post-probe-write+gc  mem_MB=", round(sum(gc()[, "(Mb)"]), 1))

  pf <- if (!is.null(probe_features)) probe_features
        else anno_probe_features_get("PROBE")  # legacy fallback (test path)
  # Only the coordinates and the probe id: probe_features also carries the
  # annotation columns (GENE_*, ISLAND_*, ...), which must not reach the
  # POSITION pivot, whose sample columns come right after CHR, START, END.
  pf <- data.frame(CHR   = as.character(pf$CHR),
                   START = pf$START,
                   END   = pf$END,
                   PROBE = as.character(pf$PROBE),
                   stringsAsFactors = FALSE)
  # Natural chromosome order; chromosomes outside 1-22, X, Y, M keep the
  # order in which they first appear, after the others.
  chr_order_key <- function(chromosomes) {
    # chromosomes: CHR values, with or without a leading "chr"; returns the
    # rank of each: its number, 23 for X, 24 for Y, 25 for M or MT, 99 else.
    bare <- sub("^chr", "", chromosomes)
    number <- suppressWarnings(as.integer(bare))
    ifelse(!is.na(number), number,
           ifelse(bare == "X", 23L,
                  ifelse(bare == "Y", 24L,
                         ifelse(bare %in% c("M", "MT"), 25L, 99L))))
  }
  chromosomes <- unique(pf$CHR)
  chromosomes <- chromosomes[order(chr_order_key(chromosomes))]
  pf$CHR_RANK <- match(pf$CHR, chromosomes)

  # io_signal_position_write() sorts in one query and falls back on one
  # chromosome at a time when the sort does not fit in the memory limit.
  connection <- io_engine_connection_get()
  coordinates_view <- paste0("signal_coordinates_", gsub("[^A-Za-z0-9]", "", basename(tempfile(""))))
  duckdb::duckdb_register(connection, coordinates_view, pf)
  on.exit(duckdb::duckdb_unregister(connection, coordinates_view), add = TRUE)
  io_signal_position_write(connection, coordinates_view, length(chromosomes), probe_id_staging, pivot_file_name_pos)
  rm(pf)

  # The PROBE pivot is the POSITION pivot keyed as every other PROBE pivot is.
  DBI::dbExecute(connection, sprintf("COPY (SELECT CHR || '_' || CAST(START AS VARCHAR) AS AREA, * EXCLUDE (CHR, START, \"END\") FROM read_parquet(%s)) TO %s (FORMAT parquet, COMPRESSION zstd)",
                                     DBI::dbQuoteString(connection, pivot_file_name_pos), DBI::dbQuoteString(connection, pivot_file_name_probe)))

  gc()
  core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"), "Saved signal data.")
  core_log_event_write("DEBUG_MEM_SS: ", format(Sys.time(), "%a %b %d %X %Y"), " post-position-write  mem_MB=", round(sum(gc()[, "(Mb)"]), 1))
}

#' Write the POSITION pivot of the signal, falling back on one chromosome at a time
#'
#' One query joins the coordinates to the PROBE pivot, sorts and writes: the
#' fast way. Under a memory limit the sort of the whole pivot can run out of
#' memory (it did under 8 GB on 400 000 probes x 1 000 samples, see the
#' engine migration notes), so an out-of-memory error switches to one sort
#' per chromosome, about three times slower. Any other error stops as
#' before. A partial pivot left by the failed query is removed first, or the
#' next run would find it and skip the save.
#'
#' @param connection the engine connection, from io_engine_connection_get()
#' @param coordinates_view name of a registered view with CHR, START, END,
#'   PROBE and CHR_RANK, the rank of the chromosome in natural order, from 1
#' @param chromosome_count number of distinct CHR_RANK values in the view
#' @param probe_path path of the signal keyed by probe id on AREA, the staging
#'   file io_signal_save() writes before the join
#' @param position_path path of the POSITION pivot to write
#' @return NULL, invisibly; the side effect is the file at position_path
#' @keywords internal
#' @noRd
io_signal_position_write <- function(connection, coordinates_view, chromosome_count, probe_path, position_path) {
  tryCatch(io_signal_position_single_write(connection, coordinates_view, probe_path, position_path), error = function(e) {
    if (!grepl("Out of Memory", conditionMessage(e), fixed = TRUE)) stop(e)
    unlink(position_path)
    core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
                   " the POSITION pivot did not fit in the engine's memory limit in one sort; writing it one chromosome at a time.")
    io_signal_position_per_chromosome_write(connection, coordinates_view, chromosome_count, probe_path, position_path)
  })
  invisible(NULL)
}

#' Write the POSITION pivot of the signal with a single join, sort and copy
#'
#' The fast way, used whenever the sort fits in the engine's memory limit.
#'
#' @inheritParams io_signal_position_write
#' @return NULL, invisibly
#' @keywords internal
#' @noRd
io_signal_position_single_write <- function(connection, coordinates_view, probe_path, position_path) {
  DBI::dbExecute(connection, sprintf("
    COPY (
      SELECT coordinates.CHR, coordinates.START, coordinates.\"END\", signal.* EXCLUDE (AREA)
      FROM %s AS coordinates JOIN read_parquet(%s) AS signal ON coordinates.PROBE = signal.AREA
      ORDER BY coordinates.CHR_RANK, coordinates.START, coordinates.\"END\"
    ) TO %s (FORMAT parquet, COMPRESSION zstd)",
    coordinates_view, DBI::dbQuoteString(connection, probe_path), DBI::dbQuoteString(connection, position_path)))
  invisible(NULL)
}

#' Write the POSITION pivot of the signal one chromosome at a time
#'
#' The fallback when one sort does not fit: each chromosome is joined,
#' sorted on START and END and written to its own file, then the pieces are
#' copied in chromosome order into the pivot, a copy and not a sort. The
#' pieces are read in the order of the list, and preserve_insertion_order
#' (on by default) keeps it in the copy. Each piece rereads the whole PROBE
#' pivot, hence the cost.
#'
#' @inheritParams io_signal_position_write
#' @return NULL, invisibly
#' @keywords internal
#' @noRd
io_signal_position_per_chromosome_write <- function(connection, coordinates_view, chromosome_count, probe_path, position_path) {
  piece_folder <- tempfile("signal_chr_pieces_")
  dir.create(piece_folder, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(piece_folder, recursive = TRUE), add = TRUE)
  piece_paths <- file.path(piece_folder, sprintf("%03d.parquet", seq_len(chromosome_count)))
  for (chromosome_rank in seq_len(chromosome_count)) {
    DBI::dbExecute(connection, sprintf("
      COPY (
        SELECT coordinates.CHR, coordinates.START, coordinates.\"END\", signal.* EXCLUDE (AREA)
        FROM (SELECT * FROM %s WHERE CHR_RANK = %d) AS coordinates
        JOIN read_parquet(%s) AS signal ON coordinates.PROBE = signal.AREA
        ORDER BY coordinates.START, coordinates.\"END\"
      ) TO %s (FORMAT parquet, COMPRESSION zstd)",
      coordinates_view, chromosome_rank, DBI::dbQuoteString(connection, probe_path),
      DBI::dbQuoteString(connection, piece_paths[chromosome_rank])))
  }
  DBI::dbExecute(connection, sprintf("COPY (SELECT * FROM read_parquet([%s])) TO %s (FORMAT parquet, COMPRESSION zstd)",
                                     paste(DBI::dbQuoteString(connection, piece_paths), collapse = ", "),
                                     DBI::dbQuoteString(connection, position_path)))
  invisible(NULL)
}

#' Statistics emitted for a signal scope
#'
#' Single source of truth for which statistics a scope carries:
#' [util_signal_descriptors_compute()] builds its output on this vector, so the computed
#' keys and the declared vocabulary cannot drift apart.
#'
#' It used to serve a second side - the producer of `SAMPLE_STATS_RESULT.csv`
#' composed that file's column names from it via [io_colname_stat_compose()]. The taxonomy unification
#' removed the file, and with it that call site; this vector now has one
#' consumer, and [io_colname_stat_compose()] has none.
#'
#' MODELOW / MODEHIGH only make sense on a bounded, bimodal scale (beta in
#' [0,1], the two peaks around 0 and 1). On M-values the distribution is
#' roughly gaussian and the two-mode split carries no meaning, so the columns
#' are omitted rather than filled with a meaningless number.
#'
#' **`N_PROBES` is not here.** This vector is the vocabulary of columns
#' an artefact carries, and no artefact carries `N_PROBES` any more: it is a
#' property of the imputation - how many positions of that sample survived the
#' treatment of missing values - and it travels on `SAMPLE_SHEET_RESULT`.
#' [util_signal_descriptors_compute()] still reports it, because a caller reducing a
#' vector legitimately wants to know how many finite values it had, but that is a
#' description of the input, not a column of the output.
#'
#' @param beta logical. TRUE when the signal is on the [0,1] beta scale.
#' @return character vector of statistic names.
#' @keywords internal
#' @noRd
io_signal_stats_get <- function(beta = TRUE) {
  base <- c("MEDIAN", "MEAN", "VARIANCE", "IQR")
  if (isTRUE(beta)) c(base, "MODELOW", "MODEHIGH") else base
}
