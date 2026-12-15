#' Create per-position pivot tables from per-sample bed/bedgraph files
#'
#' For each (marker, figure) in \code{keys} (restricted to the base markers
#' \code{MUTATIONS}, \code{DELTAR}, \code{DELTAS}), this function ensures the
#' POSITION/WHOLE pivot parquet on disk is up to date with respect to the
#' samples in \code{population}.
#'
#' The new samples are merged from their bed files by
#' \code{\link{io_bed_stream_merge}}. When the pivot already exists with a
#' subset of the samples, the new columns join it in one full outer join on
#' \code{(CHR, START, END)}, so a position found only by the new samples or
#' only by the old ones keeps its coordinates. Everything runs in the data
#' engine and the pivot never enters R: on the largest studies it holds
#' millions of positions for thousands of samples.
#'
#' @param population data.frame with \code{Sample_ID} and \code{Sample_Group}
#'   columns identifying the samples to materialise; samples only in the
#'   Reference are skipped.
#' @param keys data.frame with \code{MARKER} and \code{FIGURE} columns
#'   describing which (marker, figure) pivots to build.
#'
#' @return Invisible \code{NULL}. Side effect: parquet pivot files and their
#'   JSON sidecars are created or updated under
#'   \code{Data/Pivots/<MARKER>/<MARKER>_<FIGURE>_POSITION_WHOLE_HG19.parquet}.
#'
#' @keywords internal
#' @noRd
anno_position_pivot_create <- function(population, keys) {

  ssEnv <- core_env_get()

  # Restrict to base markers - derived markers (DELTAP/DELTARP/DELTAQ/DELTARQ)
  # are built by sem_deltax_get() post-SEM, not here. LESIONS is treated as a
  # base marker too: its per-sample bed files are written by sem_lesion_get()
  # during sem_population_analyze, and we need a POSITION pivot for annotate_*
  # to derive the PROBE/GENE/... aggregations later.
  selection <- c("MUTATIONS", "DELTAR", "DELTAS", "LESIONS")
  keys <- keys[order(keys$MARKER), ]
  keys <- keys[which(keys$MARKER %in% selection), , drop = FALSE]
  if (nrow(keys) == 0L) return(invisible())

  pop_clean <- population[!is.na(population$Sample_Group), ]
  # Pure reference samples build the thresholds and are not judged by them:
  # they get no column, not even one of zeros, which would read as a sample
  # without calls.
  pop_clean <- pop_clean[!(pop_clean$Sample_ID %in% sem_reference_role_get(pop_clean)$pure_reference_ids), ]

  for (k in seq_len(nrow(keys))) {

    key <- keys[k, ]
    marker <- as.character(key$MARKER)
    figure <- as.character(key$FIGURE)
    if (is.na(marker) || is.na(figure)) next

    area    <- "POSITION"
    subarea <- "WHOLE"
    pivot_filename <- io_file_name_pivot_parquet_compose(marker, figure,
                                                         area, subarea)

    # Figure out which samples are still missing from the existing pivot.
    connection <- io_engine_connection_get()
    pivot_source <- sprintf("read_parquet(%s)", DBI::dbQuoteString(connection, pivot_filename))
    existing_samples <- character(0)
    if (file.exists(pivot_filename))
      existing_samples <- DBI::dbGetQuery(connection, paste("DESCRIBE SELECT * FROM", pivot_source))$column_name
    missing_pop <- pop_clean[!(pop_clean$Sample_ID %in% existing_samples), ]
    if (nrow(missing_pop) == 0L) next

    # Build the on-disk bed file paths for the missing samples and keep only
    # those that actually exist (some samples have no signal for a given
    # marker/figure → no bedgraph was emitted).
    bed_paths <- vapply(seq_len(nrow(missing_pop)), function(i) {
      io_file_name_bed_compose(missing_pop$Sample_ID[i],
                                missing_pop$Sample_Group[i],
                                marker, figure)
    }, character(1))
    bed_paths <- bed_paths[file.exists(bed_paths)]
    if (length(bed_paths) == 0L && !file.exists(pivot_filename)) next

    dir.create(dirname(pivot_filename), recursive = TRUE, showWarnings = FALSE)
    tmp_filename <- paste0(pivot_filename, ".tmp")

    if (length(bed_paths) == 0L) {

      # No new bed file, only samples that found nothing: the existing pivot
      # gets their zero columns below.
      source_query <- paste("SELECT * FROM", pivot_source)
      present_columns <- existing_samples

    } else {

      core_log_event_write("INFO: ", Sys.time(),
                " anno_position_pivot_create[", marker, "_", figure,
                "] stream-merging ", length(bed_paths), " bed file(s)")

      merged_filename <- tempfile("merged_pivot_", fileext = ".parquet")
      io_bed_stream_merge(bed_paths, marker, figure, merged_filename)
      merged_source <- sprintf("read_parquet(%s)", DBI::dbQuoteString(connection, merged_filename))
      merged_columns <- DBI::dbGetQuery(connection, paste("DESCRIBE SELECT * FROM", merged_source))$column_name

      if (file.exists(pivot_filename)) {
        # USING merges the three key columns into one, taking each from
        # whichever side has the position; the old samples come first, then
        # the new ones in the order of their files.
        source_query <- sprintf("SELECT * FROM %s AS existing FULL JOIN %s AS merged USING (CHR, START, \"END\")",
                                pivot_source, merged_source)
        present_columns <- c(existing_samples, setdiff(merged_columns, existing_samples))
      } else {
        source_query <- paste("SELECT * FROM", merged_source)
        present_columns <- merged_columns
      }
    }

    # Every sample of the population gets its column. A sample that found
    # nothing writes no bed file, and without this its column would be
    # missing, which a reader cannot tell apart from a lost sample.
    absent <- setdiff(unique(pop_clean$Sample_ID), present_columns)
    zero_columns <- if (length(absent) == 0L) ""
                    else paste0(", ", paste0("CAST(0 AS DOUBLE) AS ", DBI::dbQuoteIdentifier(connection, absent), collapse = ", "))
    DBI::dbExecute(connection, sprintf("COPY (SELECT *%s FROM (%s) ORDER BY CHR, START) TO %s (FORMAT parquet, COMPRESSION zstd)",
                                       zero_columns, source_query, DBI::dbQuoteString(connection, tmp_filename)))

    file.rename(tmp_filename, pivot_filename)
    if (length(bed_paths) > 0L) unlink(merged_filename)
    # Sidecar JSON is now materialised by core_pivot_sidecars_ensure() at the end of the
    # pipeline (single point of responsibility).
    gc(verbose = FALSE)
  }

  invisible()
}

#' @title Materialise the area-level artefacts of the run
#'
#' Rewritten as a thin batch pass over [io_pivot_build()], which is now
#' the single derivation path of the taxonomy. What used to live here - the join
#' with the annotation, the multi-gene explode, the group-by - moved into
#' `io_pivot_build()` and [.anno_area_name_explode()], so the batch pre-pass and the
#' on-demand construction cannot diverge.
#'
#' What disappeared with it is the rule that chose the operator:
#'
#' \preformatted{
#' if (localKeys[i, "DISCRETE"]) pivot$group_by("AREA")$sum()
#' else                          pivot$group_by("AREA")$mean()
#' }
#'
#' One file per key, the operator picked by a flag and **absent from the name**.
#' Downstream, `inference_details$aggregation` was validated and then ignored:
#' asking for `MEDIAN` on `GENE_TSS1500` returned the mean, silently. The keys
#' now carry the aggregation, so what is written says which operator produced it.
#'
#' This pass is a convenience, not a requirement: anything it does not
#' materialise is built on first read by [io_pivot_read()].
#'
#' @return nothing
#' @importFrom doRNG %dorng%
anno_position_pivot_annotate <- function ()
{
  start_time <- Sys.time()
  ssEnv <- core_env_get()
  localKeys <- ssEnv$keys_areas_subareas_markers_figures

  # POSITION is the source, not a destination.
  localKeys <- localKeys[localKeys$AREA != "POSITION", ]

  if (nrow(localKeys) == 0)
    return()

  # Short-circuit: if every destination artefact already exists there is nothing
  # to annotate. Avoids the unconditional anno_probe_features_get() load of the
  # Illumina manifest (~10-30s) and the spurious log line on resume.
  wanted <- lapply(seq_len(nrow(localKeys)), function(i)
    util_aggregation_allowed_get(localKeys[i, "MARKER"], localKeys[i, "FIGURE"],
                              discrete = isTRUE(localKeys[i, "DISCRETE"]),
                              default  = TRUE,
                              scope    = "INSTANCE",
                              area     = localKeys[i, "AREA"]))

  all_dest_exist <- all(vapply(seq_len(nrow(localKeys)), function(i)
    all(vapply(wanted[[i]], function(agg)
      file.exists(io_file_name_pivot_parquet_compose(
        localKeys[i, "MARKER"], localKeys[i, "FIGURE"],
        localKeys[i, "AREA"],   localKeys[i, "SUBAREA"],
        aggregation = agg, scope = "INSTANCE")), logical(1))),
    logical(1)))

  if (all_dest_exist) {
    core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
      " Annotation skipped: all destination artefacts already exist.")
    return()
  }

  core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"), " Annotating genomic area.")

  progress_bar <- ""
  if (ssEnv$showprogress)
    progress_bar <- progressr::progressor(along = seq_len(nrow(localKeys)))

  for (i in seq_len(nrow(localKeys)))
  {
    marker  <- as.character(localKeys[i, "MARKER"])
    figure  <- as.character(localKeys[i, "FIGURE"])
    subarea <- as.character(localKeys[i, "SUBAREA"])
    area    <- as.character(localKeys[i, "AREA"])

    missing_aggs <- Filter(function(agg)
      !file.exists(io_file_name_pivot_parquet_compose(marker, figure, area, subarea,
                                              aggregation = agg,
                                              scope = "INSTANCE")),
      wanted[[i]])

    if (length(missing_aggs) > 0) {
      written <- tryCatch(
        io_pivot_build(marker, figure, scope = "INSTANCE", area = area,
                       subarea = subarea, aggregations = missing_aggs),
        error = function(e) {
          core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
            " Annotation of ", marker, "_", figure, " on ", area, "_", subarea,
            " failed: ", conditionMessage(e))
          character(0)
        })

      if (length(written) == 0)
        ssEnv$key_missed_areas_subareas <- unique(rbind(
          ssEnv$key_missed_areas_subareas, localKeys[i, c("AREA", "SUBAREA")]))
    }

    if (ssEnv$showprogress)
      progress_bar(sprintf("Annotating position pivots."))
  }

  # remove missed keys
  selector <- !((ssEnv$keys_areas_subareas_markers_figures$AREA %in% ssEnv$key_missed_areas_subareas$AREA) & (ssEnv$keys_areas_subareas_markers_figures$SUBAREA %in% ssEnv$key_missed_areas_subareas$SUBAREA))
  ssEnv$keys_areas_subareas_markers_figures  <- ssEnv$keys_areas_subareas_markers_figures[selector,]

  core_env_update(ssEnv)
  end_time <- Sys.time()
  core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"), " Annotation genomic areas file finished in ", difftime(end_time,start_time,units = "mins")," minutes.")
  gc()
}

#' Convert a POSITION-keyed signal pivot into a PROBE-keyed lazy table.
#'
#' The SEM step works on probes, while the SIGNAL pivot is keyed by position.
#' The result is a lazy table of the data engine, not an R data.frame:
#' callers collect only the columns they need (the reference samples, then
#' one population at a time), which keeps a 367k x 4 013 matrix out of R.
#'
#' Rows follow the order of the probe annotation, as the polars version did.
#' The annotation is reduced to the probes of the detected technology and to
#' distinct rows before the join; the pivot has one row per position, so this
#' gives the same rows as removing duplicates after the join.
#'
#' The annotation is registered as a view for the life of the connection,
#' because the lazy table returned refers to it.
#'
#' @param signal_data a tbl_lazy of the data engine (for instance from
#'   io_engine_parquet_scan()) or an R data.frame, with CHR, START, END and one
#'   column per sample
#'
#' @return A tbl_lazy with the PROBE column and one column per sample, in
#'   the order of the probe annotation.
#' @keywords internal
#' @noRd
anno_position_pivot_probe_build <- function(signal_data)
{
  ssEnv     <- core_env_get()
  tech_col  <- ssEnv$tech
  probe_features <- anno_probe_annotation_build(ssEnv$tech)[, c("PROBE", "CHR", "START", "END", tech_col)]
  in_tech <- probe_features[[tech_col]]
  probe_features <- unique(probe_features[!is.na(in_tech) & in_tech, c("PROBE", "CHR", "START", "END")])
  probe_features <- data.frame(PROBE = as.character(probe_features$PROBE),
                               CHR   = as.character(probe_features$CHR),
                               START = probe_features$START,
                               END   = probe_features$END,
                               ANNOTATION_ORDER = seq_len(nrow(probe_features)),
                               stringsAsFactors = FALSE)
  annotation <- io_engine_frame_register(probe_features)

  signal_lazy <- if (inherits(signal_data, "tbl_lazy")) signal_data else io_engine_frame_register(signal_data)
  connection <- dbplyr::remote_con(signal_lazy)
  query_text <- sprintf('
    SELECT annotation.PROBE, signal.* EXCLUDE (CHR, START, "END")
    FROM (%s) AS annotation
    JOIN (%s) AS signal
      ON annotation.CHR = CAST(signal.CHR AS VARCHAR) AND annotation.START = signal.START AND annotation."END" = signal."END"
    ORDER BY annotation.ANNOTATION_ORDER',
    dbplyr::sql_render(annotation), dbplyr::sql_render(signal_lazy))
  dplyr::tbl(connection, dbplyr::sql(query_text))
}
