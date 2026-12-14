#' Detect the Illumina methylation array technology from a signal matrix
#'
#' Identifies whether a methylation signal matrix originates from a 27k, 450k,
#' EPIC 850k, EPIC v2 (\code{"K935"}) or Methylation Screening Array
#' (\code{"MSA"}) array, or from coordinate data (WGBS).  Detection runs in
#' priority order:
#'
#' \enumerate{
#'   \item \strong{Annotation-package overlap} - the base probe IDs (EPIC v2
#'     replicate suffixes such as \code{_TC21} removed) are matched against
#'     each installed \code{IlluminaHumanMethylation*anno} package; the
#'     technology with the most matching probes wins.  Accurate for any subset
#'     size (e.g. 20 k probes out of 866 k).  Suffixed ids exclude the 27k, 450k
#'     and EPIC v1; a tie between manifests of different assemblies is
#'     broken by the declared \code{genome_build}, and stops the run without
#'     it, asking for \code{tech}.
#'   \item \strong{Id-shape and row-count heuristics} - last resort when no
#'     annotation package holds the ids: \code{<chr>_<start>} ids are WGBS,
#'     suffixed ids are EPIC v2, otherwise the row count picks the array.
#' }
#'
#' The detected technology and beta/M-value flag are written to the session
#' environment.
#'
#' @param signal_data A numeric matrix or \code{data.frame} with CpG probes as
#'   rows and samples as columns.  Row names must be probe identifiers (e.g.
#'   \code{cg00000029}) unless a \code{PROBE} column is present.
#'
#' @return The updated session environment (\code{ssEnv}), invisibly.  The
#'   detected technology is accessible via \code{core_env_get()$tech}.
#'
core_meth_tech_get <- function(signal_data) {

 
  ssEnv    <- core_env_get()
  n_probes <- nrow(signal_data)

  # If technology was explicitly declared by the user in core_env_init(), respect it.
  # This is required for LONGREAD (indistinguishable from WGBS by probe-ID pattern)
  # and useful when the user wants to override heuristics.
  .declared_techs <- c(names(.ANNO_PKGS), "WGBS", "LONGREAD")
  if (!is.null(ssEnv$tech) && ssEnv$tech %in% .declared_techs) {
    core_log_event_write("INFO:", format(Sys.time(), "%a %b %d %X %Y"),
              "technology pre-declared as '", ssEnv$tech,
              "'; skipping auto-detection.")
    # Still detect beta vs M-values
    exclude_cols <- c("AREA", core_service_columns_get())
    signal_cols  <- signal_data[seq_len(min(10000L, nrow(signal_data))),!colnames(signal_data) %in% exclude_cols, drop = FALSE]
    max_data   <- max(abs(c(max(signal_cols, na.rm = TRUE),min(signal_cols, na.rm = TRUE))))
    ssEnv$beta <- max_data <= 1
    ssEnv$probes_count <- n_probes
    core_env_update(ssEnv)
    return(ssEnv)
  }

  # Informational row-count hints
  if (n_probes == 485512)
    core_log_event_write("INFO:", format(Sys.time(), "%a %b %d %X %Y"),
              "probe count matches 450k dataset.")
  if (n_probes == 27578)
    core_log_event_write("INFO:", format(Sys.time(), "%a %b %d %X %Y"),
              "probe count matches 27k dataset.")
  if (n_probes == 866562)
    core_log_event_write("INFO:", format(Sys.time(), "%a %b %d %X %Y"),
              "probe count matches EPIC 850k dataset.")

  # Resolve probe identifiers
  probe_ids <- if ("PROBE" %in% colnames(signal_data))
    signal_data$PROBE
  else
    rownames(signal_data)

  tech <- ""
  msg  <- ""

  # ---- Step 1: annotation-package overlap (most accurate) ----
  tech <- .anno_manifest_tech_detect(probe_ids, ssEnv$genome_build)
  if (tech != "")
    msg <- paste("INFO:", format(Sys.time(), "%a %b %d %X %Y"),
                 "technology identified as", tech,
                 "via annotation-package probe-ID overlap.")

  # ---- Step 2: row-count heuristics (last resort) ----
  if (tech == "") {
    if (anno_probe_id_coordinate_is(probe_ids)) {
      tech <- "WGBS"
      msg  <- paste("INFO:", format(Sys.time(), "%a %b %d %X %Y"),
                    "dataset identified as WGBS (<chr>_<start> row ids).")
    } else if (any(anno_probe_id_suffix_has(probe_ids))) {
      tech <- "K935"
      msg  <- paste("INFO:", format(Sys.time(), "%a %b %d %X %Y"),
                    "dataset identified as EPIC v2 array (replicate suffixes in the probe ids).")
    } else if (n_probes <= 30000L) {
      tech <- "K27"
      msg  <- paste("INFO:", format(Sys.time(), "%a %b %d %X %Y"),
                    "dataset identified as 27k array (row-count heuristic).")
    } else if (n_probes <= 510000L) {
      tech <- "K450"
      msg  <- paste("INFO:", format(Sys.time(), "%a %b %d %X %Y"),
                    "dataset identified as 450k array (row-count heuristic).")
    } else {
      tech <- "K850"
      msg  <- paste("INFO:", format(Sys.time(), "%a %b %d %X %Y"),
                    "dataset identified as EPIC 850k array (row-count heuristic).")
    }
  }

  if (tech == "") {
    msg <- paste("ERROR:", format(Sys.time(), "%a %b %d %X %Y"),
                 "could not determine array technology.")
    core_log_event_write(msg)
    stop(msg)
  }

  core_log_event_write(msg)
  ssEnv$tech <- tech

  # ---- Detect beta vs M-values ----
  exclude_cols <- c("AREA", core_service_columns_get())
  signal_cols  <- signal_data[
    seq_len(min(10000L, nrow(signal_data))),
    !colnames(signal_data) %in% exclude_cols,
    drop = FALSE
  ]
  max_data   <- max(abs(c(max(signal_cols, na.rm = TRUE),
                          min(signal_cols, na.rm = TRUE))))
  ssEnv$beta <- max_data <= 1

  core_log_event_write(if (ssEnv$beta)
    paste("INFO:", format(Sys.time(), "%a %b %d %X %Y"), "values are beta (0-1).")
  else
    paste("INFO:", format(Sys.time(), "%a %b %d %X %Y"), "values appear to be M-values."))

  # the figure of SIGNAL is the scale, and the scale is only knowable
  # here - the keys were built before any data was read.
  ssEnv <- util_keys_signal_figure_refresh(ssEnv)

  ssEnv$probes_count <- n_probes
  core_env_update(ssEnv)
  core_log_event_write("JOURNAL: array technology set to:", ssEnv$tech)
  return(ssEnv)
}
