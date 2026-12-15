#' Materialise the per-sample statistics of the run
#'
#' Written for the per-sample table, rewritten by the taxonomy unification.
#' This used to produce `SAMPLE_STATS_RESULT.csv`,
#' a second kind of artefact with its own shape - samples down the rows,
#' features across the columns - and its own producer, mask and aggregation
#' code. That shape is what hid the fact that a burden over the whole sample and
#' a burden per gene are the same marker reduced over different extents.
#'
#' They are now `SCOPE = SAMPLE` artefacts: ordinary pivots, **one row tall**,
#' written by the single derivation path ([io_pivot_build()]). The readable
#' per-sample table is composed at read time by [sem_study_summary_get()], which
#' transposes them and joins them onto the sample sheet.
#'
#' This pass is therefore a **warm-up, not a requirement**: it leaves the
#' statistics of the default region class on disk at the end of a SEM run, so a
#' user who only wants the descriptive table does not pay for it later. Anything
#' it does not materialise is built on first read - which is what removed the
#' old *"produce it and rerun the analysis"*.
#'
#' @return invisibly, the character vector of written artefact paths.
#' @keywords internal
#' @noRd
sem_sample_stats_build <- function() {

  ssEnv <- core_env_get()
  keys  <- ssEnv$keys_markers_figures

  if (is.null(keys) || nrow(keys) == 0) {
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
              " No marker/figure keys; per-sample statistics not materialised.")
    return(invisible(character(0)))
  }

  core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
            " Per-sample statistics: materialising the SAMPLE-scope artefacts ",
            "of the whole sample.")

  written <- character(0)
  for (i in seq_len(nrow(keys))) {
    marker <- as.character(keys$MARKER[i])
    figure <- as.character(keys$FIGURE[i])
    aggs   <- util_aggregation_allowed_get(marker, figure,
                                        discrete = isTRUE(keys$DISCRETE[i]),
                                        default  = TRUE,
                                        scope    = "SAMPLE",
                                        area     = "PROBE")
    out <- tryCatch(
      io_pivot_build(marker, figure, scope = "SAMPLE", area = "PROBE",
                     subarea = "WHOLE", aggregations = aggs),
      error = function(e) {
        core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
                  " Per-sample statistics for ", marker, "_", figure,
                  " could not be built: ", conditionMessage(e))
        character(0)
      })
    written <- c(written, out)
  }

  core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
            " Per-sample statistics: ", length(written), " artefact(s) written.")

  invisible(written)
}

#' Usable positions per sample, a property of the imputation (internal)
#'
#' `N_PROBES` is **not** an aggregation of a marker and not a property
#' of a scope: it is how many positions of that sample survived the treatment of
#' missing values. It therefore belongs on the sample sheet, with the other
#' descriptive properties of the sample, and not in the taxonomy - which is why
#' [util_aggregation_apply()] no longer answers to the name.
#'
#' Nothing is lost for the density: the `MEAN` of a binary marker *is* the
#' density, denominator included.
#'
#' @return a data.frame with `Sample_ID` and `N_PROBES`, or `NULL`.
#' @keywords internal
#' @noRd
.sem_sample_probe_count <- function() {

  pivot <- tryCatch(
    io_pivot_read("SIGNAL", io_signal_figure_get(), "POSITION", "WHOLE",
                  aggregation = "VALUE", scope = "INSTANCE", build = FALSE),
    error = function(e) NULL)
  if (is.null(pivot))
    return(NULL)

  cols <- setdiff(colnames(pivot), c("CHR", "START", "END", "PROBE", "AREA"))
  if (length(cols) == 0)
    return(NULL)

  # One pass over the pivot, every sample counted in the same query.
  counts <- as.data.frame(dplyr::collect(dplyr::summarise(pivot,
    dplyr::across(dplyr::all_of(cols), ~ sum(ifelse(is.na(.x), 0L, 1L), na.rm = TRUE)))))

  data.frame(Sample_ID = cols,
             N_PROBES  = as.numeric(counts[1, cols]),
             stringsAsFactors = FALSE)
}
