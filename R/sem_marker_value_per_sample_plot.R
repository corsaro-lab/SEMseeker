#' Marker value of one probe across samples
#'
#' One point per sample for a single probe: the value of the marker on the y
#' axis, the sample on the x, and the colour saying whether that sample is a
#' hyper-methylation event at this probe, a hypo-methylation event, a reference
#' sample or none of those.
#'
#' It is the transpose of [sem_marker_value_per_probe_plot()], over the same
#' layout, and the pair is what the two halves of the old Manhattan family were
#' trying to be.
#'
#' @section Through 0.99.6 this was `anno_manhattan_plot_marker_per_probe()`:
#' That function had a manual page and could not produce a chart. Measured on
#' 2026-10-04 it called `core_env_init()` from inside a chart and then
#' `io_get_pivot_both()`, where the cache path was a variable that function never
#' assigned, so the normal branch raised `object not found` after completing all
#' of its work. It also scanned every marker to compute five probe statistics,
#' wrote them to a CSV, and drew ten charts per call, which is why asking it for
#' one chart was not possible. The statistics are now
#' [sem_probe_select_by_statistic()] and the chart draws the probe it is given:
#' two calls instead of one, and a chart whose subject is in its own arguments.
#'
#' @section The name says the axis:
#' `per_sample` means one point per sample, which is the x axis, and the probe is
#' what the chart holds fixed. That is the opposite of what the old name's
#' `per_probe` meant, and it is the convention the rest of this family uses: the
#' axis is in the name, the fixed subject is in the signature.
#'
#' @section Reference samples are a class, not a filter:
#' A sample whose `Sample_Group` is `Reference` is drawn in its own colour rather
#' than removed. The thresholds this probe is judged against were computed from
#' those samples, so seeing where they sit is how a reader judges whether an
#' event is a real excursion or an artefact of a narrow reference envelope. The
#' class overrides the direction: a reference sample is marked as a reference
#' even where its own signal sits outside the envelope it helped define.
#'
#' @param marker character. Marker name, e.g. `"MUTATIONS"`, `"DELTAS"`.
#' @param figure character. The figure whose values go on the y axis.
#' @param probe character. The probe held fixed, by its position, as `CHR_START` (e.g. `"11_2721619"`), the AREA of the PROBE
#'   pivots. SEMseeker indexes its results by coordinates only; a probe id of a
#'   manufacturer (`"cg..."`) is refused.
#' @param sample_sheet data.frame carrying `Sample_ID` and `Sample_Group`.
#' @param samples_selection character vector of sample names, or `NULL` for all
#'   the samples the pivot carries.
#' @param overwrite logical. Redraw when the file exists.
#' @param result_folder character. The folder a previous `semseeker()` run
#'   wrote, to reopen its results in a new R session; the chart is written
#'   under its `Chart/` folder. `NULL` (the default) uses the session already
#'   open, as right after `semseeker()`. A folder without
#'   `Log/session_info.rds` is refused.
#'
#' @return Invisibly the path of the file written, or `NULL` when there was
#'   nothing to draw.
#'
#' @examples
#' # One probe held fixed, a point per sample. Which probe is worth looking at
#' # is a separate question, answered by the cohort burden distribution rather
#' # than by this chart.
#' sample_sheet <- data.frame(
#'   Sample_ID    = c("CASE_1", "CASE_2", "REF_1"),
#'   Sample_Group = c("Case", "Case", "Reference")
#' )
#' \dontrun{
#' sem_marker_value_per_sample_plot(
#'   marker = "DELTAS", figure = "BOTH", probe = "cg11680158",
#'   sample_sheet = sample_sheet
#' )
#' }
#' @export
sem_marker_value_per_sample_plot <- function(marker, figure, probe,
                                            sample_sheet,
                                            samples_selection = NULL,
                                            overwrite = FALSE,
                                            result_folder = NULL) {

  .sem_marker_value_position_id_check(probe, "probe")
  if (core_result_folder_open(result_folder))
    on.exit(core_env_close(), add = TRUE)
  ssEnv <- core_env_get()

  chart_folder <- io_folder_create(ssEnv$result_folderChart,
                                          "MARKER_VALUE_PER_SAMPLE")
  filename <- io_file_path_build(
    chart_folder,
    toupper(c("VALUE_PER_SAMPLE", marker, figure, core_name_clean(probe))),
    ssEnv$plot_format)

  if (file.exists(filename) && !overwrite) {
    core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
              " chart already exists, skipped: ", filename)
    return(invisible(filename))
  }

  values <- .sem_plot_probe_row_get(marker, figure, probe, samples_selection)
  if (is.null(values)) {
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
              " no ", marker, "/", figure, " values at probe ", probe,
              ": nothing drawn.")
    return(invisible(NULL))
  }

  hyper <- .sem_plot_probe_row_get(marker, "HYPER", probe, values$SAMPLE)
  hypo  <- .sem_plot_probe_row_get(marker, "HYPO",  probe, values$SAMPLE)

  class_of_sample <- rep("Non-outlier", nrow(values))
  if (!is.null(hyper))
    class_of_sample[values$SAMPLE %in% hyper$SAMPLE[hyper$VALUE != 0]] <- "Hyper"
  if (!is.null(hypo))
    class_of_sample[values$SAMPLE %in% hypo$SAMPLE[hypo$VALUE != 0]] <- "Hypo"

  references <- as.character(
    sample_sheet$Sample_ID[sample_sheet$Sample_Group == "Reference"])
  class_of_sample[values$SAMPLE %in% references] <- "Reference"

  palette <- .sem_marker_value_outlier_palette(ssEnv)
  drawn_value <- ifelse(class_of_sample %in% c("Hyper", "Hypo"),
                        values$VALUE, 0)

  plot_object <- .plot_lollipop_build(
    data.frame(X = values$SAMPLE, VALUE = drawn_value, CLASS = class_of_sample,
               BASELINE = 0,
               SEGMENT_COLOUR = ifelse(class_of_sample %in% c("Hyper", "Hypo"),
                                       palette[class_of_sample], "white"),
               stringsAsFactors = FALSE),
    x_label = "Sample", y_label = marker, class_colours = palette,
    title = paste(marker, figure, "at", probe))

  ggplot2::ggsave(filename, plot = plot_object, width = 9, height = 4,
                  units = "in", dpi = as.numeric(ssEnv$plot_resolution_ppi))

  invisible(filename)
}

# One probe's row of one pivot, as SAMPLE / VALUE, or NULL when the pivot or the
# probe is not there. The transpose of .sem_marker_value_probe_column_get(): same read, the
# other axis.
# Refuse probe names that are not positions, before anything is read. The PROBE
# pivots are keyed by CHR_START whatever the technology, so a manufacturer's
# probe id would match no row and the chart would come back empty without a
# word. position_ids: the values given; argument_name: the argument they came
# in, for the message. Returns NULL invisibly, or stops.
.sem_marker_value_position_id_check <- function(position_ids, argument_name) {
  if (is.null(position_ids))
    return(invisible(NULL))
  not_positions <- position_ids[!grepl("^[^_]+_[0-9]+$", as.character(position_ids))]
  if (length(not_positions) > 0L)
    stop(argument_name, " must name positions as CHR_START, e.g. 11_2721619; not a position: ",
         paste(utils::head(not_positions, 5L), collapse = ", "), ". SEMseeker indexes its results by ",
         "coordinates, not by the probe ids of a manifest.", call. = FALSE)
  invisible(NULL)
}

.sem_plot_probe_row_get <- function(marker, figure, probe,
                               samples_selection = NULL) {

  pivot_lazy <- io_pivot_read(marker, figure, area = "PROBE", subarea = "WHOLE")
  if (is.null(pivot_lazy))
    return(NULL)

  pivot <- as.data.frame(dplyr::collect(pivot_lazy))
  if (nrow(pivot) == 0L)
    return(NULL)

  # Pivot instance names are written upper case, so the comparison is made on
  # one case rather than hoping the caller used it.
  row_index <- which(toupper(as.character(pivot$AREA)) == toupper(probe))
  if (length(row_index) == 0L)
    return(NULL)
  row_index <- row_index[1]

  sample_columns <- setdiff(colnames(pivot), "AREA")
  if (length(sample_columns) == 0L)
    return(NULL)

  values <- data.frame(
    SAMPLE = sample_columns,
    VALUE = as.numeric(unlist(pivot[row_index, sample_columns, drop = TRUE],
                               use.names = FALSE)),
    stringsAsFactors = FALSE)
  values$VALUE[is.na(values$VALUE)] <- 0

  if (!is.null(samples_selection))
    values <- values[values$SAMPLE %in% as.character(samples_selection), ,
                     drop = FALSE]

  if (nrow(values) == 0L) NULL else values
}
