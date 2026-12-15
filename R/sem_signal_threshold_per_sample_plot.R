#' Signal of one probe against the reference envelope, across samples
#'
#' One point per sample for a single probe: the raw signal on the y axis, the
#' sample on the x, the reference envelope of that probe drawn as horizontal
#' lines, and each excursion labelled with how far outside it fell.
#'
#' This is the chart that says *why* a sample is an event at a probe, where
#' [sem_marker_value_per_sample_plot()] says *that* it is one. They are two
#' questions and therefore two doors, over the same layout.
#'
#' @section The labels that had never been drawn:
#' Through 0.99.6 the delta annotation of this chart was built with
#' `ifelse(delta_label_value, "")`, a two-argument call. It raises nothing: the
#' character vector coerces to `NA`, `ifelse` returns `NA`, and `geom_text` draws
#' nothing. So the distance of each excursion - the only quantitative content of
#' the chart, and the reason it carries a `label_font_size` parameter - had never
#' appeared on a single image, and no error anywhere said so. A defect that
#' raises is found the first time the code runs; this one needed someone to
#' notice that a label was missing from a picture.
#'
#' @section Where the segment starts:
#' At the threshold the point crossed, not at zero. The length of the segment is
#' then the excursion itself, which is what the chart is about, and it is the
#' same number the label states. A sample inside the envelope gets a segment of
#' zero length rather than a line down to the axis, because it has no excursion
#' to show.
#'
#' @param probe character. The probe held fixed, by its position, as `CHR_START` (e.g. `"11_2721619"`), the AREA of the PROBE
#'   pivots. SEMseeker indexes its results by coordinates only; a probe id of a
#'   manufacturer (`"cg..."`) is refused.
#' @param sample_sheet data.frame carrying `Sample_ID` and `Sample_Group`.
#' @param samples_selection character vector of sample names, or `NULL` for all.
#' @param show_labels logical. Draw the names of the envelope lines. The deltas
#'   are drawn either way: they are the content, not a decoration.
#' @param label_font_size numeric. Size of the delta labels.
#' @param overwrite logical. Redraw when the file exists.
#' @param result_folder character. The folder a previous `semseeker()` run
#'   wrote, to reopen its results in a new R session; the chart is written
#'   under its `Chart/` folder. `NULL` (the default) uses the session already
#'   open, as right after `semseeker()`. A folder without
#'   `Log/session_info.rds` is refused.
#'
#' @return Invisibly the path of the file written, or `NULL` when the signal
#'   pivot or the thresholds of that probe are not there.
#'
#' @examples
#' # The raw signal of one probe against the envelope computed from the
#' # reference samples. The envelope is read from the study, never recomputed:
#' # a threshold recomputed on the samples at hand is a different threshold.
#' sample_sheet <- data.frame(
#'   Sample_ID    = c("CASE_1", "CASE_2", "REF_1"),
#'   Sample_Group = c("Case", "Case", "Reference")
#' )
#' \dontrun{
#' sem_signal_threshold_per_sample_plot(
#'   probe = "cg11680158", sample_sheet = sample_sheet
#' )
#' }
#' @export
sem_signal_threshold_per_sample_plot <- function(probe, sample_sheet,
                                                samples_selection = NULL,
                                                show_labels = TRUE,
                                                label_font_size = 3,
                                                overwrite = FALSE,
                                                result_folder = NULL) {

  .sem_marker_value_position_id_check(probe, "probe")
  if (core_result_folder_open(result_folder))
    on.exit(core_env_close(), add = TRUE)
  ssEnv <- core_env_get()

  chart_folder <- io_folder_create(ssEnv$result_folderChart,
                                          "SIGNAL_THRESHOLD_PER_SAMPLE")
  filename <- io_file_path_build(
    chart_folder,
    toupper(c("SIGNAL_THRESHOLD", core_name_clean(probe))),
    ssEnv$plot_format)

  if (file.exists(filename) && !overwrite) {
    core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
              " chart already exists, skipped: ", filename)
    return(invisible(filename))
  }

  signal <- .sem_plot_probe_row_get("SIGNAL", io_signal_figure_get(), probe,
                               samples_selection)
  if (is.null(signal)) {
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
              " no signal values at probe ", probe, ": nothing drawn.")
    return(invisible(NULL))
  }

  envelope <- .sem_signal_threshold_probe_get(probe)
  if (is.null(envelope)) {
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
              " no signal thresholds for probe ", probe, ": nothing drawn.")
    return(invisible(NULL))
  }

  plot_object <- .sem_signal_threshold_plot_build(
    signal, envelope, sample_sheet, probe, .sem_marker_value_outlier_palette(ssEnv),
    show_labels = show_labels, label_font_size = label_font_size)

  ggplot2::ggsave(filename, plot = plot_object, width = 9, height = 5,
                  units = "in", dpi = as.numeric(ssEnv$plot_resolution_ppi))

  invisible(filename)
}

# The reference envelope of one probe, or NULL. The thresholds are written once
# per study by the population analysis, so this is a lookup and not a
# computation: a chart must never recompute a threshold, because a threshold
# recomputed on a different sample set is a different threshold.
#
# The file is opened by sem_threshold_read(), which knows the reference_mode of
# the run: a leave_one_out run writes its thresholds to a file of its own, and
# this lookup used to open the common file by name, so on such a run it found
# nothing and the chart was never drawn. A sample left out of the Reference was
# judged on fences of its own, and the chart has to show those, not the common
# ones: they come back in per_sample.
.sem_signal_threshold_probe_get <- function(probe) {

  thresholds_read <- sem_threshold_read()
  if (is.null(thresholds_read))
    return(NULL)

  thresholds <- thresholds_read$thresholds
  # The thresholds are indexed by coordinates, like every other result.
  position <- io_coord_probe_id_parse(probe)
  row_index <- which(as.character(thresholds$CHR) == position$CHR & as.integer(thresholds$START) == position$START)
  if (length(row_index) == 0L)
    return(NULL)

  row <- thresholds[row_index[1], , drop = FALSE]
  left_out_ids <- thresholds_read$left_out_ids
  own_fences <- lapply(left_out_ids, function(sample_id) sem_threshold_sample_get(row, sample_id, left_out_ids))
  list(superior   = as.numeric(row$signal_superior_thresholds),
       inferior   = as.numeric(row$signal_inferior_thresholds),
       median     = as.numeric(row$signal_median_values),
       q1         = as.numeric(row$q1),
       q3         = as.numeric(row$q3),
       per_sample = data.frame(SAMPLE = as.character(left_out_ids),
                               LOW    = vapply(own_fences, function(fences) as.numeric(fences$signal_inferior_thresholds), numeric(1)),
                               HIGH   = vapply(own_fences, function(fences) as.numeric(fences$signal_superior_thresholds), numeric(1)),
                               stringsAsFactors = FALSE))
}

# The drawing of the threshold chart, separated from the door that reads and
# saves, so a test can assert on the layers rather than on the existence of a
# PNG.
.sem_signal_threshold_plot_build <- function(signal, envelope, sample_sheet,
                                            probe, palette,
                                            show_labels = TRUE,
                                            label_font_size = 3) {

  # Each sample is judged on the fences that judged it in the run: the common
  # ones, or, for a sample left out of the Reference, its own (per_sample).
  sample_inferior <- rep(envelope$inferior, nrow(signal))
  sample_superior <- rep(envelope$superior, nrow(signal))
  own_fences <- envelope$per_sample
  has_own_fences <- rep(FALSE, nrow(signal))
  if (!is.null(own_fences) && nrow(own_fences) > 0L) {
    own_index <- match(signal$SAMPLE, own_fences$SAMPLE)
    has_own_fences <- !is.na(own_index)
    sample_inferior[has_own_fences] <- own_fences$LOW[own_index[has_own_fences]]
    sample_superior[has_own_fences] <- own_fences$HIGH[own_index[has_own_fences]]
  }

  class_of_sample <- ifelse(signal$VALUE > sample_superior, "Hyper",
                      ifelse(signal$VALUE < sample_inferior, "Hypo",
                             "Non-outlier"))
  # A sample also in a study group is judged, in either reference_mode, like
  # in the run; only the pure reference samples are not.
  reference_ids <- as.character(sample_sheet$Sample_ID[sample_sheet$Sample_Group == "Reference"])
  study_ids     <- as.character(sample_sheet$Sample_ID[sample_sheet$Sample_Group != "Reference"])
  references    <- setdiff(reference_ids, study_ids)
  class_of_sample[signal$SAMPLE %in% references] <- "Reference"

  is_excursion <- class_of_sample %in% c("Hyper", "Hypo")

  # The segment starts at the threshold that was crossed, so its length IS the
  # excursion, and a sample inside the envelope gets no segment at all.
  baseline <- ifelse(class_of_sample == "Hyper", sample_superior,
               ifelse(class_of_sample == "Hypo", sample_inferior,
                      signal$VALUE))

  plot_data <- data.frame(
    X = signal$SAMPLE, VALUE = signal$VALUE, CLASS = class_of_sample,
    BASELINE = baseline,
    SEGMENT_COLOUR = ifelse(is_excursion, palette[class_of_sample], "white"),
    stringsAsFactors = FALSE)

  reference_lines <- data.frame(
    VALUE = c(envelope$median, envelope$superior, envelope$inferior,
              envelope$q1, envelope$q3),
    LABEL = if (show_labels)
      c("Median", "Upper Limit", "Lower Limit", "Q1", "Q3")
    else
      rep("", 5L),
    COLOUR = c("black", "red", "red", "red", "red"),
    LINETYPE = "dashed",
    stringsAsFactors = FALSE)
  # When some sample was judged on fences of its own, the upper and lower
  # limits are no longer one value for the whole chart: they are drawn below
  # as a broken line, and the straight ones would show fences that judged
  # nobody in those columns. Median, Q1 and Q3 stay: they describe the whole
  # Reference.
  if (any(has_own_fences))
    reference_lines <- reference_lines[-c(2L, 3L), , drop = FALSE]   # the Upper and Lower Limit rows above
  reference_lines <- reference_lines[is.finite(reference_lines$VALUE), ,
                                     drop = FALSE]

  # The label is the distance outside the envelope, prefixed with a delta, for
  # excursions only: writing one for every sample would annotate "0" across the
  # whole axis.
  # The delta is plotmath (`delta`), drawn from the symbol font, and not the
  # Unicode character U+03B4. The base pdf() device writes text in a single-byte
  # encoding that has no delta and fails on it, and the devices that do have it
  # are not always there: cairo_pdf() on macOS needs XQuartz. The symbol font is
  # available to every device. The number is quoted so plotmath prints it as
  # written, 1.5e-01, instead of reading it as 0.15.
  distance <- ifelse(class_of_sample == "Hyper",
                     signal$VALUE - sample_superior,
                     sample_inferior - signal$VALUE)
  annotations <- data.frame(
    X = signal$SAMPLE[is_excursion],
    VALUE = signal$VALUE[is_excursion],
    LABEL = paste0("delta~\"", format(distance[is_excursion],
                                      scientific = TRUE, digits = 2), "\""),
    COLOUR = palette[class_of_sample[is_excursion]],
    stringsAsFactors = FALSE)

  plot_object <- .plot_lollipop_build(
    plot_data, x_label = "Sample", y_label = "Signal",
    class_colours = palette,
    reference_lines = reference_lines,
    annotations = if (nrow(annotations) > 0L) annotations else NULL,
    annotations_parse = TRUE,
    label_font_size = label_font_size,
    title = paste("Signal against the reference envelope at", probe))

  # With fences of its own for some sample, each limit is a broken line: one
  # level per sample column, the fences that judged that sample, so every
  # excursion is read against its own threshold. The columns sit at the
  # positions 1, 2, ... of the discrete axis, in the order of the chart; each
  # level spans its whole column, from i - 0.5 to i + 0.5, the last one closed
  # by a repeated point.
  if (any(has_own_fences)) {
    column_edges <- c(seq_len(nrow(signal)) - 0.5, nrow(signal) + 0.5)
    fence_steps <- rbind(
      data.frame(X = column_edges, VALUE = c(sample_superior, utils::tail(sample_superior, 1L)), FENCE = "Upper Limit", stringsAsFactors = FALSE),
      data.frame(X = column_edges, VALUE = c(sample_inferior, utils::tail(sample_inferior, 1L)), FENCE = "Lower Limit", stringsAsFactors = FALSE))
    fence_steps <- fence_steps[is.finite(fence_steps$VALUE), , drop = FALSE]
    plot_object <- plot_object +
      ggplot2::geom_step(data = fence_steps, ggplot2::aes(x = .data$X, y = .data$VALUE, group = .data$FENCE),
                         direction = "hv", colour = "red", linetype = "dashed", linewidth = 0.3, inherit.aes = FALSE) +
      ggplot2::labs(subtitle = "Red broken lines: the limits that judged each sample")
    first_levels <- fence_steps[fence_steps$X == min(fence_steps$X), , drop = FALSE]
    if (show_labels && nrow(first_levels) > 0L)
      plot_object <- plot_object +
        ggplot2::geom_text(data = first_levels, ggplot2::aes(x = .data$X, y = .data$VALUE, label = .data$FENCE),
                           colour = "red", hjust = -0.1, vjust = -0.4, size = label_font_size, inherit.aes = FALSE)
  }
  plot_object
}
