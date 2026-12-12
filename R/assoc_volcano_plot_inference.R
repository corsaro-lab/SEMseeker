# The marker an inference file name begins with.
#
# io_file_name_inference_compose() composes the name as the marker, then the independent
# variable, the transformation and the family, so the marker is the leading token.
#
# This was read as the part before "_DEPTH_" until the taxonomy stopped saying the
# granularity of an artefact with an integer. The names have not carried that token
# since, so strsplit() found no separator and handed back the whole name: the marker
# became the file name, and the lookup that follows matched nothing, which is a
# function that draws nothing and says it found no match.
#
# It sits ABOVE the documentation block below, not between that block and the
# function it documents, which is where it was: roxygen attaches a block to the
# next object it finds and plain comments do not interrupt that, so the @export
# and the whole manual page were being attached to this helper. The committed
# NAMESPACE still said otherwise, so nothing broke until the next person
# regenerated the documentation, at which point the package would have lost a
# public export and gained a dot-prefixed one.
.assoc_volcano_marker_from_name <- function(file_name) {
  # The extension comes off first, so a name with no other token still answers the
  # marker rather than the marker with ".csv" stuck to it.
  sub("_.*$", "", tools::file_path_sans_ext(basename(as.character(file_name))))
}

#' Volcano plot of association results for one inference_detail row.
#'
#' Reads the inference CSV that corresponds to the given `inference_detail`
#' row (already written by `association_analysis()` into
#' `<result_folder>/Inference/`), keeps the rows of the request's `scope`
#' and `aggregation`, and writes PNG volcanoes under
#' `<result_folder>/Chart/VOLCANO/`. The y axis is the adjusted p-value
#' (`-log10`); the x axis is the estimate of the tested coefficient for the
#' regression families and, for the two-group tests, which estimate no
#' coefficient, the difference of the means (\code{t.test}) or the
#' rank-biserial correlation, 2A - 1 (\code{wilcoxon}): both are zero under
#' the null.
#'
#' The two scopes are drawn differently. At `scope = "INSTANCE"` (a
#' differential analysis) there is one plot per region class and figure, and
#' a point per instance (gene, island, probe), named
#'
#'   `<inference file name>_<AREA>_<SUBAREA>_<FIGURE>.png`
#'
#' At `scope = "SAMPLE"` (the epimutation burden) there is one plot per
#' marker, and a point per region class and figure, named
#'
#'   `<inference file name>_SAMPLE_<AGGREGATION>.png`
#'
#' (passed through `core_name_clean()` which uppercases + replaces
#' comparison operators with `_GT_` / `_LT_` / `_EQ_` etc.)
#'
#' @param inference_detail A single row of `inference_details` (data.frame
#'   or list) - the same shape consumed by `association_analysis()`. Must
#'   carry `independent_variable`, `family_test`, `covariates`,
#'   `covariates_dummy`, `transformation_y`,
#'   `areas_sql_condition`, `samples_sql_condition`.
#' @param result_folder Project results folder (e.g.
#'   `~/.../results/GSE225845`). The function reads CSVs from
#'   `<result_folder>/Inference/` and writes PNGs under
#'   `<result_folder>/Chart/VOLCANO/`.
#' @param markers Character vector of marker names to plot for this scheda
#'   (e.g. `c("SIGNAL","DELTARP","DELTARQ")` for limma_2 PROBE). If NULL,
#'   inferred from the CSVs that exist in `Inference/` matching this
#'   scheda's metadata.
#' @param alpha Significance threshold drawn as a horizontal dashed line
#'   at `-log10(alpha)`. Points with `PVALUE_ADJ <= alpha` are coloured
#'   red (significant), the rest grey (non-significant). Default 0.05.
#' @param top_n_label How many of the top-significant points (by lowest
#'   `PVALUE_ADJ`) get an `AREA_OF_TEST` text label. Default 20. Set to 0
#'   to disable labels.
#' @param width,height,units Passed to `ggplot2::ggsave()`. Default
#'   9 × 9 inches.
#' @param dpi Plot resolution. Defaults to `ssEnv$plot_resolution_ppi`
#'   (typically 600).
#' @param overwrite If FALSE (default) skip PNGs that already exist.
#' @param pvalue_column Name of the p-value column to plot on the y axis. NULL
#'   lets the function pick the adjusted column matching the inference request
#'
#' @return Invisibly, a character vector of the PNG paths written
#'   (or that would have been written, when `overwrite = FALSE` and
#'   the file already exists).
#'
#' @export
#' @examples
#' \donttest{
#' # The demo result folder ships with the package; work on a copy.
#' result_folder <- file.path(tempdir(), "volcano_example")
#' dir.create(result_folder, showWarnings = FALSE)
#' file.copy(system.file("extdata", "demo_results", package = "SEMseeker"),
#'           result_folder, recursive = TRUE)
#' result_folder <- file.path(result_folder, "demo_results")
#' request <- data.frame(independent_variable = "Sample_Group",
#'                       family_test = "t.test", transformation_y = "none",
#'                       scope = "INSTANCE", aggregation = "MEAN",
#'                       filter_p_value = FALSE)
#' association_analysis(request, result_folder = result_folder,
#'                      parallel_strategy = "sequential", markers = "DELTARP",
#'                      areas = "GENE", subareas = "WHOLE",
#'                      multiple_test_adj = "BH")
#' # association_analysis() draws the volcano already; called again, it
#' # redraws it and returns the paths.
#' assoc_volcano_plot_inference(request, result_folder = result_folder,
#'                              markers = "DELTARP", overwrite = TRUE)
#' }
assoc_volcano_plot_inference <- function(inference_detail,
                                    result_folder,
                                    markers       = NULL,
                                    pvalue_column = NULL,
                                    alpha         = 0.05,
                                    top_n_label   = 20L,
                                    width         = 9,
                                    height        = 9,
                                    units         = "in",
                                    dpi           = NULL,
                                    overwrite     = FALSE) {

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("assoc_volcano_plot_inference requires the 'ggplot2' package. Install it ",
         "with install.packages('ggplot2').")
  }
  use_ggrepel <- requireNamespace("ggrepel", quietly = TRUE)

  ssEnv <- tryCatch(core_env_get(), error = function(e) NULL)
  # Called on its own, after association_analysis() has closed its session,
  # there is no session: the inference file name could not be built and the
  # lookup fell back to scanning the folder. Open one on the result folder and
  # close it on the way out; a session the caller already holds is left alone.
  if (is.null(ssEnv) || is.null(ssEnv$result_folder)) {
    core_env_init(result_folder = result_folder)
    on.exit(core_env_close(), add = TRUE)
    ssEnv <- core_env_get()
  }
  if (is.null(dpi)) {
    dpi <- if (!is.null(ssEnv$plot_resolution_ppi))
      as.numeric(ssEnv$plot_resolution_ppi) else 600
  }
  # 2026-06-09: use SEMseeker's pastel palette (`color_palette`)
  # consistently with the rest of the package (plot_box_plot, fitted model
  # charts). `color_palette_darker` is a base-R name vector used for
  # accent strokes (e.g. trend lines); raw "red" / "blue" look harsh
  # against pastel-filled charts.
  palette_main <- if (!is.null(ssEnv$color_palette))
    ssEnv$color_palette else
    c("#b9e192", "#b3c7f7", "#f8b8d0", "#f194b8", "#ffefb6", "#cfebb6")
  palette_dark <- if (!is.null(ssEnv$color_palette_darker))
    ssEnv$color_palette_darker else c("blue", "red", "purple", "green")
  # Significant = vivid pink pastel (#f194b8, 4th); non-significant =
  # soft green pastel (#cfebb6, 6th). Threshold dashed line = soft blue
  # pastel (#b3c7f7, 2nd) so it reads as guide rather than focus.
  col_signif      <- palette_main[4]
  col_nonsignif   <- palette_main[6]
  col_threshold   <- palette_main[2]

  if (is.data.frame(inference_detail)) {
    inference_detail <- as.list(inference_detail[1L, , drop = FALSE])
  }

  # 2026-06-09: pvalue_column resolution order:
  #   1. explicit `pvalue_column` argument (caller override)
  #   2. `inference_detail$pvalue_column` (forward-compat - not yet in
  #      assoc_validate_inference_schema but accepted if user supplies)
  #   3. default `PVALUE_ADJ_ALL_<method>`, the widest family adjusted with
  #      the method the run declared (`multiple_test_adj`). It used to be
  #      `PVALUE_ADJ_ALL_FDR`, a column no run writes unless it asks for
  #      `fdr`, so the call association_analysis() makes after every marker
  #      found no column and drew nothing.
  if (is.null(pvalue_column) || !nzchar(pvalue_column)) {
    pvalue_column <- if (!is.null(inference_detail$pvalue_column) &&
                         nzchar(as.character(inference_detail$pvalue_column)))
      as.character(inference_detail$pvalue_column) else
      core_name_clean(paste0("PVALUE_ADJ_ALL_",
                                if (!is.null(ssEnv$multiple_test_adj)) ssEnv$multiple_test_adj else "q"))
  }

  iv               <- as.character(inference_detail$independent_variable)
  family_test      <- as.character(inference_detail$family_test)
  covariates       <- as.character(inference_detail$covariates)
  covariates_dummy <- as.character(inference_detail$covariates_dummy)
  transformation_y <- as.character(inference_detail$transformation_y)
  if (!nzchar(transformation_y)) transformation_y <- "none"
  areas_sql        <- as.character(inference_detail$areas_sql_condition)
  if (!util_condition_is_given(areas_sql)) areas_sql <- ""
  # The optional columns arrive as NA when the request leaves them out, and
  # as.character(NA) printed "NA" into the subtitle.
  covariates       <- covariates[!is.na(covariates)]
  covariates_dummy <- covariates_dummy[!is.na(covariates_dummy)]

  inference_folder <- file.path(result_folder, "Inference")
  chart_folder     <- io_folder_create(file.path(result_folder, "Chart"),
                                            c("VOLCANO"))

  # If markers not supplied, scan Inference/ for CSVs that match the
  # current inference_detail shape (same IV and family) and extract
  # the leading MARKER token from the file basename.
  if (is.null(markers) || length(markers) == 0L) {
    candidate_csvs <- list.files(inference_folder, pattern = "\\.csv$",
                                  full.names = FALSE)
    iv_token       <- core_name_clean(iv)
    fam_token      <- core_name_clean(family_test)
    matches        <- candidate_csvs[
      grepl(iv_token, candidate_csvs, fixed = TRUE) &
      grepl(fam_token, candidate_csvs, fixed = TRUE)
    ]
    if (length(matches) == 0L) {
      core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
                " assoc_volcano_plot_inference: no inference CSV matches IV=", iv,
                " family=", family_test, " in ", inference_folder)
      return(invisible(character(0)))
    }
    markers <- unique(vapply(matches, .assoc_volcano_marker_from_name, character(1)))
  }

  written <- character(0)

  for (marker in markers) {
    # Use canonical SEMseeker inference filename builder so the lookup
    # mirrors what `association_analysis()` wrote (handles covariates_dummy
    # split-by-"+", dummy/pca tokens, samples_sql_condition subfolder).
    csv_path <- tryCatch(
      io_file_name_inference_compose(inference_detail, marker, inference_folder,
                          file_extension = "csv"),
      error = function(e) {
        core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
                  " assoc_volcano_plot_inference: io_file_name_inference_compose failed for ",
                  marker, ": ", conditionMessage(e),
                  " - falling back to manual list.files() scan.")
        NULL
      }
    )
    # csv_basename derived from the actual path (works for both lookup
    # success above and the manual-scan path further down).
    csv_basename <- if (!is.null(csv_path))
      tools::file_path_sans_ext(basename(csv_path)) else
      paste(c(marker,
              core_name_clean(iv),
              core_name_clean(transformation_y),
              core_name_clean(family_test)), collapse = "_")

    if (is.null(csv_path) || !file.exists(csv_path)) {
      # Permissive fallback: scan Inference/ for a file starting with
      # `<MARKER>_<IV>_` and matching family. Useful when
      # the inference_detail row has changed slightly since the CSV was
      # written (e.g. additional dummy covariates added downstream).
      prefix <- core_name_clean(paste(c(marker, iv), collapse = "_"))
      fam_tok <- core_name_clean(family_test)
      candidates <- list.files(inference_folder, pattern = "\\.csv$",
                                full.names = TRUE)
      candidates <- candidates[startsWith(basename(candidates), prefix) &
                                grepl(fam_tok, basename(candidates), fixed = TRUE)]
      if (length(candidates) == 1L) {
        csv_path     <- candidates[1]
        csv_basename <- tools::file_path_sans_ext(basename(csv_path))
        core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
                  " assoc_volcano_plot_inference: matched ", basename(csv_path),
                  " for marker '", marker, "' via prefix scan.")
      } else if (length(candidates) > 1L) {
        core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
                  " assoc_volcano_plot_inference: ambiguous match for marker '",
                  marker, "' - ", length(candidates),
                  " CSVs share the prefix. Skipping.")
        next
      } else {
        core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
                  " assoc_volcano_plot_inference: no CSV for marker '", marker,
                  "' in ", inference_folder, " - skipping.")
        next
      }
    }

    df <- tryCatch(
      utils::read.csv2(csv_path, header = TRUE, stringsAsFactors = FALSE,
                        check.names = FALSE),
      error = function(e) {
        core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
                  " assoc_volcano_plot_inference: failed to read ", csv_path, ": ",
                  conditionMessage(e))
        NULL
      }
    )
    if (is.null(df) || nrow(df) == 0L) next

    needed_cols <- c("AREA", "SUBAREA", "AREA_OF_TEST", pvalue_column)
    missed <- setdiff(needed_cols, colnames(df))
    if (length(missed) > 0L) {
      core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
                " assoc_volcano_plot_inference: ", csv_path,
                " missing columns: ", paste(missed, collapse = ", "),
                " (pvalue_column='", pvalue_column, "') - skipping.")
      next
    }

    # One result file holds every request row that shares the variable, the
    # family and the transformation, whatever its scope and aggregation, so
    # the rows of the request being drawn are selected by those two
    # coordinates. Without this a burden row and a per-gene row of the same
    # family landed in the same plot.
    for (coordinate in c("scope", "aggregation")) {
      requested <- inference_detail[[coordinate]]
      result_column <- toupper(coordinate)
      if (length(requested) == 1L && !is.na(requested) && nzchar(as.character(requested)) &&
          result_column %in% colnames(df))
        df <- df[toupper(as.character(df[[result_column]])) == toupper(as.character(requested)), , drop = FALSE]
    }
    if (nrow(df) == 0L) next

    # The X axis is the first non-intercept coefficient ESTIMATE. PVALUE
    # (top-level) was set by the engine to the matching coefficient's
    # raw p-value, and PVALUE_ADJ is BH-adjusted on PVALUE. So the
    # *_ESTIMATE column with the same coefficient name as the one driving
    # PVALUE is the right X.
    estimate_col <- .assoc_volcano_pick_estimate_col(df, family_test)
    if (is.null(estimate_col)) {
      core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
                " assoc_volcano_plot_inference: ", csv_path,
                " - could not identify primary ESTIMATE column. Skipping.")
      next
    }
    x_axis_label <- if (identical(estimate_col, "RANK_BISERIAL_CORRELATION"))
      "RANK-BISERIAL CORRELATION (2A - 1)" else if (identical(estimate_col, "STATISTIC_PARAMETER"))
      "DIFFERENCE OF THE MEANS (FIRST - SECOND LEVEL)" else sprintf("ESTIMATE (%s)", estimate_col)

    df$._x      <- suppressWarnings(as.numeric(df[[estimate_col]]))
    df$._pval   <- suppressWarnings(as.numeric(df[[pvalue_column]]))
    df$._y      <- -log10(pmax(df$._pval, .Machine$double.xmin))
    df$._signif <- !is.na(df$._pval) & df$._pval <= alpha

    threshold_y <- -log10(alpha)

    # Two readings of the same plot. At SCOPE = INSTANCE (the differential
    # analysis) a point is an instance - a gene, an island, a probe - and a
    # plot holds one region class and one figure, because a hypo and a hyper
    # call of the same gene are two tests. At SCOPE = SAMPLE (the epimutation
    # burden) every row of a region class is one test whose AREA_OF_TEST is the
    # aggregation itself, so one plot per class would hold a single point:
    # the burden is drawn as one plot whose points are the (class, figure)
    # pairs, labelled with them.
    is_burden <- "SCOPE" %in% colnames(df) && all(toupper(as.character(df$SCOPE)) == "SAMPLE")
    figure_values <- if ("FIGURE" %in% colnames(df)) as.character(df$FIGURE) else rep("", nrow(df))
    df$._label <- if (is_burden) trimws(paste(df$AREA, df$SUBAREA, figure_values)) else as.character(df$AREA_OF_TEST)
    panel_keys <- if (is_burden) rep("BURDEN", nrow(df)) else paste(df$AREA, df$SUBAREA, figure_values, sep = "\r")

    for (panel_key in unique(panel_keys)) {
        sub_df <- df[panel_keys == panel_key, , drop = FALSE]
        sub_df <- sub_df[is.finite(sub_df$._x) & is.finite(sub_df$._y), ,
                          drop = FALSE]
        if (nrow(sub_df) == 0L) next
        area    <- as.character(sub_df$AREA[1])
        subarea <- as.character(sub_df$SUBAREA[1])
        figure  <- if ("FIGURE" %in% colnames(sub_df)) as.character(sub_df$FIGURE[1]) else ""
        aggregation <- if ("AGGREGATION" %in% colnames(sub_df)) as.character(sub_df$AGGREGATION[1]) else ""
        name_parts <- if (is_burden) c(csv_basename, "SAMPLE", aggregation) else c(csv_basename, area, subarea, figure)
        plot_title <- if (is_burden)
          sprintf("%s - burden (%s) - %s vs %s", marker, aggregation, iv, family_test) else
          sprintf("%s %s - %s / %s - %s vs %s", marker, figure, area, subarea, iv, family_test)

        png_basename <- core_name_clean(paste(
          name_parts[nzchar(name_parts)], collapse = "_"
        ))
        png_path <- file.path(chart_folder, paste0(png_basename, ".png"))
        if (!overwrite && file.exists(png_path)) {
          written <- c(written, png_path)
          next
        }

        p <- ggplot2::ggplot(sub_df,
                              ggplot2::aes(x = .data[["._x"]],
                                            y = .data[["._y"]],
                                            colour = .data[["._signif"]])) +
          ggplot2::geom_point(alpha = 0.6, size = 1.4) +
          ggplot2::geom_hline(yintercept = threshold_y,
                               linetype = "dashed",
                               colour = col_threshold) +
          # No effect is at zero on every x axis this function draws; the
          # axis always shows it, so the side of an effect reads at a glance.
          ggplot2::geom_vline(xintercept = 0, linetype = "dotted", colour = "grey50") +
          ggplot2::expand_limits(x = 0) +
          ggplot2::scale_colour_manual(
            values = c("FALSE" = col_nonsignif, "TRUE" = col_signif),
            labels = c("FALSE" = sprintf("%s > %.3g", pvalue_column, alpha),
                       "TRUE"  = sprintf("%s <= %.3g", pvalue_column, alpha)),
            name = NULL) +
          ggplot2::labs(
            title = util_label_format(plot_title),
            subtitle = util_label_format(sprintf(
              "areas_sql=%s | covariates=%s",
              if (nzchar(areas_sql)) areas_sql else "none",
              if (any(nzchar(c(covariates, covariates_dummy))))
                paste(c(covariates, covariates_dummy)[nzchar(c(covariates, covariates_dummy))],
                      collapse = " + ") else "none")),
            x = util_label_format(x_axis_label),
            y = util_label_format(sprintf("-log10(%s)", pvalue_column))
          ) +
          ggplot2::theme_bw() +
          ggplot2::theme(legend.position = "bottom")

        if (top_n_label > 0L) {
          n_pick <- min(top_n_label, sum(sub_df$._signif, na.rm = TRUE))
          if (n_pick > 0L) {
            top_idx <- order(sub_df$._pval, na.last = NA)[seq_len(n_pick)]
            top_df  <- sub_df[top_idx, , drop = FALSE]
            if (use_ggrepel) {
              p <- p + ggrepel::geom_text_repel(
                data = top_df,
                ggplot2::aes(label = .data[["._label"]]),
                size = 2.7, max.overlaps = top_n_label, show.legend = FALSE)
            } else {
              p <- p + ggplot2::geom_text(
                data = top_df,
                ggplot2::aes(label = .data[["._label"]]),
                size = 2.7, vjust = -0.5, show.legend = FALSE)
            }
          }
        }

        tryCatch(
          ggplot2::ggsave(filename = png_path, plot = p,
                          width = width, height = height,
                          units = units, dpi = dpi),
          error = function(e) {
            core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
                      " assoc_volcano_plot_inference: ggsave failed for ", png_path,
                      ": ", conditionMessage(e))
          }
        )
        written <- c(written, png_path)
    }
  }

  core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
            " assoc_volcano_plot_inference: wrote ", length(written),
            " PNG(s) under ", chart_folder)
  invisible(written)
}

# Pick the column to use as X for the volcano. Strategy:
#   1. Look for the coefficient that drove the top-level PVALUE column
#      (engines set PVALUE = first non-intercept coef p-value, the same
#      coefficient owns *_ESTIMATE which is the natural X).
#   2. If not directly inferable, take the first *_ESTIMATE column whose
#      *_PVALUE column equals PVALUE row-by-row (modulo rounding).
#   3. Fall back to the first non-INTERCEPT *_ESTIMATE column found.
#   4. With no coefficient at all - the two-group tests, which estimate no
#      slope - use a signed effect that is 0 under the null, which is what the
#      x axis of a volcano needs: for t.test the difference of the two means,
#      which that family stores in STATISTIC_PARAMETER (assoc_test_model()),
#      and for wilcoxon the rank-biserial correlation, 2A - 1, in [-1, 1].
#      STATISTIC_PARAMETER is read for t.test only, because other families
#      store other statistics there. EFFECT_SIZE_ESTIMATE is never used
#      although its name matches: it is Vargha-Delaney A, centred on 0.5, so
#      the no-effect line would not be at zero. These files carried no
#      coefficient, and the volcano skipped them.
#
# `family_test` is the family of the request, which decides what
# STATISTIC_PARAMETER means; NULL when unknown.
.assoc_volcano_pick_estimate_col <- function(df, family_test = NULL) {
  group_test_effect <- NULL
  if (identical(as.character(family_test), "t.test") && "STATISTIC_PARAMETER" %in% colnames(df))
    group_test_effect <- "STATISTIC_PARAMETER"
  else if ("RANK_BISERIAL_CORRELATION" %in% colnames(df))
    group_test_effect <- "RANK_BISERIAL_CORRELATION"
  est_cols <- grep("_ESTIMATE$", colnames(df), value = TRUE)
  est_cols <- est_cols[!grepl("^INTERCEPT|_INTERCEPT_|^EFFECT_SIZE_ESTIMATE$", est_cols)]
  if (length(est_cols) == 0L) return(group_test_effect)
  if (!"PVALUE" %in% colnames(df)) return(est_cols[1])

  for (ec in est_cols) {
    pc <- sub("_ESTIMATE$", "_PVALUE", ec)
    if (pc %in% colnames(df)) {
      a <- suppressWarnings(as.numeric(df[[pc]]))
      b <- suppressWarnings(as.numeric(df[["PVALUE"]]))
      ok <- !is.na(a) & !is.na(b)
      if (any(ok) && all(abs(a[ok] - b[ok]) < 1e-8, na.rm = TRUE)) {
        return(ec)
      }
    }
  }
  est_cols[1]
}
