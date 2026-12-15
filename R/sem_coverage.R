#' @param observed_probes character. Probe identifiers present in the input.
#' @param keys data.frame of AREA / SUBAREA (optionally COMBINED) to report on.
#'   Defaults to the areas selected for the run. The mandatory coverage gate passes the FULL
#'   annotation set here: `areas` defaults to POSITION only
#'   (in util_keys_create()) and this function skips POSITION and PROBE, so on
#'   a default run the session keys are empty and no chart was ever produced.
#'   The coverage picture must not depend on which areas the run analyses.
#' @keywords internal
#' @noRd
sem_coverage_analyze <- function(observed_probes, keys = NULL)
{
  # probe_features <- PROBES_CHR_CHR
  # area <- c("CHR")
  # probes_prefix <- "PROBES_CHR_"
  ssEnv <- core_env_get()
  core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"), " Started Coverage analysis.")
  if (is.null(keys))
    keys <- ssEnv$keys_areas_subareas
  if (!is.null(keys) && nrow(keys) > 0 && !("COMBINED" %in% colnames(keys)))
    keys$COMBINED <- apply(keys[, c("AREA", "SUBAREA")], 1, function(x)
      core_name_clean(gsub(" ", "", paste0(x[x != ""], collapse = "_"))))
  keys <- keys[keys$AREA != "POSITION",]
  keys <- keys[keys$AREA != "PROBE",]
  if(plyr::empty(keys))
  {
    core_log_event_write("ERROR: ", format(Sys.time(), "%a %b %d %X %Y"), " No keys found for coverage analysis.")
    return()
  }
  # local accumulators. The previous exists()-based logic resolved
  # through globalenv(), so an object of the same name left in an interactive
  # session changed the result - same defect class fixed in
  # sem_study_summary_total_get() by the fix for empty per-sample burden columns. Now that coverage runs on EVERY SEM
  # analysis this function must be deterministic.
  cov_result <- NULL
  tot_result <- NULL

  for ( k in seq_len(nrow(keys)))
  {
    # k <- 16
    subarea <- as.character(keys[k,"SUBAREA"])
    area <-  as.character(keys[k,"AREA"])
    area_subarea <- as.character(keys[k,"COMBINED"])

    if(!grepl("_",area_subarea))
      area_subarea <- paste(area_subarea,"_","WHOLE",sep="")

    # core_log_event_write(area,"\n")
    covered_count <- NULL

    probe_features <- anno_probe_features_get(area_subarea)
    if(plyr::empty(probe_features) | nrow(probe_features)==0)
      next

    total_count <- stats::aggregate(probe_features$PROBE, list(probe_features[, area_subarea]), FUN=length)
    colnames(total_count) <- c(as.character(area_subarea),"COUNT_TOTAL")

    probe_filtered <- probe_features[ probe_features$PROBE %in% observed_probes,]
    # if no probe is covered
    if (nrow(probe_filtered)>0)
    {
      covered_count <- stats::aggregate(probe_filtered$PROBE,list(probe_filtered[,area_subarea]), FUN=length)
      colnames(covered_count) <- c(as.character(area_subarea),"COUNT_COVERED")
      coverage <- merge(total_count, covered_count, by=area_subarea, all.x = TRUE)
    }
    else
    {
      coverage <- total_count
      if(nrow(total_count)>0)
        coverage$COUNT_COVERED <- 0
      # coverage <- merge(total_count, covered_count, by=area_subarea, all.x = TRUE)
    }

    coverage[is.na(coverage)] <- 0
    if(nrow(coverage)<2)
      next

    coverage <- coverage[ !is.na(coverage[,area_subarea]),]
    coverage <- coverage[ coverage[,area_subarea]!="",]

    coverage$PERC <- plyr::round_any(100 * as.numeric(coverage$COUNT_COVERED) / coverage$COUNT_TOTAL, 5)
    cov_stat <- stats::aggregate(coverage$PERC, list(coverage$PERC), FUN=length)
    colnames(cov_stat) <- c("COV_PERC","COUNT")

    cov_stat$AREA <- area
    cov_stat$SUBAREA <- subarea
    if(!is.null(cov_result))
      cov_result <- rbind(cov_result, cov_stat)
    else
      cov_result <- cov_stat

    colnames(total_count) <- c("AREA","COUNT_TOTAL")
    total_count$AREA <- area
    total_count$SUBAREA <- subarea

    if(!is.null(tot_result))
      tot_result <- rbind(total_count, tot_result)
    else
      tot_result <- total_count

  }

  # No area produced a usable table (e.g. tech without Illumina annotation):
  # nothing to plot. Previously this line dereferenced a possibly non-existent
  # tot_result and raised "object 'tot_result' not found".
  if(is.null(tot_result) || nrow(tot_result)<1 || is.null(cov_result))
    return()

  chartFolder <- io_folder_create(ssEnv$result_folderChart,"COVERAGE")
  filename  <-  io_file_path_build(chartFolder,c("EACH_AREA_COVERAGE_ANALYSIS"),ssEnv$plot_format)

  temp_cov_result <- subset(cov_result,cov_result$SUBAREA !="WHOLE")
  if(nrow(temp_cov_result)>2)
  {
    number_areas <- stats::aggregate(temp_cov_result$COUNT, list(temp_cov_result$AREA,temp_cov_result$SUBAREA), FUN=sum)
    colnames(number_areas) <- c("AREA","SUBAREA","TOTAL_AREAS")
    temp_cov_result <- merge(temp_cov_result, number_areas, by=c("AREA","SUBAREA"), all.x = TRUE)
    temp_cov_result$GENOMIC_AREA <- paste(temp_cov_result$AREA, temp_cov_result$SUBAREA, sep=" ")
    temp_cov_result$AREA_PERC <- round(100* temp_cov_result$COUNT / temp_cov_result$TOTAL_AREAS,2)

    ggp <- ggplot2::ggplot(temp_cov_result, ggplot2::aes(.data$GENOMIC_AREA, .data$COV_PERC)) +    # Create default ggplot2 heatmap
      ggplot2::geom_tile(ggplot2::aes(fill = .data$AREA_PERC)) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust=1)) +
      ggplot2::geom_text(ggplot2::aes(label = .data$AREA_PERC), size = 3) +
      ggplot2::scale_fill_gradient(low = "white", high = "#1b98e0") +
      ggplot2::labs(x = "Genomic Area", y = " Percentage of covered Probes") +
      ggplot2::labs(fill  = "Percentage\nover\neach\narea") +
      ggplot2::scale_y_continuous(breaks = seq(0,100, by=5))

    invisible
    (
      ggplot2::ggsave(
        filename,
        plot = ggp,
        # scale = 1,
        # width = 1240,
        # height = 1240,
        # units = c("px"),
        dpi = as.numeric(ssEnv$plot_resolution_ppi)
      )
    )
  }

  temp_cov_result <- subset(cov_result, cov_result$SUBAREA !="WHOLE" & cov_result$SUBAREA !="CHR" & cov_result$SUBAREA !="PROBE" & cov_result$AREA != "PROBE")
  if(nrow(temp_cov_result>2))
  {
    total_areas <- sum(number_areas$TOTAL_AREAS)
    temp_cov_result$GENOMIC_AREA <- paste(temp_cov_result$AREA, temp_cov_result$SUBAREA, sep=" ")
    temp_cov_result$AREA_PERC <- round(100* temp_cov_result$COUNT / total_areas,2)
    filename  <-  io_file_path_build(chartFolder,c("WHOLE_GENOME_COVERAGE_ANALYSIS"),ssEnv$plot_format)
    # temp_cov_result$COV_PERC <- sprintf('%02d', str_pad(temp_cov_result$COV_PERC, 3, pad = "0"))
    temp_cov_result$COV_PERC <- sprintf('%03d', temp_cov_result$COV_PERC)
    temp_cov_result$AREA_PERC <-  round(temp_cov_result$AREA_PERC,2)
    h_total <- temp_cov_result %>%
      dplyr::group_by(.data$GENOMIC_AREA) %>%
      dplyr::summarise(AREA_PERC = sum(.data$AREA_PERC)) %>%
      dplyr::mutate(COV_PERC = 'Total')
    v_total <- temp_cov_result %>%
      dplyr::group_by(.data$COV_PERC) %>%
      dplyr::summarise(AREA_PERC = sum(.data$AREA_PERC)) %>%
      dplyr::mutate(GENOMIC_AREA = 'Total')

    ggp <- ggplot2::ggplot(data = temp_cov_result, ggplot2::aes( x =.data$GENOMIC_AREA, y=.data$COV_PERC )) +    # Create default ggplot2 heatmap
      ggplot2::geom_tile(ggplot2::aes(fill = .data$AREA_PERC)) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust=1)) +
      ggplot2::geom_text(ggplot2::aes(label = .data$AREA_PERC), size = 3) +
      ggplot2::scale_fill_gradient(low = "white", high = "#1b98e0") +
      ggplot2::labs(x = "Genomic Area", y = " Percentage of covered Probes") +
      ggplot2::labs(fill  = "Percentage\nover\nwhole\ngenome", color="% Covered\narea\nover\nstudied") +
      ggplot2::geom_point(data = h_total, ggplot2::aes(color = .data$AREA_PERC), size = 8, shape = 19) +
      ggplot2::geom_point(data = v_total, ggplot2::aes(color = .data$AREA_PERC), size = 8, shape = 19) +
      ggplot2::scale_color_gradient2(low = "white",high = "grey",midpoint = 0) +
      ggplot2::geom_text(data = h_total, size = 3, ggplot2::aes(label = .data$AREA_PERC)) +
      ggplot2::geom_text(data = v_total, size = 3, ggplot2::aes(label = .data$AREA_PERC))

    invisible(
      ggplot2::ggsave(
        filename,
        plot = ggp,
        # scale = 1,
        # width = 1240,
        # height = 1240,
        # units = c("px"),
        dpi = as.numeric(ssEnv$plot_resolution_ppi)
      )
    )

  }

  #show total count of probe_features per area
  # temp_cov_result <- subset(cov_result, SUBAREA !="WHOLE" & SUBAREA !="CHR" & SUBAREA !="PROBE")
  # temp_cov_result$GENOMIC_AREA <- paste(temp_cov_result$AREA, temp_cov_result$SUBAREA, sep=" ")
  # temp_cov_result$AREA_PERC <- round(100* temp_cov_result$COUNT / total_areas,2)
  # filename = paste0( chartFolder,"/","WHOLE_GENOME_COVERAGE_ANALYSIS_ABSOLUTE_COUNT.png",sep="")
  # h_total <- temp_cov_result %>%
  #   dplyr::group_by(.data$GENOMIC_AREA) %>%
  #   dplyr::summarise(AREA_COUNT = sum(.data$COUNT_COVERED)) %>%
  #   dplyr::mutate(COUNT_TOTAL = 'Total')
  # v_total <- temp_cov_result %>%
  #   dplyr::group_by(.data$COV_PERC) %>%
  #   dplyr::summarise(AREA_COUNT = sum(.data$COUNT_COVERED)) %>%
  #   dplyr::mutate(GENOMIC_AREA = 'Total')
  #
  # ggp <- ggplot2::ggplot(data = temp_cov_result, ggplot2::aes( x =.data$GENOMIC_AREA, y=.data$COUNT_COVERED )) +    # Create default ggplot2 heatmap
  #   ggplot2::geom_tile(ggplot2::aes(fill = .data$AREA_COUNT)) +
  #   ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust=1)) +
  #   ggplot2::geom_text(ggplot2::aes(label = .data$AREA_COUNT), size=3) +
  #   ggplot2::scale_fill_gradient(low = "white", high = "#1b98e0") +
  #   ggplot2::labs(x = "Genomic Area", y = " Absolute count of covered Probes") +
  #   ggplot2::labs(fill  = "Absolute Count\nover\nwhole\ngenome", color="% Absolute Count \narea\nover\nstudied") +
  #   ggplot2::geom_point(data = h_total, ggplot2::aes(color = .data$AREA_COUNT), size = 10, shape = 19) +
  #   ggplot2::geom_point(data = v_total, ggplot2::aes(color = .data$AREA_COUNT), size = 10, shape = 19) +
  #   ggplot2::scale_color_gradient2(low = "white",high = "grey",midpoint = 0) +
  #   ggplot2::geom_text(data = h_total, size = 3, ggplot2::aes(label = .data$AREA_COUNT)) +
  #   ggplot2::geom_text(data = v_total, size = 3, ggplot2::aes(label = .data$AREA_COUNT))
  #
  # ggplot2::ggsave(
  #   filename,
  #   plot = ggp,
  #   scale = 1,
  #   width = 1240,
  #   height = 1240,
  #   units = c("px"),
  #   dpi = as.numeric(ssEnv$plot_resolution_ppi)
  # )
  core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"), " Coverage analysis executed." )

  # cov_result <- reshape2::dcast(data = cov_result, AREA + SUBAREA ~ COV_PERC, value.var = "COUNT", sum)
  # number_areas <- rowSums(cov_result[,3:ncol(cov_result)])
  # cov_result[,3:ncol(cov_result)] <- round(100*cov_result[,3:ncol(cov_result)]/number_areas,0)
  # chartFolder <- io_folder_create(ssEnv$result_folderChart,"COVERAGE")
  # tt <- as.data.frame(cov_result[,3:ncol(cov_result)])
  # rownames(tt) <- paste(cov_result$AREA,cov_result$SUBAREA, sep=" ")
  # colors <- grDevices::hsv(0.560, seq(0,1,length.out = 100) , 1)
  # if (!plyr::empty(tt))
  #   if(nrow(tt) > 2 & ncol(tt) > 2)
  #   {
  #     filename = paste0( chartFolder,"/","COVERAGE_ANALYSIS.png",sep="")
  #     grDevices::png(file= filename, width=1240, height = 1240, pointsize = 15, res = ssEnv$plot_resolution)
  #     stats::heatmap(
  #       x =  as.matrix(tt),
  #       col = colors,
  #       scale = "column",
  #       Colv = NA,
  #       Rowv = NA,
  #       # RowSideColors = as.vector( as.character(cov_result$COV_PERC)),
  #       margins = c(15, 15),
  #       main = "Coverage analysis of probe_features for each genomic area"
  #     )
  #     graphics::legend(x="right", legend=c("min 0%", "mean 50%", "max 100%"), fill=colors[c(1,50,100)])
  #     grDevices::dev.off()
  #   }
  #
  #
  # tot_result <- subset(tot_result, SUBAREA!="CHR" & SUBAREA != "WHOLE")
  # # tot_result <- aggregate(tot_result$SUBAREA, list(tot_result$COUNT_TOTAL), FUN=length)
  # tot_result <- reshape2::dcast(data = tot_result, AREA + SUBAREA ~ COUNT_TOTAL, value.var = "COUNT_TOTAL", length)
  core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"), " Completed Coverage analysis.")

  return(cov_result)
}

#' Mandatory coverage check run before every SEM analysis (internal)
#'
#' Coverage used to be an opt-in report: any pipeline path could go
#' straight to the SEM rebuild on signal data that has little or no overlap
#' with the reference annotation (Nanopore input against an Illumina manifest,
#' a batch with a probe mismatch, the wrong genome build). The run then
#' produced thresholds computed on a handful of probes and every downstream
#' number was quietly wrong.
#'
#' This gate always runs, in this order:
#' \enumerate{
#'   \item the coverage charts (\code{\link{sem_coverage_analyze}}) are
#'     generated on EVERY run, whatever the verdict - they are the artefact the
#'     analyst reads to understand what was covered;
#'   \item a global coverage percentage (input positions found in the reference
#'     annotation) is logged as a BANNER and written to a JSON sidecar for
#'     later audit;
#'   \item the run STOPS when coverage is below \code{coverage_minimum}
#'     (default 80\%), naming the numbers involved.
#' }
#'
#' Coordinate-based technologies (WGBS / long reads) derive their annotation
#' from the positions themselves, so the overlap is 100\% by construction and
#' the threshold is not applied; the charts are still attempted and the JSON
#' sidecar still written, with \code{gate = "skipped"}.
#'
#' @param observed_probes character. Probe / position identifiers of the input.
#' @param tech character. Technology label; defaults to the session value.
#'
#' @return Invisibly the list of coverage metrics.
#' @keywords internal
#' @noRd
sem_coverage_gate_check <- function(observed_probes, tech = NULL) {

  ssEnv <- core_env_get()
  if (is.null(tech)) tech <- ssEnv$tech
  tech <- if (is.null(tech)) "" else as.character(tech)

  observed_probes <- unique(as.character(observed_probes))
  n_input <- length(observed_probes)

  minimum <- suppressWarnings(as.numeric(ssEnv$coverage_minimum))
  if (length(minimum) != 1L || is.na(minimum)) minimum <- 80

  # ---- (1) charts ALWAYS, whatever the verdict -----------------------------
  # A plotting failure must never take down a SEM run: log it and carry on to
  # the numeric gate, which is the part that protects the results.
  # Report on the FULL annotation set, not on ssEnv$keys_areas_subareas: the
  # latter is filtered down to the areas the run analyses (POSITION only by
  # default), which would leave the charts empty on a default run.
  keys_all <- ssEnv$default$keys_areas_subareas_default
  tryCatch(
    sem_coverage_analyze(observed_probes, keys = keys_all),
    error = function(e)
      core_log_event_write("ERROR: ", format(Sys.time(), "%a %b %d %X %Y"),
                " Coverage charts could not be generated: ",
                conditionMessage(e))
  )

  # ---- (2) global coverage -------------------------------------------------
  coord_tech <- tech %in% c("WGBS", "LONGREAD")
  n_covered <- NA_integer_
  pct <- NA_real_
  verdict <- "skipped"

  if (coord_tech) {
    core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
              " Coverage gate not applicable to tech '", tech,
              "': positions carry their own coordinates, overlap is 100% by construction.")
    n_covered <- n_input
    pct <- 100
  } else {
    reference <- tryCatch(anno_probe_features_get("PROBE"),
                          error = function(e) NULL)
    if (is.null(reference) || nrow(reference) == 0) {
      core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
                " Coverage gate could not load the probe annotation for tech '",
                tech, "' / build '", ssEnv$genome_build,
                "': the gate is not enforced for this run.")
    } else {
      n_covered <- sum(observed_probes %in% as.character(reference$PROBE))
      pct <- if (n_input > 0) 100 * n_covered / n_input else 0
      verdict <- if (pct >= minimum) "pass" else "fail"
    }
  }

  metrics <- list(
    tech             = tech,
    genome_build     = if (is.null(ssEnv$genome_build)) NA_character_ else ssEnv$genome_build,
    input_positions  = n_input,
    covered_positions = n_covered,
    coverage_percent = if (is.na(pct)) NA_real_ else round(pct, 2),
    coverage_minimum = minimum,
    gate             = verdict
  )

  core_log_event_write("BANNER: ", format(Sys.time(), "%a %b %d %X %Y"),
            " Coverage - input_positions=", n_input,
            " | covered_by_reference=", n_covered,
            " | coverage=", if (is.na(pct)) "NA" else paste0(round(pct, 2), "%"),
            " | minimum=", minimum, "%",
            " | gate=", verdict)

  # ---- (3) JSON sidecar for later audit ------------------------------------
  tryCatch({
    sidecar <- io_file_path_build(ssEnv$result_folderData, "coverage_gate", "json")
    writeLines(jsonlite::toJSON(metrics, auto_unbox = TRUE, pretty = TRUE), sidecar)
  }, error = function(e)
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
              " Coverage sidecar not written: ", conditionMessage(e)))

  # ---- (4) verdict ---------------------------------------------------------
  if (identical(verdict, "fail")) {
    msg <- paste0(
      "Coverage gate failed: only ", n_covered, " of ", n_input,
      " input positions (", round(pct, 2), "%) are present in the reference ",
      "annotation for tech '", tech, "' / genome_build '", ssEnv$genome_build,
      "', below the required ", minimum, "%. This usually means the input does ",
      "not match the declared technology or genome build. Fix the input, or ",
      "lower the threshold explicitly with coverage_minimum = <value> if a ",
      "partial overlap is expected (e.g. a deliberate cross-technology run)."
    )
    core_log_event_write("ERROR: ", format(Sys.time(), "%a %b %d %X %Y"), " ", msg)
    stop(msg)
  }

  invisible(metrics)
}

#' @title Probe coverage analysis report
#' @description Generate a coverage analysis report for Illumina methylation
#'   array data, summarising probe representation across genomic regions.
#'   WGBS data are not supported and will cause the function to stop with an
#'   informative error.
#' @param signal_data character. Path to the signal parquet file under
#'   \code{Data/Pivots/SIGNAL/}, or a data.frame already loaded into memory.
#'   The file is named \code{SIGNAL_<FIGURE>_PROBE_WHOLE_<GENOME_BUILD>.parquet},
#'   where \code{FIGURE} is the scale the run was written on - \code{BETA} for a
#'   proportion bounded in [0,1], \code{MVALUE} for the logit-transformed one.
#' @param result_folder character. Path to the SEMseeker result folder.
#' @param maxResources numeric. Maximum percentage of CPU cores to use
#'   (default 90).
#' @param parallel_strategy character. Parallelisation backend passed to
#'   \code{future} (default \code{"multisession"}).
#'   Asking for \code{"multicore"} is accepted and converted to
#'   \code{"multisession"}: it means fork(), which is unsafe with this
#'   package's native thread pool on every platform that offers it, and
#'   absent on Windows. The conversion is logged.
#' @param ... Additional named arguments passed to \code{core_env_init()}.
#' @return Invisibly \code{NULL}. Coverage tables and charts are written to
#'   the result folder.
#' @examples
#' result_dir <- tempdir()
#' \dontrun{
#' # BETA is the scale this particular run was written on; a run on the
#' # logit scale produces SIGNAL_MVALUE_PROBE_WHOLE_HG19.parquet instead.
#' sem_coverage_report_write(
#'   signal_data   = file.path(tempdir(), "semseeker_results", "Data", "Pivots", "SIGNAL", "SIGNAL_BETA_PROBE_WHOLE_HG19.parquet"),
#'   result_folder = file.path(tempdir(), "semseeker_results")
#' )
#' }
#' @keywords internal
#' @noRd
sem_coverage_report_write <- function (signal_data, result_folder, maxResources = 90, parallel_strategy  = "multisession", ...)
{

  ssEnv <- core_env_init( result_folder =  result_folder, maxResources =  maxResources, ...)
  # signal_data_path <- io_file_name_pivot_parquet_compose("SIGNAL", io_signal_figure_get(),"PROBE","WHOLE")
  # if (!file.exists(signal_data_path))
  # {
  #   core_log_event_write("ERROR:  ", format(Sys.time(), "%a %b %d %X %Y"), " Signal data is missing")
  #   core_env_close()
  #   stop()
  # }
  signal_data <- io_source_data_get(signal_data)
  ssEnv <- core_meth_tech_get(signal_data)
  if (ssEnv$tech=="WGBS")
  {
    core_log_event_write("ERROR:  ", format(Sys.time(), "%a %b %d %X %Y"), " WGBS data is not supported for coverage analysis")
    core_env_close()
    stop()
  }
  sem_coverage_analyze(signal_data$AREA)
  core_env_close()
}
