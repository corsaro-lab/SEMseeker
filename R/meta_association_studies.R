#' Cross-study meta-analysis of association results
#'
#' Pools the association results of several studies: for each region class
#' (marker, figure, area, subarea) and each instance within it, it combines the
#' per-study effect sizes and their standard errors and reports fixed-effect and
#' random-effect estimates with heterogeneity statistics.
#'
#' @section Not implemented:
#' This function refuses every call. It is exported and named because its
#' contract is settled, but its body was never executed once: the step that
#' reads the per-study results was missing, so every call died on an unbound
#' variable before reaching the model. Rather than leave a function that fails
#' on a missing object, or guess a body that cannot be run, it refuses at the
#' door and says so.
#'
#' The contract it will honour, so that a caller can be written against it:
#'
#' \itemize{
#'   \item \code{studies} is a vector of paths, one per study. The label of a
#'     study is the element's name when it has one, otherwise the final
#'     component of its path. Studies are therefore not required to sit under a
#'     common parent, and there is no second argument that can disagree with the
#'     first. Two studies whose paths end in the same component are refused:
#'     they would become one label and merge silently.
#'   \item \code{result_folder} is where the meta-analysis writes. It is the
#'     opposite direction from the study paths, which are read.
#'   \item the space of the meta-analysis is the \strong{strict intersection} of
#'     the region classes the studies have in common, read from each study's own
#'     session and with no filter applied. Classes left out of the intersection
#'     are reported, with how many and which studies lacked them.
#'   \item \code{markers}, \code{figures}, \code{areas} and \code{subareas} are
#'     the caller's selection, checked against that space one coordinate at a
#'     time: a value no study measured is refused and named. The classes
#'     analysed are the selection intersected with the space, and the number of
#'     combinations that fell outside is reported. The selection is deliberately
#'     not passed on to the per-study sessions: filtering them first would
#'     compute the intersection over the narrowed space, and a class missing
#'     from one study would vanish from the space instead of falling outside it.
#'   \item estimates are pooled within one region class at a time. Combining
#'     across markers or areas would average effects that are not the same
#'     effect and return something with the shape of a meta-analysis.
#' }
#'
#' @param studies Character vector of study result paths, optionally named. The
#'   name, or else the final path component, labels the study.
#' @param result_folder Directory the meta-analysis writes to.
#' @param inference_detail One row of the inference specification, identifying
#'   the request whose per-study results are pooled.
#' @param markers,figures,areas,subareas Optional selection within the space of
#'   the meta-analysis. \code{NULL} takes the whole space.
#' @param statistic_parameter Name of the effect-size column to pool.
#' @param pvalue_column Name of the adjusted p-value column carried alongside.
#' @param alpha Significance threshold passed to the per-study readers.
#' @param adjustment_method Multiple-testing correction passed to the per-study
#'   readers.
#' @param ... Passed to the per-study session setup.
#'
#' @return Nothing: the call stops. When implemented, one row per region class
#'   and instance with the pooled estimate, its confidence intervals, the
#'   p-values and the heterogeneity statistics, plus the coordinates that
#'   identify the class the row came from.
#'
#' @keywords internal
#' @noRd
#' @examples
#' # This function refuses every call; see the "Not implemented" section for the
#' # contract it will honour.
#' invisible(NULL)
meta_association_studies_pool <- function(studies, result_folder, inference_detail,
  markers = NULL, figures = NULL, areas = NULL, subareas = NULL,
  statistic_parameter = "BETA", pvalue_column = "PVALUE_ADJ_ALL_BH",
  alpha = 0.05, adjustment_method = "BH", ...)
{
  stop("meta_association_studies_pool() is not implemented. Its previous body ",
       "never read the per-study results, so it could not run; it was removed ",
       "rather than left to fail on a missing object. See ?meta_association_studies_pool ",
       "for the contract it will honour.")
}

#' Compare association results across studies
#'
#' Reads the inference results of several studies from a shared result folder,
#' joins them on the area taxonomy (marker, figure, area, subarea) and reports,
#' per area, which studies called it significant. The aggregated table and one
#' table per marker are written as CSV under the inference folder; the function
#' is called for those files and returns nothing.
#'
#' @param inference_detail One row of the inference specification identifying
#'   the request whose results are compared. If more than one row is passed the
#'   first supplies the run-level parameters.
#' @param studies Character vector of study names to compare. Each must have
#'   its results already present under \code{result_folder}.
#' @param alpha Significance threshold applied to \code{pvalue_column}.
#' @param adjust_per_area Adjust p-values within each area separately.
#' @param adjust_globally Adjust p-values across the whole result set.
#' @param pvalue_column Name of the p-value column to test against
#'   \code{alpha}. Defaults to the all-scope BH-adjusted column.
#' @param statistic_parameter Name of the effect-size column carried into the
#'   comparison table alongside the p-value.
#' @param adjustment_method Multiple-testing correction passed to
#'   \code{stats::p.adjust()}.
#' @param result_folder Folder holding the studies' results and receiving the
#'   comparison output.
#' @param ... Passed through to the session setup.
#'
#' @return Called for its side effect: CSV files written under the inference
#'   folder. Returns \code{NULL} invisibly, and early if no results are found.
# compare inference associations of different studies
#' @examples
#' # The overlap is computed across studies that were analysed with the same
#' # inference detail, so the detail is the argument that says which question
#' # the studies answered:
#' inference_detail <- data.frame(
#'   independent_variable = "Sample_Group",
#'   family_test          = "wilcoxon",
#'   transformation_y     = "none",
#'   aggregation          = "MEAN",
#'   scope                = "INSTANCE"
#' )
#' \dontrun{
#' meta_association_studies_compare(
#'   inference_detail    = inference_detail,
#'   studies             = c("STUDY_A", "STUDY_B"),
#'   statistic_parameter = "PVALUE",
#'   result_folder       = tempdir()
#' )
#' }
#' @keywords internal
#' @noRd
meta_association_studies_compare <- function(inference_detail, studies,alpha = 0.05, adjust_per_area = FALSE,
  adjust_globally = FALSE,pvalue_column="PVALUE_ADJ_ALL_BH",statistic_parameter, adjustment_method = "BH",
  result_folder, ...)
{

  pvalue_column <- core_name_clean(pvalue_column)
  # this used to keep the "depth 3" row, i.e. the per-area one. The rows
  # are joined on the taxonomy below, so which detail supplies the run-level
  # parameters is no longer a question about depth: take the first.
  if (nrow(inference_detail) > 1)
    inference_detail <- inference_detail[1, ]

  if (nrow(inference_detail) ==0)
  {
    core_log_event_write("ERROR: ",format(Sys.time(), "%a %b %d %X %Y")," No inference details found!")
    return(NULL)
  }

  ssEnv <- core_env_init( result_folder =  result_folder, start_fresh = FALSE, ...)
  cross_study_env <- ssEnv

  core_log_event_write("BANNER: ", format(Sys.time(), "%a %b %d %X %Y"), " SEMseeker will perform the cross study association analysys for projects \n ", paste0(studies$STUDY, collapse = ", "))

  color_palette <- ssEnv$color_palette
  localKeys <- unique(ssEnv$keys_areas_subareas_markers_figures[,c("MARKER","AREA")])


  aggregated_study_results <- data.frame()
  for (a in seq_len(nrow(localKeys)))
  {
    MARKER <- localKeys[a, "MARKER"]
    AREA <- localKeys[a, "AREA"]
    # for each study in studies
    for (s in seq_len(nrow(studies)))
    {
      # get the inference details for the study
      result_folder_study <- studies[s,"RESULT_FOLDER"]
      ssEnv <- core_env_init( result_folder =  result_folder_study, start_fresh = FALSE,alpha=alpha, ...)
      temp_res <- assoc_result_read(inference_detail = inference_detail, marker = MARKER,
        area = AREA, scope = "INSTANCE",
        pvalue_column= pvalue_column,
        adjustment_method = adjustment_method, significance = NULL)
      if(nrow(temp_res) != 0)
        temp_res$STUDY <- studies[s,"STUDY"]
      aggregated_study_results <- plyr::rbind.fill(aggregated_study_results, temp_res)
    }
  }

  # change STUDY column to take int account the direction of the statistic
  # aggregated_study_results$STUDY <- as.character(paste0(aggregated_study_results$STUDY,"_", ifelse((aggregated_study_results[,statistic_parameter] > 0),"INCR","DECR") ))
  core_env_update(cross_study_env)
  ssEnv <- core_env_get(result_folder)

  core_log_event_write("INFO: ",format(Sys.time(), "%a %b %d %X %Y")," inference files aggregated!")
  # filename <- io_file_name_inference_compose( inference_detail, "AGGREGATED",ssEnv$result_folderInference,file_extension = "csv",suffix = "", prefix = "")
  # write.csv2(aggregated_study_results, filename, row.names = F)
  # create a file with max of pvalue column for the cross study and mean of statistic parameter
  if(nrow(aggregated_study_results)>0)
    # write a file for each marker
    for (m in unique(aggregated_study_results$MARKER))
    {
      tt <- aggregated_study_results[aggregated_study_results$MARKER == m, ]
      # the per-instance artefacts, said by the taxonomy instead of by a depth number
      tt <- tt[tt$SCOPE == "INSTANCE", ]

      tt$KEY <- paste0(tt$AREA,"_",tt$SUBAREA,"_",tt$MARKER,"_",tt$FIGURE,"_",tt$AREA_OF_TEST)
      SPLIT <- split(tt$KEY, tt$STUDY)
      # get the common keys
      common_keys <- Reduce(intersect, SPLIT)
      # get the common keys
      tt <- tt[tt$KEY %in% common_keys, ]
      # remove KEY column
      tt$KEY <- NULL

      if(statistic_parameter!="")
      {
        tt <- tt[,c("MARKER","FIGURE","SCOPE","AREA","SUBAREA","AGGREGATION","AREA_OF_TEST",statistic_parameter, pvalue_column)]
        # get only the taxonomy key + AREA_OF_TEST common to STUDY
        tt <- tt %>%
          dplyr::group_by(.data$AREA, .data$SUBAREA, .data$MARKER, .data$FIGURE, .data$SCOPE, .data$AGGREGATION, .data$AREA_OF_TEST) %>%
          dplyr::summarise(
            alpha = max(get(pvalue_column), na.rm = TRUE),
            statistic_parameter = mean(get(statistic_parameter), na.rm = TRUE)
          ) %>%
          dplyr::ungroup()
        colnames(tt)[colnames(tt) == statistic_parameter] <- statistic_parameter
      }
      else
      {
        tt <- tt[,c("MARKER","FIGURE","SCOPE","AREA","SUBAREA","AGGREGATION","AREA_OF_TEST",pvalue_column)]
        # summarise grouping by "AREA","SUBAREA","MARKER","FIGURE","AREA_OF_TEST" and calculate the max of the pvalues
        tt <- tt %>%
          dplyr::group_by(.data$AREA, .data$SUBAREA, .data$MARKER, .data$FIGURE, .data$SCOPE, .data$AGGREGATION, .data$AREA_OF_TEST) %>%
          dplyr::summarise(
            alpha = max(get(pvalue_column), na.rm = TRUE)
          ) %>%
          dplyr::ungroup()
      }
      # rename pvalue_column to the original name
      colnames(tt)[colnames(tt) == "alpha"] <- pvalue_column
      dest_folder <- io_folder_create(ssEnv$result_folderInference,util_condition_folder_get(inference_detail$areas_sql_condition))
      filename <- io_file_name_inference_compose(inference_detail, m, dest_folder ,prefix="" )

      if(file.exists(filename))
      {
        old_results <- utils::read.csv2(filename, header = TRUE, stringsAsFactors = FALSE)
        # remove statistic_parameter column
        old_results <- old_results[,!colnames(old_results) %in% c(statistic_parameter)]
        if(!pvalue_column %in% colnames(old_results))
          tt <- merge(old_results, tt, all = TRUE, by = c("MARKER","FIGURE","SCOPE","AREA","SUBAREA","AGGREGATION","AREA_OF_TEST"))
        # remove KEY COLUMN
        tt$KEY <- NULL
      }
      utils::write.csv2(tt, filename, row.names = FALSE)
    }

  aggregated_study_results <- data.frame()
  for (signif in c(TRUE,FALSE))
  {
    for (a in seq_len(nrow(localKeys)))
    {
      MARKER <- localKeys[a, "MARKER"]
      AREA <- localKeys[a, "AREA"]
      # for each study in studies
      for (s in seq_len(nrow(studies)))
      {
        # get the inference details for the study
        result_folder_study <- studies[s,"RESULT_FOLDER"]
        ssEnv <- core_env_init( result_folder =  result_folder_study, start_fresh = FALSE,alpha=alpha, ...)
        temp_res <- assoc_result_read(inference_detail = inference_detail, marker = MARKER,
          area = AREA, scope = "INSTANCE",
          pvalue_column= pvalue_column,
          adjustment_method = adjustment_method, significance = signif)
        if(nrow(temp_res) != 0)
          temp_res$STUDY <- studies[s,"STUDY"]
        aggregated_study_results <- plyr::rbind.fill(aggregated_study_results, temp_res)
      }
    }

    # change STUDY column to take int account the direction of the statistic
    # aggregated_study_results$STUDY <- as.character(paste0(aggregated_study_results$STUDY,"_", ifelse((aggregated_study_results[,statistic_parameter] > 0),"INCR","DECR") ))
    core_env_update(cross_study_env)
    ssEnv <- core_env_get(result_folder)

    if(nrow(aggregated_study_results)==0)
      next

    if(statistic_parameter!="")
      aggregated_study_results <- unique(aggregated_study_results[,c("AREA","SUBAREA","MARKER","FIGURE","AREA_OF_TEST","STUDY",statistic_parameter, pvalue_column)])
    else
      aggregated_study_results <- unique(aggregated_study_results[,c("AREA","SUBAREA","MARKER","FIGURE","AREA_OF_TEST","STUDY", pvalue_column)])

    # reshape to a table with study as columns, area as rows and values as cell without aggreagtion
    aggregated_study_results_table <- reshape2::dcast(aggregated_study_results, AREA + SUBAREA + MARKER + FIGURE + AREA_OF_TEST ~ STUDY, value.var = pvalue_column)
    #
    studies_to_comb <- na.omit(unique(aggregated_study_results$STUDY))
    # calculate the mean of the pvalues
    aggregated_study_results_table[, pvalue_column] <- mean(aggregated_study_results_table[,studies_to_comb], na.rm = TRUE)

    # rename columns
    studies_to_comb_cols <- paste0(studies_to_comb,"_",pvalue_column)
    colnames(aggregated_study_results_table) <- c("AREA","SUBAREA","MARKER","FIGURE","AREA_OF_TEST",studies_to_comb_cols, pvalue_column)


    if(statistic_parameter != "")
    {
      aggregated_study_results_table_statistic_parameter <- reshape2::dcast(aggregated_study_results, AREA + SUBAREA + MARKER + FIGURE + AREA_OF_TEST ~ STUDY, value.var = statistic_parameter)
      aggregated_study_results_table_statistic_parameter[, statistic_parameter] <- mean(aggregated_study_results_table_statistic_parameter[,studies_to_comb], na.rm = TRUE)

      studies_to_comb_cols <- paste0(studies_to_comb,"_",statistic_parameter)
      colnames(aggregated_study_results_table_statistic_parameter) <- c("AREA","SUBAREA","MARKER","FIGURE","AREA_OF_TEST",studies_to_comb_cols, statistic_parameter)

      aggregated_study_results_table <- merge(aggregated_study_results_table, aggregated_study_results_table_statistic_parameter, by = c("AREA", "SUBAREA", "MARKER", "FIGURE", "AREA_OF_TEST"))
    }

    # 2026-06-09: removed the legacy round-trip
    #   gsub("-","_") then gsub("_","-")
    # which forced ALL underscores into dashes - a posticcio for CSV
    # written with the old sanitisation that incidentally corrupted
    # WGBS coordinate names ("chr1_12345_12346" → "chr1-12345-12346").
    # Post-all CSVs preserve raw names from the upstream
    # annotation; no transformation is needed here.


    markers <- unique(aggregated_study_results_table[, c("MARKER")])
    # for (i in seq_along(markers))
    # {
    #   marker <- markers[i]
    #   filename <- io_file_name_inference_compose(inference_detail, marker,ssEnv$result_folderInference,file_extension = "csv",suffix = "", prefix = "")
    #   aggregated_study_results_table_marker <- subset(aggregated_study_results_table, MARKER == marker)
    #   aggregated_study_results_table_marker$DEPTH <- 3
    #   write.csv2(aggregated_study_results_table_marker, filename, row.names = F)
    # }
    filename <- io_file_name_inference_compose(inference_detail, paste0(markers, collapse = "_") ,ssEnv$result_folderInference,file_extension = "csv",suffix = "AGGREGATED", prefix = ifelse(signif,"SIGNIFICANT","NOT_SIGNIFICANT"))
    utils::write.csv2(aggregated_study_results_table, filename, row.names = FALSE)
    core_log_event_write("INFO: ",format(Sys.time(), "%a %b %d %X %Y"),"  aggregated files saved!")
    # for( j in 2:length(studies_to_comb))
    {
      # studies_comb <- combinat::combn(studies_to_comb, j)
      # if (j==length(studies_to_comb))
      #   studies_comb <- data.frame("st"=studies_comb)
      # message(studies_comb)
      # for(k in 1: ncol(studies_comb))
      {


        # results_inference_comb <- subset(aggregated_study_results, STUDY %in% studies_comb[,k])
        results_inference_comb <- aggregated_study_results
        keys <- unique(results_inference_comb[, c("SUBAREA", "AREA", "MARKER", "FIGURE")])
        study_count <- length(na.omit(unique(results_inference_comb$STUDY)))

        # Load library
        # library(VennDiagram)
        for (i in seq_len(nrow(keys)))
        {
          # i <- 1
          area_set <- results_inference_comb[
            results_inference_comb$AREA == keys[i, ]$AREA &
              results_inference_comb$SUBAREA == keys[i, ]$SUBAREA &
              results_inference_comb$MARKER == keys[i, ]$MARKER &
              results_inference_comb$FIGURE == keys[i, ]$FIGURE
            , c("AREA_OF_TEST", "STUDY"), ]
          # table(is.na(results_inference_comb))
          area_set <- na.omit(area_set)
          SPLIT <- split(area_set$AREA_OF_TEST, area_set$STUDY)
          categories <- names(SPLIT)
          if(length(categories)<2)
            next
          # 2026-06-09: use shared `util_label_format()` helper.
          categories <- util_label_format(categories)
          folder <- io_folder_create(ssEnv$result_folderChart,c("OVERLAPS",util_condition_folder_get(inference_detail$areas_sql_condition)))
          filename <-
            paste(
              folder,  "/",
              keys[i, ]$AREA,
              "_",
              keys[i, ]$SUBAREA,
              "_",
              keys[i, ]$MARKER,
              "_",
              keys[i, ]$FIGURE,
              "_",
              pvalue_column,
              "_",
              ifelse(signif,"SIGNIFICANT","NOT_SIGNIFICANT"),
              "_",
              alpha,
              "_venn_diagramm.",
              ssEnv$plot_format,
              sep = ""
            )

          # Set up the Venn diagram parameters
          # color_palette <- color_palette[length(SPLIT)]

          # Create a Venn diagram using ggvenn
          venn_plot <- ggvenn::ggvenn(
            data = SPLIT,
            fill_color = color_palette[seq_along(SPLIT)],
            set_name_color = "white"
          )

          # Customize the plot with ggplot2
          venn_plot <- venn_plot +
            ggplot2::theme_void() +
            ggplot2::theme(
              legend.position = "bottom",
              legend.title = ggplot2::element_blank(),
              legend.text = ggplot2::element_text(size = 10, face = "bold")
            ) +
            ggplot2::scale_fill_identity() +
            ggplot2::scale_fill_manual(
              values = color_palette[seq_along(SPLIT)],
              labels = categories
            ) +
            ggplot2::guides(fill = ggplot2::guide_legend(title = NULL, override.aes = list(color = NA)))

          # Create a Venn diagram using ggvenn
          # venn_plot <- ggvenn::ggvenn(SPLIT,
          #   fill_color = color_palette[seq_along(SPLIT)],
          #   set_name_color = "white")
          #
          # # Customize the plot with ggplot2
          # venn_plot <- venn_plot +
          #   ggplot2::theme_void() +
          #   ggplot2::theme(
          #     legend.position = "bottom",
          #     legend.title = ggplot2::element_blank(),
          #     legend.text = ggplot2::element_text(size = 12, face = "bold")
          #   ) +
          #   ggplot2::guides(fill = ggplot2::guide_legend(title = NULL, override.aes = list(color = NA)))

          # save the plot
          ggplot2::ggsave(filename, venn_plot, width = 2048, height = 2048, dpi = as.numeric(ssEnv$plot_resolution_ppi), unit="px")

          # Chart
          # Set up the Venn diagram parameters
          # color_palette <- color_palette[length(SPLIT)]
          #
          # Plot Venn diagram
          # suppressMessages(
          #   VennDiagram::venn.diagram(
          #     x = SPLIT,
          #     fill = color_palette[seq_along(SPLIT)],
          #     alpha = 0.5,
          #     category.names = categories,
          #     cat.col = rep("black", length(SPLIT)),
          #     cat.cex = 1.2,
          #     cat.fontface = "bold",
          #     cex = 1.5,
          #     output = TRUE,
          #     individuals.in.intersections = TRUE,
          #     disable.logging = TRUE,
          #     filename = filename,
          #     resolution = ssEnv$plot_resolution,
          #     units = "px",
          #     height = 1024,
          #     width = 1024
          #   )
          # )
          core_log_event_write("DEBUG: ",format(Sys.time(), "%a %b %d %X %Y"),"  venn diagram completed !")

          overlaps <- Reduce(intersect, SPLIT)
          if(length(overlaps)>0)
          {
            filename <- io_file_name_inference_compose(inference_detail, paste(keys[i, ]$AREA, keys[i, ]$SUBAREA, keys[i, ]$MARKER, keys[i, ]$FIGURE , sep="_"),ssEnv$result_folderInference,file_extension = "csv",suffix = "OVERLAPS", prefix = ifelse(signif,"SIGNIFICANT","NOT_SIGNIFICANT"))
            overlaps <- data.frame("AREA_OF_TEST" = overlaps)
            utils::write.csv2(overlaps, filename, append = TRUE)
          }
        }
      }
    }

    core_log_event_write("INFO: ",format(Sys.time(), "%a %b %d %X %Y"),"  job completed !")
    # remove all files ending with .log
    files <- list.files(ssEnv$result_folderInference, pattern = ".log")
    for (f in seq_along(files))
    {
      file <- files[f]
      file.remove(paste(ssEnv$result_folderInference, "/", file, sep = ""))
    }
  }
  core_env_close()
}
