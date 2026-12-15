#' Association analysis of SEMseeker results
#'
#' Run statistical association models between SEM metrics and a phenotype
#' variable. Supports group tests (Wilcoxon, t-test), GLM families (gaussian,
#' poisson, binomial), quantile regression, correlations (Pearson, Kendall,
#' Spearman), and multi-covariate formulas (e.g.
#' \code{MUTATIONS_* ~ covariate1 + covariate2}).
#'
#' @param inference_details data.frame. Each row defines one analysis run.
#'   Required columns:
#'   \describe{
#'     \item{independent_variable}{Sample sheet column used as grouping /
#'       covariate variable.}
#'     \item{independent_variable_order}{Optional. The levels of an ordinal
#'       independent variable in the order the request intends,
#'       \code{"+"}-separated, e.g.
#'       \code{"reference + in situ + I + II + III + IV"}.
#'
#'       It is not a presentation detail. The order decides which comparisons
#'       are consecutive, the sign of a difference between two levels, and
#'       \code{levels()[1]}, which is the reference category every regression on
#'       the variable is expressed against. Sorting the labels answers a
#'       different question: the stage above sorts to
#'       \code{I, II, III, in situ, IV, reference}, so the two comparisons that
#'       matter are not adjacent and two that mean nothing are.
#'
#'       It also removes the need for a hand-built numeric column. The
#'       regression families coerce their data to numeric, so a labelled ordinal
#'       variable became \code{NA} and the only way to analyse it was to add a
#'       second column holding the same thing as a number. With a declared order
#'       the labels have positions and the position is the number.
#'
#'       A level present in the data that the order does not place is refused and
#'       named: appending it would invent a position and dropping it would remove
#'       samples silently. A declared level absent from the subset is dropped,
#'       because a samples filter legitimately removes one.
#'
#'       Absent, the levels are sorted with \code{gtools::mixedsort}, which reads
#'       embedded numbers as numbers (\code{"2"} before \code{"10"}). That helps
#'       levels that are numbers written as text and does nothing for words. The
#'       order used is recorded in the result as
#'       \code{INDEPENDENT_VARIABLE_ORDER}.}
#'     \item{family_test}{Statistical model: \code{"wilcoxon"},
#'       \code{"stats::t.test"}, \code{"gaussian"}, \code{"poisson"},
#'       \code{"binomial"}, \code{"pearson"}, \code{"kendall"},
#'       \code{"spearman"}, or quantile regression as
#'       \code{"quantreg_<tau>_<runs>"} (e.g. \code{"quantreg_0.25_2000"}).}
#'     \item{covariates}{Sample sheet columns to adjust for,
#'       \code{"+"}-separated. They enter the model as main effects, which is
#'       what holding them constant means.}
#'     \item{covariates_transformation}{Optional. One transformation per
#'       covariate, \code{"+"}-separated and paired with \code{covariates} by
#'       position, e.g. \code{"exp + pow_2 + none"} for three covariates of
#'       which the third is used as it is. The vocabulary is the one
#'       \code{transformation_y} uses, plus \code{"pow_<n>"}.
#'
#'       A single value cannot answer for several covariates: asking for
#'       \code{log10} of the covariates would mean \code{log10} of age and of
#'       body mass index alike, and the reason to transform one is rarely the
#'       reason to transform another. If the burden grows exponentially with age,
#'       adjusting a second-degree polynomial in stage with a LINEAR term in age
#'       does not leave small residuals: it leaves a curvature in age inside the
#'       residual, and the model attributes it to stage, because stage is the
#'       only term that can curve. The approximation does not blur the covariate,
#'       it contaminates the estimate the request is about.
#'
#'       The values are transformed before the formula sees them, so a
#'       transformed covariate is a new column named
#'       \code{<COVARIATE>_<TRANSFORMATION>} and its coefficient is reported
#'       under that name. The lengths of the two fields have to agree; they are
#'       not recycled.}
#'     \item{transformation_y}{Transformation applied to the dependent variable:
#'       \code{"none"}, \code{"scale"}, \code{"log"}, \code{"log2"},
#'       \code{"log10"}, \code{"exp"}, or
#'       \code{"quantile_<n>"} (e.g. \code{"quantile_3"}).}
#'     \item{scope}{Required. Which of the two aggregations to run, over the
#'       region classes of the call (\code{areas}, \code{subareas}).
#'       \code{"SAMPLE"} reduces the positions of each class to one number per
#'       sample: the burden, or its density, or a descriptor of the signal.
#'       \code{"INSTANCE"} reduces them to one number per instance of the class:
#'       one row per gene, per island, per cytoband, per probe.
#'
#'       The two are \strong{mutually exclusive}. They used to be produced
#'       together and written into the same file, which made every result the
#'       union of two different questions; a request that wants both now writes
#'       two rows, and each carries its own \code{SCOPE} in the output.
#'
#'       It has no default on purpose. Any default would answer half of what was
#'       asked and say nothing about the other half.}
#'     \item{aggregation}{Required. How the positions are reduced to the one
#'       number the model is fitted on: \code{"SUM"}, \code{"MEAN"},
#'       \code{"MEDIAN"}, \code{"VARIANCE"}, \code{"IQR"}, \code{"MODELOW"} or
#'       \code{"MODEHIGH"}. While every marker admitted exactly one operator
#'       this could stay implicit; a scope now carries several, so the request
#'       has to name the one it wants. Which are admissible depends on the
#'       marker: a count carries \code{SUM} (the burden) and \code{MEAN} (the
#'       density, the form comparable across regions of different size), while
#'       its median and IQR are degenerate; the two modes exist only for the
#'       signal on the beta scale. A request no marker of the run admits is
#'       dropped with a warning naming it, not answered with an empty result.}
#'   }
#'
#'   The markers are \strong{not} named in \code{inference_details} either.
#'   They are chosen by the \code{markers} argument of this call and every row
#'   of the request is tested on all of them, one result file per marker. A
#'   \code{marker} column was documented here for a long time and never existed
#'   in the vocabulary, so a request written from that description was rejected
#'   as carrying an unknown column.
#'
#'   The region classes are \strong{not} named in \code{inference_details}: they
#'   are the \code{(AREA, SUBAREA)} pairs of the run, declared with the
#'   \code{areas} and \code{subareas} arguments of this call and built at
#'   runtime. Both scopes range over the same pairs, so
#'   \code{scope = "SAMPLE"} with \code{areas = c("GENE", "PROBE")} gives the
#'   burden over the gene probes and the burden over the whole sample, and
#'   \code{scope = "INSTANCE"} gives one row per gene and one row per probe.
#'   The artefact is built on the way in if it does not exist yet, so a class no
#'   previous run foresaw costs one scan of the position pivot rather than a
#'   rerun.
#'
#'   Result rows carry the coordinates as columns: \code{MARKER},
#'   \code{FIGURE}, \code{SCOPE}, \code{AREA}, \code{SUBAREA},
#'   \code{AGGREGATION}, never a class name squashed into one of them.
#' @param result_folder character. Path to the SEMseeker result folder.
#' @param maxResources numeric. Maximum percentage of CPU cores to use
#'   (default 90).
#' @param parallel_strategy character. Parallelisation backend; one of
#'   \code{"multisession"}, \code{"sequential"}, \code{"cluster"}
#'   (default \code{"multisession"}).
#'   Asking for \code{"multicore"} is accepted and converted to
#'   \code{"multisession"}: it means fork(), which is unsafe with this
#'   package's native thread pool on every platform that offers it, and
#'   absent on Windows. The conversion is logged.
#' @param start_fresh logical. If \code{TRUE}, delete the previous inference
#'   results (the \code{Inference} folder inside \code{result_folder}) before
#'   running (default \code{FALSE}). The deletion is refused, and the run
#'   stops, when \code{result_folder} is not a folder SEMseeker created (it
#'   holds no \code{Log/session_info.rds}).
#' @param ... Additional arguments passed to \code{core_env_init()}.
#'
#' @return Invisibly \code{NULL}. Inference result CSV files are written to
#'   the \code{Inference/} sub-folder of \code{result_folder}, one file per
#'   marker/area/family combination defined in \code{inference_details}.
#' @importFrom doRNG %dorng%
#' @examples
#' result_dir <- tempdir()
#' \dontrun{
#' association_analysis(
#'   inference_details = data.frame(
#'     independent_variable = "Sample_Group",
#'     family_test          = "wilcoxon",
#'     transformation_y     = "none",
#'     aggregation          = "MEAN",
#'     scope                = "INSTANCE"
#'   ),
#'   result_folder     = file.path(tempdir(), "semseeker_results"),
#'   markers           = "DELTARP",
#'   areas             = "GENE",
#'   subareas          = "WHOLE",
#'   multiple_test_adj = "BH"
#' )
#' }
#' @export
association_analysis <- function(inference_details, result_folder, maxResources = 90,
  parallel_strategy = "multisession", start_fresh = FALSE, ...) {

  arguments <- list(...)
  areas_selection <- c()
  if (!is.null(arguments[["areas_selection"]])) {
    areas_selection <- arguments$areas_selection
    arguments[["areas_selection"]] <- NULL
  }

  ssEnv <- core_env_init(result_folder = result_folder, maxResources = maxResources,
    parallel_strategy = parallel_strategy, start_fresh = FALSE, ...)

  core_log_event_write("BANNER: ", format(Sys.time(), "%a %b %d %X %Y"),
    " SEMseeker will perform the association analysys for project \n in ",
    ssEnv$result_folderData)

  if (start_fresh) core_folder_delete(ssEnv$result_folderInference, result_folder = result_folder)
  io_folder_create(ssEnv$result_folderInference, c())

  localKeys <- ssEnv$keys_markers_figures

  sem_deltax_get()
  anno_position_pivot_annotate()

  inference_details <- assoc_request_schema_validate(unique(inference_details))
  # shape first, then meaning. Refuse a request that cannot be honoured
  # before any result is written: checking it inside the per-marker loop would
  # surface the mistake after part of the output exists.
  #
  # the scope goes first, because which aggregations are admissible
  # depends on it. The two peaks of a bimodal density need one big group, so
  # they exist at SCOPE = SAMPLE and nowhere else; asking for them per instance
  # used to travel all the way to io_pivot_build() and stop there, with the run
  # already under way.
  inference_details <- assoc_request_scope_validate(inference_details)
  inference_details <- assoc_request_aggregation_validate(inference_details)
  inference_details <- assoc_request_transformation_validate(inference_details)
  # and the model. A family test that is absent or unknown used to make
  # the row vanish from the loop below, leaving a result file indistinguishable
  # from one where the test had run.
  inference_details <- assoc_family_validate(inference_details)

  for (z in seq_len(nrow(inference_details))) {
    start_time <- Sys.time()
    inference_detail <- inference_details[z, ]
    filter_p_value <- .assoc_pvalue_filter(inference_detail)

    core_log_inference_header_write(inference_detail)

    # validated at the door, so there is nothing to check and nothing to
    # skip here. The `next` this replaces is the reason a malformed request
    # could produce a complete-looking file.
    family_test <- util_string_split_clean(inference_detail$family_test)

    # the models read artefacts, not columns - assoc_marker_run() opens
    # the pivot for every key, collapsed or not. So what this needs from the
    # sample sheet is the phenotype and the covariates, and joining the
    # per-sample statistics onto it would build artefacts nobody then reads:
    # io_colname_feature_compose() has exactly one caller left, the composer inside
    # sem_study_summary_get(), and nothing reads those names back.
    #
    # The join is still done when the request names a feature the plain sheet
    # does not have - adjusting for the global burden is a legitimate thing to
    # ask - but it is no longer paid for on every run by default.
    study_summary <- sem_study_summary_get(inference_detail$samples_sql_condition,
                                           with_sample_stats = FALSE)
    wanted_cols <- c(gsub(" ", "", as.character(inference_detail$independent_variable)),
                     util_string_split_clean(inference_detail$covariates))
    wanted_cols <- wanted_cols[nzchar(wanted_cols) & !is.na(wanted_cols)]
    if (!is.null(study_summary) && !all(wanted_cols %in% colnames(study_summary))) {
      core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
                " The request names ", paste(setdiff(wanted_cols, colnames(study_summary)),
                                             collapse = ", "),
                ", which the sample sheet does not carry: joining the per-sample ",
                "features as well.")
      # the request no longer names region classes: they are the
      # (AREA, SUBAREA) pairs of the run. A covariate the sheet does not carry
      # can name any of them, plus "SAMPLE" for the unrestricted feature, so the
      # join offers the whole registry rather than a list the request no longer
      # has.
      study_summary <- sem_study_summary_get(
        inference_detail$samples_sql_condition,
        regions = unique(c("SAMPLE", as.character(ssEnv$keys_areas_subareas$COMBINED))))
    }
    prep <- sem_study_analysis_prepare(inference_detail, study_summary, family_test)
    if (is.null(prep)) next

    processed_items <- 0L
    last_results <- data.frame()
    last_filename <- NULL

    for (marker in unique(localKeys$MARKER)) {
      keys <- unique(localKeys[localKeys$MARKER == marker, ])
      fileNameResults <- io_file_name_inference_compose(prep$inference_detail, marker,
        ssEnv$result_folderInference,
        prefix = ifelse(length(areas_selection) == 0, "",
          paste(areas_selection, "_", sep = "")))
      core_log_event_write("JOURNAL:", "Result saved into file:", fileNameResults, ".")

      # one road. There used to be two calls here, chosen by
      # depth_analysis, because the collapsed artefact and the per-instance one
      # had different shapes - a table of columns against a pivot of rows. They
      # have the same shape now, so a model handed a row does not know, and has
      # no reason to ask, whether the key of that row is a gene symbol or
      # PROBE_WHOLE. It fits. The scope travels in the key; the batch-family
      # exclusion travels with it (see .assoc_marker_key_list).
      dn <- assoc_marker_run(prep, marker, family_test, fileNameResults,
        filter_p_value, ssEnv, selected_areas = areas_selection,
        data.frame(), start_time, processed_items, ...)
      results <- dn$results
      processed_items <- dn$processed_items

      last_results  <- results
      last_filename <- fileNameResults

      # 2026-06-09: volcano plot for this marker right after the
      # CSV is finalised. One call per marker; assoc_volcano_plot_inference
      # splits internally by (AREA, SUBAREA) and writes one PNG per
      # combination under <result_folder>/Chart/VOLCANO/. Best-effort:
      # plot failure must not abort the analysis loop - log WARNING and
      # continue with the next marker.
      tryCatch(
        assoc_volcano_plot_inference(
          inference_detail = prep$inference_detail,
          result_folder    = ssEnv$result_folder,
          markers          = marker
        ),
        error = function(e) {
          core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
                    " assoc_volcano_plot_inference failed for marker '", marker,
                    "': ", conditionMessage(e))
        }
      )
    }

    assoc_result_job_finalize(last_results, prep$inference_detail, family_test,
      filter_p_value, last_filename, start_time, processed_items)
  }

  core_env_close()
}

assoc_analysis_log_write <- function(inference_detail, start_time, end_time, processed_items)
{
  ssEnv <- core_env_get()
  log_folder <- ssEnv$session_folder
  association_file <- paste0(log_folder, "/association_analysis.csv")
  inference_detail$node_name <- as.character(Sys.info()["nodename"])
  inference_detail$session_id <- ssEnv$session_id
  # inference_detail$start_time <- as.character(format(start_time, "%a %b %d %X %Y"))
  # inference_detail$end_time <- as.character(format(end_time, "%a %b %d %X %Y"))
  inference_detail$processed_time <- as.numeric(difftime(end_time, start_time, units  =  "mins"))
  inference_detail$processed_items <- processed_items
  if(!file.exists(association_file))
  {
    utils::write.csv2(inference_detail, file  =  association_file, row.names  =  FALSE)
  } else
  {
    # convert all columns of inference detail as character
    tryCatch({
      association_file_data <- utils::read.csv2(association_file, header  =  TRUE, stringsAsFactors  =  FALSE)
      association_file_data <- plyr::rbind.fill(inference_detail, association_file_data)
      utils::write.csv2(association_file_data, file  =  association_file, row.names  =  FALSE)
    }, error = function(e) {
      # print("ERROR: I'm stopping here, data to associate are not correct, file a bug!")
    })
  }

}

#' Summarise an association result over its metric columns
#'
#' Reduces a result table to the metrics it carries, which means deciding what
#' counts as a metric. That decision is \code{metrics_properties}, a dataset
#' shipped with the package: it names the metrics and says, for each, whether
#' scaling affects it and whether higher is better. Columns not in that registry
#' are dropped.
#'
#' @section Two kinds of column are carried past the registry:
#' A p-value is not a metric to rank and there is one per adjustment family and
#' per method, so registering them is neither possible nor useful; they are
#' matched by name instead. The bounds of a confidence interval are the same kind
#' of thing - an attribute of a metric rather than a metric - so they travel the
#' same way, matched as \code{_CI_LOWER} and \code{_CI_UPPER}.
#'
#' Without that second exception the AUC would appear in a summary while its
#' interval vanished from it, silently, because \code{C_STATISTIC_AUC} is
#' registered and its two bounds are not.
#'
#' @section A limitation of the registry, not of this function:
#' \code{Higher_the_Better} is a boolean, which presupposes that goodness is
#' monotone in the value. For an AUC it is not - 0.1 is as informative as 0.9,
#' and what is monotone is the distance from 0.5 - and the same holds for a
#' correlation. No value of the flag is right for those, so a ranking over them
#' is wrong whichever way it is set. Fixing it means changing the schema of a
#' bundled dataset and the behaviour of \code{sem_metric_rank()}, so it is
#' tracked rather than done here.
#'
#' @param inference_details The request rows whose results are summarised. The
#'   result table itself is read by \code{assoc_data_extract()}, not passed in.
#' @param destination_folder Where the summary is written.
#' @param result_folder The results to read. When given, the session is reopened
#'   on it with \code{start_fresh = FALSE}; when empty the current session is
#'   used. A reopen applies the defaults for whatever the call does not name, so
#'   a summary of a folder whose run used non-default coordinates has to name
#'   them.
#' @param ... Passed to the session setup and to the extractor.
#' @return The summary table.
#'
#' @keywords internal
#' @noRd
assoc_analysis_summary_build <- function(inference_details,destination_folder="", result_folder="", ...)
{
  if(result_folder!="")
    ssEnv <- core_env_init( result_folder =  result_folder, start_fresh = FALSE, ...)
  else
    ssEnv <- core_env_get()
  association_data <- assoc_data_extract(inference_details, destination_folder, result_folder, ...)

  sem_metric_available_list <- toupper(SEMseeker::metrics_properties[,"Metric"])

  # The registry says which metrics are comparable and in which direction, so a
  # p-value column is carried past it rather than registered: there is one per
  # adjustment family and per method, and they are not metrics to rank. The
  # bounds of a confidence interval are the same kind of thing - an attribute of
  # a metric, not a metric - so they travel the same way. Without this the AUC
  # would appear in a summary and its interval would vanish from it, silently.
  carried <- grepl("PVALUE|_CI_LOWER$|_CI_UPPER$", colnames(association_data))
  if(any(carried))
    sem_metric_available_list <- c(sem_metric_available_list, colnames(association_data)[carried])

  # remove not numeric columns metrics
  metrics_to_remove <- colnames(association_data[,!vapply(association_data, is.numeric, logical(1))])
  sem_metric_available_list <- sem_metric_available_list[!(sem_metric_available_list %in% metrics_to_remove)]

  sem_metric_available_list <- sem_metric_available_list[sem_metric_available_list %in% colnames(association_data)]

  #  create a summary table for the association analysis grouping by AREA,SUBAREA,MARKER,FIGURE and SAMPLES_SQL_CONDITION if exists
  if(any("SAMPLES_SQL_CONDITION" %in% colnames(association_data))) {
    summary_table <- association_data %>%
      dplyr::group_by(.data$AREA, .data$SUBAREA, .data$MARKER, .data$FIGURE, .data$SAMPLES_SQL_CONDITION) %>%
      dplyr::summarise(dplyr::across(sem_metric_available_list, list(
        max= ~max(., na.rm=TRUE),
        min= ~min(., na.rm=TRUE),
        mean = ~mean(., na.rm = TRUE),
        sd = ~sd(., na.rm = TRUE),
        count_below_0.05 = ~sum(. < 0.05, na.rm = TRUE))))
  } else {
    summary_table <- association_data %>%
      dplyr::group_by(.data$AREA, .data$SUBAREA, .data$MARKER, .data$FIGURE) %>%
      dplyr::summarise(dplyr::across(sem_metric_available_list, list(
        max= ~max(., na.rm=TRUE),
        min= ~min(., na.rm=TRUE),
        mean = ~mean(., na.rm = TRUE),
        sd = ~sd(., na.rm = TRUE),
        count_below_0.05 = ~sum(. < 0.05, na.rm = TRUE))))
  }

  summary_table <- as.data.frame(summary_table)
  return(summary_table)
}
