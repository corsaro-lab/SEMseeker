#' Read the study sample sheet, optionally joined with the per-sample statistics
#'
#' The statistics used to live in a sibling CSV produced during the SEM
#' run, which meant the region classes had to be **foreseen six hours earlier**:
#' asking for one that had not been produced raised *"produce it with
#' semseeker(sample_stats_scopes = ...) and rerun the analysis"*. They are now
#' `SCOPE = SAMPLE` artefacts - pivots one row tall - and **this call is what
#' builds them**. Changing your mind costs one scan of the position pivot; the
#' written artefact is the cache, so the second call is a read.
#'
#' @param sql_sample_selection filter applied via [assoc_data_sql_filter()].
#' @param regions character vector of region classes to carry, named the way the
#'   columns name them: `"SAMPLE"` (no restriction - every position of the
#'   sample) or any `(AREA, SUBAREA)` pair of the run, e.g. `"GENE_TSS1500"`.
#'   Default `"SAMPLE"`, the historical behaviour.
#' @param with_sample_stats logical. When `TRUE` (default) the statistics are
#'   LEFT JOINed on `Sample_ID`, so consumers see `SAMPLE_<MARKER>_<FIGURE>_<AGG>`
#'   and `GENE_TSS1500_<MARKER>_<FIGURE>_<AGG>` as ordinary columns. Producers
#'   call it with `FALSE` to avoid feeding their own output back in.
#' @keywords internal
#' @noRd
sem_study_summary_get <- function(sql_sample_selection = "", regions = NULL,
                                  with_sample_stats = TRUE)
{
  ssEnv <- core_env_get()
  # io_file_path_build() uppercases via core_name_clean() - the on-disk file is
  # SAMPLE_SHEET_RESULT.csv, written by sem_study_summary_total_get(). Going through
  # io_file_path_build() here guarantees the same path is resolved on every OS
  # regardless of file-system case sensitivity.
  summary_file <- io_file_path_build( ssEnv$result_folderData, "sample_sheet_result","csv")
  if(!file.exists(summary_file))
    summary_file <- io_file_path_build( ssEnv$result_folderData, "1_SAMPLE_SHEET_ORIGINAL","csv")

  if(!file.exists(summary_file))
  {
    core_log_event_write("ERROR: ", format(Sys.time(), "%a %b %d %X %Y"), " No sample sheet found in ", ssEnv$result_folderData)
    return()
  }

  study_summary <-   utils::read.csv2(summary_file)
  study_summary <- assoc_data_sql_filter(sql_sample_selection, study_summary)

  reference <- study_summary[study_summary$Sample_Group == "Reference",]
  no_reference <- study_summary[study_summary$Sample_Group != "Reference",]
  reference <- reference[!(reference$Sample_ID %in% no_reference$Sample_ID), ]

  study_summary <- rbind(no_reference, reference)

  if(nrow(reference)==0)
    study_summary <- no_reference

  if (isTRUE(with_sample_stats))
    study_summary <- .sem_study_summary_stats_join(study_summary, regions)

  return(study_summary)
}

#' Compose the per-sample statistics from the SAMPLE-scope artefacts
#'
#' Each artefact is one row wide as the study; transposing it gives one
#' column per `(region, marker, figure, aggregation)`, which is exactly what a
#' model wants. Missing artefacts are built by [io_pivot_read()] on the way in.
#'
#' Silent no-op when nothing can be produced (e.g. a session that only ran the
#' exploratory step): the sample sheet is perfectly usable on its own, and
#' callers that need the burden check for their columns.
#'
#' @keywords internal
#' @noRd
.sem_study_summary_stats_join <- function(study_summary, regions = NULL) {

  if (is.null(study_summary) || !("Sample_ID" %in% colnames(study_summary)))
    return(study_summary)

  ssEnv <- core_env_get()
  keys  <- ssEnv$keys_markers_figures
  if (is.null(keys) || nrow(keys) == 0)
    return(study_summary)

  regions <- .sem_study_summary_region_resolve(regions)
  if (length(regions) == 0)
    return(study_summary)

  stats <- NULL
  for (region in regions) {
    for (i in seq_len(nrow(keys))) {
      marker <- as.character(keys$MARKER[i])
      figure <- as.character(keys$FIGURE[i])
      aggs <- util_aggregation_allowed_get(marker, figure,
                                        discrete = isTRUE(keys$DISCRETE[i]),
                                        default  = TRUE,
                                        scope    = "SAMPLE",
                                        area     = region$area)
      for (agg in aggs) {
        col <- .sem_study_summary_scope_column_get(marker, figure, agg, region)
        if (is.null(col))
          next
        stats <- if (is.null(stats)) col else
          merge(stats, col, by = "Sample_ID", all = TRUE)
      }
    }
  }

  if (is.null(stats) || nrow(stats) == 0)
    return(study_summary)

  # Moved here together with the join, from the fix for burden columns
  # that were left empty in the per-sample result. The sample sheet identifiers are
  # the reference; the artefacts name their columns after the pivot columns. If
  # the two sets do not intersect at all, the join would silently produce a table
  # of NAs that looks like "this study has no burden" rather than like the
  # identifier mismatch it is.
  ids_sheet <- unique(as.character(study_summary$Sample_ID))
  ids_stats <- unique(as.character(stats$Sample_ID))
  if (length(intersect(ids_sheet, ids_stats)) == 0)
    stop("no Sample_ID in common between the sample sheet and the computed ",
         "artefacts. Sample sheet ids: ",
         paste(utils::head(ids_sheet, 4), collapse = ", "),
         " | artefact columns: ",
         paste(utils::head(ids_stats, 4), collapse = ", "), ".", call. = FALSE)

  missing_ids <- setdiff(ids_sheet, ids_stats)
  if (length(missing_ids) > 0)
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
              " ", length(missing_ids), " sample(s) have no computed statistics: ",
              paste(utils::head(missing_ids, 10), collapse = ", "),
              if (length(missing_ids) > 10) ", ..." else "")

  # Never let the statistics shadow a column of the sample sheet.
  duplicated_cols <- setdiff(intersect(colnames(stats), colnames(study_summary)),
                             "Sample_ID")
  if (length(duplicated_cols) > 0)
    stats <- stats[, !(colnames(stats) %in% duplicated_cols), drop = FALSE]

  merge(study_summary, stats, by = "Sample_ID", all.x = TRUE)
}

#' One SAMPLE-scope artefact, transposed into a Sample_ID/value data.frame
#'
#' @keywords internal
#' @noRd
.sem_study_summary_scope_column_get <- function(marker, figure, aggregation, region) {

  lazy <- tryCatch(
    io_pivot_read(marker, figure, area = region$area, subarea = region$subarea,
                  aggregation = aggregation, scope = "SAMPLE"),
    error = function(e) {
      core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"),
                " study summary: ", marker, "_", figure, " ", aggregation,
                " on ", region$name, " unavailable: ", conditionMessage(e))
      NULL
    })
  if (is.null(lazy))
    return(NULL)

  row <- as.data.frame(dplyr::collect(lazy))
  if (nrow(row) == 0)
    return(NULL)

  sample_cols <- setdiff(colnames(row), "AREA")
  if (length(sample_cols) == 0)
    return(NULL)

  out <- data.frame(Sample_ID = sample_cols,
                    value = as.numeric(row[1, sample_cols]),
                    stringsAsFactors = FALSE)
  colnames(out)[2] <- io_colname_feature_compose(region$name, marker, figure, aggregation)
  out
}

#' Resolve requested region classes against the registry of the run
#'
#' `"SAMPLE"` means no restriction - every position of the sample, which
#' in the taxonomy is the region class `PROBE_WHOLE`. It stays spelled `SAMPLE`
#' in the column prefixes because that is what a reader of the table expects to
#' see, and because the depth-1 consumer looks its columns up by that name.
#'
#' A region that does not resolve is an error, not a silent drop: a run that
#' quietly ignores the argument looks identical to one that honoured it.
#'
#' @keywords internal
#' @noRd
.sem_study_summary_region_resolve <- function(regions = NULL) {

  ssEnv <- core_env_get()
  if (is.null(regions) || length(regions) == 0)
    regions <- "SAMPLE"
  regions <- unique(core_name_clean(as.character(regions)))

  registry <- ssEnv$keys_areas_subareas
  available <- if (is.null(registry) || !("COMBINED" %in% colnames(registry)))
    character(0) else core_name_clean(as.character(registry$COMBINED))

  out <- list()
  for (name in regions) {
    if (identical(name, "SAMPLE")) {
      out[[length(out) + 1L]] <- list(name = "SAMPLE", area = "PROBE",
                                      subarea = "WHOLE")
      next
    }
    idx <- which(available == name)
    if (length(idx) == 0)
      stop("regions: unknown region class '", name,
           "'. A region class is an (AREA, SUBAREA) pair of this run. ",
           "Available: ", paste(c("SAMPLE", available), collapse = ", "), ".",
           call. = FALSE)
    out[[length(out) + 1L]] <- list(name = name,
                                    area    = as.character(registry$AREA[idx[1]]),
                                    subarea = as.character(registry$SUBAREA[idx[1]]))
  }
  out
}

#' Write the study sample sheet of the run (internal)
#'
#' this function used to append the per-sample burden
#' (`MUTATIONS_HYPER`, `DELTAS_HYPO`, ...) and `PROBES_COUNT` to the sample
#' sheet. Those columns were aggregated over the `AREA == "POSITION"` keys -
#' i.e. over every probe, with no genomic filter - which is exactly the
#' `SAMPLE` scope of the statistics sibling. They now live in
#' the `SCOPE = SAMPLE` artefacts, one row tall, and are joined back on read by
#' [sem_study_summary_get()], so the sample sheet stays the description of the
#' study.
#'
#' The taxonomy unification brought **one** of them back here: `N_PROBES`. It is a property of the
#' imputation - how many positions of that sample survived the treatment of
#' missing values - not an aggregation of a marker over a region class, so it
#' belongs with the descriptive properties of the sample rather than in the
#' taxonomy.
#'
#' @return Invisibly the path of the file written.
#' @keywords internal
#' @noRd
sem_study_summary_total_get <- function()
{
  ssEnv <- core_env_get()
  study_summary <- sem_study_summary_get(with_sample_stats = FALSE)

  if (is.null(study_summary) || nrow(study_summary) == 0) {
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
              " No sample sheet available; SAMPLE_SHEET_RESULT not written.")
    return(invisible(NULL))
  }

  # N_PROBES is an imputation property of the sample, so it travels with
  # the sample sheet. Absent when the position pivot has not been produced yet,
  # which is not an error: the sheet is usable without it.
  n_probes <- .sem_sample_probe_count()
  if (!is.null(n_probes) && "Sample_ID" %in% colnames(study_summary)) {
    study_summary <- study_summary[, colnames(study_summary) != "N_PROBES", drop = FALSE]
    study_summary <- merge(study_summary, n_probes, by = "Sample_ID", all.x = TRUE)
  }

  # io_file_path_build() uppercases via core_name_clean() - on-disk name is
  # SAMPLE_SHEET_RESULT.csv. Linux ext4 is case-sensitive; readers that
  # hard-code the path must use the uppercase form. See io_file_path_build().
  summary_file <- io_file_path_build( ssEnv$result_folderData, "sample_sheet_result","csv")
  utils::write.csv2(study_summary, summary_file, row.names = FALSE)

  invisible(summary_file)
}

#' Prepare study_summary, covariates, and sample_names for one inference job
#'
#' Extracted from association_analysis() (was inline at lines 143-214).
#' Wraps assoc_predictor_prepare() + independent_variable validation + factor
#' conversion for dichotomous families + sample_names construction with
#' complete_cases filtering.
#'
#' @param inference_detail single-row data.frame.
#' @param study_summary data.frame returned by sem_study_summary_get().
#' @param family_test character. Already util_string_split_clean'd.
#' @return list(study_summary, covariates, sample_names, independent_variable,
#'   transformation_y, inference_detail, file_result_prefix)
#'   OR NULL if the job must be skipped (logged via core_log_event_write).
#' @keywords internal
sem_study_analysis_prepare <- function(inference_detail, study_summary, family_test) {
  transformation_y <- inference_detail$transformation_y
  if (is.null(transformation_y) || length(transformation_y) == 0)
    transformation_y <- NULL

  res_model_covariates <- assoc_predictor_prepare(inference_detail, study_summary)
  study_summary    <- res_model_covariates$study_summary
  covariates       <- res_model_covariates$covariates
  inference_detail <- res_model_covariates$inference_detail

  independent_variable <- gsub(" ", "", inference_detail$independent_variable)

  if (independent_variable %in% covariates) {
    core_log_event_write("ERROR: ", format(Sys.time(), "%a %b %d %X %Y"),
      " The independent variable is also present as covariate!")
    return(NULL)
  }

  if (is.null(independent_variable) || length(independent_variable) == 0) {
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
      " One indipendent variable is missed! Skipped.")
    return(NULL)
  }

  # transform independent variable as factor for dichotomous families.
  # The order comes from the same helper io_data_prepare() uses: the two
  # places convert on DIFFERENT family lists - kruskal.test is factored there and
  # not here - so an order imposed in one of them alone would disagree with the
  # other for every family the two lists do not share.
  if (family_test == "binomial" || family_test == "wilcoxon" || family_test == "t.test")
    study_summary[, independent_variable] <- factor(
      as.character(study_summary[, independent_variable]),
      levels = util_level_order_get(study_summary[, independent_variable],
                                inference_detail$independent_variable_order))

  file_result_prefix <- as.character(independent_variable)

  if (!(independent_variable %in% colnames(study_summary))) {
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
      " This indipendent variabile:", independent_variable, " is missed! Skipping")
    return(NULL)
  }

  # build sample_names with optional covariates
  has_covariates <- !is.null(covariates) && length(covariates) != 0
  if (has_covariates) {
    sample_names <- data.frame(study_summary[, c("Sample_ID", independent_variable, covariates)])
    sample_names <- sample_names[, c("Sample_ID", independent_variable, covariates)]
    colnames(sample_names) <- c("Sample_ID", independent_variable, covariates)
  } else {
    sample_names <- data.frame(study_summary[, c("Sample_ID", independent_variable)])
    sample_names <- unique(sample_names[, c("Sample_ID", independent_variable)])
    colnames(sample_names) <- c("Sample_ID", independent_variable)
  }

  # remove samples with missing values
  sample_names <- sample_names[complete.cases(sample_names), ]
  if (nrow(sample_names) == 0) {
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
      " No samples with complete data for the analysis! Skipped.")
    return(NULL)
  }

  list(
    study_summary        = study_summary,
    covariates           = covariates,
    sample_names         = sample_names,
    independent_variable = independent_variable,
    transformation_y     = transformation_y,
    inference_detail     = inference_detail,
    file_result_prefix   = file_result_prefix
  )
}
