#' Title
#'
#' @param tempDataFrame data frame to apply association
#' @param g_start index of starting data
#' @param family_test family of test to run
#' @param covariates vector of covariates
#' @param key key to identify file to elaborate
#' @param transformation_y transformation_y to apply to covariates, burden and independent variable
#' @param session_folder where to save log file
#' @param independent_variable independent variable name
#' @param samples_sql_condition SQL condition string to filter samples
#' @param inference_detail one row of the inference specification, carrying the
#'   per-request fields (scope, aggregation, transformation_x) that the model
#'   call needs; NULL falls back to the defaults
#' @param ... extra parameters
#'
#' @return A data.frame with one row per tested genomic area, including columns
#'   for p-value, adjusted p-value, test statistic, AIC, residuals, and model
#'   metadata; returns \code{NULL} if no results could be computed.
#'
#' @importFrom doRNG %dorng%
#' @importFrom doFuture %dofuture%
#'
#'
assoc_apply_stat_model <- function(tempDataFrame, g_start, family_test, covariates = NULL, key, transformation_y,
  session_folder, independent_variable, samples_sql_condition,
  inference_detail = NULL, ...)
{
  arguments <- list(...)

  # Fase 2+3: limma_<N> and voom_<N> bypass the per-area foreach.
  # limma needs the full M x N response matrix for eBayes shrinkage to
  # mean anything; voom literally cannot estimate its mean-variance
  # trend on a 1-row matrix. assoc_apply_stat_model_batch() fits once on the
  # whole chunk and returns N rows with the same schema the foreach
  # would have produced. The guard mirrors the dispatch=guard
  # pattern: fail fast with install hint if limma is missing.
  if (grepl("^(limma|voom)_", family_test)) {
    if (!requireNamespace("limma", quietly = TRUE)) {
      stop("family_test='", family_test,
           "' requires the 'limma' package. Install it with:\n",
           "  BiocManager::install('limma')")
    }
    return(assoc_apply_stat_model_batch(
      tempDataFrame        = tempDataFrame,
      g_start              = g_start,
      family_test          = family_test,
      covariates           = covariates,
      key                  = key,
      transformation_y     = transformation_y,
      session_folder       = session_folder,
      independent_variable = independent_variable,
      samples_sql_condition = samples_sql_condition,
      inference_detail     = inference_detail,
      ...
    ))
  }

  # 2026-06-08: bulk path for logistic regression. Same
  # dispatch=guard pattern as limma/voom - guard against missing
  # Rfast lives inside assoc_glm_model_bulk(). Returns one row per probe
  # with the legacy schema (per-coef PVALUE/ESTIMATE + top-level
  # PVALUE/PVALUE_ADJ) so downstream CSV machinery doesn't change.
  if (family_test == "binomial_bulk") {
    return(assoc_glm_model_bulk(
      tempDataFrame        = tempDataFrame,
      g_start              = g_start,
      family_test          = family_test,
      covariates           = covariates,
      key                  = key,
      transformation_y     = transformation_y,
      session_folder       = session_folder,
      independent_variable = independent_variable,
      samples_sql_condition = samples_sql_condition,
        inference_detail     = inference_detail,
      ...
    ))
  }

  # Session info is only needed for the per-area (foreach) path -
  # the batch path above is intentionally session-independent so it
  # can be exercised in unit tests without a materialised session.
  ssEnv <- core_get_session_info()

  g_end <- ncol(tempDataFrame)
  transformation_x_local <- if (!is.null(inference_detail$transformation_x)) as.character(inference_detail$transformation_x) else "none"
  level_order_local <- if (!is.null(inference_detail$independent_variable_order)) as.character(inference_detail$independent_variable_order) else NULL
  prepared_data <- io_data_preparation(family_test,transformation_y,tempDataFrame, independent_variable, g_start, g_end, covariates, key, transformation_x = transformation_x_local,
                                       independent_variable_order = level_order_local)
  # if(ncol(prepared_data$tempDataFrame) != ncol(tempDataFrame))
  #   return(NULL)

  tempDataFrame <- prepared_data$tempDataFrame
  independent_variable1stLevel <- prepared_data$independent_variableLevels[1]
  independent_variable2ndLevel <- prepared_data$independent_variableLevels[2]

  # 2026-06-09: name memoisation. R formula identifiers cannot
  # contain '-', ':', '/', etc., but the upstream annotation may carry
  # raw names like "HLA-A" or "chr10:100028204-100028508". We sanitise
  # the colnames to a R-safe form BEFORE the foreach loop, keep a
  # safe→real mapping in scope, and reverse it when assigning
  # AREA_OF_TEST so the result CSV preserves the original names.
  # Enrichment downstream (WebGestalt / STRINGdb / pathfindR) then
  # resolves HGNC symbols correctly; resume match is exact.
  real_cols <- colnames(tempDataFrame)
  safe_cols <- gsub("[^A-Za-z0-9_.]", "_", real_cols)
  # A name must also start with a letter to stand in a formula. The position
  # ids of sequencing data are "<chromosome>_<start>" ("1_10000"), and
  # "1_10000 ~ x" does not parse: every area failed and was skipped, so a
  # per-position analysis of WGBS or long-read data never produced a result.
  # The prefix is the one make.names() uses; safe_to_real restores the real
  # name in the output.
  needs_prefix <- !grepl("^[A-Za-z]", safe_cols)
  safe_cols[needs_prefix] <- paste0("X", safe_cols[needs_prefix])
  # Disambiguate if sanitisation collapses distinct real names onto the
  # same safe form (rare in practice for HGNC, but possible for noisy
  # annotations): append a numeric suffix to the duplicates.
  if (anyDuplicated(safe_cols)) {
    safe_cols <- make.unique(safe_cols, sep = "_")
  }
  safe_to_real <- stats::setNames(real_cols, safe_cols)
  colnames(tempDataFrame) <- safe_cols

  cols <- colnames(tempDataFrame)
  # The burden columns by name, as io_data_preparation() found and checked them,
  # carried over to their R-safe form.
  burden_cols <- unname(safe_cols[match(prepared_data$burden_columns, real_cols)])
  n_burden <- length(burden_cols)

  # Nothing left to test (every burden column was constant and dropped):
  # foreach would be called on an empty set, which doRNG refuses. The old
  # positional loop counted g_start:g_end backwards in this case and tested the
  # independent variable as if it were an area.
  if (n_burden == 0L) {
    core_log_event("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
                   " assoc_apply_stat_model [", key$MARKER, " ", key$FIGURE, " ",
                   key$AREA, " ", key$SUBAREA, "]: no burden column to test.")
    return(NULL)
  }

  if(ssEnv$showprogress)
    progress_bar <- progressr::progressor(along = burden_cols)
  else
    progress_bar <- ""

  to_export <- c("cols", "family_test", "covariates", "independent_variable", "tempDataFrame",
    "independent_variable1stLevel", "independent_variable2ndLevel",
    "key", "transformation_y","assoc_exact_pvalue","g_end",
    "io_data_preparation","apply_stat_model_sig.formula","assoc_quantreg_permutation_model",
    "assoc_apply_stat_model_sig_formula", "data_distribution_info", "assoc_glm_model", "assoc_test_model", "assoc_test_model_paired", "Breusch_Pagan_pvalue",
    "progress_bar","progression_index", "progression", "progressor_uuid", "owner_session_uuid", "trace","signal_values","ssEnv","g_start",
    "assoc_execute_model", "assoc_is_family_dicotomic", "core_log_event","mediate","mediation","core_get_session_info","core_update_session_info", "samples_sql_condition",
    # 2026-06-09: safe_to_real mapping must reach each foreach worker
    "safe_to_real")

  result_columns <- c("MARKER", "FIGURE", "AREA", "SUBAREA", "AREA_OF_TEST", "CI.LOWER", "CI.UPPER", "PVALUE", "STATISTIC_PARAMETER", "AIC_VALUE", "RESIDUALS", "SHAPIRO_PVALUE", "R_MODEL", "STD.ERROR", "N_PERMUTATIONS", "N_PERMUTATIONS_TEST")
  core_log_event("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"),  " Starting foreach with: ", n_burden, " items")

  core_log_event("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"), " I'll perform:", n_burden," tests." )
  result_temp <- data.frame()
  # How the internal helpers reach a worker. .packages attaches SEMseeker there,
  # and an attach exposes the EXPORTED functions only, so it is not what carries
  # them. .export is: it resolves each name in the frame this call is made from,
  # and that frame's enclosure is the namespace, so a name living there is found
  # and the function object travels with the task.
  #
  # Measured, because an earlier version of this comment asserted the opposite and
  # the calls below were qualified with the namespace on that basis - while the
  # same names were already in the list above. The prefix was doing nothing, and
  # R CMD check was reporting it.
  result_temp <- foreach::foreach(
    burdenValue = burden_cols,
    .combine = plyr::rbind.fill,
    .export = to_export,
    .packages = "SEMseeker"
  ) %dorng%
  tryCatch({
    # NOTE: this tryCatch is intentional. doFuture internally wraps the foreach
    # body in tryCatch(error = identity), which returns the error *condition*
    # object as the task result. A simpleError has length 2 (message + call),
    # causing doFuture to throw "parsing result not of length one, but 2".
    # By catching errors ourselves and returning NULL, we prevent the condition
    # object from reaching doFuture's result-combination logic.
    # plyr::rbind.fill silently ignores NULL results.
    # in-memory only; saveRDS happens at end-of-batch in the caller,
    # not per-gene (was the hot-path culprit causing ~5-7x slowdown).
    core_update_session_info(ssEnv, save_to_disk = FALSE)
    ssEnv <- core_get_session_info()

    if(ssEnv$showprogress)
      progress_bar(sprintf("doing genomic area: %s", stringr::str_pad(burdenValue, 10, pad = " ")))

    if(!is.null(tempDataFrame[,burdenValue]) & length(unique(tempDataFrame[,burdenValue]))>=2){


      #
      sig.formula <- assoc_apply_stat_model_sig_formula(family_test, burdenValue, independent_variable, covariates)
      model_result <- assoc_execute_model(family_test, tempDataFrame, sig.formula, burdenValue, independent_variable, transformation_y, (n_burden <= 10), samples_sql_condition, key)

      #
      local_result <- data.frame("INDIPENDENT_VARIABLE" = independent_variable)
      local_result$MARKER <- as.character(key$MARKER)
      local_result$FIGURE <-  as.character(key$FIGURE)
      local_result$AREA <-  as.character(key$AREA)
      local_result$SUBAREA <-  as.character(key$SUBAREA)
      # which operator reduced the positions to this number. Absent for
      # the depths that do not aggregate, present wherever the caller declared
      # it - and part of the row identity, so two aggregations of the same
      # scope never collapse into one.
      if (!is.null(key$AGGREGATION))
        local_result$AGGREGATION <- as.character(key$AGGREGATION)
      # SCOPE completes the identity of the row. Without it a burden over
      # the whole sample and a burden per gene are two rows that differ only in
      # AREA, which reads as two region classes rather than as two extents.
      if (!is.null(key$SCOPE))
        local_result$SCOPE <- as.character(key$SCOPE)
      # 2026-06-09: reverse-map back to the upstream raw name
      # (HLA-A, chr10:100028204-100028508, ...) so the CSV preserves it
      # for enrichment / resume match. Fallback to burdenValue itself if
      # the mapping is missing (defensive - should not happen).
      local_result$AREA_OF_TEST <- if (burdenValue %in% names(safe_to_real)) {
        safe_to_real[[burdenValue]]
      } else {
        burdenValue
      }
      local_result$FAMILY_TEST <- family_test
      local_result$transformation_y <- transformation_y
      local_result$COVARIATES <- ifelse(length(covariates)>0,paste0(covariates,collapse=" "),NA)
      # local_result$bartlett.pvalue <- data_distribution_info(family_test, tempDataFrame, burdenValue, independent_variable)

      if (assoc_is_family_dicotomic(family_test))
      {
        #
        selector <- tempDataFrame[, independent_variable]==independent_variable1stLevel
        independent_variableData1stLevel <- stats::na.omit(tempDataFrame[selector,burdenValue])
        selector <- tempDataFrame[, independent_variable]==independent_variable2ndLevel
        independent_variableData2ndLevel <- stats::na.omit(tempDataFrame[selector,burdenValue])

        if(length(stats::na.omit(independent_variableData2ndLevel))==0 | length(stats::na.omit(independent_variableData1stLevel))==0)
        {
          core_log_event("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"), " I skip this test because one of the two groups is empty." )
          colnames(local_result) <- toupper(colnames(local_result))
          local_result$PVALUE <- NA
        }
      }

      if (!assoc_is_family_dicotomic(family_test))
      {
        dependentVariableData <- as.numeric(stats::na.omit(tempDataFrame[!is.na(tempDataFrame[,independent_variable]),burdenValue]))
        independent_variableData <- as.numeric(stats::na.omit(tempDataFrame[  ,independent_variable]))

        if(sum(is.na(dependentVariableData)>0) | sum(is.na(independent_variableData)))
        {
          core_log_event("ERROR: ", format(Sys.time(), "%a %b %d %X %Y"), "The submitted data are not factorial or numeric.")
          stop()
        }
      }

      if(nrow(model_result)>0)
        local_result <- cbind(local_result, model_result)

      colnames(local_result) <- toupper(colnames(local_result))

      # local_result
      # result_temp <- plyr::rbind.fill(result_temp, local_result)
      local_result
    }
  }, error = function(e) {
    core_log_event("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
              " Skipping area '", if(exists("burdenValue")) burdenValue else "?",
              "': ", conditionMessage(e))
    # A row carrying only the error, instead of NULL: rbind.fill drops NULL
    # without a trace, so a model that failed on every area left a run that
    # finished with no result and no error. The rows are separated again
    # right after the loop.
    data.frame(.AREA_MODEL_ERROR = conditionMessage(e), stringsAsFactors = FALSE, check.names = FALSE)
  })

  model_failures <- .assoc_split_area_failures(result_temp)
  result_temp <- model_failures$results
  .assoc_report_area_failures(family_test, key, model_failures$messages,
                              n_succeeded = if (is.null(result_temp)) 0L else nrow(result_temp))


  # Report the actual count of non-NULL fits, not the chunk upper bound.
  # Before this change the log said "I performed: 1512 tests" even on chunks
  # where every gene was filtered out via area_to_remove or fitted to NULL,
  # which was confusing during resume runs that legitimately had 0 work left.
  n_done <- if (is.null(result_temp)) 0L else nrow(result_temp)
  if (n_done > 0L) {
    core_log_event("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
              " I performed:", n_done, " tests." )
  } else {
    core_log_event("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
              " No new tests to perform in this chunk (already cached)." )
  }

  # end-of-foreach disk snapshot (workers used save_to_disk=FALSE
  # inside the per-gene loop; here we persist the session exactly once after
  # the parallel section closes).
  core_update_session_info(ssEnv, save_to_disk = TRUE)

  # & !is.null(result_temp)
  if(exists("result_temp") & !is.null(result_temp))
  {

    # result_temp <- unique(result_temp)
    result_temp <- result_temp %>% dplyr::distinct()

    # no adjustment here any more. What this function holds is one
    # chunk - assoc_run_marker() splits a pivot at ceiling(6e6 / ncol)
    # rows - so any family it could form is a memory parameter, not a
    # statistical choice. assoc_analysis_save_results() is the only place where
    # every row of a family is together, and it computes all three levels there.
    #
    # The block removed here also split on `grepl("TOTAL", AREA_OF_TEST)`, and
    # TOTAL went with the taxonomy unification: it labelled rows built by composing aggregates
    # over a partition that is not disjoint. The predicate had been false on
    # every row since, so the two branches had quietly become one.
    colnames(result_temp) <- core_name_cleaning(colnames(result_temp))
    return(result_temp)
  }
  return(NULL)
}

#' Separate the areas whose model failed from those it fitted (internal)
#'
#' The per-area loop returns a row holding only `.AREA_MODEL_ERROR` for an area
#' whose model stopped, so that the failure survives the row binding that
#' collects the areas.
#'
#' @param result_temp the rows collected by the per-area loop, or `NULL`.
#' @return a list: `results`, the fitted rows without the error column (`NULL`
#'   when there are none), and `messages`, the error messages of the failed
#'   areas (empty when none failed).
#' @keywords internal
#' @noRd
.assoc_split_area_failures <- function(result_temp) {
  failure_column <- ".AREA_MODEL_ERROR"
  if (is.null(result_temp) || !(failure_column %in% colnames(result_temp)))
    return(list(results = result_temp, messages = character(0)))
  failed <- !is.na(result_temp[[failure_column]])
  messages <- as.character(result_temp[[failure_column]][failed])
  fitted <- result_temp[!failed, setdiff(colnames(result_temp), failure_column), drop = FALSE]
  list(results = if (nrow(fitted) == 0) NULL else fitted, messages = messages)
}

#' Stop when no area could be fitted, warn when some could not (internal)
#'
#' An area whose model fails used to be skipped with a line in the log, which
#' is right for one area whose data the model cannot take. When the model
#' fails on every area, the defect is in the model or in the request, and the
#' run used to finish with an empty result and no error: that is how two
#' mediation families went unnoticed although they had never run.
#'
#' @param family_test the family of the request, for the message.
#' @param key the region class being fitted (`MARKER`, `FIGURE`, `AREA`,
#'   `SUBAREA`), for the message.
#' @param failure_messages the error messages of the failed areas.
#' @param n_succeeded number of areas the model fitted.
#' @return `NULL`, invisibly; called for the error or the warning.
#' @keywords internal
#' @noRd
.assoc_report_area_failures <- function(family_test, key, failure_messages, n_succeeded) {
  n_failed <- length(failure_messages)
  if (n_failed == 0)
    return(invisible(NULL))
  where <- paste(c(as.character(key$MARKER), as.character(key$FIGURE),
                   as.character(key$AREA), as.character(key$SUBAREA)), collapse = " ")
  if (n_succeeded == 0)
    stop("family_test '", family_test, "' failed on all ", n_failed, " areas of ", where,
         "; the first error was: ", failure_messages[1], call. = FALSE)
  warning("family_test '", family_test, "' failed on ", n_failed, " of ", n_failed + n_succeeded,
          " areas of ", where, "; they are missing from the result. The first error was: ",
          failure_messages[1], call. = FALSE)
  invisible(NULL)
}
