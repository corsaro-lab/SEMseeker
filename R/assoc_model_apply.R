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
#' @param blocks_per_worker positive integer, how many blocks of areas each
#'   worker receives in the per-area loop. One block per worker leaves the
#'   workers that drew cheap areas idle while one block of expensive areas
#'   (adaptive permutations) runs on; more blocks let a free worker take the
#'   next one. Each block costs about 15 ms of dispatch, so 20 keeps that cost
#'   to seconds on a table of twenty thousand areas. The value does not change
#'   the results: the random seed of an area depends on its position in the
#'   loop, not on its block.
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
assoc_model_apply <- function(tempDataFrame, g_start, family_test, covariates = NULL, key, transformation_y,
  session_folder, independent_variable, samples_sql_condition,
  inference_detail = NULL, blocks_per_worker = 20L, ...)
{
  arguments <- list(...)
  if (!is.numeric(blocks_per_worker) || length(blocks_per_worker) != 1L || is.na(blocks_per_worker) ||
      blocks_per_worker < 1 || blocks_per_worker != round(blocks_per_worker))
    stop("blocks_per_worker must be one positive whole number, not ", paste(format(blocks_per_worker), collapse = ", "), ".", call. = FALSE)

  # Fase 2+3: limma_<N> and voom_<N> bypass the per-area foreach.
  # limma needs the full M x N response matrix for eBayes shrinkage to
  # mean anything; voom literally cannot estimate its mean-variance
  # trend on a 1-row matrix. assoc_model_batch_apply() fits once on the
  # whole chunk and returns N rows with the same schema the foreach
  # would have produced. The guard mirrors the dispatch=guard
  # pattern: fail fast with install hint if limma is missing.
  if (grepl("^(limma|voom)_", family_test)) {
    if (!requireNamespace("limma", quietly = TRUE)) {
      stop("family_test='", family_test,
           "' requires the 'limma' package. Install it with:\n",
           "  BiocManager::install('limma')")
    }
    return(assoc_model_batch_apply(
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
  # Rfast lives inside assoc_glm_bulk_fit(). Returns one row per probe
  # with the legacy schema (per-coef PVALUE/ESTIMATE + top-level
  # PVALUE/PVALUE_ADJ) so downstream CSV machinery doesn't change.
  if (family_test == "binomial_bulk") {
    return(assoc_glm_bulk_fit(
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
  ssEnv <- core_env_get()

  g_end <- ncol(tempDataFrame)
  transformation_x_local <- if (!is.null(inference_detail$transformation_x)) as.character(inference_detail$transformation_x) else "none"
  level_order_local <- if (!is.null(inference_detail$independent_variable_order)) as.character(inference_detail$independent_variable_order) else NULL
  prepared_data <- io_data_prepare(family_test,transformation_y,tempDataFrame, independent_variable, g_start, g_end, covariates, key, transformation_x = transformation_x_local,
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
  # The burden columns by name, as io_data_prepare() found and checked them,
  # carried over to their R-safe form.
  burden_cols <- unname(safe_cols[match(prepared_data$burden_columns, real_cols)])
  n_burden <- length(burden_cols)

  # Nothing left to test (every burden column was constant and dropped):
  # foreach would be called on an empty set, which doRNG refuses. The old
  # positional loop counted g_start:g_end backwards in this case and tested the
  # independent variable as if it were an area.
  if (n_burden == 0L) {
    core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
                   " assoc_model_apply [", key$MARKER, " ", key$FIGURE, " ",
                   key$AREA, " ", key$SUBAREA, "]: no burden column to test.")
    return(NULL)
  }

  if(ssEnv$showprogress)
    progress_bar <- progressr::progressor(along = burden_cols)
  else
    progress_bar <- ""

  to_export <- c("cols", "family_test", "covariates", "independent_variable", "shared_data", "n_burden",
    "independent_variable1stLevel", "independent_variable2ndLevel",
    "key", "transformation_y","assoc_permutation_pvalue_compute","g_end",
    "io_data_prepare","apply_stat_model_sig.formula","assoc_permutation_quantreg_run",
    "assoc_model_formula_apply", "data_distribution_info", "assoc_glm_fit", "assoc_htest_run", "assoc_htest_paired_run", "Breusch_Pagan_pvalue",
    "progress_bar","progression_index", "progression", "progressor_uuid", "owner_session_uuid", "trace","signal_values","ssEnv","g_start",
    "assoc_model_execute", "assoc_family_dichotomous_is", "core_log_event_write","mediate","mediation","core_env_get","core_env_update", "samples_sql_condition",
    # 2026-06-09: safe_to_real mapping must reach each foreach worker
    "safe_to_real")

  result_columns <- c(.REGION_CLASS_COLS, "AREA_OF_TEST", "CI.LOWER", "CI.UPPER", "PVALUE", "STATISTIC_PARAMETER", "AIC_VALUE", "RESIDUALS", "SHAPIRO_PVALUE", "R_MODEL", "STD.ERROR", "N_PERMUTATIONS", "N_PERMUTATIONS_TEST")
  core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"),  " Starting foreach with: ", n_burden, " items")

  core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"), " I'll perform:", n_burden," tests." )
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
  # burdenValue is the iteration variable of the foreach below, bound by
  # foreach in each task; declared here so that R CMD check does not read it
  # as a global variable.
  burdenValue <- NULL
  burden_column <- NULL
  # What travels to the workers. Exported objects are copied whole into every
  # block of areas, so exporting the table made each block carry every area
  # (measured on a 46 MB table: 0.2 s for 2 blocks, 21 s for 400). The columns
  # shared by every model (independent variable, covariates) are exported; the
  # values of each area travel as an iteration argument, so a block carries
  # the columns of its own areas and nothing more.
  shared_data <- tempDataFrame[, setdiff(cols, burden_cols), drop = FALSE]
  burden_values <- as.list(tempDataFrame[, burden_cols, drop = FALSE])
  rm(tempDataFrame)
  result_temp <- foreach::foreach(
    burdenValue = burden_cols,
    burden_column = burden_values,
    .combine = plyr::rbind.fill,
    .export = to_export,
    .packages = "SEMseeker",
    .options.future = list(scheduling = blocks_per_worker)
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
    core_env_update(ssEnv, save_to_disk = FALSE)
    ssEnv <- core_env_get()
    # The table of this area's model: the shared columns and its own.
    area_data_frame <- shared_data
    area_data_frame[[burdenValue]] <- burden_column

    if(ssEnv$showprogress)
      progress_bar(sprintf("doing genomic area: %s", stringr::str_pad(burdenValue, 10, pad = " ")))

    if(!is.null(area_data_frame[,burdenValue]) & length(unique(area_data_frame[,burdenValue]))>=2){

      #
      sig.formula <- assoc_model_formula_apply(family_test, burdenValue, independent_variable, covariates)
      model_result <- assoc_model_execute(family_test, area_data_frame, sig.formula, burdenValue, independent_variable, transformation_y, (n_burden <= 10), samples_sql_condition, key)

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
      # local_result$bartlett.pvalue <- data_distribution_info(family_test, area_data_frame, burdenValue, independent_variable)

      if (assoc_family_dichotomous_is(family_test))
      {
        #
        selector <- area_data_frame[, independent_variable]==independent_variable1stLevel
        independent_variableData1stLevel <- stats::na.omit(area_data_frame[selector,burdenValue])
        selector <- area_data_frame[, independent_variable]==independent_variable2ndLevel
        independent_variableData2ndLevel <- stats::na.omit(area_data_frame[selector,burdenValue])

        if(length(stats::na.omit(independent_variableData2ndLevel))==0 | length(stats::na.omit(independent_variableData1stLevel))==0)
        {
          core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"), " I skip this test because one of the two groups is empty." )
          colnames(local_result) <- toupper(colnames(local_result))
          local_result$PVALUE <- NA
        }
      }

      if (!assoc_family_dichotomous_is(family_test))
      {
        dependentVariableData <- as.numeric(stats::na.omit(area_data_frame[!is.na(area_data_frame[,independent_variable]),burdenValue]))
        independent_variableData <- as.numeric(stats::na.omit(area_data_frame[  ,independent_variable]))

        if(sum(is.na(dependentVariableData)>0) | sum(is.na(independent_variableData)))
        {
          core_log_event_write("ERROR: ", format(Sys.time(), "%a %b %d %X %Y"), "The submitted data are not factorial or numeric.")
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
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
              " Skipping area '", if(exists("burdenValue")) burdenValue else "?",
              "': ", conditionMessage(e))
    # A row carrying only the error, instead of NULL: rbind.fill drops NULL
    # without a trace, so a model that failed on every area left a run that
    # finished with no result and no error. The rows are separated again
    # right after the loop.
    data.frame(.AREA_MODEL_ERROR = conditionMessage(e), stringsAsFactors = FALSE, check.names = FALSE)
  })

  model_failures <- .assoc_model_area_failure_split(result_temp)
  result_temp <- model_failures$results
  .assoc_model_area_failure_report(family_test, key, model_failures$messages,
                              n_succeeded = if (is.null(result_temp)) 0L else nrow(result_temp))

  # Report the actual count of non-NULL fits, not the chunk upper bound.
  # Before this change the log said "I performed: 1512 tests" even on chunks
  # where every gene was filtered out via area_to_remove or fitted to NULL,
  # which was confusing during resume runs that legitimately had 0 work left.
  n_done <- if (is.null(result_temp)) 0L else nrow(result_temp)
  if (n_done > 0L) {
    core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
              " I performed:", n_done, " tests." )
  } else {
    core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
              " No new tests to perform in this chunk (already cached)." )
  }

  # end-of-foreach disk snapshot (workers used save_to_disk=FALSE
  # inside the per-gene loop; here we persist the session exactly once after
  # the parallel section closes).
  core_env_update(ssEnv, save_to_disk = TRUE)

  # & !is.null(result_temp)
  if(exists("result_temp") & !is.null(result_temp))
  {

    # result_temp <- unique(result_temp)
    result_temp <- result_temp %>% dplyr::distinct()

    # no adjustment here any more. What this function holds is one
    # chunk - assoc_marker_run() splits a pivot at ceiling(6e6 / ncol)
    # rows - so any family it could form is a memory parameter, not a
    # statistical choice. assoc_result_save() is the only place where
    # every row of a family is together, and it computes all three levels there.
    #
    # The block removed here also split on `grepl("TOTAL", AREA_OF_TEST)`, and
    # TOTAL went with the taxonomy unification: it labelled rows built by composing aggregates
    # over a partition that is not disjoint. The predicate had been false on
    # every row since, so the two branches had quietly become one.
    colnames(result_temp) <- core_name_clean(colnames(result_temp))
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
.assoc_model_area_failure_split <- function(result_temp) {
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
.assoc_model_area_failure_report <- function(family_test, key, failure_messages, n_succeeded) {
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

# batch path for limma_<N> and voom_<N>.
#
# Why a separate batch path:
#   - Per-area limma (one area at a time) feeds lmFit a 1-row matrix, so
#     eBayes shrinkage collapses to OLS t-stat - same answer as
#     stats::lm(), no statistical gain.
#   - voom literally cannot work per-area: the precision weights come
#     from the empirical mean-variance trend estimated ACROSS areas. A
#     1-row matrix has no trend to fit.
# Batch mode calls lmFit (or voom + lmFit) once on the whole M x N
# response matrix (M genes / areas, N samples), then eBayes, then
# extracts per-area results in the same schema assoc_model_apply would
# have returned area-by-area.
#
# Architectural placement: apply_stat_model.R early-returns into this
# function when family_test matches '^(limma|voom)_'. The per-area
# assoc_limma_fit() from Fase 1 stays in place for the direct
# assoc_model_execute() entry point used by unit tests; it is NOT reached
# during a normal pipeline run because the dispatch happens upstream
# in apply_stat_model.R.

#' Fit a batch limma / voom model across all genomic areas at once.
#'
#' @param tempDataFrame data.frame after io_data_prepare(); rows are
#'   samples, columns are: independent variable + covariates + one
#'   column per genomic area (the burden for that area).
#' @param g_start integer index of the first area column (everything
#'   before it is sample-level metadata: IV + covariates).
#' @param family_test character, of the form 'limma_<degree>' or
#'   'voom_<degree>' (optional '_<partition>' suffix is ignored -
#'   eBayes shrinkage replaces train/test holdout).
#' @param covariates character vector of covariate column names.
#' @param key data.frame row carrying MARKER/FIGURE/AREA/SUBAREA.
#' @param transformation_y character label for the y-side transformation
#'   (currently passed through unchanged in the output row).
#' @param independent_variable character, single column name.
#' @param ... ignored (kept for caller-symmetry with assoc_model_apply).
#'
#' @return data.frame with one row per kept area. Returns NULL when
#'   the design matrix can't be built or limma::lmFit fails on every
#'   area.
#'
#' @keywords internal
#' @noRd
assoc_model_batch_apply <- function(tempDataFrame, g_start, family_test,
                                    covariates = NULL, key,
                                    transformation_y,
                                    session_folder,
                                    independent_variable,
                                    samples_sql_condition,
                                    inference_detail = NULL, ...) {

  # Parser: <engine>_<degree>[_<partition>]
  parts  <- unlist(strsplit(as.character(family_test), "_"))
  engine <- parts[1]
  if (!engine %in% c("limma", "voom") || length(parts) < 2L) {
    core_log_event_write("ERROR: ", format(Sys.time(), "%a %b %d %X %Y"),
              " assoc_model_batch_apply: malformed family_test='", family_test, "'")
    return(NULL)
  }
  degree <- suppressWarnings(as.integer(parts[2]))
  if (is.na(degree) || degree < 1L) {
    core_log_event_write("ERROR: ", format(Sys.time(), "%a %b %d %X %Y"),
              " assoc_model_batch_apply: family_test='", family_test,
              "' has invalid degree.")
    return(NULL)
  }
  partition_percentage <- if (length(parts) >= 3L)
    suppressWarnings(as.numeric(parts[3])) else 1
  if (is.na(partition_percentage)) partition_percentage <- 1

  # Same pre-processing the per-area path runs
  transformation_x_local <- if (!is.null(inference_detail$transformation_x)) as.character(inference_detail$transformation_x) else "none"
  level_order_local <- if (!is.null(inference_detail$independent_variable_order))
    as.character(inference_detail$independent_variable_order) else NULL
  prepared <- io_data_prepare(family_test, transformation_y, tempDataFrame,
                                independent_variable, g_start, ncol(tempDataFrame),
                                covariates, key,
                                transformation_x = transformation_x_local,
                                independent_variable_order = level_order_local)
  tempDataFrame <- prepared$tempDataFrame

  # The burden columns by name, as io_data_prepare() found and checked them.
  area_cols <- prepared$burden_columns
  if (length(area_cols) == 0L) return(NULL)

  # Drop areas with no variance - uninformative, would crash lmFit.
  area_keep <- vapply(area_cols, function(a) {
    v <- tempDataFrame[, a]
    length(unique(v[!is.na(v)])) >= 2L
  }, logical(1))
  area_cols <- area_cols[area_keep]
  if (length(area_cols) == 0L) {
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
              " assoc_model_batch_apply: no informative areas after constant-burden filter.")
    return(NULL)
  }

  # Drop samples with NA in IV or covariates
  use_iv <- c(independent_variable, covariates)
  use_iv <- use_iv[nzchar(use_iv) & use_iv %in% colnames(tempDataFrame)]
  keep_rows <- stats::complete.cases(tempDataFrame[, use_iv, drop = FALSE])
  td <- tempDataFrame[keep_rows, , drop = FALSE]
  min_n <- degree + length(covariates) + 2L
  if (nrow(td) < min_n) {
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
              " assoc_model_batch_apply: too few complete samples (",
              nrow(td), " < ", min_n, ") - skip.")
    return(NULL)
  }

  # Design matrix: poly(IV, degree) + covariates. Use 'I_<IV>_<n>'
  # naming to match the assoc_polynomial_fit CSV schema.
  iv_vec <- as.numeric(td[, independent_variable])
  poly_mat <- stats::poly(iv_vec, degree, raw = TRUE)
  colnames(poly_mat) <- paste0("I_", independent_variable, "_", seq_len(degree))

  cov_used <- character(0)
  if (length(covariates) > 0L && any(nzchar(covariates))) {
    cov_used <- intersect(covariates[nzchar(covariates)], colnames(td))
    if (length(cov_used) > 0L) {
      cov_mat <- as.matrix(td[, cov_used, drop = FALSE])
      design  <- cbind(`(Intercept)` = 1, poly_mat, cov_mat)
    } else {
      design <- cbind(`(Intercept)` = 1, poly_mat)
    }
  } else {
    design <- cbind(`(Intercept)` = 1, poly_mat)
  }

  # Response matrix: M areas x N samples. An empty burden cell follows the
  # one rule for pivot values (assoc_data_empty_cell_fill).
  y_mat <- t(as.matrix(td[, area_cols, drop = FALSE]))
  y_mat <- assoc_data_empty_cell_fill(y_mat, key$MARKER)
  rownames(y_mat) <- area_cols
  mode(y_mat) <- "numeric"

  # Fit
  if (engine == "voom") {
    voom_obj <- tryCatch(limma::voom(y_mat, design),
                          error = function(e) {
                            core_log_event_write("ERROR: ", format(Sys.time(), "%a %b %d %X %Y"),
                                      " voom failed: ", conditionMessage(e))
                            NULL
                          })
    if (is.null(voom_obj)) return(NULL)
    fit <- limma::lmFit(voom_obj, design)
    r_model_label <- "limma::voom+lmFit+eBayes"
  } else {
    fit <- tryCatch(limma::lmFit(y_mat, design),
                     error = function(e) {
                       core_log_event_write("ERROR: ", format(Sys.time(), "%a %b %d %X %Y"),
                                 " lmFit failed: ", conditionMessage(e))
                       NULL
                     })
    if (is.null(fit)) return(NULL)
    r_model_label <- "limma::lmFit+eBayes"
  }
  fit <- limma::eBayes(fit)

  # Extract per-area results matching the schema assoc_model_apply
  # would have returned area-by-area through assoc_polynomial_fit:
  #   MARKER, FIGURE, AREA, SUBAREA, AREA_OF_TEST,
  #   PL_DEGREE, PL_PERC, R_MODEL,
  #   FAMILY_TEST, TRANSFORMATION_Y, INDEPENDENT_VARIABLE, COVARIATES,
  #   then per-coefficient PVALUE + ESTIMATE columns with the same
  #   name-cleaning the polynomial path uses, finally a top-level
  #   PVALUE column equal to the first poly-term coefficient pvalue
  #   (so the existing FDR + selector machinery in assoc_model_apply's
  #   caller works without changes).
  coef_names <- colnames(fit$coefficients)

  build_pname <- function(cn) {
    pn <- core_name_clean(paste0(cn, "_pvalue"))
    pn <- core_name_clean(gsub("_STATS_POLY_EVAL_PARSE_TEXT_EQ", "", pn))
    pn <- core_name_clean(gsub("_RAW_EQ_TRUE", "", pn))
    pn <- core_name_clean(gsub("INDEPENDENT_VARIABLE", independent_variable, pn))
    pn
  }
  build_ename <- function(cn) {
    en <- core_name_clean(paste0(cn, "_estimate"))
    en <- core_name_clean(gsub("_STATS_POLY_EVAL_PARSE_TEXT_EQ", "", en))
    en <- core_name_clean(gsub("_RAW_EQ_TRUE", "", en))
    en <- core_name_clean(gsub("INDEPENDENT_VARIABLE", independent_variable, en))
    en
  }
  pnames <- vapply(coef_names, build_pname, character(1))
  enames <- vapply(coef_names, build_ename, character(1))

  cov_label <- if (length(cov_used) > 0L) paste(cov_used, collapse = "+") else ""

  result_temp <- data.frame(
    MARKER               = rep(as.character(key$MARKER),  length(area_cols)),
    FIGURE               = rep(as.character(key$FIGURE),  length(area_cols)),
    AREA                 = rep(as.character(key$AREA),    length(area_cols)),
    SUBAREA              = rep(as.character(key$SUBAREA), length(area_cols)),
    AREA_OF_TEST         = area_cols,
    PL_DEGREE            = degree,
    PL_PERC              = partition_percentage,
    R_MODEL              = r_model_label,
    FAMILY_TEST          = as.character(family_test),
    TRANSFORMATION_Y     = as.character(transformation_y),
    INDEPENDENT_VARIABLE = as.character(independent_variable),
    COVARIATES           = cov_label,
    stringsAsFactors     = FALSE
  )
  for (i in seq_along(coef_names)) {
    result_temp[[pnames[i]]] <- fit$p.value[, i]
    result_temp[[enames[i]]] <- fit$coefficients[, i]
  }

  # 2026-06-09: emit eBayes-derived goodness-of-fit metrics
  # registered in metrics_properties.rda. These replace R²/R²_adj for the
  # limma/voom batch path (R² isn't natively returned by lmFit and is
  # not the canonical limma diagnostic anyway).
  #   T_STAT_MODERATED: moderated t-stat for the first non-intercept coef
  #     (per-area; positive = positive effect direction). Higher |t| = stronger
  #     evidence per row.
  #   B_STATISTIC: log-odds posterior of differential expression (limma's lods),
  #     same coef. Pseudo-R² analog: Higher = stronger evidence.
  #   F_STAT_MODERATED: moderated F for the joint contrast of ALL non-intercept
  #     coefs (e.g. poly_1 + poly_2 → "parabolic effect present?"). Per row.
  #   POSTERIOR_RESIDUAL_VAR: s2.post - posterior residual variance per area.
  #     Lower = better fit; useful as a diagnostic alongside the t-stat.
  if (ncol(fit$coefficients) >= 2L) {
    result_temp$T_STAT_MODERATED <- as.numeric(fit$t[, 2L])
    if (!is.null(fit$lods)) {
      result_temp$B_STATISTIC <- as.numeric(fit$lods[, 2L])
    }
  }
  # Joint F-statistic across ALL non-intercept coefs (i.e. excluding intercept).
  # Computed lazily - only when degree >= 2 since for degree 1 it equals t².
  if (ncol(fit$coefficients) >= 3L) {
    coef_idx_no_intercept <- seq_len(ncol(fit$coefficients))[-1L]
    f_obj <- tryCatch(
      limma::topTable(fit, number = Inf, sort.by = "none"),
      error = function(e) NULL
    )
    if (!is.null(f_obj) && "F" %in% colnames(f_obj)) {
      f_obj <- f_obj[rownames(fit$coefficients), , drop = FALSE]
      result_temp$F_STAT_MODERATED <- as.numeric(f_obj[, "F"])
    }
  }
  if (!is.null(fit$s2.post)) {
    result_temp$POSTERIOR_RESIDUAL_VAR <- as.numeric(fit$s2.post)
  }

  # Top-level PVALUE = first non-intercept (= first poly term) pvalue,
  # so the BH adjustment + significativity selector in the assoc_model_apply
  # caller path can hook into it the same way it does for polynomial.
  first_poly_pcol <- pnames[2L]  # coef 1 methods::is (Intercept), coef 2 is poly_1
  if (!is.null(first_poly_pcol) && first_poly_pcol %in% colnames(result_temp)) {
    result_temp$PVALUE <- result_temp[[first_poly_pcol]]
  }

  colnames(result_temp) <- core_name_clean(colnames(result_temp))
  result_temp
}

# lazy / low-memory batch path for limma_<N> and voom_<N>.
#
# Why a separate function: apply_stat_model_batch.R receives a fully
# materialised, transposed, sample-merged tempDataFrame that the caller
# (assoc_marker_run) builds with the standard
#   tempDataFrame <- as.data.frame(dplyr::collect(pivot_lazy))
#   ... t() ... merge(sample_sheet, ...)
# pipeline. Even at GENE/WHOLE scale (~17 k genes × ~500 samples
# ≈ 70 MB raw) that path peaks around 4×-5× the raw size in R memory
# alone, plus the engine-side frame that stays alive in parallel.
# Smoke SIGNAL@PROBE (366 k × 500 ≈ 1.4 GB raw) ran to 45 GB before
# lmFit was even called and was OOM-killed at ~60 GB.
#
# This function takes the pivot as a lazy table of the data engine,
# applies the area_to_remove filter LAZILY, materialises only ONE
# R matrix (genes × samples), and explicitly rm()+gc()'s the collected
# frame before lmFit so the peak working set drops to roughly:
#   collected frame     ≈ 1×  raw  (released column by column)
#   R y_mat             ≈ 1×  raw  (the single matrix lmFit sees)
#   design + lmFit work  small
# i.e. ~3×-4× the raw size at peak vs ~30× on the legacy path.

#' Lazy batch fit for limma_<N> and voom_<N>.
#'
#' @param pivot_lazy lazy table of the data engine (`tbl_lazy`). The annotated AREA-level pivot
#'   for one (MARKER, FIGURE, AREA, SUBAREA) key, with at least an
#'   AREA column and one column per sample.
#' @param sample_sheet data.frame. Per-sample metadata returned by
#'   sem_study_analysis_prepare(); must contain Sample_ID, the
#'   independent variable, and any covariates referenced.
#' @param family_test character, of the form 'limma_<degree>' or
#'   'voom_<degree>' (optional '_<partition>' suffix is ignored).
#' @param covariates character vector of covariate column names.
#' @param key data.frame row carrying MARKER/FIGURE/AREA/SUBAREA.
#' @param transformation_y character label passed through unchanged.
#' @param independent_variable character, single column name.
#' @param area_to_remove character. AREA values to skip (resume cache).
#' @param ... ignored (kept for caller-symmetry).
#'
#' @return data.frame with one row per kept area, same schema
#'   assoc_model_batch_apply() returns. NULL on degenerate input.
#'
#' @keywords internal
#' @noRd
assoc_model_batch_lazy_apply <- function(pivot_lazy,
                                         sample_sheet,
                                         family_test,
                                         covariates = NULL,
                                         key,
                                         transformation_y,
                                         independent_variable,
                                         area_to_remove = character(0),
                                         ...) {

  # Parser: <engine>_<degree>[_<partition>]
  parts  <- unlist(strsplit(as.character(family_test), "_"))
  engine <- parts[1]
  if (!engine %in% c("limma", "voom") || length(parts) < 2L) {
    core_log_event_write("ERROR: ", format(Sys.time(), "%a %b %d %X %Y"),
              " assoc_model_batch_lazy_apply: malformed family_test='",
              family_test, "'")
    return(NULL)
  }
  degree <- suppressWarnings(as.integer(parts[2]))
  if (is.na(degree) || degree < 1L) {
    core_log_event_write("ERROR: ", format(Sys.time(), "%a %b %d %X %Y"),
              " assoc_model_batch_lazy_apply: invalid degree in '",
              family_test, "'")
    return(NULL)
  }
  partition_percentage <- if (length(parts) >= 3L)
    suppressWarnings(as.numeric(parts[3])) else 1
  if (is.na(partition_percentage)) partition_percentage <- 1

  # Drop genomic-coord and probe-metadata columns LAZILY - no
  # materialisation yet.
  schema_names <- colnames(pivot_lazy)
  drop_cols <- intersect(schema_names,
                          c("CHR", "START", "END", "PROBE",
                            anno_probe_id_flag_column_list()))
  if (length(drop_cols) > 0L) {
    pivot_lazy <- dplyr::select(pivot_lazy, -dplyr::all_of(drop_cols))
  }

  # resume: filter out areas already in the on-disk CSV.
  # 2026-06-09: no more gsub("-","_") normalisation on either
  # side - names stay pass-through from the upstream annotation. The
  # downstream CSV and the pivot AREA column carry identical raw names,
  # so the match is exact. A filter, not an anti-join: the engine keeps
  # the order of the rows through a filter, and a join does not.
  if (length(area_to_remove) > 0L) {
    pivot_lazy <- dplyr::filter(pivot_lazy, !(.data$AREA %in% !!as.character(area_to_remove)))
  }

  # 2026-06-09: apply transformation_y + universal
  # degenerate-burden filter LAZILY before materialisation. Before this
  # change the lazy path silently skipped io_data_prepare() entirely,
  # so any `transformation_y` ≠ "none" on a limma_/voom_ inference_detail
  # produced a CSV with UN-transformed values (silent bug), and rows with
  # var(Y) == 0 made it through to lmFit producing NaN t-stats. See
  # `io_data_lazy_prepare()` for the data-engine equivalent of the
  # R-side `io_data_prepare()` Y-side transformations + filter.
  # Unifying the two paths into one API is still to be done.
  schema_pre <- colnames(pivot_lazy)
  sample_cols_pre <- setdiff(schema_pre, c("AREA", "PROBE", "CHR", "START", "END",
                                            anno_probe_id_flag_column_list()))
  pivot_lazy <- io_data_lazy_prepare(
    pivot_lazy        = pivot_lazy,
    sample_cols       = sample_cols_pre,
    transformation_y  = transformation_y,
    apply_degenerate_filter = TRUE,
    key               = key,
    family_test       = family_test
  )

  # 2026-06-09: SEPARATE LAZY PREP FROM FIT.
  # We need n_genes + sample_cols BEFORE materialising y_mat so the
  # memory gate can decide monolithic vs chunked. Both pieces are
  # discoverable lazily - the column names give us the sample columns, a
  # count gives us the row count without ever pulling values into R.
  schema_post <- colnames(pivot_lazy)
  sample_cols_all <- setdiff(schema_post, c("AREA", "PROBE", "CHR", "START", "END",
                                              anno_probe_id_flag_column_list()))
  n_genes <- as.integer(dplyr::pull(dplyr::collect(dplyr::summarise(pivot_lazy, n = dplyr::n())), "n")[1])
  if (is.na(n_genes) || n_genes == 0L) {
    core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
              " assoc_model_batch_lazy_apply: nothing left after resume",
              " filter for ", key$MARKER, "/", key$FIGURE, "/",
              key$AREA, "/", key$SUBAREA, ".")
    return(NULL)
  }

  # Align sample_sheet to the lazy pivot's sample columns. Drop samples
  # without a matching row OR with NA in IV/covariates. This is the
  # same logic that used to operate on the materialised y_mat - pulled
  # forward so we can compute the design BEFORE the memory gate.
  ss <- sample_sheet[match(sample_cols_all,
                            as.character(sample_sheet$Sample_ID)), , drop = FALSE]
  use_iv <- c(independent_variable, covariates)
  use_iv <- use_iv[nzchar(use_iv) & use_iv %in% colnames(ss)]
  keep <- !is.na(ss$Sample_ID) &
          stats::complete.cases(ss[, use_iv, drop = FALSE])
  if (sum(keep) < (degree + length(covariates) + 2L)) {
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
              " assoc_model_batch_lazy_apply: too few complete samples (",
              sum(keep), " < ", degree + length(covariates) + 2L, ")")
    return(NULL)
  }
  ss <- ss[keep, , drop = FALSE]
  sample_cols_kept <- sample_cols_all[keep]

  # Design matrix: poly(IV, degree, raw=TRUE) + covariates. Name the
  # polynomial columns the same way assoc_polynomial_fit's
  # I(...) formula winds up after core_name_clean - 'I_<IV>_<deg>' - so
  # the CSV columns landed by build_pname/build_ename match the
  # polynomial CSV schema bit-for-bit.
  iv_vec <- as.numeric(ss[, independent_variable])
  poly_mat <- stats::poly(iv_vec, degree, raw = TRUE)
  colnames(poly_mat) <- paste0("I_", independent_variable, "_", seq_len(degree))

  cov_used <- character(0)
  if (length(covariates) > 0L && any(nzchar(covariates))) {
    cov_used <- intersect(covariates[nzchar(covariates)], colnames(ss))
  }
  if (length(cov_used) > 0L) {
    cov_mat <- as.matrix(ss[, cov_used, drop = FALSE])
    design  <- cbind(`(Intercept)` = 1, poly_mat, cov_mat)
  } else {
    design <- cbind(`(Intercept)` = 1, poly_mat)
  }

  # ---- MEMORY GATE & DISPATCH ----
  # Decides if a monolithic lmFit fits in budget. Chunked path activates
  # when the monolithic y_mat would push past
  # `total_RAM × SEMSEEKER_BULK_MODEL_MEM_FRACTION` (default 0.6).
  ssEnv_local      <- tryCatch(core_env_get(), error = function(e) NULL)
  tech_is_longread <- !is.null(ssEnv_local$tech) &&
                       ssEnv_local$tech %in% c("WGBS", "LONGREAD")
  memgate <- .core_bulk_model_memory_check(
    n_probes  = n_genes,
    n_samples = length(sample_cols_kept),
    n_coef    = ncol(design)
  )
  core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
            " assoc_model_batch_lazy_apply ", family_test,
            " [", key$MARKER, "/", key$FIGURE, "/", key$AREA, "/",
            key$SUBAREA, "] gate decision=", memgate$decision,
            " (mono=", round(memgate$mono_peak_GB, 1),
            " GB | chunk=", round(memgate$chunk_peak_GB, 1),
            " GB | avail=", round(memgate$available_GB, 1), " GB)")

  fit <- switch(memgate$decision,
    "monolithic" = assoc_lmfit_monolithic_run(
      pivot_lazy        = pivot_lazy,
      sample_cols_kept  = sample_cols_kept,
      design            = design,
      engine            = engine,
      key               = key,
      family_test       = family_test
    ),
    "chunked"    = assoc_lmfit_chr_chunked_run(
      pivot_lazy        = pivot_lazy,
      sample_cols_kept  = sample_cols_kept,
      design            = design,
      engine            = engine,
      key               = key,
      family_test       = family_test,
      probe_features    = if (!tech_is_longread)
                            tryCatch(anno_probe_features_get("PROBE"),
                                      error = function(e) NULL) else NULL,
      tech_is_longread  = tech_is_longread
    ),
    "abort"      = {
      stop(sprintf(
        "assoc_model_batch_lazy_apply: even the biggest chunk's lmFit exceeds budget on [%s/%s/%s/%s]. needed=%.1f GB (chunk peak), avail=%.1f GB. Raise SEMSEEKER_BULK_MODEL_MEM_FRACTION or move to a bigger machine.",
        key$MARKER, key$FIGURE, key$AREA, key$SUBAREA,
        memgate$chunk_peak_GB, memgate$available_GB
      ))
    }
  )
  if (is.null(fit)) return(NULL)

  r_model_label <- if (engine == "voom") "limma::voom+lmFit+eBayes"
                   else                  "limma::lmFit+eBayes"
  area_cols <- rownames(fit$coefficients)
  fit <- limma::eBayes(fit)

  # Build the result data.frame in the same schema assoc_model_batch_apply
  # returns - same column names, so the FDR + selector machinery in
  # assoc_result_save() picks them up unchanged.
  coef_names <- colnames(fit$coefficients)

  build_pname <- function(cn) {
    pn <- core_name_clean(paste0(cn, "_pvalue"))
    pn <- core_name_clean(gsub("_STATS_POLY_EVAL_PARSE_TEXT_EQ", "", pn))
    pn <- core_name_clean(gsub("_RAW_EQ_TRUE", "", pn))
    pn <- core_name_clean(gsub("INDEPENDENT_VARIABLE", independent_variable, pn))
    pn
  }
  build_ename <- function(cn) {
    en <- core_name_clean(paste0(cn, "_estimate"))
    en <- core_name_clean(gsub("_STATS_POLY_EVAL_PARSE_TEXT_EQ", "", en))
    en <- core_name_clean(gsub("_RAW_EQ_TRUE", "", en))
    en <- core_name_clean(gsub("INDEPENDENT_VARIABLE", independent_variable, en))
    en
  }
  pnames <- vapply(coef_names, build_pname, character(1))
  enames <- vapply(coef_names, build_ename, character(1))

  cov_label <- if (length(cov_used) > 0L) paste(cov_used, collapse = "+") else ""

  result_temp <- data.frame(
    MARKER               = rep(as.character(key$MARKER),  length(area_cols)),
    FIGURE               = rep(as.character(key$FIGURE),  length(area_cols)),
    AREA                 = rep(as.character(key$AREA),    length(area_cols)),
    SUBAREA              = rep(as.character(key$SUBAREA), length(area_cols)),
    AREA_OF_TEST         = area_cols,
    PL_DEGREE            = degree,
    PL_PERC              = partition_percentage,
    R_MODEL              = r_model_label,
    FAMILY_TEST          = as.character(family_test),
    TRANSFORMATION_Y     = as.character(transformation_y),
    INDEPENDENT_VARIABLE = as.character(independent_variable),
    COVARIATES           = cov_label,
    stringsAsFactors     = FALSE
  )
  for (i in seq_along(coef_names)) {
    result_temp[[pnames[i]]] <- fit$p.value[, i]
    result_temp[[enames[i]]] <- fit$coefficients[, i]
  }

  first_poly_pcol <- pnames[2L]  # coef 1 methods::is (Intercept), coef 2 is poly_1
  if (!is.null(first_poly_pcol) && first_poly_pcol %in% colnames(result_temp)) {
    result_temp$PVALUE <- result_temp[[first_poly_pcol]]
  }

  colnames(result_temp) <- core_name_clean(colnames(result_temp))

  # Release the heavy locals BEFORE the function returns. The MArrayLM
  # carries several gene-sized matrices; without explicit cleanup the
  # next batch piles a fresh fit on top of the previous one (R's GC
  # is lazy), driving the process into Jetsam OOM by the second
  # batch (limma_2 SIGNAL@PROBE, 2026-06-05). y_mat is now released
  # inside `assoc_lmfit_monolithic_run()` / `assoc_lmfit_chr_chunked_run()`.
  rm(fit, design)
  if (exists("poly_mat", inherits = FALSE)) rm(poly_mat)
  if (exists("cov_mat",  inherits = FALSE)) rm(cov_mat)
  gc(verbose = FALSE)

  result_temp
}

#' The model formula of one request row (internal)
#'
#' Every family reads its data through one formula, and which side the marker
#' sits on depends on the family: the tests and the correlations compare the
#' marker across the independent variable, the regressions and the mediation
#' models explain the marker with the variable and the covariates, and the
#' binomial and multinomial models explain the variable with the marker. One
#' builder keeps that choice in one place. Families dispatched before this
#' point (limma, voom, binomial_bulk) do not reach it.
#'
#' @param family_test the \code{family_test} of the request, with its
#'   parameters (for example \code{"quantreg_0.5"}).
#' @param burdenValue name of the column holding the marker value of each
#'   sample.
#' @param independent_variable name of the sample sheet column tested.
#' @param covariates character vector of covariate column names; \code{NULL}
#'   or empty when the request has none.
#' @return a formula. A family with no branch here leaves it unbuilt, which
#'   stops the caller.
#' @keywords internal
#' @noRd
assoc_model_formula_apply <- function (family_test, burdenValue, independent_variable, covariates)
{

  if(grepl("wilcoxon.paired",family_test) | grepl("t.test.paired",family_test))
  {
    predictors <- independent_variable
    sig.formula <- stats::as.formula(paste0(burdenValue,"~", predictors, sep=""))
  }

  #
  if(family_test=="wilcoxon" | family_test=="t.test" | family_test =="jsd" | family_test=="chisq.test" | family_test=="fisher.test" | family_test=="kruskal.test")
  {
    predictors <- independent_variable
    sig.formula <- stats::as.formula(paste0(burdenValue,"~", predictors, sep=""))
  }

  if(grepl("mean-permutation",family_test) | grepl("quantile-permutation",family_test) | grepl("spearman-permutation",family_test) )
  {
    predictors <- independent_variable
    sig.formula <- stats::as.formula(paste0(burdenValue,"~", predictors, sep=""))
  }

  if( family_test=="pearson" | family_test=="kendall" | family_test=="spearman")
  {
    predictors <- independent_variable
    sig.formula <- stats::as.formula(paste0(burdenValue,"~", predictors, sep=""))
  }

  if ( family_test=="multinomial" | family_test=="binomial")
  {
    # inversion of roles for variable
    if(is.null(covariates) || length(covariates)==0)
    {
      predictors <- burdenValue
    } else
    {
      predictors <- paste0(paste0(c(burdenValue, covariates),collapse="+", sep=""))
    }
    sig.formula <- stats::as.formula(paste0(independent_variable,"~", predictors, sep=""))
  }

  if(family_test=="gaussian" | family_test=="poisson" | grepl("quantreg", family_test) | grepl("polynomial",family_test) | grepl("exp",family_test)
    | grepl("pow10",family_test) | grepl("log10",family_test) | grepl("log",family_test) | grepl("mediation-ridge",family_test)
    # mediation-linear reads the same "mediator ~ outcome + treatment +
    # covariates" formula as mediation-ridge and mediation-quantreg. It had no
    # branch here, so the formula was never built and every request with this
    # family stopped on "object 'sig.formula' not found".
    | grepl("mediation-linear",family_test) )
  {
    if(is.null(covariates) || length(covariates)==0)
      predictors <- independent_variable
    else
      predictors <- paste0(paste0(c(independent_variable, covariates),collapse="+", sep=""))
    sig.formula <- stats::as.formula(paste0(burdenValue,"~", predictors, sep=""))
  }

  return (sig.formula)
}

assoc_model_execute <- function(family_test, tempDataFrame, sig.formula, burdenValue, independent_variable, transformation_y="", plot=FALSE,
  samples_sql_condition="", key=c()){

  area <- as.character(key$AREA)
  subarea <- as.character(key$SUBAREA)
  marker <- as.character(key$MARKER)
  figure <- as.character(key$FIGURE)

  samples_sql_condition <- as.character(samples_sql_condition)
  transformation_y <- as.character(transformation_y)
  family_test <- as.character(family_test)
  # model_result <- data.frame()
  #
  # tryCatch({
  if( family_test=="binomial" | family_test=="poisson" | family_test=="gaussian")
    model_result <- assoc_glm_fit(family_test, tempDataFrame, sig.formula, transformation_y, plot , samples_sql_condition=samples_sql_condition,key)

  if(family_test=="wilcoxon" | family_test=="t.test" | family_test=="pearson" | family_test=="kendall" | family_test=="spearman" | family_test=="jsd"
    | family_test=="chisq.test" | family_test=="fisher.test" | family_test=="kruskal.test" | family_test=="bartlett.test")
    model_result <- assoc_htest_run(family_test =  family_test, tempDataFrame =  tempDataFrame, sig.formula =  sig.formula,
      burdenValue = burdenValue, independent_variable = independent_variable, transformation_y =  transformation_y, plot =  plot,
      samples_sql_condition = samples_sql_condition, key)

  if (grepl("wilcoxon.paired",family_test) | grepl("t.test.paired",family_test ))
    model_result <- assoc_htest_paired_run(family_test, tempDataFrame, sig.formula,burdenValue,independent_variable, transformation_y, plot, samples_sql_condition=samples_sql_condition,key)

  if(grepl("mean-permutation",family_test))
    model_result <- assoc_permutation_mean_run(family_test, sig.formula, tempDataFrame, independent_variable,plot, samples_sql_condition=samples_sql_condition,key)

  # The two permutation families below are called by name: called by
  # position, key landed in plot (spearman) or in transformation_y (quantile)
  # and both stopped on a missing key before computing anything.
  if(grepl("quantile-permutation",family_test))
    model_result <- assoc_permutation_quantile_run(family_test = family_test, sig.formula = sig.formula, tempDataFrame = tempDataFrame,
      independent_variable = independent_variable, transformation_y = transformation_y, plot = plot,
      samples_sql_condition = samples_sql_condition, key = key)

  if(grepl("spearman-permutation",family_test))
    model_result <- assoc_permutation_spearman_run(family_test = family_test, sig.formula = sig.formula, tempDataFrame = tempDataFrame,
      independent_variable = independent_variable, plot = plot, samples_sql_condition = samples_sql_condition, key = key)

  if(grepl("polynomial",family_test))
    model_result <- assoc_polynomial_fit(family_test, tempDataFrame, sig.formula, transformation_y, plot, samples_sql_condition=samples_sql_condition,key)

  # limma_<degree>[_<partition>] backend (Suggests:limma).
  # Dispatcher = guard point: fail fast with install hint if the
  # opt-in dependency is missing, before constructing any design matrix.
  # NOTE: in normal pipeline runs limma_<N> is intercepted upstream by
  # assoc_model_apply() and routed through the batch path. This per-area
  # branch is kept for direct assoc_model_execute() calls (unit tests, custom
  # downstream callers).
  if (grepl("^limma_", family_test)) {
    if (!requireNamespace("limma", quietly = TRUE)) {
      stop("family_test='", family_test,
           "' requires the 'limma' package. Install it with:\n",
           "  BiocManager::install('limma')")
    }
    model_result <- assoc_limma_fit(
      family_test, tempDataFrame, sig.formula, transformation_y, plot,
      samples_sql_condition = samples_sql_condition, key)
  }

  # voom_<degree> is BATCH-ONLY. Per-area voom can't
  # estimate its mean-variance trend (lowess on 1 point), so any per-area
  # entry point is an architectural mistake. Refuse explicitly instead
  # of returning a degenerate result.
  if (grepl("^voom_", family_test)) {
    stop("family_test='", family_test,
         "' is batch-only: voom estimates its mean-variance trend across ",
         "many genomic areas at once. Call assoc_model_apply() instead of ",
         "assoc_model_execute() - assoc_model_apply dispatches batch families ",
         "to assoc_model_batch_apply() automatically.")
  }

  if(family_test=="multinomial")
    model_result <- assoc_multinomial_fit(family_test, tempDataFrame, sig.formula, transformation_y, plot, samples_sql_condition=samples_sql_condition,key)

  if(grepl("log10_",family_test) | grepl("pow10_",family_test) | grepl("log_",family_test) | grepl("exp",family_test))
    model_result <- assoc_nls_fit(family_test, tempDataFrame, sig.formula, transformation_y, plot, samples_sql_condition=samples_sql_condition,key)

  if(grepl("mediation-quantreg",family_test))
    model_result <- assoc_mediation_lqm_fit(family_test, tempDataFrame, sig.formula, transformation_y, plot, samples_sql_condition=samples_sql_condition,key)

  if(grepl("mediation-ridge",family_test))
    model_result <- assoc_mediation_ridge_fit(family_test, tempDataFrame, sig.formula, transformation_y, plot, samples_sql_condition=samples_sql_condition,key)

  if(grepl("mediation-linear",family_test))
    model_result <- assoc_mediation_linear_fit(family_test, tempDataFrame, sig.formula, transformation_y, plot, samples_sql_condition=samples_sql_condition,key)

  if (grepl("quantreg-permutation", family_test))
  {
    # Determine the null device for the current platform
    null_device <- if (.Platform$OS.type == "windows") "NUL" else "/dev/null"
    # Redirect output to the null device
    sink(null_device)
    model_result <- assoc_permutation_quantreg_run(family_test, sig.formula, tempDataFrame, independent_variable, transformation_y, plot , samples_sql_condition=samples_sql_condition,key)
    sink()
  }
  if (grepl("quantreg", family_test) & !grepl("quantreg-permutation", family_test)  & !grepl("mediation-quantreg", family_test))
    model_result <- assoc_quantreg_fit(family_test, sig.formula, tempDataFrame, independent_variable, transformation_y, plot,
      samples_sql_condition=samples_sql_condition,key)

  #   return (model_result)
  # }, error = function(e) {
  #   return (model_result)
  # })

  #
  model_result <- as.data.frame(model_result)
  return (model_result)

}
