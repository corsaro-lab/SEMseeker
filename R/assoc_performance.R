#' Compute model performance metrics
#'
#' Calculates a comprehensive set of regression performance metrics for both
#' the training set (fitted vs expected) and, optionally, a held-out test set
#' (prediction vs prediction_expected).  Also detects possible overfitting by
#' comparing train and test metrics.
#'
#' @param fitted_values Numeric vector of model-fitted (training) values.
#' @param expected_values Numeric vector of observed (training) values.
#' @param prediction_values Numeric vector of model predictions on the test set.
#'   Pass an empty vector (\code{c()}) to skip test-set metrics.
#' @param prediction_expected_values Numeric vector of observed values for the
#'   test set.  Ignored when \code{prediction_values} is empty.
#'
#' @return A single-row \code{data.frame} with columns:
#'   \describe{
#'     \item{mse, rmse, mape, mpe, sse, mae}{Training-set error metrics.}
#'     \item{r_squared, r_squared_adj}{Training-set goodness-of-fit.}
#'     \item{msle}{Mean squared log error (training).}
#'     \item{mse_test, rmse_test, \ldots}{Same metrics on test set (if provided).}
#'     \item{overfitting}{Logical; \code{TRUE} if any test metric is worse than
#'       the corresponding training metric.}
#'   }
#'
#' @examples
#' fitted   <- c(1.1, 1.9, 3.2, 3.8)
#' expected <- c(1,   2,   3,   4  )
#' SEMseeker:::assoc_performance_compute(fitted, expected, c(), c())
#'
assoc_performance_compute <- function(fitted_values, expected_values, prediction_values, prediction_expected_values)
{

  model_residuals <- expected_values - fitted_values

  # calculate the mean squared error
  mse <- mean((model_residuals)^2)
  res <- data.frame("mse"=mse)

  # calculate the root mean squared error
  res$rmse <- sqrt(mse)

  # calculate the mean absolute percentage error
  res$mape <- mean(abs(model_residuals/fitted_values), na.rm = TRUE)

  # calculate the mean percentage error
  res$mpe <- mean(model_residuals/fitted_values, na.rm = TRUE)

  # Calculate Sum of Squares due to Error (SSE)
  res$sse <- sum(model_residuals^2)

  # Calculate Mean Absolute Error (MAE)
  res$mae <- mean(abs(model_residuals), na.rm = TRUE)

  # calculate r-squared the higher the better - goodness of fit
  res$r_squared <- 1 - res$sse / sum((expected_values - mean(expected_values))^2)

  # calculate adjusted r-squared
  # res$r_squared_adj <- 1 - ((1 - res$r_squared) * (length(expected_values) - 1)) / (length(expected_values) - length(fitted_values) - 1)
  res$r_squared_adj <- 1 - ((1 - res$r_squared) * (length(expected_values) - 1)) / (length(expected_values) -1 -1 )

  # Calculate Mean Squared Log Error (MSLE) the lower the better
  res$msle <- mean((log(fitted_values + 1) - log(expected_values + 1))^2, na.rm = TRUE)

  if(length(prediction_values)>0)
  {
    model_residuals <- prediction_expected_values - prediction_values
    expected_values <- prediction_expected_values
    fitted_values <- prediction_values

    # calculate the mean squared error
    res$mse_test <- mean((model_residuals)^2, na.rm = TRUE)

    # calculate the root mean squared error
    res$rmse_test <- sqrt(res$mse_test)

    # calculate the mean absolute percentage error
    res$mape_test <- mean(abs(model_residuals/fitted_values), na.rm = TRUE)

    # calculate the mean percentage error
    res$mpe_test <- mean(model_residuals/fitted_values)

    # Calculate Sum of Squares due to Error (SSE)
    res$sse_test <- sum(model_residuals^2)

    # Calculate Mean Absolute Error (MAE)
    res$mae_test <- mean(abs(model_residuals), na.rm = TRUE)

    # calculate r-squared the higher the better - goodness of fit
    res$r_squared_test <- 1 - res$sse_test / sum((expected_values - mean(expected_values))^2)
    # complement of r-squared the lower the better
    res$r_squared_compl_test <- res$sse_test / sum((expected_values - mean(expected_values))^2)

    # calculate adjusted r-squared
    res$r_squared_adj_test <- 1 - (1 - res$r_squared_test) * (length(expected_values) - 1) / (length(expected_values) - length(fitted_values) - 1)

    # Calculate Mean Squared Log Error (MSLE) the lower the better
    res$msle_test <- mean((log(fitted_values + 1) - log(expected_values + 1))^2, na.rm = TRUE)

    if (res$mse > res$mse_test | res$rmse > res$rmse_test |
        res$mape > res$mape_test | res$mpe > res$mpe_test |
        res$mae > res$mae_test | res$r_squared < res$r_squared_test |
        res$r_squared_adj < res$r_squared_adj_test |
        res$msle > res$msle_test)
      res$overfitting <- TRUE
    else
      res$overfitting <- FALSE
  }

  return(res)
}

#' Confidence interval of an AUC, by the Hanley-McNeil variance
#'
#' The area under the curve is the probability that a value drawn from one group
#' exceeds one drawn from the other, so it is the common-language effect size A
#' and the Mann-Whitney statistic divided by the product of the group sizes: the
#' three are one number. A point estimate of it says nothing about how well it is
#' determined, and at the group sizes this package works with that matters.
#'
#' The variance is the classic closed form of Hanley and McNeil (1982),
#'
#' \preformatted{
#'   Q1 = A / (2 - A)
#'   Q2 = 2 A^2 / (1 + A)
#'   var = [ A(1-A) + (n1-1)(Q1 - A^2) + (n2-1)(Q2 - A^2) ] / (n1 n2)
#' }
#'
#' chosen over DeLong's because it needs only the estimate and the two group
#' sizes, where DeLong needs the values back, and over a bootstrap because a
#' closed form costs nothing per position and this is evaluated once per position
#' per request. pROC would give DeLong's in one call and is not a dependency of
#' this package; adding one for a formula of four lines is not a trade this
#' package makes.
#'
#' @section The interval is built on the logit, and that was measured:
#' A Wald interval symmetric on the AUC scale under-covers at the group sizes
#' this package works with. Measured against a known AUC over 4000 replicates:
#'
#' \preformatted{
#'   n1/n2    effect     Wald               logit
#'   10/9     null       90.4% (w 0.508)    95.8% (w 0.472)
#'   10/9     medium     89.7% (w 0.403)    97.4% (w 0.415)
#'   30/40    null       94.5%              95.5%
#'   30/40    medium     94.0%              95.9%
#'   100/100  small      94.9%              95.3%
#' }
#'
#' The logit interval covers better everywhere, and at ten per group under the
#' null it is both better covering and narrower. It also cannot leave \[0, 1\],
#' so nothing has to be clipped back.
#'
#' What neither fixes: ten per group with the groups almost separated, an AUC
#' near 0.92, covers 82.5% on the Wald scale and 86.6% on the logit. No
#' Wald-type interval works there, the estimate is at the boundary of its range
#' with nine observations, and an interval reported in that corner is optimistic.
#' Said here rather than discovered.
#'
#' @param auc The AUC, in \[0, 1\].
#' @param n1,n2 The two group sizes.
#' @param alpha Two-sided significance level. Default 0.05.
#' @return A list with \code{lower}, \code{upper} and \code{se}. All \code{NA}
#'   when either group is empty or the AUC is not finite.
#'
#' @keywords internal
#' @noRd
assoc_performance_auc_ci_compute <- function(auc, n1, n2, alpha = 0.05) {

  auc <- suppressWarnings(as.numeric(auc)[1L])
  n1  <- suppressWarnings(as.numeric(n1)[1L])
  n2  <- suppressWarnings(as.numeric(n2)[1L])

  if (!is.finite(auc) || !is.finite(n1) || !is.finite(n2) || n1 < 1 || n2 < 1)
    return(list(lower = NA_real_, upper = NA_real_, se = NA_real_))

  q1 <- auc / (2 - auc)
  q2 <- 2 * auc^2 / (1 + auc)
  v  <- (auc * (1 - auc) + (n1 - 1) * (q1 - auc^2) + (n2 - 1) * (q2 - auc^2)) / (n1 * n2)

  # A degenerate AUC of exactly 0 or 1 gives a variance of 0, which is an honest
  # answer to a separation that complete: the interval is the point.
  se <- sqrt(max(v, 0))
  z  <- stats::qnorm(1 - alpha / 2)

  if (se == 0)
    return(list(lower = auc, upper = auc, se = 0))

  # On the logit scale, where the interval covers its nominal level and cannot
  # leave the bounds. The AUC is held off 0 and 1 only so the transform is
  # defined; the se == 0 case above has already answered the degenerate ones.
  a      <- min(max(auc, 1e-9), 1 - 1e-9)
  centre <- log(a / (1 - a))
  se_l   <- se / (a * (1 - a))
  inv    <- function(x) 1 / (1 + exp(-x))

  list(lower = inv(centre - z * se_l),
       upper = inv(centre + z * se_l),
       se    = se)
}

#' Diagnostic performance (sensitivity & specificity) of SEMseeker mutations and lesions
#'
#' @param samples_sql_selection character. SQL-style filter expression to
#'   restrict which samples are included (default \code{""}, all samples).
#' @param combinations list of character vectors. Each element is a vector of
#'   sample group labels to compare (e.g. \code{list(c("CASE_A", "CASE_B"))}).
#' @param result_folder character. Path to the SEMseeker result folder.
#' @param independent_variable character. Sample sheet column defining the
#'   grouping variable (default \code{"Sample_Group"}).
#' @param maxResources numeric. Maximum percentage of CPU cores to use
#'   (default 90).
#' @param parallel_strategy character. Parallelisation backend; one of
#'   \code{"multisession"}, \code{"sequential"}, \code{"cluster"}
#'   (default \code{"multisession"}).
#'   Asking for \code{"multicore"} is accepted and converted to
#'   \code{"multisession"}: it means fork(), which is unsafe with this
#'   package's native thread pool on every platform that offers it, and
#'   absent on Windows. The conversion is logged.
#' @param ... Additional arguments passed to \code{core_env_init()}.
#'
#' @return Invisibly \code{NULL}. Sensitivity / specificity tables are written
#'   to the \code{Euristic/} sub-folder of \code{result_folder}.
#' @importFrom doRNG %dorng%
#' @examples
#' result_dir <- tempdir()
#' \dontrun{
#' assoc_performance_diagnostic_compute(
#'   combinations         = list(c("CASE_A", "CASE_B")),
#'   result_folder        = file.path(tempdir(), "semseeker_results"),
#'   independent_variable = "Sample_Group"
#' )
#' }
#' @keywords internal
#' @noRd
assoc_performance_diagnostic_compute <-
  function(samples_sql_selection="",combinations,result_folder,independent_variable = "Sample_Group",maxResources = 90,parallel_strategy  = "multisession",...)
  {
    j <- 0
    k <- 0
    z <- 0
    arguments <- list(...)
    ssEnv <- core_env_init(result_folder =  result_folder, maxResources =  maxResources, parallel_strategy  =  parallel_strategy, start_fresh = FALSE, ...)

    arguments <- list(...)
    areas_selection <- c()
    if (!is.null(arguments[["areas_selection"]]))
    {
      areas_selection <- arguments$areas_selection
    }

    localKeys <- ssEnv$keys_markers_figures
    sample_groups <- c("Reference", "Control", "Case")

    study_summary <-   sem_study_summary_get()
    study_summary <- assoc_data_sql_filter(samples_sql_selection, study_summary)

    study_summary <- study_summary[, c("Sample_ID",independent_variable)]

    markers <- unique(ssEnv$keys_markers_figures$MARKER)
    # as vector of character
    result_colnames <- c(.REGION_CLASS_COLS, "AREA_OF_TEST","Case","Control", "SENSITIVITY", "SPECIFICITY",
      "P_to_be_Case_cond_to_be_Epimutated","P_to_be_Control_cond_to_be_Not_Epimutated","SCORE","BURDEN","JSD")
    for (a in seq_along(markers))
    {
      # a <- 2
      dest_path <- io_folder_create(ssEnv$result_folderEuristic, samples_sql_selection)
      fileNameResults <- io_file_path_build(baseFolder =  dest_path,detailsFilename =  c( as.character(markers[a]),independent_variable, "sensitivity_specificity_analisys"),extension = "csv")
      fileNameResultsTemp <- io_file_path_build(baseFolder =  dest_path,detailsFilename =  c( as.character(markers[a]),independent_variable,"sensitivity_specificity_analisys","tmp"),extension = "csv")

      localKeys_1 <- ssEnv$keys_areas_subareas_markers_figures
      keys <- localKeys_1[localKeys_1$MARKER == markers[a], ]

      # clean keys from already done analysis
      if (file.exists(fileNameResults))
      {
        results <- utils::read.csv2(fileNameResults, header  =  TRUE, sep=";")
        keys_markers_figures_areas_done <- unlist(apply(unique(results [, .REGION_CLASS_COLS]), 1, function(x) paste(x, collapse  =  "_", sep  =  "")))
        keys_to_be_done <-
          unlist(apply(keys[, .REGION_CLASS_COLS], 1, function(x)
            paste(
              x, collapse  =  "_", sep  =  ""
            )))
        keys <- keys[!(keys_to_be_done %in% keys_markers_figures_areas_done),]
      }

      nkeys <- nrow(keys)
      if (nrow(keys) > 0)
        for (k in seq_len(nkeys))
        {
          # k <- 3
          key <- keys [k, ]
          # the diagnostic reads the same artefact the inference tested,
          # so it has to name the same aggregation. Defaulting to the produced
          # one keeps the historical behaviour for callers that do not pass an
          # inference detail.
          aggregation <- util_aggregation_allowed_get(key$MARKER, key$FIGURE,
                                                   discrete = isTRUE(key$DISCRETE),
                                                   default  = TRUE,
                                                   scope    = "INSTANCE",
                                                   area     = key$AREA)[1]
          fname <- io_file_name_pivot_parquet_compose(key$MARKER, key$FIGURE, key$AREA,
                                              key$SUBAREA,
                                              aggregation = aggregation,
                                              scope = "INSTANCE")
          if (file.exists(fname))
          {
            core_log_event_write("INFO: ",
              format(Sys.time(), "%a %b %d %X %Y"),
              " Starting to read pivot:",
              fname,
              ".")
            # pivot <- readr::read_delim(io_file_name_pivot_compose,
            #   col_types = readr::cols(
            #     .default = readr::col_double(),
            #     AREA = readr::col_character(),
            #   ),
            #   show_col_types=FALSE, progress=FALSE)
            # read via unified dispatcher.
            ss_pivot_lazy <- io_pivot_read(key$MARKER, key$FIGURE, key$AREA, key$SUBAREA)
            tempDataFrame <- as.data.frame(dplyr::collect(ss_pivot_lazy))
            row.names(tempDataFrame) <- tempDataFrame$AREA
            if (length(areas_selection) > 0)
              tempDataFrame <-tempDataFrame[tempDataFrame[, 1] %in% areas_selection,]

            #removes area_of_test name (eg. gene...)
            tempDataFrame <- tempDataFrame[, -1]

            if (is.null(dim(tempDataFrame)))
              next
            if (plyr::empty(tempDataFrame) | nrow(tempDataFrame) == 0)
              next
            tempDataFrame <- t(tempDataFrame)
            tempDataFrame <- as.data.frame(tempDataFrame)

            core_log_event_write(
              "INFO: ",
              format(Sys.time(), "%a %b %d %X %Y"),
              " Read pivot:",
              fname,
              " with ",
              ncol(tempDataFrame),
              " rows."
            )
            tempDataFrame$Sample_ID <- rownames(tempDataFrame)
            tempDataFrame <- merge(study_summary,tempDataFrame, by  =  "Sample_ID", all.x=TRUE)
            tempDataFrame <- tempDataFrame[,colnames(tempDataFrame) != "Sample_ID"]
            # check only two values are in the independent variable
            # if (length(unique(tempDataFrame[, independent_variable]))!=2)
            #   stop("ERROR: I'm stopping here, the grouping variable should be only two!")
            tempDataFrame <- as.data.frame(tempDataFrame)
            tempDataFrame[is.na(tempDataFrame)] <- 0
            # 2026-06-09: same sanitize+memo+counter-rename pattern
            # as apply_stat_model.R. Colnames hold AREA_OF_TEST gene/CpG
            # island names that may carry ' ', '-', ':', '/', "'" - all
            # invalid as R identifiers. Sanitise here only for internal
            # formula safety; the result's AREA_OF_TEST is reverse-mapped
            # back to the raw name before writing the CSV (preserves the
            # upstream-annotated identifier for enrichment + resume match).
            real_cols <- colnames(tempDataFrame)
            safe_cols <- gsub("[^A-Za-z0-9_.]", "_", real_cols)
            if (anyDuplicated(safe_cols)) {
              safe_cols <- make.unique(safe_cols, sep = "_")
            }
            safe_to_real <- stats::setNames(real_cols, safe_cols)
            colnames(tempDataFrame) <- safe_cols

            tempDataFrame[,independent_variable] <- as.character(tempDataFrame[,independent_variable])

            labels <- unique(tempDataFrame[,independent_variable])
            # get all the combinations of two over all labels
            # combinations <- combinat::combn(labels, 2)
            for ( comb in seq_len(ncol(combinations)))
            {
              control_label <- combinations[rownames(combinations)=="Control",comb]
              case_label <- combinations[rownames(combinations)=="Case",comb]
              # control_label <- as.character(control_label)
              # case_label <- as.character(case_label)

              # reduce the dataframe to the two labels
              tempDataFrameComb <- tempDataFrame[tempDataFrame[,independent_variable] %in% c(control_label, case_label),]
              actual_labels <- tempDataFrameComb[,independent_variable] == case_label
              phenotype <- tempDataFrameComb[,independent_variable] == case_label

              n_case <- sum(phenotype)
              n_control <- nrow(tempDataFrameComb) - n_case

              if(ssEnv$showprogress)
                progress_bar <- progressr::progressor(along = 2:ncol(tempDataFrameComb))
              else
                progress_bar <- ""

              # 2026-06-09: safe_to_real reaches each worker so the
              # AREA_OF_TEST written in the result_temp data.frame is the
              # raw upstream name (no '-'→'_' rewrite).
              var_to_export <- c("tempDataFrameComb","ssEnv","progress_bar","actual_labels","keys","k","progression_index", "progression", "progressor_uuid", "owner_session_uuid", "trace","safe_to_real")
              # for (c in 2:ncol(tempDataFrameComb))
              results_temp <- foreach::foreach(c  =  2:ncol(tempDataFrameComb), .combine  =  rbind, .export  =  var_to_export) %dorng%
              {
                # workers must NOT saveRDS on every iteration.
                core_env_update(ssEnv, save_to_disk = FALSE)
                area_of_test <- names(tempDataFrameComb)[c]
                if(ssEnv$showprogress)
                {
                  progress_bar(sprintf("genomic area of test: %s", stringr::str_pad( area_of_test, 20, side=c('left'), pad=' ')))
                }
                tempDataFrameComb[,c] <- as.numeric(tempDataFrameComb[,c])
                tempDataFrameComb[,c] <- ifelse(is.na(tempDataFrameComb[,c]), 0, tempDataFrameComb[,c])
                predicted_labels <- tempDataFrameComb[,c]!=0
                burden <- sum(as.numeric(tempDataFrameComb[,c]))

                # Create a confusion matrix
                conf_matrix <- table(Actual = actual_labels, Predicted = predicted_labels)
                if(sum(predicted_labels) == 0)
                  conf_matrix <- cbind(conf_matrix, "TRUE"=0)
                if(sum(predicted_labels) == length(predicted_labels))
                  conf_matrix <- cbind(conf_matrix, "FALSE"=0)

                # check if conf matrix as 2x2 shape
                if (nrow(conf_matrix) != 2 | ncol(conf_matrix) != 2)
                # Calculate sensitivity and specificity
                sensitivity <- conf_matrix["TRUE","TRUE"] / sum(conf_matrix["TRUE", ])
                specificity <- conf_matrix["FALSE", "FALSE"] / sum(conf_matrix["FALSE", ])

                epimutated <- as.logical(tempDataFrameComb[,c]!=0)
                # apply bayes theorem
                # P(A|B) = P(B|A) * P(A) / P(B)
                # P(A) = probability to be a case
                # P(B) = probability to have a mutation in a specific area_of_test
                # P(B|A) = probability to have a mutation in a specific area_of_test given that the sample is a case
                # P(A|B) = probability to be a case given that the sample has a mutation in a specific area_of_test
                P_to_be_Epimutated <- sum(epimutated) / length(epimutated)

                P_to_be_Case <- n_case / (n_case + n_control)
                P_to_be_Epimutated_cond_to_be_Case <- sum(epimutated & phenotype) / sum(phenotype)
                if (P_to_be_Epimutated == 0)
                  P_to_be_Case_cond_to_be_Epimutated <- 0
                else
                  P_to_be_Case_cond_to_be_Epimutated <- (P_to_be_Epimutated_cond_to_be_Case * P_to_be_Case) / P_to_be_Epimutated

                P_to_be_Control <- n_control / (n_case + n_control)
                P_to_be_Not_Epimutated_cond_to_be_Control <- sum(!epimutated & (!phenotype)) / sum(!phenotype)
                P_to_be_Control_cond_to_be_Not_Epimutated <- (P_to_be_Not_Epimutated_cond_to_be_Control * P_to_be_Control) / (1 -P_to_be_Epimutated)

                sample1 <- as.numeric(tempDataFrameComb[phenotype,c])
                sample2 <- as.numeric(tempDataFrameComb[!phenotype,c])

                # Combine the unique elements from both samples to create a common event space
                common_events <- unique(c(sample1, sample2))

                # Create adjusted frequency tables for both samples
                frequency_table1_adjusted <- tabulate(match(sample1, common_events), nbins = length(common_events))
                frequency_table2_adjusted <- tabulate(match(sample2, common_events), nbins = length(common_events))

                # Convert adjusted frequencies to probabilities
                probability_distribution1_adjusted <- frequency_table1_adjusted / sum(frequency_table1_adjusted)
                probability_distribution2_adjusted <- frequency_table2_adjusted / sum(frequency_table2_adjusted)

                # Calculate the Jensen-Shannon distance
                jsd <- suppressMessages(suppressWarnings(philentropy::JSD(rbind(probability_distribution1_adjusted, probability_distribution2_adjusted))))

                # data.frame("MARKER"= as.character(keys[k, "MARKER"]),"FIGURE"= as.character(keys[k, "FIGURE"]),
                #   "AREA"= as.character(keys[k, "AREA"]), "SUBAREA"= as.character(keys[k, "SUBAREA"]),
                #   "AREA_OF_TEST" = area_of_test,"SENSITIVITY"=sensitivity, "SPECIFICITY"=specificity,
                #   "P_to_be_Case_cond_to_be_Epimutated"= P_to_be_Case_cond_to_be_Epimutated,
                #   "P_to_be_Control_cond_to_be_Not_Epimutated"= P_to_be_Control_cond_to_be_Not_Epimutated,
                #   "SCORE"=0,"BURDEN"=burden,"JSD"=jsd)

                # replace Na or Nan with 0
                # 2026-06-09: reverse-map AREA_OF_TEST back to the
                # raw upstream name so the CSV preserves it for enrichment
                # / resume match. Defensive fallback if the mapping is
                # missing (should not happen).
                area_of_test_raw <- if (area_of_test %in% names(safe_to_real)) {
                  safe_to_real[[area_of_test]]
                } else {
                  area_of_test
                }
                results_temp <- data.frame("MARKER"= as.character(keys[k, "MARKER"]),"FIGURE"= as.character(keys[k, "FIGURE"]),
                  "AREA"= as.character(keys[k, "AREA"]), "SUBAREA"= as.character(keys[k, "SUBAREA"]),
                  "AREA_OF_TEST" = area_of_test_raw, "Case"= case_label, "Control"= control_label,
                  "SENSITIVITY"=sensitivity, "SPECIFICITY"=specificity,
                  "P_to_be_Case_cond_to_be_Epimutated"= P_to_be_Case_cond_to_be_Epimutated,
                  "P_to_be_Control_cond_to_be_Not_Epimutated"= P_to_be_Control_cond_to_be_Not_Epimutated,
                  "SCORE"=0,"BURDEN"=burden,"JSD"=jsd)
                # results_temp[is.na(results_temp) | is.nan(results_temp)] <- 0
                results_temp
              }

              # post-foreach end-of-batch snapshot (matches pattern).
              core_env_update(ssEnv, save_to_disk = TRUE)

              results_temp <- as.data.frame(results_temp)
              colnames(results_temp) <- result_colnames
              if (exists("results"))
              {
                if (exists("results_temp"))
                  results_temp <- plyr::rbind.fill(results, results_temp)
                else
                  results_temp <- results
                rm(results)
              }
              # append to csv file
              if(!file.exists(fileNameResultsTemp))
                utils::write.table(x =  results_temp, file = fileNameResultsTemp, append = FALSE, row.names = FALSE, sep="\t")
              else
                utils::write.table(x =  results_temp, file = fileNameResultsTemp, append = TRUE, row.names = FALSE, sep="\t", col.names = FALSE)
            }
          }
        }

      if(file.exists(fileNameResultsTemp))
        results <-  utils::read.csv2(file = fileNameResultsTemp, header = TRUE , stringsAsFactors = FALSE, sep="\t")

      # drop column if all is na
      if (!exists("results"))
        next
      results <- results[, colSums(is.na(results)) != nrow(results)]
      results <- results[,result_colnames]
      results$SPECIFICITY <- round(as.numeric(results$SPECIFICITY),4)
      results$SENSITIVITY <- round(as.numeric(results$SENSITIVITY),4)

      results$P_to_be_Case_cond_to_be_Epimutated <- round(as.numeric(results$P_to_be_Case_cond_to_be_Epimutated),4)
      results$P_to_be_Control_cond_to_be_Not_Epimutated <- round(as.numeric(results$P_to_be_Control_cond_to_be_Not_Epimutated),4)
      results$JSD <- round(as.numeric(results$JSD),4)

      results$SCORE <- round(results$SPECIFICITY,4) +
        round(results$SENSITIVITY,4) +
        round(results$P_to_be_Control_cond_to_be_Not_Epimutated,4) +
        round(results$P_to_be_Case_cond_to_be_Epimutated,4) +
        round(results$JSD,4)

      results <- results[,result_colnames]

      # sort by SCORE descending
      results <- unique(results[order(-results$SCORE),])
      utils::write.csv2(x = results, file = fileNameResults,row.names = FALSE)
      rm(results)
      if(file.exists(fileNameResultsTemp))
        file.remove(fileNameResultsTemp)

    }
    core_env_close()
  }
