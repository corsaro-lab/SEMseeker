#' Compute mean delta permutation (CPU)
#'
#' @param sig.formula formula to apply
#' @param df dataframe to use
#' @param shuffle logical; if TRUE, permute the independent variable before fitting
#'
#' @return A numeric scalar: the observed mean difference between the two groups
#'   (used as the test statistic in the permutation test).
#'
assoc_compute_mean_delta_permutation_cpu <- function(sig.formula,df, shuffle = FALSE)
{
  # #
  cols <- colnames(df)
  indepVar <- as.character(all.vars(sig.formula)[2])
  burden <- as.character(all.vars(sig.formula)[1])
  tempDataFrame <- df
  idx <- which(colnames(tempDataFrame) == indepVar)
  tempDataFrame[,idx] <- as.factor(tempDataFrame[,idx])
  if (shuffle == TRUE)
    tempDataFrame[ ,indepVar] <- sample(tempDataFrame[,indepVar])
  tempDataFrame <- as.data.frame(tempDataFrame)
  colnames(tempDataFrame) <- cols
  # calculate mean difference based on indepVar
  mean_difference <- tapply(tempDataFrame[,burden], tempDataFrame[,indepVar], mean)
  # statistic_parameter <- mean(tempDataFrame[tempDataFrame[,indepVar]==1,burden]) - mean(tempDataFrame[tempDataFrame[,indepVar]==0,burden])
  statistic_parameter <- diff(mean_difference)
  statistic_parameter <- -1 * as.numeric(statistic_parameter[[1]])
  return(statistic_parameter)
}

#' Mean permutation model
#'
#' @param family_test family test string encoding model type and permutation parameters
#' @param sig.formula formula of the model
#' @param tempDataFrame data
#' @param independent_variable name of regressor
#' @param plot logical; if TRUE, generate diagnostic plots
#' @param samples_sql_condition SQL condition string used to filter samples (used for plot file naming)
#' @param key named list with AREA, SUBAREA, MARKER and FIGURE identifiers for this test
#'
#' @return A numeric p-value from the permutation-based mean-difference test.
#'
assoc_mean_permutation <- function(family_test, sig.formula, tempDataFrame, independent_variable,plot, samples_sql_condition=samples_sql_condition, key)
{
  area <- as.character(key$AREA)
  subarea <- as.character(key$SUBAREA)
  marker <- as.character(key$MARKER)
  figure <- as.character(key$FIGURE)

  n_permutations <- NA
  n_permutations_test <- NA
  ci.lower <- NA
  ci.upper <- NA
  aic_value <- NA
  residuals <- NA
  shapiro_pvalue <- NA
  std.error <- NA
  statistic_parameter <- NA
  pvalue <- NA

  mean_params <- unlist(strsplit(as.character(family_test),"_"))

  # mean_params template mean + first_round_of_permutations + second_round_of_permutations + confidence_interval_of_beta
  # apply permutation to obtain signal using mean
  # Define function to compute delta mean regression coefficient
  n_permutations_test <- as.numeric(mean_params[2])
  n_permutations <- as.numeric(mean_params[3])
  conf.level <- as.numeric(mean_params[4])



  # Compute signal and p-value for n_permutations replications
  statistic_parameter <-  assoc_compute_mean_delta_permutation_cpu(sig.formula=sig.formula, df=tempDataFrame, shuffle = FALSE)

  permutation_vector <- replicate(n_permutations_test, assoc_compute_mean_delta_permutation_cpu(sig.formula=sig.formula, df=tempDataFrame, shuffle=TRUE))

  summary_results <- assoc_exact_pvalue(permutation_vector, statistic_parameter, conf.level = conf.level)
  pvalue <- summary_results[3]
  pvalue_limit <- summary_results[4]


  # Compute average signal and p-value
  if ((pvalue < pvalue_limit) && (n_permutations_test < n_permutations))
    permutation_vector <- replicate(n_permutations, assoc_compute_mean_delta_permutation_cpu(sig.formula=sig.formula, df=tempDataFrame, shuffle=TRUE))


  summary_results <- assoc_exact_pvalue(permutation_vector, statistic_parameter, conf.level = conf.level)
  pvalue <- summary_results[3]

  r_model <- "assoc_mean_permutation"
  n_permutations <- length(permutation_vector)

  ci.lower <- summary_results[1]
  ci.upper <- summary_results[2]


  return (data.frame(ci.lower,ci.upper, pvalue, statistic_parameter,aic_value,residuals,shapiro_pvalue,r_model,std.error,n_permutations))
}
