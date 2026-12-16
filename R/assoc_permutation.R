#' Compute mean delta permutation (CPU)
#'
#' @param sig.formula formula to apply
#' @param df dataframe to use
#' @param shuffle logical; if TRUE, permute the independent variable before fitting
#'
#' @return A numeric scalar: the observed mean difference between the two groups
#'   (used as the test statistic in the permutation test).
#'
assoc_permutation_mean_compute <- function(sig.formula,df, shuffle = FALSE)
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
assoc_permutation_mean_run <- function(family_test, sig.formula, tempDataFrame, independent_variable,plot, samples_sql_condition=samples_sql_condition, key)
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
  statistic_parameter <-  assoc_permutation_mean_compute(sig.formula=sig.formula, df=tempDataFrame, shuffle = FALSE)

  permutation_vector <- replicate(n_permutations_test, assoc_permutation_mean_compute(sig.formula=sig.formula, df=tempDataFrame, shuffle=TRUE))

  summary_results <- assoc_permutation_pvalue_compute(permutation_vector, statistic_parameter, conf.level = conf.level)
  pvalue <- summary_results[3]
  pvalue_limit <- summary_results[4]

  # Compute average signal and p-value
  if ((pvalue < pvalue_limit) && (n_permutations_test < n_permutations))
    permutation_vector <- replicate(n_permutations, assoc_permutation_mean_compute(sig.formula=sig.formula, df=tempDataFrame, shuffle=TRUE))

  summary_results <- assoc_permutation_pvalue_compute(permutation_vector, statistic_parameter, conf.level = conf.level)
  pvalue <- summary_results[3]

  r_model <- "assoc_mean_permutation"
  n_permutations <- length(permutation_vector)

  ci.lower <- summary_results[1]
  ci.upper <- summary_results[2]

  return (data.frame(ci.lower,ci.upper, pvalue, statistic_parameter,aic_value,residuals,shapiro_pvalue,r_model,std.error,n_permutations))
}

#' Compute Spearman permutation statistic (CPU)
#'
#' @param sig.formula formula to apply
#' @param df dataframe to use
#' @param shuffle logical; if TRUE, permute the independent variable before computing the correlation
#'
#' @return A numeric scalar: the Spearman correlation coefficient between the
#'   burden and the independent variable (used as the permutation test statistic).
#'
assoc_permutation_spearman_compute <- function(sig.formula,df, shuffle = FALSE)
{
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
  # calculate spearman correlation between indepVar and burden
  spearman_coeff <- stats::cor.test(as.numeric(tempDataFrame[,burden]), as.numeric(tempDataFrame[,indepVar]), method="spearman")
  statistic_parameter <- spearman_coeff$estimate
  #
  statistic_parameter <- as.numeric(statistic_parameter[[1]])
  return(statistic_parameter)
}

#' Spearman permutation model
#'
#' @param family_test family test string encoding model type and permutation parameters
#' @param sig.formula formula of the model
#' @param tempDataFrame data
#' @param independent_variable name of regressor
#' @param plot logical; if TRUE, generate diagnostic plots
#' @param samples_sql_condition SQL condition string used to filter samples (used for plot file naming)
#' @param key named list with AREA, SUBAREA, MARKER and FIGURE identifiers for this test
#'
#' @return A numeric p-value from the permutation-based Spearman correlation test.
#'
assoc_permutation_spearman_run <- function(family_test, sig.formula, tempDataFrame, independent_variable,plot, samples_sql_condition=samples_sql_condition, key)
{
  area <- as.character(key$AREA)
  subarea <- as.character(key$SUBAREA)
  marker <- as.character(key$MARKER)
  figure <- as.character(key$FIGURE)

  # alpha decides whether the second, longer round of permutations runs
  ssEnv <- core_env_get()

  spearman_params <- unlist(strsplit(as.character(family_test),"_"))
  # spearman_params template spearman + first_round_of_permutations + second_round_of_permutations + confidence_interval_of_beta
  # apply permutation to obtain signal using spearman
  # Define function to compute delta spearman regression coefficient
  n_permutations_test <- as.numeric(spearman_params[2])
  # one row from the start: columns added to a zero-row data frame stop with
  # "replacement has 1 row, data has 0"
  res <- data.frame(n_permutations = n_permutations_test)
  n_permutations <- as.numeric(spearman_params[3])
  conf.level <- as.numeric(spearman_params[4])
  res$conf.level <- conf.level

  pvalue_limit <- 1 - conf.level
  pvalue_limit_inf <- (pvalue_limit/2)
  pvalue_limit_sup <- 1 - (pvalue_limit/2)

  # Compute signal and p-value for n_permutations replications
  statistic_parameter <-  assoc_permutation_spearman_compute(sig.formula=sig.formula, df=tempDataFrame, shuffle = FALSE)
  res$statistic_parameter <- statistic_parameter

  permutation_vector <- replicate(n_permutations_test, assoc_permutation_spearman_compute(sig.formula=sig.formula, df=tempDataFrame, shuffle = TRUE))

  pvalue <- mean(abs(permutation_vector) >= abs(statistic_parameter))
  if (pvalue>1)
    pvalue <- 1
  # Compute average signal and p-value
  if ((pvalue < as.numeric(ssEnv$alpha)) && (n_permutations_test < n_permutations))
    permutation_vector <- replicate(n_permutations, assoc_permutation_spearman_compute(sig.formula=sig.formula, df=tempDataFrame, shuffle=TRUE))
  res$r_model <- "assoc_spearman_permutation"

  if(length(permutation_vector) == n_permutations_test)
    n_permutations <- n_permutations_test

  res$n_permutations <- n_permutations
  pvalue <- mean(abs(permutation_vector) >= abs(statistic_parameter))
  res$pvalue <- pvalue
  ci <- stats::quantile(permutation_vector, probs = c(pvalue_limit_inf, pvalue_limit_sup))
  ci.lower <- ci[1]
  res$ci.lower <- ci.lower
  ci.upper <- ci[2]
  res$ci.upper <- ci.upper

  return (res)
}

#' Compute quantile delta permutation (CPU)
#'
#' @param sig.formula formula to apply
#' @param df dataframe to use
#' @param shuffle logical; if TRUE, permute the independent variable before fitting
#' @param quantile quantile level (0-1) at which to compute the group difference; default 0.5 (median)
#'
#' @return A numeric scalar: the observed quantile difference between groups
#'   (used as the test statistic in the permutation test).
#'
assoc_permutation_quantile_compute <- function(sig.formula,df, shuffle = FALSE, quantile = 0.5)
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
  # calculate quantile difference based on indepVar
  quantile_difference <- tapply(tempDataFrame[,burden], tempDataFrame[,indepVar], function(x) stats::quantile(x, probs=quantile))
  statistic_parameter <- diff(quantile_difference)
  statistic_parameter <- as.numeric(statistic_parameter[[1]])
  return(statistic_parameter)
}

#' assoc_permutation_quantile_run calculate differences between the same quantile of two distribution
#'
#' @param family_test family quantile
#' @param sig.formula formula of the model
#' @param tempDataFrame data
#' @param independent_variable name of regressor
#' @param transformation_y transformation to apply to the dependent variable
#' @param plot logical; if TRUE, generate diagnostic plots
#' @param samples_sql_condition SQL condition string used to filter samples (used for plot file naming)
#' @param key named list with AREA, SUBAREA, MARKER and FIGURE identifiers for this test
#'
#' @return A numeric p-value from the permutation-based quantile-difference test.
#'
assoc_permutation_quantile_run <- function(family_test, sig.formula, tempDataFrame, independent_variable, transformation_y = "", plot = FALSE, samples_sql_condition = "", key)
{
  quantile_params <- unlist(strsplit(as.character(family_test),"_"))
  area <- as.character(key$AREA)
  subarea <- as.character(key$SUBAREA)
  marker <- as.character(key$MARKER)
  figure <- as.character(key$FIGURE)

  # quantile_params template quantile + first_round_of_permutations + second_round_of_permutations + confidence_interval_of_beta
  # apply permutation to obtain signal using quantile
  # Define function to compute delta quantile regression coefficient

  # Read in the documented order, the one the template above, the validator,
  # the vignette and quantreg-permutation use: tau first. Read with tau last, a
  # documented request ran 0.5 test permutations with a confidence of 1000.
  tau <- as.numeric(quantile_params[2])
  n_permutations_test <- as.numeric(quantile_params[3])
  res <- data.frame(n_permutations = n_permutations_test)

  n_permutations <- as.numeric(quantile_params[4])
  conf.level <- as.numeric(quantile_params[5])
  res$conf.level <- conf.level
  res$tau <- tau

  res$independent_variable <- as.character(all.vars(sig.formula)[2])

  pvalue_limit <- 1 - conf.level
  pvalue_limit_inf <- (pvalue_limit/2)
  pvalue_limit_sup <- 1 - (pvalue_limit/2)

  # Compute signal and p-value for n_permutations replications
  # The statistic and the p-value are kept in local variables and then
  # written to the result columns. They used to be assigned straight into
  # res$... and read back as bare names three lines later, which are two
  # different things: the bare names never existed and the function died
  # here every time it was called.
  # The observed statistic is taken at tau, like the permutations: taken at
  # the default 0.5 it compared the medians against a null of tau-quantile
  # differences, and for tau other than 0.5 the p-value was wrong with no error.
  statistic_parameter <- assoc_permutation_quantile_compute(sig.formula = sig.formula, df = tempDataFrame, shuffle = FALSE, quantile = tau)
  res$statistic_parameter <- statistic_parameter
  permutation_vector <- replicate(n_permutations_test, assoc_permutation_quantile_compute(sig.formula=sig.formula, df=tempDataFrame, shuffle = TRUE, quantile = tau))
  pvalue <- mean(abs(permutation_vector) >= abs(statistic_parameter))
  if (pvalue > 1)
    pvalue <- 1
  res$pvalue <- pvalue
  # Compute average signal and p-value
  if ((pvalue < pvalue_limit) && (n_permutations_test < n_permutations))
    permutation_vector <- replicate(n_permutations, assoc_permutation_quantile_compute(sig.formula=sig.formula, df=tempDataFrame, shuffle=TRUE, quantile = tau))
  res$r_model <- "assoc_quantile_permutation_model"
  if(length(permutation_vector) == n_permutations_test)
    res$n_permutations <- n_permutations_test
  pvalue <- mean(abs(permutation_vector) >= abs(statistic_parameter))
  res$pvalue <- pvalue
  ci <- stats::quantile(permutation_vector, probs = c(pvalue_limit_inf, pvalue_limit_sup))
  res$ci.lower <- ci[1]
  res$ci.upper <- ci[2]

  # independent_variable <- as.character(all.vars(sig.formula)[2])
  # dependent_variable <- as.character(all.vars(sig.formula)[1])

  # predicted_values <- lqmm::predict.lqm(model, tempDataFrame[,independent_variable])
  # expected_values <- quantile(tempDataFrame[,independent_variable], tau)
  # res <- assoc_quantreg_metric_compute(predicted_values = predicted_values, expected_values = expected_values,
  #   tau = tau, res = res, family_test = family_test, independent_variable = independent_variable, transformation_y = transformation_y,
  #   dependent_variable = dependent_variable, permutation_vector = permutation_vector, plot = plot)

  return(res)
}

#' Title
#'
#' @param sig.formula formula to apply
#' @param df dataframe to use
#' @param tau tau at which apply the wuantile regression
#' @param lqm_control specification of the lqmm package
#'
#' @return A numeric scalar: the permuted quantile regression coefficient
#'   (used as a single draw in the permutation distribution).
#'
assoc_permutation_quantreg_compute <- function(sig.formula,df, tau, lqm_control)
{
  # #
  cols <- colnames(df)
  # tempDataFrame <- Rfast::colShuffle(as.matrix(df))
  indepVar <- as.character(all.vars(sig.formula)[-1][1])
  tempDataFrame <- df
  tempDataFrame[ ,indepVar] <- sample(tempDataFrame[,indepVar])
  tempDataFrame <- as.data.frame(tempDataFrame)
  colnames(tempDataFrame) <- cols
  suppressMessages({
    model <- lqmm::lqm(sig.formula, tau =tau, data = tempDataFrame, na.action = stats::na.omit, control = lqm_control)
  })
  summary_qr <- suppressMessages(summary(model)$tTable)
  not_permutated_regression_coefficient <- summary_qr[2,"Value"]
  return(not_permutated_regression_coefficient)
}

#' Quantile regression permutation model
#'
#' @param family_test family test string encoding model type, quantile and permutation counts
#' @param sig.formula formula of the model
#' @param tempDataFrame data
#' @param independent_variable name of regressor
#' @param transformation_y transformation applied to the dependent variable (for labelling plots)
#' @param plot logical; if TRUE, generate diagnostic plots
#' @param samples_sql_condition SQL condition string used to filter samples (used for plot file naming)
#' @param key named list with AREA, SUBAREA, MARKER and FIGURE identifiers for this test
#'
#' @return A numeric p-value from the permutation-based quantile regression test.
#'
assoc_permutation_quantreg_run <- function(family_test, sig.formula, tempDataFrame, independent_variable, transformation_y, plot, samples_sql_condition=samples_sql_condition, key)
{
  #
  ssEnv <- core_env_get()
  area <- as.character(key$AREA)
  subarea <- as.character(key$SUBAREA)
  marker <- as.character(key$MARKER)
  figure <- as.character(key$FIGURE)

  lqm_control <- list(loop_tol_ll = 1e-5, loop_max_iter = 10000, verbose = FALSE )
  quantreg_params <- unlist(strsplit(as.character(family_test),"_"))

  # do permutations
  if(length(quantreg_params)!=5)
  {
    core_log_event_write("ERROR: number of parameter incorrect for quantreg-permutation expected:
      quantreg-permutation + quantile + first_round_of_permutations + second_round_of_permutations + confidence_interval_of_regression_coefficient")
    stop()
  }

  dep_var <- assoc_formula_var_list(sig.formula)
  dependent_variable <- dep_var$dependent_variable
  independent_variable <- dep_var$independent_variable
  # independent_variable <- dep_var$dependent_variable
  # dependent_variable <- dep_var$independent_variable

  tau <- as.numeric(quantreg_params[2])
  n_permutations_test <- as.numeric(quantreg_params[3])
  n_permutations <- as.numeric(quantreg_params[4])
  conf.level <- as.numeric(quantreg_params[5])

  pvalue_limit <- 1 - conf.level
  pvalue_limit_inf <- (pvalue_limit/2)
  pvalue_limit_sup <- 1 - (pvalue_limit/2)

  suppressMessages({
    model <- lqmm::lqm(sig.formula, tau =tau, data = as.data.frame(tempDataFrame), na.action = stats::na.omit, control = lqm_control)
  })
  summary_qr <- suppressMessages(summary(model)$tTable)
  not_permutated_regression_coefficient <- summary_qr[2,"Value"]
  res <- data.frame("not_permutated_regression_coefficient" = not_permutated_regression_coefficient)
  res$std.error <- summary_qr[2,"Std. Error"]
  res$ci.lower <- summary_qr[2,"lower bound"]
  res$ci.upper <- summary_qr[2,"upper bound"]
  res$pvalue <- summary_qr[2,"Pr(>|t|)"]
  res$conf.level <- conf.level

  perms <- sort(unique(c(n_permutations, n_permutations_test)), decreasing = FALSE)

  for(p in seq_along(perms))
  {
    perm <- perms[p]
    res$n_permutations <- perm
    permutated_regression_coefficient <- suppressMessages(replicate(perm, assoc_permutation_quantreg_compute(sig.formula,as.data.frame(tempDataFrame), tau, lqm_control)))
    summary_results <- assoc_permutation_pvalue_compute(permutated_regression_coefficient, not_permutated_regression_coefficient, conf.level = conf.level)
    res$pvalue <- summary_results[3]
    if(res$pvalue > ssEnv$alpha)
      break
  }

  res$ci.lower <- summary_results[1]
  res$ci.upper <- summary_results[2]

  predicted_values <- lqmm::predict.lqm(model, tempDataFrame)
  expected_values <- tempDataFrame[,dependent_variable]
  res <- assoc_quantreg_metric_compute(predicted_values = predicted_values, expected_values = expected_values,
    tau = tau, res = res, family_test = family_test, independent_variable = independent_variable, transformation_y = transformation_y,
    dependent_variable = dependent_variable, permutation_vector = permutated_regression_coefficient, plot = plot)

  if(length(permutated_regression_coefficient) == n_permutations_test)
    n_permutations <- n_permutations_test

  res$n_permutations <- n_permutations
  res$r_model <- family_test

  return (res)

}

#' Quantile regression result value, confidence interval and p.value
#'
#' @param permutation_vector vector of permutation statistc signal regression
#' @param statistic_parameter signal regression
#' @param conf.level confidence intervals alpha level
#'
#' @return ci and p.value and pvalue_limit
#' @importFrom doRNG %dorng%
assoc_permutation_pvalue_compute <-function(permutation_vector, statistic_parameter, conf.level){

  pvalue_limit <- 1 - conf.level
  pvalue_limit_inf <- (pvalue_limit/2)
  pvalue_limit_sup <- 1 - (pvalue_limit/2)

  ci <- stats::quantile(permutation_vector, probs = c(pvalue_limit_inf, 0.5, pvalue_limit_sup))
  ci.lower <- ci[1]
  ci.median <- ci[2]
  ci.upper <- ci[3]
  if (statistic_parameter>ci.median)
    p.value <- mean(permutation_vector>statistic_parameter)
  else
    p.value <- mean(permutation_vector<statistic_parameter)

  return(c(ci.lower,ci.upper, p.value, pvalue_limit))
}
