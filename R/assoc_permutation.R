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
#' @return A one-row data frame with pvalue, statistic_parameter (the difference
#'   of the group means, first level minus second), null_quantile_lower,
#'   null_quantile_upper, conf.level, n_permutations and r_model.
#'   The p-value is two-sided and counts the observed labelling among the
#'   permutations, (1 + count) / (1 + permutations), so it is never 0; a second,
#'   longer round of permutations runs when the first gives a p-value below
#'   1 - conf.level. null_quantile_lower and null_quantile_upper are the
#'   quantiles of the statistic under the null that leave (1 - conf.level) / 2
#'   of the permutations on each side, not a confidence interval of the
#'   statistic. n_permutations is the number of permutations behind the
#'   p-value.
#'
assoc_permutation_mean_run <- function(family_test, sig.formula, tempDataFrame, independent_variable,plot, samples_sql_condition=samples_sql_condition, key)
{
  area <- as.character(key$AREA)
  subarea <- as.character(key$SUBAREA)
  marker <- as.character(key$MARKER)
  figure <- as.character(key$FIGURE)

  # mean-permutation_<first round>_<second round>_<conf.level>
  mean_params <- unlist(strsplit(as.character(family_test),"_"))
  n_permutations_test <- as.numeric(mean_params[2])
  n_permutations <- as.numeric(mean_params[3])
  conf.level <- as.numeric(mean_params[4])

  # The statistic is the difference of the group means; the groups are
  # relabelled at random for each permutation. See
  # assoc_permutation_rounds_run() for the schedule and the p-value rule.
  statistic_parameter <- assoc_permutation_mean_compute(sig.formula = sig.formula, df = tempDataFrame, shuffle = FALSE)
  permutation_rounds <- assoc_permutation_rounds_run(
    function() assoc_permutation_mean_compute(sig.formula = sig.formula, df = tempDataFrame, shuffle = TRUE),
    statistic_parameter, n_permutations_test, n_permutations, conf.level)

  data.frame(pvalue = permutation_rounds$pvalue, statistic_parameter = statistic_parameter,
    null_quantile_lower = permutation_rounds$null_quantile_lower, null_quantile_upper = permutation_rounds$null_quantile_upper,
    conf.level = conf.level, n_permutations = permutation_rounds$n_permutations, r_model = "assoc_mean_permutation")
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
#' @return A one-row data frame with pvalue, statistic_parameter (the Spearman
#'   correlation), null_quantile_lower, null_quantile_upper, conf.level,
#'   n_permutations and r_model.
#'   The p-value is two-sided and counts the observed labelling among the
#'   permutations, (1 + count) / (1 + permutations), so it is never 0; a second,
#'   longer round of permutations runs when the first gives a p-value below
#'   1 - conf.level. null_quantile_lower and null_quantile_upper are the
#'   quantiles of the statistic under the null that leave (1 - conf.level) / 2
#'   of the permutations on each side, not a confidence interval of the
#'   statistic. n_permutations is the number of permutations behind the
#'   p-value.
#'
assoc_permutation_spearman_run <- function(family_test, sig.formula, tempDataFrame, independent_variable,plot, samples_sql_condition=samples_sql_condition, key)
{
  area <- as.character(key$AREA)
  subarea <- as.character(key$SUBAREA)
  marker <- as.character(key$MARKER)
  figure <- as.character(key$FIGURE)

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

  # The statistic is the Spearman correlation; the exposure is reordered at
  # random for each permutation. See assoc_permutation_rounds_run() for the
  # schedule and the p-value rule.
  statistic_parameter <- assoc_permutation_spearman_compute(sig.formula = sig.formula, df = tempDataFrame, shuffle = FALSE)
  res$statistic_parameter <- statistic_parameter
  permutation_rounds <- assoc_permutation_rounds_run(
    function() assoc_permutation_spearman_compute(sig.formula = sig.formula, df = tempDataFrame, shuffle = TRUE),
    statistic_parameter, n_permutations_test, n_permutations, conf.level)

  res$pvalue <- permutation_rounds$pvalue
  res$null_quantile_lower <- permutation_rounds$null_quantile_lower
  res$null_quantile_upper <- permutation_rounds$null_quantile_upper
  res$n_permutations <- permutation_rounds$n_permutations
  res$r_model <- "assoc_spearman_permutation"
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
#' @return A one-row data frame with pvalue, statistic_parameter (the
#'   difference of the group quantiles at tau), tau, null_quantile_lower,
#'   null_quantile_upper, conf.level, n_permutations, independent_variable and
#'   r_model.
#'   The p-value is two-sided and counts the observed labelling among the
#'   permutations, (1 + count) / (1 + permutations), so it is never 0; a second,
#'   longer round of permutations runs when the first gives a p-value below
#'   1 - conf.level. null_quantile_lower and null_quantile_upper are the
#'   quantiles of the statistic under the null that leave (1 - conf.level) / 2
#'   of the permutations on each side, not a confidence interval of the
#'   statistic. n_permutations is the number of permutations behind the
#'   p-value.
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

  # The observed statistic is taken at tau, like the permutations: taken at
  # the default 0.5 it compared the medians against a null of tau-quantile
  # differences, and for tau other than 0.5 the p-value was wrong with no error.
  # See assoc_permutation_rounds_run() for the schedule and the p-value rule;
  # the number of permutations reported is the number behind the p-value (the
  # first round's count used to stay after the second round had run).
  statistic_parameter <- assoc_permutation_quantile_compute(sig.formula = sig.formula, df = tempDataFrame, shuffle = FALSE, quantile = tau)
  res$statistic_parameter <- statistic_parameter
  permutation_rounds <- assoc_permutation_rounds_run(
    function() assoc_permutation_quantile_compute(sig.formula = sig.formula, df = tempDataFrame, shuffle = TRUE, quantile = tau),
    statistic_parameter, n_permutations_test, n_permutations, conf.level)

  res$pvalue <- permutation_rounds$pvalue
  res$null_quantile_lower <- permutation_rounds$null_quantile_lower
  res$null_quantile_upper <- permutation_rounds$null_quantile_upper
  res$n_permutations <- permutation_rounds$n_permutations
  res$r_model <- "assoc_quantile_permutation_model"

  # independent_variable <- as.character(all.vars(sig.formula)[2])
  # dependent_variable <- as.character(all.vars(sig.formula)[1])

  # predicted_values <- lqmm::predict.lqm(model, tempDataFrame[,independent_variable])
  # expected_values <- quantile(tempDataFrame[,independent_variable], tau)
  # res <- assoc_quantreg_metric_compute(predicted_values = predicted_values, expected_values = expected_values,
  #   tau = tau, res = res, family_test = family_test, independent_variable = independent_variable, transformation_y = transformation_y,
  #   dependent_variable = dependent_variable, permutation_vector = permutation_vector, plot = plot)

  return(res)
}

#' One Freedman-Lane permutation of a quantile regression
#'
#' Permuting the regressor alone, as this function did, also breaks its link
#' with the covariates: under the null the permuted regressor is unrelated to
#' them while the observed one is not, so the permuted coefficients are less
#' spread than the observed one would be and the p-value is too small exactly
#' when regressor and covariates are correlated. Freedman and Lane (1983)
#' permute instead the residuals of the model without the regressor: the
#' reduced model (burden on the covariates, or on the intercept alone) is fitted
#' once at tau, its residuals are permuted and added back to its fitted values,
#' and the full model is fitted on that burden. The covariates keep their effect
#' and their link with the regressor; only the part of the burden the regressor
#' could explain is shuffled. Without covariates the scheme is a permutation of
#' the burden, equivalent to a permutation of the regressor.
#'
#' @param sig.formula formula of the full model, burden ~ regressor + covariates.
#' @param df data frame holding every variable of the formula.
#' @param tau quantile in (0, 1) at which both models are fitted.
#' @param lqm_control list of convergence settings passed to lqmm::lqm().
#' @param reduced_fitted numeric, fitted values of the reduced model on the rows
#'   of df; NULL fits the reduced model here. The caller passes it to fit the
#'   reduced model once rather than once per permutation.
#' @param reduced_residuals numeric, residuals of the reduced model, paired with
#'   reduced_fitted; NULL with it.
#'
#' @return numeric scalar, the coefficient of the regressor in the full model
#'   fitted on the permuted burden: one draw of its null distribution.
#' @keywords internal
#' @noRd
assoc_permutation_quantreg_compute <- function(sig.formula, df, tau, lqm_control, reduced_fitted = NULL, reduced_residuals = NULL)
{
  df <- as.data.frame(df)
  dependent_variable <- as.character(all.vars(sig.formula)[1])
  if (is.null(reduced_fitted) || is.null(reduced_residuals)) {
    reduced_model <- assoc_permutation_quantreg_reduced_fit(sig.formula, df, tau, lqm_control)
    reduced_fitted <- reduced_model$fitted
    reduced_residuals <- reduced_model$residuals
  }
  df[, dependent_variable] <- reduced_fitted + sample(reduced_residuals)
  suppressMessages({
    model <- lqmm::lqm(sig.formula, tau = tau, data = df, na.action = stats::na.omit, control = lqm_control)
  })
  stats::coef(model)[[2]]
}

#' Reduced model of the Freedman-Lane scheme for a quantile regression
#'
#' @param sig.formula formula of the full model, burden ~ regressor + covariates.
#' @param df data frame holding every variable of the formula, without missing
#'   values in them.
#' @param tau quantile in (0, 1).
#' @param lqm_control list of convergence settings passed to lqmm::lqm().
#'
#' @return list with fitted and residuals of the model of the burden on the
#'   covariates alone (on the intercept alone when there are none), one value
#'   per row of df.
#' @keywords internal
#' @noRd
assoc_permutation_quantreg_reduced_fit <- function(sig.formula, df, tau, lqm_control) {
  model_variables <- all.vars(sig.formula)
  dependent_variable <- model_variables[1]
  covariates <- model_variables[-(1:2)]
  reduced_formula <- stats::as.formula(paste(dependent_variable, "~", if (length(covariates) > 0) paste(covariates, collapse = " + ") else "1"))
  suppressMessages({
    reduced_model <- lqmm::lqm(reduced_formula, tau = tau, data = df, control = lqm_control)
  })
  reduced_fitted <- as.numeric(stats::predict(reduced_model))
  list(fitted = reduced_fitted, residuals = df[, dependent_variable] - reduced_fitted)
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
#' @return A one-row data frame with not_permutated_regression_coefficient (the
#'   coefficient of the regressor at tau), its std.error, ci.lower and ci.upper
#'   (its confidence interval, from lqmm), pvalue, null_quantile_lower,
#'   null_quantile_upper, conf.level, n_permutations, the fit metrics of
#'   assoc_quantreg_metric_compute() and r_model. The permutations follow the
#'   Freedman-Lane scheme: the residuals of the model without the regressor are
#'   permuted, so the covariates keep their effect and their link with the
#'   regressor (see assoc_permutation_quantreg_compute()).
#'   The p-value is two-sided and counts the observed labelling among the
#'   permutations, (1 + count) / (1 + permutations), so it is never 0; a second,
#'   longer round of permutations runs when the first gives a p-value below
#'   1 - conf.level. null_quantile_lower and null_quantile_upper are the
#'   quantiles of the statistic under the null that leave (1 - conf.level) / 2
#'   of the permutations on each side, not a confidence interval of the
#'   statistic. n_permutations is the number of permutations behind the
#'   p-value.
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

  # Rows with a missing value in the model are dropped once, so the reduced and
  # the full model, and every permutation, use the same samples.
  tempDataFrame <- as.data.frame(tempDataFrame)
  tempDataFrame <- tempDataFrame[stats::complete.cases(tempDataFrame[, all.vars(sig.formula), drop = FALSE]), , drop = FALSE]

  suppressMessages({
    model <- lqmm::lqm(sig.formula, tau =tau, data = tempDataFrame, control = lqm_control)
  })
  summary_qr <- suppressMessages(summary(model)$tTable)
  not_permutated_regression_coefficient <- summary_qr[2,"Value"]
  res <- data.frame("not_permutated_regression_coefficient" = not_permutated_regression_coefficient)
  # The standard error and the confidence interval are those of the
  # coefficient, from lqmm. The permutations used to overwrite the interval
  # with quantiles of the null distribution, which are written below under
  # their own names.
  res$std.error <- summary_qr[2,"Std. Error"]
  res$ci.lower <- summary_qr[2,"lower bound"]
  res$ci.upper <- summary_qr[2,"upper bound"]
  res$conf.level <- conf.level

  # Freedman-Lane: the reduced model is fitted once, its residuals are permuted
  # in each draw; see assoc_permutation_quantreg_compute(). The schedule and the
  # p-value rule are those of every permutation family, see
  # assoc_permutation_rounds_run(); the second round runs when the first gives
  # a p-value below 1 - conf.level (it used to run when the p-value was below
  # the session alpha).
  reduced_model <- assoc_permutation_quantreg_reduced_fit(sig.formula, tempDataFrame, tau, lqm_control)
  permutation_rounds <- assoc_permutation_rounds_run(
    function() assoc_permutation_quantreg_compute(sig.formula, tempDataFrame, tau, lqm_control,
      reduced_fitted = reduced_model$fitted, reduced_residuals = reduced_model$residuals),
    not_permutated_regression_coefficient, n_permutations_test, n_permutations, conf.level)
  permutated_regression_coefficient <- permutation_rounds$permutation_vector
  res$pvalue <- permutation_rounds$pvalue
  res$null_quantile_lower <- permutation_rounds$null_quantile_lower
  res$null_quantile_upper <- permutation_rounds$null_quantile_upper
  res$n_permutations <- permutation_rounds$n_permutations

  predicted_values <- lqmm::predict.lqm(model, tempDataFrame)
  expected_values <- tempDataFrame[,dependent_variable]
  res <- assoc_quantreg_metric_compute(predicted_values = predicted_values, expected_values = expected_values,
    tau = tau, res = res, family_test = family_test, independent_variable = independent_variable, transformation_y = transformation_y,
    dependent_variable = dependent_variable, permutation_vector = permutated_regression_coefficient, plot = plot)

  res$r_model <- family_test

  return (res)

}

#' Two-sided permutation p-value and quantiles of the null distribution
#'
#' One rule for every permutation family of the package, so that their
#' p-values mean the same thing as those of the parametric tests, which are
#' two-sided. The statistics of these families (a difference of means or of
#' quantiles, a correlation, a regression coefficient) are centred on 0 when
#' the null hypothesis holds, so a permuted statistic is as extreme as the
#' observed one when its absolute value is at least as large.
#'
#' The p-value counts the observed labelling among the permutations,
#' (1 + count) / (1 + number of permutations), as Phipson and Smyth (2010)
#' recommend: the observed labelling is one of the possible ones, so a p-value
#' of 0 would claim it impossible under the null, and a 0 also breaks every
#' adjustment that goes through a logarithm. The rule replaces a one-sided
#' p-value whose side was chosen after looking at where the observed statistic
#' fell (about half the two-sided p-value, so twice the declared false-positive
#' rate) and, in two families, a two-sided p-value that could be 0.
#'
#' The two quantiles describe where the statistic falls when the null holds.
#' They are not a confidence interval of the statistic, and the result names
#' them null_quantile_lower and null_quantile_upper for that reason.
#'
#' @param permutation_vector numeric, the statistic on each permutation.
#' @param statistic_parameter numeric scalar, the statistic on the observed
#'   labelling.
#' @param conf.level numeric in (0, 1), the coverage of the two quantiles: they
#'   leave (1 - conf.level) / 2 of the permutations on each side.
#'
#' @return numeric vector of four: the lower and upper quantile of the null
#'   distribution, the p-value, and 1 - conf.level, the threshold below which a
#'   first round of permutations is followed by the second.
#' @importFrom doRNG %dorng%
#' @keywords internal
#' @noRd
assoc_permutation_pvalue_compute <- function(permutation_vector, statistic_parameter, conf.level) {
  pvalue_limit <- 1 - conf.level
  null_quantiles <- stats::quantile(permutation_vector, probs = c(pvalue_limit / 2, 1 - pvalue_limit / 2), names = FALSE)
  # the tolerance keeps a permuted statistic equal to the observed one, up to
  # floating point, among the ones as extreme
  as_extreme_count <- sum(abs(permutation_vector) >= abs(statistic_parameter) - 1e-12)
  pvalue <- (1 + as_extreme_count) / (1 + length(permutation_vector))
  c(null_quantiles[1], null_quantiles[2], pvalue, pvalue_limit)
}

#' Two rounds of permutations with one p-value rule
#'
#' Every permutation family runs the same schedule: a first round of
#' n_permutations_test permutations, and a second, longer round of
#' n_permutations only when the first gives a p-value below 1 - conf.level,
#' where the precision of a small p-value matters. The second round replaces
#' the first. The four families used to repeat this schedule each in its own
#' way, with two different thresholds (the session alpha and 1 - conf.level)
#' and two different p-value rules.
#'
#' @param permutation_draw function without arguments returning the statistic
#'   on one random permutation.
#' @param statistic_parameter numeric scalar, the statistic on the observed
#'   labelling.
#' @param n_permutations_test number of permutations of the first round.
#' @param n_permutations number of permutations of the second round.
#' @param conf.level numeric in (0, 1); see assoc_permutation_pvalue_compute().
#'
#' @return list with permutation_vector (the statistics of the round kept),
#'   pvalue, null_quantile_lower, null_quantile_upper and n_permutations (the
#'   number of permutations behind the p-value).
#' @keywords internal
#' @noRd
assoc_permutation_rounds_run <- function(permutation_draw, statistic_parameter, n_permutations_test, n_permutations, conf.level) {
  permutation_vector <- replicate(n_permutations_test, permutation_draw())
  summary_results <- assoc_permutation_pvalue_compute(permutation_vector, statistic_parameter, conf.level = conf.level)
  if (summary_results[3] < summary_results[4] && n_permutations_test < n_permutations) {
    permutation_vector <- replicate(n_permutations, permutation_draw())
    summary_results <- assoc_permutation_pvalue_compute(permutation_vector, statistic_parameter, conf.level = conf.level)
  }
  list(permutation_vector = permutation_vector, pvalue = summary_results[3], null_quantile_lower = summary_results[1],
    null_quantile_upper = summary_results[2], n_permutations = length(permutation_vector))
}
