#' Mediation analysis using linear models
#'
#' Fits a causal mediation model via \code{\link[mediation]{mediate}}, testing
#' whether the effect of \code{treatment} on \code{outcome} methods::is (partially)
#' mediated by a \code{mediator} variable.  The formula must follow the
#' convention \code{mediator ~ outcome + treatment [+ covariates]}.
#'
#' The two-round permutation scheme mirrors the approach used in
#' \code{assoc_permutation_mean_run} and \code{assoc_permutation_spearman_run}: a fast first round
#' (\code{permutations_test}) establishes significance; if significant, a
#' slower second round (\code{permutations}) refines the estimate.
#'
#' @param family_test Character string encoding the model type and permutation
#'   counts, formatted as \code{"mediation_<permutations_test>_<permutations>"}.
#' @param tempDataFrame \code{data.frame} containing all variables referenced
#'   in \code{sig.formula}.
#' @param sig.formula Formula of the form
#'   \code{mediator ~ outcome + treatment [+ covariates]}.
#' @param transformation_y Character scalar: transformation applied to the
#'   dependent variable (e.g. \code{"none"}, \code{"log"}).
#' @param plot Logical; if \code{TRUE}, generate diagnostic plots.
#' @param samples_sql_condition Character scalar: SQL \code{WHERE} clause used
#'   to subset samples (propagated to file-naming helpers).
#' @param key Named list with elements \code{AREA}, \code{SUBAREA},
#'   \code{MARKER}, and \code{FIGURE} identifying this test instance.
#'
#' @return A \code{data.frame} with one row containing mediation results:
#'   ACME (average causal mediation effect), ADE (average direct effect),
#'   total effect, proportion mediated, their confidence intervals and
#'   p-values, plus the number of permutations used.
#'
# (family_test, tempDataFrame, sig.formula, transformation_y, plot)
assoc_mediation_linear_fit <- function(family_test,tempDataFrame, sig.formula, transformation_y, plot, samples_sql_condition=samples_sql_condition, key)
{

  area <- as.character(key$AREA)
  subarea <- as.character(key$SUBAREA)
  marker <- as.character(key$MARKER)
  figure <- as.character(key$FIGURE)

  model_params <- unlist(strsplit(as.character(family_test),"_"))
  permutations_test <- as.numeric(model_params[2])
  res <- data.frame(permutations_test = permutations_test)
  permutations <- as.numeric(model_params[3])
  res$permutations <- permutations

  # decompose the formula, to move the mediator
  # the expected formula is "mediator ~ outcome + treatment + covariates"
  vars <- assoc_formula_var_list(sig.formula)
  mediator <- vars[[1]] # burdnValue
  outcome <- vars[[2]] # dependent variable
  treatment <- vars[[3]][1]

  res$mediator <- mediator
  res$outcome <- outcome
  res$treatment <- treatment

  if(length(vars[[3]])>1)
  {
    covariates <- vars[[3]][-c(1)]
    # transform covariates in a vector of string
    covariates <- vapply(covariates, as.character, character(1))
  } else
    covariates <- c()

  df_mediator <- data.frame(tempDataFrame)
  df_mediator$mediator <- df_mediator[,mediator]
  df_mediator$treatment <- df_mediator[,treatment]
  if(length(covariates) != 0)
    df_mediator <- df_mediator[,c("treatment", "mediator",covariates)]
  else
    df_mediator <- df_mediator[,c("treatment", "mediator")]

  df_outcome <- data.frame(tempDataFrame)
  df_outcome$outcome <- df_outcome[,outcome]
  df_outcome$mediator <- df_outcome[,mediator]
  df_outcome$treatment <- df_outcome[,treatment]
  if(length(covariates) != 0)
    df_outcome <- df_outcome[,c("outcome", "mediator", "treatment",covariates)]
  else
    df_outcome <- df_outcome[,c("outcome", "mediator", "treatment")]

  if (!requireNamespace("mediation", quietly = TRUE))
    stop("family_test='", family_test, "' requires the 'mediation' package. Install it with install.packages('mediation').")

  # alpha decides whether the second, longer round of simulations runs
  ssEnv <- core_env_get()

  model_mediator <- stats::lm(mediator ~ ., data = df_mediator)
  model_outcome <- stats::lm(outcome ~ ., data = df_outcome)

  perms <- sort(unique(c(permutations_test, permutations)))

  for (i in seq_along(perms)) {

    perm <- perms[i]
    # mediate() returns a list, not a table: the effects are read by name.
    # Without a treatment x mediator interaction the effects under control and
    # under treatment coincide, so the averages (*.avg) are the effects.
    mediation_result <- mediation::mediate(model.m = model_mediator, model.y = model_outcome,
      treat = "treatment", mediator = "mediator", boot = TRUE, sims = perm)
    res$permutations <- perm

    res$acme <- mediation_result$d.avg
    res$acme_ci_start <- mediation_result$d.avg.ci[[1]]
    res$acme_ci_end <- mediation_result$d.avg.ci[[2]]
    res$acme_pvalue <- mediation_result$d.avg.p

    res$ade <- mediation_result$z.avg
    res$ade_ci_start <- mediation_result$z.avg.ci[[1]]
    res$ade_ci_end <- mediation_result$z.avg.ci[[2]]
    res$ade_pvalue <- mediation_result$z.avg.p

    res$total_effect <- mediation_result$tau.coef
    res$total_effect_ci_start <- mediation_result$tau.ci[[1]]
    res$total_effect_ci_end <- mediation_result$tau.ci[[2]]
    res$total_effect_pvalue <- mediation_result$tau.p

    res$prop_mediated <- mediation_result$n.avg
    res$prop_mediated_ci_start <- mediation_result$n.avg.ci[[1]]
    res$prop_mediated_ci_end <- mediation_result$n.avg.ci[[2]]

    res$pvalue <- max(res$acme_pvalue, res$ade_pvalue, res$total_effect_pvalue, mediation_result$n.avg.p)
    res$r_model <- family_test
    # the longer round only refines a result that the short one found
    # significant
    if (res$pvalue >= as.numeric(ssEnv$alpha))
      break
  }

  # Return the summary of the mediation analysis
  return(res)
}

assoc_mediation_lqm_fit <- function(family_test,tempDataFrame, sig.formula, transformation_y, plot, samples_sql_condition=samples_sql_condition, key)
{
  # mediation_lqm_model
  ssEnv <- core_env_get()
  area <- as.character(key$AREA)
  subarea <- as.character(key$SUBAREA)
  marker <- as.character(key$MARKER)
  figure <- as.character(key$FIGURE)

  quantreg_params <- unlist(strsplit(as.character(family_test),"_"))
  tau <- as.numeric(quantreg_params[2])
  res <- data.frame("tau" = tau)
  permutations_test <- as.numeric(quantreg_params[3])
  permutations <- as.numeric(quantreg_params[4])

  # decompose the formula, to move the mediator
  # the expected formula is "mediator ~ outcome + treatment + covariates"
  vars <- assoc_formula_var_list(sig.formula)
  mediator <- vars[[1]] # burden_Value
  outcome <- vars[[2]] # dependent variable
  treatment <- vars[[3]][1]

  # core_log_event_write("DEBUG: ",  format(Sys.time(), "%a %b %d %X %Y"), " - Starting mediation analysis for: ", mediator, " and ", outcome)

  res$mediator <- mediator
  res$outcome <- outcome
  res$treatment <- treatment

  if(length(vars[[3]])>1)
  {
    covariates <- vars[[3]][-c(1)]
    # transform covariates in a vector of string
    covariates <- vapply(covariates, as.character, character(1))
  } else
    covariates <- c()

  df_mediator <- data.frame(tempDataFrame)
  df_mediator$mediator <- df_mediator[,mediator]
  df_mediator$treatment <- df_mediator[,treatment]
  if(length(covariates) != 0)
    df_mediator <- df_mediator[,c("treatment", "mediator",covariates)]
  else
    df_mediator <- df_mediator[,c("treatment", "mediator")]

  df_outcome <- data.frame(tempDataFrame)
  df_outcome$outcome <- df_outcome[,outcome]
  df_outcome$mediator <- df_outcome[,mediator]
  df_outcome$treatment <- df_outcome[,treatment]
  if(length(covariates) != 0)
    df_outcome <- df_outcome[,c("outcome", "mediator", "treatment",covariates)]
  else
    df_outcome <- df_outcome[,c("outcome", "mediator", "treatment")]

  df_direct <- data.frame(tempDataFrame)
  df_direct$outcome <- df_direct[,outcome]
  df_direct$treatment <- df_direct[,treatment]
  if(length(covariates) != 0)
    df_direct <- df_direct[,c("outcome", "treatment",covariates)]
  else
    df_direct <- df_direct[,c("outcome", "treatment")]

  perms <- sort(unique(c(permutations_test, permutations)))

  lqm_control <- list(loop_tol_ll = 1e-5, loop_max_iter = 10000, verbose = FALSE )

  if(assoc_predictor_collinearity_score(df_outcome[, -which(colnames(df_outcome) == "outcome")]) > 0.5)
  {
    core_log_event_write("DEBUG: ",  format(Sys.time(), "%a %b %d %X %Y"), " - Collinearity detected in the mediator model")
    res$collinearity_mediator <- TRUE
    return(res)
  } else
    res$collinearity_mediator <- FALSE

  for ( p in seq_len(2))
  {
    permutations <- perms[p]
    res$permutations <- permutations
    tryCatch(
      expr ={
        res <- data.frame("permutations"=permutations)

        b1_fun <- function(data,i){
          # model.x <- lm("outcome ~ . ", data= data[i,] , na.action =stats::na.omit)
          # b1 <- model.x$coefficients[2]
          model.x <- lqmm::lqm("outcome ~ . ", tau=tau,  data= data[i,] , na.action =stats::na.omit, control = lqm_control)
          b1 <- model.x$theta[2]
          return(b1)
        }

        b2_fun <- function(data,i){
          # model.m <- lm("mediator ~ . ", data= data[i,] , na.action =stats::na.omit)
          # b2 <- model.m$coefficients[2]
          model.m <- lqmm::lqm("mediator ~ . ", tau=tau, data= data[i,], na.action = stats::na.omit, control = lqm_control)
          b2 <- model.m$theta[2]
          return(b2)
        }

        b3_fun <- function(data,i){
          # model.y <- lm("outcome ~ . ", data= data[i,] , na.action =stats::na.omit)
          # b3 <- model.y$coefficients[2]
          model.y <- lqmm::lqm(formula = as.formula("outcome ~ . "), tau=tau,  data= data[i,] , na.action = stats::na.omit, control = lqm_control)
          b3 <- model.y$theta[3]
          return(b3)
        }

        b1_res <- boot::boot(data=df_direct, statistic = b1_fun, R=permutations, parallel = "no", ncpus=1)
        b3_res <- boot::boot(data=df_outcome, statistic = b3_fun, R=permutations, parallel = "no", ncpus=1)

        mediation_fun <- function(data, i){
          model.y <- lqmm::lqm(formula = as.formula("outcome ~ ."), tau=tau,  data= data[i,] , na.action = stats::na.omit, control = lqm_control)
          b3 <- model.y$theta[3]
          # model.x <- lm("outcome ~ treatment + mediator ", data= data[i,] , na.action =stats::na.omit)
          # b3 <- model.x$coefficients[2]
          # remove mediator from the data
          data[i,] <- data[i,][, -which(colnames(data[i,]) == "mediator")]
          model.x <- lqmm::lqm("outcome ~ . ", tau=tau,  data= data[i,] , na.action =stats::na.omit, control = lqm_control)
          b1 <- model.x$theta[2]
          # model.m <- lm("outcome ~ treatment ", data= data[i,] , na.action =stats::na.omit)
          # b1 <- model.m$coefficients[2]
          mediation_res <- b1 - b3
          return(mediation_res)
        }

        prop_effect_fun <- function(data, i){
          model.y <- lqmm::lqm(formula = as.formula("outcome ~ ."), tau=tau,  data= data[i,] , na.action = stats::na.omit, control = lqm_control)
          b3 <- model.y$theta[3]
          # model.x <- lm("outcome ~ treatment + mediator ", data= data[i,] , na.action =stats::na.omit)
          # b3 <- model.x$coefficients[2]
          model.m <- lqmm::lqm("mediator ~ . ", tau=tau, data= data[i,], na.action = stats::na.omit, control = lqm_control)
          b2 <- model.m$theta[2]
          # model.m <- lm("mediator ~ treatment ", data= data[i,] , na.action =stats::na.omit)
          # b2 <- model.m$coefficients[2]
          mediation_res <- b3 * b2
          return(mediation_res)
        }

        # calculate the mediation effect
        mediation_res <- boot::boot(data=df_outcome, statistic = mediation_fun, R=permutations, parallel = "no", ncpus=1)
        boot.res <- boot::boot.ci(mediation_res, type="bca")
        res$mediation_effect_ci_lower <- boot.res$bca[4]
        res$mediation_effect_ci_upper <- boot.res$bca[5]
        res$mediation_effect_significative <- !(boot.res$bca[4]<0 & boot.res$bca[5]>0)

        # Compute the proportion mediated
        prop_res <- boot::boot(data=df_outcome, statistic = prop_effect_fun, R=permutations, parallel = "no", ncpus=1)
        boot.res <- boot::boot.ci(prop_res, type="bca")
        res$prop_effect_ci_lower <- boot.res$bca[4]
        res$prop_effect_ci_upper <- boot.res$bca[5]
        res$prop_effect_significative <- !(boot.res$bca[4]<0 & boot.res$bca[5]>0)
        # calculate pvalue

        # Compute b1: Total Effect
        boot.res <- boot::boot.ci(b1_res, type="bca")
        res$total_effect_ci_lower <- boot.res$bca[4]
        res$total_effect_ci_upper <- boot.res$bca[5]
        res$total_effect_significative <- !(boot.res$bca[4]<0 & boot.res$bca[5]>0)

        # Compute b3: Direct Effect
        boot.res <- boot::boot.ci(b3_res, type="bca")
        res$direct_effect_ci_lower <- boot.res$bca[4]
        res$direct_effect_ci_upper <- boot.res$bca[5]
        res$direct_effect_significative <- !(boot.res$bca[4]<0 & boot.res$bca[5]>0)

        res$pvalue <- as.numeric(!(res$mediation_effect_significative & res$prop_effect_significative & res$total_effect_significative & res$direct_effect_significative))
        res$tau <- tau
        if(res$pvalue == 1)
          break
      },
      finally = {

      }
    )
  }
  res$family_test <- "mediation-quantreg"
  return(res)
}

# Function to calculate mediation effects using Ridge Regression
assoc_mediation_ridge_fit <-  function(family_test,tempDataFrame, sig.formula, transformation_y, plot, samples_sql_condition=samples_sql_condition, key)
{
  # function(tempDataFrame, treatment, mediator, outcome,covariates, lambda = 0.1, permutations = 1000) {

  area <- as.character(key$AREA)
  subarea <- as.character(key$SUBAREA)
  marker <- as.character(key$MARKER)
  figure <- as.character(key$FIGURE)

  ssEnv <- core_env_get()

  ridge_params <- unlist(strsplit(as.character(family_test),"_"))
  lambda <- as.numeric(ridge_params[2])
  res <- data.frame("lambda" = lambda)
  permutations_test <- as.numeric(ridge_params[3])
  permutations <- as.numeric(ridge_params[4])

  # decompose the formula, to move the mediator
  # the expected formula is "mediator ~ outcome + treatment + covariates"
  vars <- assoc_formula_var_list(sig.formula)
  mediator <- vars[[1]] # burden_Value
  outcome <- vars[[2]] # dependent variable
  treatment <- vars[[3]][1]

  # core_log_event_write("DEBUG: ",  format(Sys.time(), "%a %b %d %X %Y"), " - Starting mediation analysis for: ", mediator, " and ", outcome)

  res$mediator <- mediator
  res$outcome <- outcome
  res$treatment <- treatment

  if(length(vars[[3]])>1)
  {
    covariates <- vars[[3]][-c(1)]
    # transform covariates in a vector of string
    covariates <- vapply(covariates, as.character, character(1))
  } else
    covariates <- c()

  # Prepare data matrices for glmnet::glmnet
  if(length(covariates) != 0)
    x <- as.matrix(tempDataFrame[, c(treatment, covariates)])
  else
    x <- as.matrix(tempDataFrame[, c(treatment)])
  z <- as.matrix(tempDataFrame[, mediator])
  y <- as.matrix(tempDataFrame[, outcome])

  # Ensure the matrices are correctly dimensioned
  x <- matrix(x, ncol = (1 + length(covariates)))
  z <- matrix(z, ncol = 1)
  y <- matrix(y, ncol = 1)

  perms <- sort(unique(c(permutations_test, permutations)))

  tryCatch(
    {
      # Cross-validation to select the best lambda
      cv_model_mediator <- glmnet::cv.glmnet(x, z, alpha=0)
      # Visualizza il miglior valore di lambda
      best_lambda_mediator <- cv_model_mediator$lambda.min
      res$best_lambda_mediator <- best_lambda_mediator

      # Cross-validation to select the best lambda
      cv_model_outcome <- glmnet::cv.glmnet(cbind(x, z), y, alpha=0)
      # Visualizza il miglior valore di lambda
      best_lambda_outcome<- cv_model_outcome$lambda.min
      res$best_lambda_outcome <- best_lambda_outcome

      # Fit the mediator model using Ridge Regression
      mediator_model <- glmnet::glmnet(x, z, alpha = 0, lambda = best_lambda_mediator)
      treatment_on_mediator_effect <- coef(mediator_model)[2]

      predictions <- predict(mediator_model, newx = x, s = "lambda.min")
      expected_values <- z
      fitted_values <- predictions
      res_mdl <- assoc_performance_compute(fitted_values, expected_values, c(), c())
      res <- cbind(res, res_mdl)

      # Fit the outcome model using Ridge Regression
      outcome_model <- glmnet::glmnet(cbind(x, z), y, alpha = 0, lambda = best_lambda_outcome)
      mediator_on_outcome_effect <- coef(outcome_model)[3]
      direct_effect <- coef(outcome_model)[2]

      # Calculate the indirect effect (indirect_effect)
      indirect_effect <- treatment_on_mediator_effect * mediator_on_outcome_effect

      # Calculate the total effect (c = c' + indirect_effect)
      total_effect <- direct_effect + indirect_effect
    },
    error = function(e) {
      core_log_event_write("DEBUG: ",  format(Sys.time(), "%a %b %d %X %Y"), " - Error in mediation analysis for: ", mediator, " and ", outcome)
      core_log_event_write("DEBUG: ",  format(Sys.time(), "%a %b %d %X %Y"), " - Error message: ", e$message)
    },
    finally = {
      if (!exists("mediator_on_outcome_effect") | !exists("treatment_on_mediator_effect") |
          !exists("direct_effect") | !exists("indirect_effect") | !exists("total_effect"))
        return(res)
      # Save the results
      res$mediator_on_outcome_effect <- mediator_on_outcome_effect
      res$treatment_on_mediator_effect <- treatment_on_mediator_effect
      res$direct_effect <- direct_effect
      res$indirect_effect <- indirect_effect
      res$total_effect <- total_effect
    }
  )

  # Function to calculate mediation effects for bootstrapped samples
  boot_mediation_ridge <- function(tempDataFrame, indices) {
    tryCatch(
      {
        boot_data <- tempDataFrame[indices, ]
        if(length(covariates) != 0)
          x_boot <- as.matrix(boot_data[, c(treatment, covariates)])
        else
          x_boot <- as.matrix(boot_data[, c(treatment)])
        z_boot <- as.matrix(boot_data[, mediator])
        y_boot <- as.matrix(boot_data[, outcome])

        x_boot <- matrix(x_boot, ncol = (1 + length(covariates)))
        z_boot <- matrix(z_boot, ncol = 1)
        y_boot <- matrix(y_boot, ncol = 1)

        mediator_model <- glmnet::glmnet(x_boot, z_boot, alpha = 0, lambda = best_lambda_mediator)
        outcome_model <- glmnet::glmnet(cbind(x_boot, z_boot), y_boot, alpha = 0, lambda = best_lambda_outcome)
        treatment_on_mediator_effect <- coef(mediator_model)[2]
        mediator_on_outcome_effect <- coef(outcome_model)[3]
        direct_effect <- coef(outcome_model)[2]
        indirect_effect <- treatment_on_mediator_effect * mediator_on_outcome_effect
        total_effect <- direct_effect + indirect_effect
      },
      error = function(e) {
        core_log_event_write("DEBUG: ",  format(Sys.time(), "%a %b %d %X %Y"), " - Error in bootstrapping for: ", mediator, " and ", outcome)
        core_log_event_write("DEBUG: ",  format(Sys.time(), "%a %b %d %X %Y"), " - Error message: ", e$message)
        return(c(NA, NA, NA, NA, NA))
      }, finally = {
        if (!exists("mediator_on_outcome_effect") | !exists("treatment_on_mediator_effect") |
            !exists("direct_effect") | !exists("indirect_effect") | !exists("total_effect"))
          return(NULL)
        return(c(treatment_on_mediator_effect, mediator_on_outcome_effect, direct_effect, indirect_effect, total_effect))
      })
  }

  for (i in seq_along(perms)) {

    permutations <- perms[i]

    # Perform bootstrapping
    boot_results <- boot::boot(data = tempDataFrame, statistic = boot_mediation_ridge, R = permutations)

    if(is.null(boot_results))
      return(res)

    # Calculate p-values
    p_value <- function(observed, bootstrapped) {
      (sum(abs(bootstrapped) >= abs(observed)) + 1) / (length(bootstrapped) + 1)
    }

    p_values <- vapply(seq_len(4), function(i) p_value(c(treatment_on_mediator_effect, mediator_on_outcome_effect, direct_effect, indirect_effect)[i], boot_results$t[, i]), numeric(1))
    p_values <- as.data.frame(matrix(p_values, nrow = 1))
    colnames(p_values) <- c("Treatment_on_Mediator_Pvalue", "Mediator_on_Outcome_Pvalue", "Direct_Effect_Pvalue", "Indirect_Effect_Pvalue")

    res$pvalue <- max(p_values)
    res <- cbind(res, p_values)
    if(!all(p_values < as.numeric(ssEnv$alpha)))
      break

  }
  return(res)
}

# # Example usage
# set.seed(123)
# df <- data.frame(
#   treatment = rbinom(100, 1, 0.5),
#   mediator = rnorm(100),
#   outcome = rnorm(100),
#   covariates = rnorm(100)
# )
#
# # Calculate mediation effects with Ridge Regression and bootstrapping
# mediation_result <- calculate_mediation_effect_ridge(df, treatment = "treatment", mediator = "mediator", outcome = "outcome", covariates = "covariates")
#
# # Print the results
# print(mediation_result)

