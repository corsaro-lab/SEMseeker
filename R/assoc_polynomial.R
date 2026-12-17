assoc_polynomial_fit <- function (family_test, tempDataFrame, sig.formula , transformation_y, plot, samples_sql_condition=samples_sql_condition, key)
{

  area <- as.character(key$AREA)
  subarea <- as.character(key$SUBAREA)
  marker <- as.character(key$MARKER)
  figure <- as.character(key$FIGURE)

  ssEnv <- core_env_get()

  # polynomial_degree_partition-partition_percentage
  polynomial_params <- unlist(strsplit(as.character(family_test),"_"))

  if(length(polynomial_params)!=3)
  {
    core_log_event_write("ERROR: ", format(Sys.time(), "%a %b %d %X %Y"), " The polynomial model must have 3 parameters: polynomial followed by degree and partition percentage eg: polynomial_2_1 " )
  }

  degree <- as.numeric(polynomial_params[2])
  res <- data.frame("PL_DEGREE"= degree)
  partition_percentage <- as.numeric(polynomial_params[3])
  res$PL_PERC <- partition_percentage
  # res$sig.fromula <- as.character(sig.formula)

  if(length(polynomial_params)==4)
    res$r_model <- paste0("polynomial",polynomial_params[4], sep="")
  else
    res$r_model <- "polynomial"

  tempDataFrame <- as.data.frame(tempDataFrame)
  dep_var <- assoc_formula_var_list(sig.formula)
  dependent_variable <- dep_var$dependent_variable
  independent_variable <- dep_var$independent_variable
  covariates <- dep_var$covariates

  if(length(polynomial_params)==4)
    if(polynomial_params[4]=="predictor")
    {
      dependent_variable <- dep_var$independent_variable
      independent_variable <- dep_var$dependent_variable
    }

  if (nrow(tempDataFrame) == 0)
    return(res)

  # Split the data into training and test set
  training.samples <- tempDataFrame[, dependent_variable] %>% caret::createDataPartition(p = partition_percentage, list = FALSE)

  train.data  <- tempDataFrame[training.samples, ]
  test.data <- tempDataFrame[-training.samples, ]

  # One formula for both cases. The no-covariate branch used to write its own
  # model, stats::poly(eval(parse(text = ...)), degree, raw = TRUE), which spans
  # the same column space as I(x^1) + ... + I(x^degree) - a raw poly IS the
  # monomials - so the fit was identical and only the coefficient names differed.
  # They differed badly; see the loop below.
  formula <- assoc_polynomial_formula_build(dependent_variable, independent_variable,
                                            degree, covariates)
  polynomial_model_result <- stats::lm(formula, data = train.data,
                                       na.action = stats::na.exclude)

  # check id polynomial_model_result is null
  if(is.null(polynomial_model_result))
    return(res)

  predictions <- stats::predict(polynomial_model_result)
  if(partition_percentage < 1)
  {
    # Make predictions
    predictions_test <- stats::predict(polynomial_model_result, newdata = test.data)
    res <- cbind(res, assoc_performance_compute(predictions, train.data[,dependent_variable], predictions_test, test.data[,dependent_variable]))
  }
  else
    res <- cbind(res, assoc_performance_compute(predictions, train.data[,dependent_variable], c(),c()))

  # The p-value of the family is the F test of all the polynomial terms
  # together: the full model against the same model without the regressor,
  # which keeps the covariates (the intercept alone when there are none), both
  # fitted on the same complete rows of the training data. One term at a time
  # answers a different question (is the curve bent at this power?), and
  # without a pvalue column the rows of this family never received the
  # adjustments computed on PVALUE. statistic_parameter is the F statistic.
  model_variables <- c(dependent_variable, independent_variable, covariates[nzchar(as.character(covariates))])
  complete_rows <- train.data[stats::complete.cases(train.data[, model_variables, drop = FALSE]), , drop = FALSE]
  kept_covariates <- covariates[nzchar(as.character(covariates))]
  reduced_formula <- stats::as.formula(paste(dependent_variable, "~", if (length(kept_covariates) > 0) paste(kept_covariates, collapse = " + ") else "1"))
  joint_test <- stats::anova(stats::lm(reduced_formula, data = complete_rows), stats::lm(formula, data = complete_rows))
  res$pvalue <- joint_test[2, "Pr(>F)"]
  res$statistic_parameter <- joint_test[2, "F"]

  # Coefficients and Confidence Intervals
  coefficients <- coef(summary(polynomial_model_result))
  # conf_int <- confint(polynomial_model_result)

  # One cleaning for the three columns of a term, so a p-value, its estimate and
  # its standard error carry the same name. They did not: the p-value ran through
  # three gsub calls and the estimate through none, so the estimate came out as
  # STATS_POLY_EVAL_PARSE_TEXT_EQ_INDEPENDENT_VARIABLE_DEGREE_RAW_EQ_TRUE_1,
  # carrying the literal string INDEPENDENT_VARIABLE instead of the name of the
  # variable - two runs on two different predictors produced the same column
  # name - while its own p-value was in a column named for the variable. The
  # first of those gsub calls never fired at all: its pattern begins with an
  # underscore and the text it was meant to strip begins the name. All three are
  # gone with the model that needed them, because I(x^k) cleans to I_<VAR>_<k>
  # by itself.
  #
  # STD_ERROR is new. The value was always in coefficients[, 2] and was never
  # written, which is what left a cross-study pooling of these coefficients with
  # nothing to weight them by.
  coefficient_columns <- c(ESTIMATE = 1L, STD_ERROR = 2L, PVALUE = 4L)

  for (i in seq_len(nrow(coefficients))) {
    term_name <- core_name_clean(rownames(coefficients)[i])

    for (what in names(coefficient_columns)) {
      value <- data.frame(coefficients[i, coefficient_columns[[what]]])
      colnames(value) <- paste0(term_name, "_", what)
      res <- cbind(res, value)
    }
  }

  # remove rowname from res
  rownames(res) <- NULL
  if(plot)
  {
    chartFolder <- io_folder_create(ssEnv$result_folderChart,c("FITTED_MODEL", util_condition_folder_get(samples_sql_condition)))

    if(is.null(covariates) || length(covariates)  ==  0)
      file_suffix <- ""
    else
    {
      long_covariates <- length(covariates) > 2
      # split each covariates by _
      if (long_covariates)
      {
        covariates <- unlist(t(strsplit( gsub(" ","",covariates),split  =  "_", fixed  =  TRUE)))
        covariates <- unique(covariates)
      }
      covariates <- paste(covariates, collapse = "_")
    }

    filename  <-  io_file_path_build(chartFolder,
      c(as.character(family_test), independent_variable,"Vs",as.character(transformation_y), dependent_variable, covariates, key$COMBINED),
      ssEnv$plot_format)

    # Predict the values for the plot
    train.data$predicted <- predict(polynomial_model_result, newdata = train.data)

    if(length(covariates)>0)
    {
      # Plot the data and the polynomial fit
      ggp <- ggplot2::ggplot(train.data, ggplot2::aes_string(x = independent_variable, y = dependent_variable)) +
        ggplot2::geom_point(color = ssEnv$color_palette[1]) +
        ggplot2::stat_smooth(method = lm, formula = y ~ poly(x, degree, raw = TRUE), color = ssEnv$color_palette_darker[3]) +
        ggplot2::xlab(independent_variable) +
        ggplot2::ylab(dependent_variable) +
        ggplot2::ggtitle("")
    }
    else
    {
      # do a plot with train.data, test.data and predictions with 3 different colors 1 color for train.data, 1 color for test.data and 1 color for predictions
      ggp <- ggplot2::ggplot(train.data, ggplot2::aes(eval(parse(text=independent_variable)), eval(parse(text=dependent_variable))) ) +
        ggplot2::geom_point( color = ssEnv$color_palette[1] ) +
        ggplot2::stat_smooth(method = lm, formula = y ~ poly(x, degree, raw = TRUE), color = ssEnv$color_palette_darker[3]) +
        ggplot2::xlab(independent_variable) +
        ggplot2::ylab(dependent_variable)
    }

    if(partition_percentage < 1)
      ggp <- ggp + ggplot2::geom_line(ggplot2::aes_string(y = "predicted"), color = ssEnv$color_palette_darker[2])

    if (partition_percentage < 1)
      ggp <- ggp + ggplot2::geom_point(data = test.data, ggplot2::aes(y = predictions_test, x = eval(parse(text=independent_variable))), color = ssEnv$color_palette_darker[3]) +
      ggplot2::xlab(independent_variable) +
      ggplot2::ylab(dependent_variable)

    ggplot2::ggsave(
      filename,
      plot = ggp,
      scale = 1,
      width = 8,
      height = 8,
      units = c("in"),
      dpi = as.numeric(ssEnv$plot_resolution_ppi)
    )

    # data_to_save <- cbind(train.data, predicted = apply(train.data[,independent_variable],1, function(x) (poly(x, degree, raw = TRUE))))
    # colnames(data_to_save) <- c("Independent_Variable","Dependent_Variable","Predicted")

  }
  # # do a plot with train.data, test.data and predictions with 3 different colors 1 color for train.data, 1 color for test.data and 1 color for predictions
  # ggplot2::ggplot(train.data, ggplot2::aes(eval(parse(text=independent_variable)), eval(parse(text=dependent_variable))) ) +
  #   ggplot2::geom_point( color = ssEnv$color_palette[1] ) +
  #   ggplot2::stat_smooth(method = lm, formula = y ~ stats::poly(x, degree, raw = TRUE))
  #
  # # do a plot with train.data, test.data and predictions with 3 different colors 1 color for train.data, 1 color for test.data and 1 color for predictions
  # ggplot2::ggplot(train.data, ggplot2::aes(eval(parse(text=independent_variable)), eval(parse(text=dependent_variable))) ) +
  #   ggplot2::geom_point( color = ssEnv$color_palette[1] ) + ggplot2::stat_smooth(method = lm, formula = y ~ poly(x, degree, raw = TRUE)) +
  #   ggplot2::geom_point(data = test.data, ggplot2::aes(y = predictions), color = ssEnv$color_palette[2])
  #
  # # do a plot with train.data, test.data and predictions with 3 different colors 1 color for train.data, 1 color for test.data and 1 color for predictions
  # ggplot2::ggplot(train.data, ggplot2::aes(eval(parse(text=independent_variable)), eval(parse(text=dependent_variable))) ) +
  #   ggplot2::geom_point( color = ssEnv$color_palette[1] ) + ggplot2::stat_smooth(method = lm, formula = y ~ poly(x, degree, raw = TRUE)) +
  #   ggplot2::geom_point(data = test.data, ggplot2::aes(y = predictions), color = ssEnv$color_palette[2]) +
  #   ggplot2::geom_point(data = data.frame(train.data,polynomial_model_result$residuals) , ggplot2::aes(y = polynomial_model_result$residuals), color = "cyan")
  #
  return (res)
}

# polynomial_model_result("polynomial_4_0.8", sample_sheet, "DELTARQ_HYPO ~ Age")

#' Build a polynomial regression formula, adjusting for covariates
#'
#' Pure helper: no I/O, no side effects. Constructs a formula of the form
#' \code{y ~ I(x^1) + I(x^2) + ... + I(x^degree) + cov1 + cov2 + ...}
#'
#' @section Why the covariates are main effects:
#' Adjusting for a covariate means holding it constant, and the term that does
#' that is the covariate on its own. The polynomial coefficients are then the
#' shape of the curve at a fixed covariate value, which is the quantity the
#' request is asking for.
#'
#' Through 0.99.5 the covariates entered only as interactions with each
#' polynomial term, \code{I(x^k):cov}, with no \code{cov} term of its own. That is not a
#' different amount of adjustment, it is none: writing the model out,
#'
#' \preformatted{
#'   was      y = b0 + b1 x + b2 x^2 + c1 (x cov) + c2 (x^2 cov)
#'   is       y = b0 + b1 x + b2 x^2 + a cov
#' }
#'
#' the covariate is at the first power in both, so neither model is more linear
#' in it than the other. What the old one lacked was a term able to shift the
#' level: its derivative with respect to the covariate was \code{c1 x + c2 x^2},
#' which is \strong{zero at x = 0} and grows with x. Nobody chose that
#' constraint; it is what is left when the main effect is missing. And with no
#' other place for the covariate to enter, it entered the slopes, so the
#' polynomial coefficients came out as the curve at \code{cov = 0} - age zero,
#' reference sex - an extrapolation outside the data presented as an adjusted
#' estimate.
#'
#' @section What is assumed, and what is not:
#' For a two-valued covariate, a dummy among them, nothing is assumed: one
#' coefficient on a 0/1 column is the whole difference between the groups.
#'
#' For a continuous covariate it is an assumption, and it is worth naming: the
#' covariate's effect on the response is taken to be a straight line. A caller
#' who doubts it does not need new code, because \code{covariates} is a list of
#' column names: supplying both \code{AGE} and a derived \code{AGE_SQ} column
#' gives a quadratic in age. That was unreachable while the terms were
#' interactions only.
#'
#' The shape of the curve in x is assumed to be the same at every covariate
#' value. Letting it vary is a different question - whether the covariate
#' modifies the effect rather than confounds it - and it is deliberately not
#' reachable from here.
#'
#' The asymmetry is deliberate: flexible in the variable under study, degree 2
#' or 3, and rigid in the covariates, degree 1. The covariates are nuisance to
#' be held constant, not the object of the request.
#'
#' @param dependent_variable  Name of the response column (string).
#' @param independent_variable Name of the predictor column (string).
#' @param degree              Polynomial degree (positive integer).
#' @param covariates          Character vector of covariate column names. Empty
#'   strings are dropped: \code{assoc_formula_var_list()} can return one, and it
#'   used to reach the formula as a bare \code{I(x^k):} and stop the run on a
#'   parse error.
#' @return A \code{formula} object.
#'
assoc_polynomial_formula_build <- function(dependent_variable, independent_variable, degree, covariates) {
  polynomial_terms <- paste0("I(", independent_variable, "^", seq_len(degree), ")")
  x_part <- paste(polynomial_terms, collapse = " + ")

  covariates <- covariates[nzchar(as.character(covariates))]

  if (length(covariates) > 0)
    formula_string <- paste(dependent_variable, "~", x_part, "+",
                            paste(covariates, collapse = " + "))
  else
    formula_string <- paste(dependent_variable, "~", x_part)

  stats::as.formula(formula_string)
}
