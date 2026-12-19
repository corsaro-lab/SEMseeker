#' Quantile regression model (lqm)
#'
#' @param family_test family test string encoding model type and quantile level (e.g. "quantreg_0.5")
#' @param sig.formula formula of the model
#' @param tempDataFrame data
#' @param independent_variable name of regressor
#' @param transformation_y transformation applied to the dependent variable (for labelling plots)
#' @param plot logical; if TRUE, generate diagnostic plots
#' @param samples_sql_condition SQL condition string used to filter samples (used for plot file naming)
#' @param key named list with AREA, SUBAREA, MARKER and FIGURE identifiers for this test
#'
#' @return A list (as a data.frame row) with quantile regression model results
#'   including tau, p-value, standard error, regression coefficient, confidence
#'   interval bounds, and model performance metrics.
#'
assoc_quantreg_fit <- function(family_test, sig.formula, tempDataFrame, independent_variable, transformation_y, plot,
  samples_sql_condition=samples_sql_condition, key)
{

  area <- as.character(key$AREA)
  subarea <- as.character(key$SUBAREA)
  marker <- as.character(key$MARKER)
  figure <- as.character(key$FIGURE)

  lqm_control <- list(loop_tol_ll = 1e-5, loop_max_iter = 10000, verbose = FALSE )
  quantreg_params <- unlist(strsplit(as.character(family_test),"_"))
  res <- data.frame()
  tau <- as.numeric(quantreg_params[2])
  res <- data.frame("tau" = tau)

  dep_var <- assoc_formula_var_list(sig.formula)
  # independent_variable <- dep_var$dependent_variable
  # dependent_variable <- dep_var$independent_variable
  dependent_variable <- dep_var$dependent_variable
  independent_variable <- dep_var$independent_variable

  try({
    model <- lqmm::lqm(sig.formula, tau =tau, data = tempDataFrame, na.action = stats::na.omit, control = lqm_control)
    summary_qr <- suppressMessages(summary(model)$tTable)
    res$pvalue <- summary_qr[2,"Pr(>|t|)"]
    res$std.error <- summary_qr[2,"Std. Error"]
    res$regressor_coefficient <- summary_qr[2,"Value"]
    res$ci.lower <- summary_qr[2,"lower bound"]
    res$ci.upper <- summary_qr[2,"upper bound"]

    # predict.lqm
    # residuals.lqm
    predicted_values <- lqmm::predict.lqm(model, tempDataFrame)
    expected_values <- tempDataFrame[,dependent_variable]
    res <- assoc_quantreg_metric_compute(predicted_values = predicted_values, expected_values = expected_values,
      tau = tau, res = res, family_test = family_test, independent_variable = independent_variable, transformation_y = transformation_y,
      dependent_variable = dependent_variable, permutation_vector = c(), plot = plot)
  })
  res$r_model <- family_test

  #
  res <- as.data.frame(res)
  return (res)

}

# extract quantgile regression metrics and plot the results of the quantile regression and the permutation vector histogram
assoc_quantreg_metric_compute <- function(predicted_values, expected_values, tau, res, family_test,independent_variable,
  transformation_y, dependent_variable, permutation_vector=c(), plot = FALSE ){

  ###########

  ssEnv <- core_env_get()

  pinball_loss <- function(expected_values, predicted_values, tau) {
    residuals <- expected_values - predicted_values
    loss <- sum(ifelse(residuals < 0, (1 - tau) * (-residuals), tau * residuals))
    return(loss)
  }

  # Calculate the Pinball Loss
  local_res <- data.frame("pinball_loss" = pinball_loss(expected_values, predicted_values, tau))

  ###########

  # Calculate the proportion of observations below the predicted quantile
  local_res$below_quantile <- mean(expected_values <= predicted_values)

  local_res$qq_distance <-  abs(tau - local_res$below_quantile)

  ###########

  # if(plot & 1!=1)
  # {
  #   chartFolder <- io_folder_create(ssEnv$result_folderChart,c("FITTED_MODEL"))
  #   filename  =  io_file_path_build(chartFolder,c(as.character(family_test), independent_variable,"Vs",as.character(transformation_y), dependent_variable),ssEnv$plot_format)
  #
  #   # Save the plot
  #   # grDevices::png(file =  filename, width = 2480,height = 2480, pointsize  =  15, res = ssEnv$plot_resolution)
  #   if(ssEnv$plot_format == "png")
  #     grDevices::png(file =  filename, width = 2480,height = 2480, pointsize  =  15, res = ssEnv$plot_resolution, bg = "transparent")
  #   if(ssEnv$plot_format == "eps")
  #     grDevices::postscript(file =  filename, width = 2480,height = 2480, pointsize  =  15, res = ssEnv$plot_resolution, bg = "transparent")
  #   graphics::plot(expected_values, predicted_values, main = "Observed vs. Predicted",
  #     xlab = "Observed", ylab = "Predicted", pch = 19)
  #   graphics::abline(0, 1, col = ssEnv$color_palette_darker[1] )  # Adding a 45-degree line for reference
  #   grDevices::dev.off()
  #
  #   # plot histograms of betas
  #   if (length(permutation_vector) > 0)
  #   {
  #     chartFolder <- io_folder_create(ssEnv$result_folderChart,c("FITTED_MODEL"))
  #     filename  =  io_file_path_build(chartFolder,c(as.character(family_test), independent_variable,"Vs",as.character(transformation_y), dependent_variable, "HISTOGRAM"),ssEnv$plot_format)
  #
  #     # grDevices::png(file =  filename, width = 2480,height = 2480, pointsize  =  15, res = ssEnv$plot_resolution)
  #     if(ssEnv$plot_format == "png")
  #       grDevices::png(file =  filename, width = 2480,height = 2480, pointsize  =  15, res = ssEnv$plot_resolution, bg = "transparent")
  #     if(ssEnv$plot_format == "eps")
  #       grDevices::postscript(file =  filename, width = 2480,height = 2480, pointsize  =  15, res = ssEnv$plot_resolution, bg = "transparent")
  #     graphics::hist(permutation_vector, main = "Histogram of Betas",
  #       xlab = "Regression Coefficent Value", ylab = "Frequency", col = ssEnv$color_palette[1])
  #     grDevices::dev.off()
  #   }
  # }

  if (plot) {
    if (!exists("expected_values") || !exists("predicted_values") || !exists("permutation_vector")) {
      stop("Required variables (expected_values, predicted_values, permutation_vector) are missing.")
    }

    if (length(expected_values) != length(predicted_values)) {
      stop("Length of expected_values and predicted_values must be the same.")
    }

    if (length(expected_values) == 0 || length(predicted_values) == 0) {
      warning("No data available for plotting observed vs. predicted.")
    } else {
      chartFolder <- io_folder_create(ssEnv$result_folderChart, c("FITTED_MODEL"))
      filename <- io_file_path_build(chartFolder, c(as.character(family_test), independent_variable, "Vs", as.character(transformation_y), dependent_variable), ssEnv$plot_format)

      # Observed vs. Predicted plot
      observed_predicted_plot <- ggplot2::ggplot(data = data.frame(expected_values, predicted_values), ggplot2::aes(x = expected_values, y = predicted_values)) +
        ggplot2::geom_point() +
        ggplot2::geom_abline(intercept = 0, slope = 1, color = ssEnv$color_palette_darker[1]) +
        ggplot2::labs(title = "Observed vs. Predicted", x = "Observed", y = "Predicted") +
        ggplot2::theme_minimal()

      ggplot2::ggsave(filename = filename, plot = observed_predicted_plot, device = ssEnv$plot_format, width = 8.27, height = 8.27, dpi = as.numeric(ssEnv$plot_resolution_ppi), bg = "transparent")
    }

    # The histogram of the permuted coefficients exists only for
    # quantreg-permutation; quantreg never has one, and the warning this branch
    # raised fired on every area of every run with charts.
    if (length(permutation_vector) > 0) {
      chartFolder <- io_folder_create(ssEnv$result_folderChart, c("FITTED_MODEL"))
      filename <- io_file_path_build(chartFolder, c(as.character(family_test), independent_variable, "Vs", as.character(transformation_y), dependent_variable, "HISTOGRAM"), ssEnv$plot_format)

      betas_histogram <- ggplot2::ggplot(data = data.frame(permutation_vector), ggplot2::aes(x = permutation_vector)) +
        ggplot2::geom_histogram(fill = ssEnv$color_palette[1], color = "black", bins = 30) +
        ggplot2::labs(title = "Histogram of Betas", x = "Regression Coefficient Value", y = "Frequency") +
        ggplot2::theme_minimal()

      ggplot2::ggsave(filename = filename, plot = betas_histogram, device = ssEnv$plot_format, width = 8.27, height = 8.27, dpi = as.numeric(ssEnv$plot_resolution_ppi), bg = "transparent")
    }
  }

  ###########

  # Calculate correlation
  correlation <- stats::cor(expected_values, predicted_values)
  local_res$qq_correlation <- correlation

  ###########
  model_performance_res <- assoc_performance_compute(predicted_values, expected_values, c(),c())
  res <- cbind(res, local_res, model_performance_res)

  return(res)
}
