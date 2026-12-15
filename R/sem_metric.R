sem_metric_available_list <- function(inference_details,result_folder, ...)
{
  
  arguments <- list(...)
  areas_selection <- c()
  if(!is.null(arguments[["areas_selection"]]))
  {
    areas_selection <-arguments$areas_selection
    arguments[["areas_selection"]] <- NULL
  }

  ssEnv <- core_env_init( result_folder =  result_folder, start_fresh = FALSE, ...)
  localKeys <- ssEnv$keys_markers_figures
  markers <- unique(localKeys$MARKER)
  for(z in seq_len(nrow(inference_details)))
  {
    start_time <- Sys.time()
    inference_detail <- inference_details[z,]
    for (a in seq_along(markers) )
    {
      if (exists("results_inference"))
        rm(results_inference)

      keys <- localKeys[localKeys$MARKER==markers[a],]
      keys <- unique(keys)
      fileNameResults <- io_file_name_inference_compose(inference_detail, markers[a], ssEnv$result_folderInference)
      if (file.exists(fileNameResults))
      {
        results_inference <- utils::read.csv2(fileNameResults, header  =  TRUE, nrows = 1)
      }
      colnames_ass <- toupper(colnames(results_inference))
      pvalue_col <- colnames_ass[grepl("PVALUE", colnames_ass)]
      metrics_col <- colnames_ass[ colnames_ass %in% ssEnv$model_metrics]

      metrics_col <- c(metrics_col, pvalue_col)
      # sort
      metrics_col <- sort(metrics_col)
      # replace . and space with underscore
      metrics_col <- gsub("[.]","_",metrics_col)
      metrics_col <- gsub(" ","_",metrics_col)
      return(metrics_col)
    }
  }
}

sem_metric_name_collect <- function(data_frame)
{
  # NOTE: this function body is entirely commented out and currently does nothing.
  # Kept for historical reference; candidate for removal in a future cleanup.
  # # # browser
  # metrics_temp <- toupper(colnames(data_frame))
  # # read from package cache
  # if(file.exists("~/Desktop/metrics.csv"))
  #   metrics <- utils::read.csv2("~/Desktop/metrics.csv")
  # # metrics <- semseeker::metrics
  # #remove from temp existing metrics and all with PVALUE inside
  # metrics_temp <- metrics_temp[!(metrics_temp %in% semseeker::metrics_properties$Metric)]
  # metrics_temp <- metrics_temp[!(grepl("PVALUE",metrics_temp))]
  # if (length(metrics_temp)>0)
  # {
  #   metrics_temp <- data.frame("NAME"=metrics_temp)
  #   metrics_temp$IS_A_METRIC <- NA
  #   metrics_temp$SCALE_AFFECTED <- NA
  #   metrics_temp$THE_LOWER_THE_BETTER <- NA
  #   metrics <- rbind(metrics, metrics_temp)
  #   # sort by name
  #   metrics <- metrics[order(semseeker::metrics_properties$Metric),]
  #   # utils::write.csv2(metrics, file = "metrics.csv", row.names = FALSE)
  #   # usethis::use_data(metrics, overwrite = TRUE,compress = "bzip2")
  #   write.csv2(metrics, file = "~/Desktop/metrics.csv")
  #   # save to semseeker::metrics
  #   # semseeker::metrics <<- metrics
  # }
}

#' Filter metrics by transformation type
#'
#' Removes scale-sensitive metrics from the requested set when a non-scale
#' transformation (e.g. \code{"log"}, \code{"sqrt"}) is applied to the
#' dependent variable.  Scale-sensitive metrics (e.g. MAE, RMSE) are
#' meaningless after a non-linear transformation because their units change.
#'
#' @param metrics Character vector of metric names to filter (upper-case).
#' @param transformation_y Character scalar describing the transformation
#'   applied to the dependent variable.  Use \code{"none"} to return all
#'   metrics unchanged, \code{"scale"} to keep all metrics (z-score does not
#'   change units), or any other value (e.g. \code{"log"}) to drop
#'   scale-affected metrics.
#'
#' @return A sorted character vector of metric names that are valid for the
#'   given transformation.
#'
#' @examples
#' SEMseeker:::sem_metric_filter(c("MAE", "RMSE", "COUNT_SIGN"), "none")
#' SEMseeker:::sem_metric_filter(c("MAE", "RMSE", "COUNT_SIGN"), "log")
#'
sem_metric_filter <- function(metrics, transformation_y){

  if(transformation_y=="none")
    return(metrics)

  affected_by_tranformation <- toupper(SEMseeker::metrics_properties[SEMseeker::metrics_properties$Affected_by_Scaling==TRUE,"Metric"])

  if (transformation_y!="scale")
  {
    to_remove_metrics <- metrics %in% affected_by_tranformation
    metrics <- metrics[!to_remove_metrics]
  }
  metrics <- sort(unique(c(metrics)))

  return(metrics)

}

sem_metric_rank <- function (metric,data_frame, column_to_rank ="REBASED"){

  #
  the_lower_the_better_markers <- toupper(SEMseeker::metrics_properties[SEMseeker::metrics_properties$Higher_the_Better==FALSE,"Metric"])

  # R_SQUARED   R_SQUARED_ADJ
  the_higher_the_better_markers <-  toupper(SEMseeker::metrics_properties[SEMseeker::metrics_properties$Higher_the_Better==TRUE,"Metric"])

  # replace -Inf with 1E-ssEnv$plot_resolution
  data_frame[data_frame == -Inf] <- 1E-300
  # replace Inf with 1E300
  data_frame[data_frame == Inf] <- 1E300

  if(grepl("PVALUE",metric))
    the_lower_the_better_markers <- c(the_lower_the_better_markers, metric)

  # metric <- toupper(metric)
  # # data_frame[,column_to_rank] <- abs(data_frame[,column_to_rank])
  # if(metric %in% the_lower_the_better_markers){
  #   data_frame <- data_frame[order(data_frame[,column_to_rank], decreasing = T),]
  # }else if(metric %in% the_higher_the_better_markers){
  #   data_frame <- data_frame[order(data_frame[,column_to_rank], decreasing = F),]
  # }else{
  #   core_log_event_write("ERROR: Metric not found")
  #   stop()
  # }
  #
  #
  # values_to_rank <- unique(data_frame[,column_to_rank])
  # values_to_rank <- data.frame("VALUE"=values_to_rank)
  # # create a new column with the rank
  # # values_to_rank$SCORE <- 1:nrow(values_to_rank)
  #
  # values_to_rank$SCORE <- cut(values_to_rank$VALUE, breaks = 100, right = FALSE, labels = FALSE)
  # # merge the rank with the data frame
  # data_frame <- merge(data_frame, values_to_rank, by.x=column_to_rank, by.y="VALUE", all.x=TRUE)

  data_frame$METRIC <- metric

  if(max(data_frame[,column_to_rank]) == min(data_frame[,column_to_rank])){
    data_frame$SCORE <- 1
    return(data_frame)
  }

  if(metric %in% the_lower_the_better_markers){
    data_frame$SCORE <- sem_metric_minimize_normalize(data_frame[,column_to_rank])
  }else if(metric %in% the_higher_the_better_markers){
    data_frame$SCORE <- sem_metric_maximize_normalize(data_frame[,column_to_rank])
  }else{
    core_log_event_write("ERROR: Metric not found")
    stop()
  }

  if(max(data_frame$SCORE)>1)
  {

  }
  data_frame$SCORE <- rank(data_frame$SCORE, ties.method = "min")
  # # add the marker and figure to the data frame
  # scores <- rbind(scores, )

  return(data_frame)
}

# Normalisation helpers used by sem_metric_rank():
#   sem_metric_minimize_normalize: maps x to [0,1] where the MAXIMUM of x → 0 and
#     the MINIMUM → 1 (lower-is-better metrics get a higher normalised score).
#   sem_metric_maximize_normalize: maps x to [0,1] where the MINIMUM of x → 0 and
#     the MAXIMUM → 1 (higher-is-better metrics get a higher normalised score).
sem_metric_minimize_normalize <- function(x) {(max(x) - x) / (max(x) - min(x))}

sem_metric_maximize_normalize <- function(x) {(x - min(x)) / (max(x) - min(x))}

# Compute the Structural Similarity Index (SSIM) between two vectors
sem_metric_ssim_compute <- function(x, y, K1 = 0.01, K2 = 0.03, L = 1) {

  
  are_matrix <- is.matrix(x) & is.matrix(y)
  if(are_matrix)
    # Ensure both vectors have the same length
    if (nrow(x) != nrow(y) | ncol(x)!=ncol(y)) {
      stop("I vettori devono avere la stessa lunghezza.")
    }
  else
    if (length(x) != length(y)) {
      stop("I vettori devono avere la stessa lunghezza.")
    }
  # Compute the means
  mu_x <- mean(x)
  mu_y <- mean(y)

  if(are_matrix)
  {
    n_item <- nrow(x)*ncol(x)
    # Calculate the variance using the formula
    sigma_x2 <- sum((x - mu_x)^2) / ( n_item - 1)
    sigma_y2 <- sum((y - mu_y)^2) / (n_item - 1)
    # Calculate the covariance using the formula
    sigma_xy <- sum((x - mu_x) * (y - mu_y)) / (n_item - 1)
  }
  else
  {
    # Compute the variances
    sigma_x2 <- var(x)
    sigma_y2 <- var(y)
    # Compute the covariance
    sigma_xy <- cov(x, y)
  }

  # Constants to stabilise division with small denominators
  C1 <- (K1 * L)^2
  C2 <- (K2 * L)^2

  # Compute the three SSIM components
  luminance <- (2 * mu_x * mu_y + C1) / (mu_x^2 + mu_y^2 + C1)
  contrast <- (2 * sqrt(sigma_x2) * sqrt(sigma_y2) + C2) / (sigma_x2 + sigma_y2 + C2)
  structure <- (sigma_xy + C2 / 2) / (sqrt(sigma_x2) * sqrt(sigma_y2) + C2 / 2)

  # Compute final SSIM value
  ssim_value <- luminance * contrast * structure
  return(ssim_value)
}

# VI
sem_metric_voi_compute <- function(original, quantized) {

  original <- as.vector(original)
  quantized <- as.vector(quantized)

  entropy <- function(p) {
    p <- p[p > 0]  # Remove zeros to avoid log(0)
    -sum(p * log2(p))
  }

  joint_table <- table(original, quantized)
  joint_prob <- joint_table / sum(joint_table)
  original_prob <- margin.table(joint_prob, 1)
  quantized_prob <- margin.table(joint_prob, 2)

  H_original <- entropy(original_prob)
  H_quantized <- entropy(quantized_prob)
  H_joint <- entropy(joint_prob)

  # VI = H(X|Y) + H(Y|X) = 2*H(X,Y) - H(X) - H(Y)  (always >= 0)
  VI <- 2 * H_joint - H_original - H_quantized

  # # Function to calculate entropy
  # entropy <- function(p) {
  #   p <- p[p > 0]  # Remove zeros to avoid log(0)
  #   -sum(p * log2(p))
  # }

  # # Create a joint frequency table for the original and quantized distributions
  # joint_table <- table(original, quantized)
  #
  # # Convert joint frequency table to joint probability table
  # joint_prob <- joint_table / sum(joint_table)
  #
  # # Calculate marginal probabilities for the original and quantized distributions
  # original_prob <- margin.table(joint_prob, 1)
  # quantized_prob <- margin.table(joint_prob, 2)
  #
  # # Calculate entropy for original and quantized distributions
  # H_original <- entropy(original_prob)
  # H_quantized <- entropy(quantized_prob)
  #
  # # Calculate joint entropy by flattening the joint probability table
  # H_joint <- entropy(as.vector(joint_prob))
  #
  # # Calculate Variation of Information (VI)
  # VI <- H_original + H_quantized - 2 * H_joint

  # if(VI<0)
  #   

  # Return the calculated Variation of Information

  return(VI)
}

sem_metric_marker_compare <- function(inference_detail, result_folder, studies, adjust_per_area = FALSE, adjust_globally = FALSE, pvalue_column = "PVALUE_ADJ_ALL_BH", adjustment_method = "BH", ...){

  ssEnv <- core_env_init( result_folder =  result_folder, start_fresh = FALSE, ...)
  color_palette <- ssEnv$color_palette
  localKeys <- ssEnv$keys_areas_subareas_markers_figures

  aggregated_markers_results <- data.frame()
  for (a in seq_len(nrow(localKeys)))
  {
    MARKER <- localKeys[a, "MARKER"]
    AREA <- localKeys[a, "AREA"]
    # for each study in studies
    for (s in seq_len(nrow(studies)))
    {
      # get the inference details for the study
      # SCOPE declared. Without it this read mixed the collapsed row of a
      # region class with its per-instance rows, which are different quantities.
      temp_res <- assoc_result_read(inference_detail = inference_detail, marker = MARKER,
         area = AREA, scope = "INSTANCE",
         pvalue_column= pvalue_column,
        adjustment_method = adjustment_method,significance = TRUE)
      if(nrow(temp_res) != 0)
        temp_res$STUDY <- studies[s,"STUDY"]
      aggregated_markers_results <- plyr::rbind.fill(aggregated_markers_results, temp_res)
    }
  }
}
