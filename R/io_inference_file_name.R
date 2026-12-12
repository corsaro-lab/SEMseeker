io_inference_file_name <- function(inference_detail, marker, folder,file_extension="csv", prefix = "", suffix="",
                                  skip_dir_create = FALSE)
{
  ssEnv <- core_env_get()

  # util_string_split_clean() returns "" for a column the request does not have,
  # and that "" counted as one dummy covariate and added "_dummy" to the name:
  # a request written by hand without the optional columns named a file the
  # analysis never wrote, so every reader called with it found nothing.
  # The fields are read with exact matching: on a request without a
  # covariates column, $covariates matched covariates_dummy partially and the
  # dummy covariates entered the name twice.
  covariates <- setdiff(util_string_split_clean(inference_detail[["covariates", exact = TRUE]], "\\+"), "")
  covariates_dummy <- setdiff(util_string_split_clean(inference_detail[["covariates_dummy", exact = TRUE]], "\\+"), "")
  covariates_pca <- util_boolean_coerce(inference_detail[["covariates_pca", exact = TRUE]])
  family_test <- util_string_split_clean(inference_detail$family_test)
  transformation_y <- util_string_split_clean(inference_detail$transformation_y)
  inference_detail$independent_variable <- as.character(inference_detail$independent_variable)
  inference_detail$independent_variable <- as.character(gsub("_SCALED","",inference_detail$independent_variable))
  # transformation_x is optional: the schema validator fills it with NA when the
  # request leaves it out, and NA inside if() stops the analysis.
  if(isTRUE(as.character(inference_detail$transformation_x) == "scale"))
    inference_detail$independent_variable <- paste0(inference_detail$independent_variable, "_SCALED")
  independent_variable <- util_string_split_clean(inference_detail$independent_variable)

  file_suffix <- ""
  file_result_prefix <- paste(as.character(independent_variable),as.character(transformation_y),as.character(family_test),sep="_")

  if(length(covariates)>0)
    file_suffix <- paste(covariates, collapse = "_")

  if(length(covariates_dummy)>0)
    file_suffix <- c(file_suffix, paste(covariates_dummy, collapse = "_"))

  if(length(covariates_dummy)>0)
    file_suffix <- c(file_suffix, paste("dummy", sep = "_"))

  if(covariates_pca)
    file_suffix <- c(file_suffix, paste("pca", sep = "_"))

  file_result_prefix <- paste(prefix, file_result_prefix, sep = "_")
  file_suffix <- paste(file_suffix, suffix, sep = "_")

  # skip_dir_create is for callers that want the NAME and must not touch the
  # filesystem: checking whether another study holds the results of a request
  # would otherwise create folders inside that study's tree. Same idiom as
  # io_bed_file_name().
  if(util_condition_is_given(inference_detail$samples_sql_condition))
  {
    if (skip_dir_create)
      folder <- file.path(folder, core_name_clean(inference_detail$samples_sql_condition))
    else
      folder <- io_dir_check_and_create(folder,core_name_clean(inference_detail$samples_sql_condition))
  }


  fileNameResults <- io_file_path_build(folder,c(as.character(marker),file_result_prefix ,file_suffix) , file_extension)

  return(fileNameResults)
}


