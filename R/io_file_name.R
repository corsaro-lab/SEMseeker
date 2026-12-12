io_file_name_bed_compose <- function(sample_id, sample_group, marker, figure,
                          skip_dir_create = FALSE)
{
  ssEnv <- core_env_get()
  if (is.na(sample_group) || sample_group=="")
  {
    stop("io_file_name_bed_compose: sample_group is empty")
  }

  # when the caller has already ensured the destination dir exists
  # (e.g. sem_analyze_population creates all combos once at the top of the
  # function), skip the per-call file.exists+dir.create check. On a 4000-
  # sample population with 4 marker/figure combos this saves ~16k stat
  # syscalls per pipeline pass.
  if (skip_dir_create) {
    folder_to_save <- file.path(ssEnv$result_folderData,
                                as.character(sample_group),
                                paste0(marker, "_", figure))
  } else {
    folder_to_save <- io_folder_create(ssEnv$result_folderData,
                                           c(as.character(sample_group),
                                             paste0(marker, "_", figure)))
  }
  bed_ext <- unique(ssEnv$keys_markers_figures_default[ ssEnv$keys_markers_figures_default$MARKER==marker & ssEnv$keys_markers_figures_default$FIGURE==figure, "EXT"])
  if(length(bed_ext)==0){
    stop("io_file_name_bed_compose: bed_ext is empty")
  }
  file_name <- io_file_path_build(folder_to_save,c(sample_id,marker,figure),bed_ext, add_gz=TRUE)
  return(file_name)
}

io_file_name_inference_compose <- function(inference_detail, marker, folder,file_extension="csv", prefix = "", suffix="",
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
  # io_file_name_bed_compose().
  if(util_condition_is_given(inference_detail$samples_sql_condition))
  {
    if (skip_dir_create)
      folder <- file.path(folder, core_name_clean(inference_detail$samples_sql_condition))
    else
      folder <- io_folder_create(folder,core_name_clean(inference_detail$samples_sql_condition))
  }


  fileNameResults <- io_file_path_build(folder,c(as.character(marker),file_result_prefix ,file_suffix) , file_extension)

  return(fileNameResults)
}



#' Compose the on-disk name of a pivot (internal)
#'
#' Written when the aggregation became explicit, rewritten by the taxonomy
#' unification. The file name of a pivot **is** its identity key
#' ([io_artefact_key_compose()]) plus an extension: a pivot copied out of its folder and
#' attached to a mail still says what it is.
#'
#' \preformatted{
#' <MARKER>_<FIGURE>_<SCOPE>_<AREA>_<SUBAREA>_<AGGREGATION>_<build>.parquet
#'
#' MUTATIONS_HYPER_SAMPLE_PROBE_WHOLE_SUM_HG19.parquet
#' DELTAS_HYPO_INSTANCE_GENE_TSS200_MEDIAN_HG19.parquet
#' SIGNAL_BETA_INSTANCE_PROBE_WHOLE_VALUE_HG19.parquet
#' }
#'
#' The aggregation is in the name because the name used to **not** say
#' which operator had produced the file: an existing pivot was reused on trust.
#' With one operator per marker that trust was justified; with several it is the
#' worst kind of bug - silent, because the file is there and the run does not
#' complain while a mean is consumed as if it were a sum.
#'
#' The scope is in the name because the taxonomy unification made it a coordinate: a burden over
#' the whole sample and a burden per gene are the same marker reduced over
#' different extents, and used to live in files of different *shape* - a CSV
#' sibling and a pivot - which is what hid the difference.
#'
#' @param marker,figure,area,subarea the region class and the quantity.
#' @param aggregation the AGGREGATION axis. `NULL` is resolved to `"VALUE"` when
#'   the block is already a single position (`PROBE`/`POSITION` at
#'   `SCOPE = INSTANCE`), where `VALUE` is the only meaningful operator, and is
#'   an error anywhere else: a block holding many positions was reduced somehow,
#'   and the name has to say how.
#' @param scope `"INSTANCE"` (default, one row per instance) or `"SAMPLE"` (one
#'   row, the whole extent collapsed).
#' @param add_gz passed through for the CSV flavour.
#' @keywords internal
#' @noRd
io_file_name_pivot_compose <- function(marker, figure, area, subarea, add_gz = TRUE,
                               aggregation = NULL, scope = "INSTANCE")
{
  .io_file_name_pivot_path_get(marker, figure, area, subarea, aggregation, scope, ".csv", add_gz)
}

#' @rdname io_file_name_pivot_compose
#' @keywords internal
#' @noRd
io_file_name_pivot_parquet_compose <- function(marker, figure, area, subarea,
                                       aggregation = NULL, scope = "INSTANCE")
{
  .io_file_name_pivot_path_get(marker, figure, area, subarea, aggregation, scope, ".parquet", FALSE)
}

#' Resolve an omitted aggregation, or refuse to guess (internal)
#'
#' The absence of the segment used to mean "POSITION-level pivot, nothing
#' aggregated yet". That reading only ever worked because there was one such
#' case; with `VALUE` in the vocabulary the case has a name, and the absence goes
#' back to being an error everywhere else.
#'
#' @keywords internal
#' @noRd
.io_file_name_aggregation_resolve <- function(aggregation, scope, area) {
  if (!is.null(aggregation) && nzchar(as.character(aggregation)[1]))
    return(core_name_clean(as.character(aggregation)[1]))

  if (identical(scope, "INSTANCE") && io_area_is_single_position(area))
    return("VALUE")

  stop("aggregation is required for scope '", scope, "' on area '", area,
       "': a block holding more than one position was reduced somehow, and the ",
       "name has to say how. Legal names: ",
       paste(util_aggregation_vocabulary_get(), collapse = ", "), ".", call. = FALSE)
}

#' @keywords internal
#' @noRd
.io_file_name_pivot_path_get <- function(marker, figure, area, subarea, aggregation, scope,
                           extension, add_gz)
{
  ssEnv <- core_env_get()
  scope <- io_scope_validate(scope)

  # No normalisation of an empty subarea. There is nothing to normalise: the
  # registry assigns every area an explicit subarea, WHOLE at minimum
  # (util_keys_create(): PROBE/WHOLE, POSITION/WHOLE, DMR/WHOLE, ...), so "" is not
  # a value the system produces. Where it used to appear it came from a caller
  # writing it by hand, and turning it into WHOLE here would accept a hole in a
  # coordinate - the same thing as filling a missing SUBAREA with "TOTAL", which
  # is how a defect hides inside a key. io_artefact_key_compose() refuses it instead, and
  # the message names the caller's mistake.
  aggregation <- .io_file_name_aggregation_resolve(aggregation, scope, area)

  reportFolder <- io_folder_create(ssEnv$result_folderData, "Pivots")
  pivot_subfolder <- io_folder_create(reportFolder, marker)

  pivot_base <- io_artefact_key_compose(marker = marker, figure = figure, scope = scope,
                                area = area, subarea = subarea,
                                aggregation = aggregation)

  io_file_path_build(baseFolder = pivot_subfolder, detailsFilename = pivot_base,
                     extension = extension, add_gz = add_gz)
}

io_file_name_plot_compose <- function(inference_detail, folder,file_extension="png", prefix = "", suffix="", key=c())
{
  ssEnv <- core_env_get()
  area <- as.character(key$AREA)
  subarea <- as.character(key$SUBAREA)
  marker <- as.character(key$MARKER)
  figure <- as.character(key$FIGURE)

  covariates <- inference_detail$covariates
  covariates <- if(length(covariates) !=  0 && !is.null(covariates)) unlist(t(strsplit( gsub(" ","",covariates),split  =  "+", fixed  =  TRUE)))
  covariates_dummy <- inference_detail$covariates_dummy
  covariates_dummy <- if(length(covariates_dummy) !=  0 && !is.null(covariates_dummy)) unlist(t(strsplit( gsub(" ","",covariates_dummy),split  =  "+", fixed  =  TRUE)))
  covariates_pca <- ifelse(is.null(inference_detail$covariates_pca),FALSE,inference_detail$covariates_pca)

  family_test <- inference_detail$family_test
  transformation_y <- inference_detail$transformation_y
  independent_variable <- gsub(" ","", inference_detail$independent_variable)

  file_suffix <- ""

  if(!is.null(covariates) & (length(covariates) !=0))
  {
    long_covariates <- length(covariates) > 2
    # split each covariates by _
    if (long_covariates)
    {
      covariates <- unlist(t(strsplit( gsub(" ","",covariates),split  =  "_", fixed  =  TRUE)))
      covariates <- unique(covariates)
    }
    file_suffix <- paste(covariates, collapse = "_")
  }

  if (!is.null(covariates_dummy) && (length(covariates_dummy)  !=  0))
  {
    long_covariates <- length(covariates_dummy) > 2
    # split each covariates_dummy by _
    if (long_covariates)
    {
      covariates_dummy <- unlist(t(strsplit( gsub(" ","",covariates_dummy),split  =  "_", fixed  =  TRUE)))
      covariates_dummy <- unique(covariates_dummy)
    }
    file_suffix <- c(file_suffix, paste(covariates_dummy, collapse = "_"))
  }

  if(length(covariates_dummy))
    file_suffix <- c(file_suffix, paste("dummy", sep = "_"))

  if(covariates_pca)
    file_suffix <- c(file_suffix, paste("pca", sep = "_"))

  file_suffix <- paste(file_suffix, suffix, sep = "_")

  file_result_prefix <- paste(as.character(family_test),as.character(independent_variable),as.character(transformation_y),sep="_")
  file_result_prefix <- paste(prefix, file_result_prefix, sep = "_")

  if(area != "")
    file_result_prefix <- paste(file_result_prefix, area, sep = "_")

  if(subarea != "")
    file_result_prefix <- paste(file_result_prefix, subarea, sep = "_")

  if(util_condition_is_given(inference_detail$samples_sql_condition))
    folder <- io_folder_create(folder,core_name_clean(inference_detail$samples_sql_condition))

  fileNameResults <- io_file_path_build(folder,c(as.character(marker),as.character(figure),file_result_prefix ,file_suffix) , file_extension)

  return(fileNameResults)
}



io_file_name_compose <- function(...)
{

  details <- c(...)
  # details <- c("prova:zozz","a","scrivere","sto belino","di_nome",".csv")
  fname <- paste0(details, collapse="_")
  fname <- gsub(" ","_", fname)
  fname <- gsub(":","_", fname)
  fname <- gsub("__","_", fname)
  fname <- gsub("_[.]",".", fname)
  fname <- gsub("/_","/", fname)
  fname <- gsub("_/","/", fname)
  fname <- gsub("\\.\\.",".", fname)

  # check if the final character is underscore
  if(fname[length(fname)]=="_")
    fname <- fname[seq_len(length(fname)-1)]

  return(fname)
}
