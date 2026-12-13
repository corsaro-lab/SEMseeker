# Optional request fields arrive as NA from the schema validator.
#
# filter_p_value is optional and means TRUE when absent. The schema validator
# fills an absent optional column with NA, and the run read the field with a
# test for NULL only, so NA reached an if() when the results were saved and
# stopped the run at its end. The request here is the validator's own output,
# because that is what the analysis loop hands on.

test_that("a request without filter_p_value keeps the documented default", {
  request <- SEMseeker:::assoc_validate_inference_schema(data.frame(
    independent_variable = "Sample_Group",
    family_test          = "wilcoxon",
    transformation_y     = "none",
    scope                = "INSTANCE",
    aggregation          = "SUM",
    stringsAsFactors     = FALSE))
  expect_true(is.na(request$filter_p_value))
  expect_true(SEMseeker:::.assoc_filter_p_value(request[1, ]))
})

test_that("an explicit filter_p_value is honoured", {
  expect_false(SEMseeker:::.assoc_filter_p_value(list(filter_p_value = FALSE)))
  expect_true(SEMseeker:::.assoc_filter_p_value(list(filter_p_value = TRUE)))
  expect_false(SEMseeker:::.assoc_filter_p_value(list(filter_p_value = "FALSE")))
  expect_true(SEMseeker:::.assoc_filter_p_value(list()))
})

# samples_sql_condition is optional too. Its readers tested only the length of
# the field, which is 1 for NA, so a request without a samples condition wrote
# its results under a folder named NA.
test_that("a request without samples_sql_condition names no condition folder", {
  expect_false(SEMseeker:::util_condition_is_given(NA))
  expect_false(SEMseeker:::util_condition_is_given(NULL))
  expect_false(SEMseeker:::util_condition_is_given(character(0)))
  expect_false(SEMseeker:::util_condition_is_given("  "))
  expect_true(SEMseeker:::util_condition_is_given("Sample_Group = 'Case'"))

  tf <- sem_test_folder()
  SEMseeker:::core_env_init(result_folder = tf, start_fresh = TRUE)
  on.exit({ SEMseeker:::core_env_close(); unlink(tf, recursive = TRUE) }, add = TRUE)

  request <- SEMseeker:::assoc_validate_inference_schema(data.frame(
    independent_variable = "Sample_Group",
    family_test          = "wilcoxon",
    transformation_y     = "none",
    scope                = "INSTANCE",
    aggregation          = "SUM",
    stringsAsFactors     = FALSE))
  expect_true(is.na(request$samples_sql_condition))

  path <- SEMseeker:::io_file_name_inference_compose(request[1, ], marker = "MUTATIONS",
                                             folder = tf, skip_dir_create = TRUE)
  expect_equal(normalizePath(dirname(path), mustWork = FALSE),
               normalizePath(tf, mustWork = FALSE))

  # A request that names a condition still gets its own folder.
  request$samples_sql_condition <- "Sample_Group = 'Case'"
  filtered <- SEMseeker:::io_file_name_inference_compose(request[1, ], marker = "MUTATIONS",
                                                 folder = tf, skip_dir_create = TRUE)
  expect_false(identical(dirname(filtered), dirname(path)))
})

# The same NA was turned into a folder named "NA" by every chart, enrichment
# and meta-analysis path built with core_name_clean() on an optional
# condition: core_name_clean(NA) is NA, and file.path() writes it out.
test_that("an absent condition adds no folder segment, a given one adds one", {
  expect_identical(SEMseeker:::util_condition_folder_get(NA), character(0))
  expect_identical(SEMseeker:::util_condition_folder_get(NULL), character(0))
  expect_identical(SEMseeker:::util_condition_folder_get(""), character(0))
  expect_identical(SEMseeker:::util_condition_folder_get(NA_character_), character(0))
  expect_identical(SEMseeker:::util_condition_folder_get("Sample_Group = 'Case'"),
                   SEMseeker:::core_name_clean("Sample_Group = 'Case'"))

  base <- file.path(tempdir(), "condition_folder")
  # The callers build the path from c(): there the empty segment disappears.
  expect_identical(SEMseeker:::io_folder_create(base, c("COMPARISON", SEMseeker:::util_condition_folder_get(NA))),
                   normalizePath(file.path(base, "COMPARISON"), mustWork = FALSE))
  unlink(base, recursive = TRUE)
})

test_that("the enrichment folder of a request without conditions has no NA segment", {
  request <- SEMseeker:::assoc_validate_inference_schema(data.frame(
    independent_variable = "Sample_Group",
    family_test          = "wilcoxon",
    transformation_y     = "none",
    scope                = "INSTANCE",
    aggregation          = "SUM",
    stringsAsFactors     = FALSE))
  base <- file.path(tempdir(), "enrichment_base")
  folder <- SEMseeker:::io_folder_enrichment_get(request[1, ], label = "WEBGESTALT", base = base,
                                             skip_dir_create = TRUE)
  expect_identical(folder, file.path(base, "WEBGESTALT"))
  expect_false(grepl("(^|/)NA(/|$)", folder))
})

# The readers of the results (overlaps, enrichment, the volcano called on its
# own) take the request as the user wrote it, not as the validator completed
# it. A request without covariates_dummy named a file ending in "_DUMMY",
# which the analysis never writes, so the reader found no results.
test_that("a request without the covariate columns names the file the analysis writes", {
  tf <- sem_test_folder()
  SEMseeker:::core_env_init(result_folder = tf, start_fresh = TRUE)
  on.exit({ SEMseeker:::core_env_close(); unlink(tf, recursive = TRUE) }, add = TRUE)

  written_by_hand <- data.frame(
    independent_variable = "Sample_Group",
    family_test          = "wilcoxon",
    transformation_y     = "none",
    scope                = "INSTANCE",
    aggregation          = "SUM",
    stringsAsFactors     = FALSE)
  completed <- SEMseeker:::assoc_validate_inference_schema(written_by_hand)

  by_hand_path <- SEMseeker:::io_file_name_inference_compose(written_by_hand[1, ], marker = "MUTATIONS",
                                                     folder = tf, skip_dir_create = TRUE)
  completed_path <- SEMseeker:::io_file_name_inference_compose(completed[1, ], marker = "MUTATIONS",
                                                       folder = tf, skip_dir_create = TRUE)
  expect_identical(basename(by_hand_path), "MUTATIONS_SAMPLE_GROUP_NONE_WILCOXON.csv")
  expect_identical(basename(completed_path), "MUTATIONS_SAMPLE_GROUP_NONE_WILCOXON.csv")

  # Dummy covariates that are given still name the file, once: without a
  # covariates column, $covariates used to match covariates_dummy partially.
  with_dummy <- written_by_hand
  with_dummy$covariates_dummy <- "Sex"
  dummy_path <- SEMseeker:::io_file_name_inference_compose(with_dummy[1, ], marker = "MUTATIONS",
                                                   folder = tf, skip_dir_create = TRUE)
  expect_identical(basename(dummy_path), "MUTATIONS_SAMPLE_GROUP_NONE_WILCOXON_SEX_DUMMY.csv")
})
