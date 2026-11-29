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
  expect_false(SEMseeker:::util_condition_given(NA))
  expect_false(SEMseeker:::util_condition_given(NULL))
  expect_false(SEMseeker:::util_condition_given(character(0)))
  expect_false(SEMseeker:::util_condition_given("  "))
  expect_true(SEMseeker:::util_condition_given("Sample_Group = 'Case'"))

  tf <- sem_test_folder()
  SEMseeker:::core_init_env(result_folder = tf, start_fresh = TRUE)
  on.exit({ SEMseeker:::core_close_env(); unlink(tf, recursive = TRUE) }, add = TRUE)

  request <- SEMseeker:::assoc_validate_inference_schema(data.frame(
    independent_variable = "Sample_Group",
    family_test          = "wilcoxon",
    transformation_y     = "none",
    scope                = "INSTANCE",
    aggregation          = "SUM",
    stringsAsFactors     = FALSE))
  expect_true(is.na(request$samples_sql_condition))

  path <- SEMseeker:::io_inference_file_name(request[1, ], marker = "MUTATIONS",
                                             folder = tf, skip_dir_create = TRUE)
  expect_equal(normalizePath(dirname(path), mustWork = FALSE),
               normalizePath(tf, mustWork = FALSE))

  # A request that names a condition still gets its own folder.
  request$samples_sql_condition <- "Sample_Group = 'Case'"
  filtered <- SEMseeker:::io_inference_file_name(request[1, ], marker = "MUTATIONS",
                                                 folder = tf, skip_dir_create = TRUE)
  expect_false(identical(dirname(filtered), dirname(path)))
})
