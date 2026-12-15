## An area whose model fails was dropped with a line in the log. When the model
## failed on every area the run finished with no result and no error, which is
## how two mediation families went unnoticed although they had never run.

.failure_key <- list(MARKER = "MUTATIONS", FIGURE = "HYPO", AREA = "GENE", SUBAREA = "WHOLE")

test_that("failed areas are separated from fitted ones", {
  collected <- plyr::rbind.fill(
    data.frame(AREA_OF_TEST = "KCNQ1", PVALUE = 0.01),
    data.frame(.AREA_MODEL_ERROR = "undefined columns selected", check.names = FALSE),
    data.frame(AREA_OF_TEST = "H19", PVALUE = 0.2))
  split <- SEMseeker:::.assoc_model_area_failure_split(collected)
  expect_identical(split$messages, "undefined columns selected")
  expect_identical(split$results$AREA_OF_TEST, c("KCNQ1", "H19"))
  expect_false(".AREA_MODEL_ERROR" %in% colnames(split$results))

  all_failed <- data.frame(.AREA_MODEL_ERROR = c("boom", "boom"), check.names = FALSE)
  expect_null(SEMseeker:::.assoc_model_area_failure_split(all_failed)$results)

  # A loop without failures is returned as it is.
  clean <- data.frame(AREA_OF_TEST = "KCNQ1", PVALUE = 0.01)
  expect_identical(SEMseeker:::.assoc_model_area_failure_split(clean)$results, clean)
  expect_length(SEMseeker:::.assoc_model_area_failure_split(NULL)$messages, 0L)
})

test_that("no fitted area stops the run, some fitted areas warn", {
  expect_error(SEMseeker:::.assoc_model_area_failure_report("mediation-quantreg_0.5_10_100", .failure_key,
                                                       c("argument is of length zero", "x"), n_succeeded = 0L),
               "failed on all 2 areas of MUTATIONS HYPO GENE WHOLE.*argument is of length zero")
  expect_warning(SEMseeker:::.assoc_model_area_failure_report("gaussian", .failure_key, "singular fit", n_succeeded = 9L),
                 "failed on 1 of 10 areas")
  expect_silent(SEMseeker:::.assoc_model_area_failure_report("gaussian", .failure_key, character(0), n_succeeded = 9L))
})

test_that("the two mediation families that never ran are refused at the door", {
  request <- function(family) data.frame(independent_variable = "outcome", family_test = family,
                                         transformation_y = "none", scope = "SAMPLE", aggregation = "SUM",
                                         covariates = "treatment", stringsAsFactors = FALSE)
  for (family in c("mediation-linear_10_100", "mediation-quantreg_0.5_10_100"))
    expect_error(SEMseeker:::assoc_family_validate(request(family)), "mediation-ridge", info = family)
  expect_silent(SEMseeker:::assoc_family_validate(request("mediation-ridge_0.1_10_100")))
})
