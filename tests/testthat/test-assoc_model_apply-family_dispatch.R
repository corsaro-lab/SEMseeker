## Families reached through the dispatcher.
##
## Every call goes through assoc_model_execute(), the way the pipeline calls a
## family, and not to the family function directly: three families stopped on
## the call itself (an argument passed by position landing in the wrong
## formal), which a direct call with named arguments never sees. The data are
## built with a known answer, so the test checks a number and not only that a
## data frame comes back.

# Key of the test instance, as the pipeline passes it to every family.
.dispatch_key <- function() {
  list(AREA = "GENE", SUBAREA = "TSS200", MARKER = "MUTATIONS", FIGURE = "HYPER", COMBINED = "GENE_TSS200")
}

# Runs one family through the dispatcher inside a fresh session, so that the
# families reading the session (alpha, chart folder, palette) find it.
#
# @param family_test family string, as written in inference_details.
# @param data_frame data frame holding every variable of the formula.
# @param formula_text formula of the model, as text.
# @param independent_variable name of the regressor.
# @param plot logical; TRUE asks the family for its chart.
# @return list with the result data frame and the session result folder.
.dispatch_run <- function(family_test, data_frame, formula_text, independent_variable, plot = FALSE) {
  result_folder <- sem_test_folder()
  SEMseeker:::core_env_init(result_folder = result_folder, start_fresh = TRUE)
  result <- SEMseeker:::assoc_model_execute(
    family_test = family_test,
    tempDataFrame = data_frame,
    sig.formula = stats::as.formula(formula_text),
    burdenValue = all.vars(stats::as.formula(formula_text))[1],
    independent_variable = independent_variable,
    transformation_y = "",
    plot = plot,
    samples_sql_condition = "",
    key = .dispatch_key()
  )
  list(result = result, result_folder = result_folder)
}

test_that("spearman-permutation reaches its p-value through the dispatcher", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  set.seed(11)
  exposure <- stats::rnorm(40)
  data_frame <- data.frame(BURDEN = exposure * 3 + stats::rnorm(40, sd = 0.5), EXPOSURE = exposure)

  run <- .dispatch_run("spearman-permutation_50_100_0.95", data_frame, "BURDEN ~ EXPOSURE", "EXPOSURE")
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  expect_equal(nrow(run$result), 1L)
  # a correlation this strong is never matched by a shuffled exposure
  expect_lt(run$result$pvalue, 0.05)
  expect_gt(run$result$statistic_parameter, 0.8)
})

test_that("quantile-permutation reaches its p-value through the dispatcher", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  set.seed(12)
  data_frame <- data.frame(
    BURDEN = c(stats::rnorm(25, mean = 0), stats::rnorm(25, mean = 5)),
    GROUP = factor(c(rep("ctrl", 25), rep("case", 25)))
  )

  run <- .dispatch_run("quantile-permutation_0.5_50_100_0.95", data_frame, "BURDEN ~ GROUP", "GROUP")
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  expect_equal(nrow(run$result), 1L)
  expect_lt(run$result$pvalue, 0.05)
})

test_that("mediation-linear recovers a known indirect effect through the dispatcher", {
  skip_if_not_installed("mediation")
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  set.seed(13)
  # treatment -> mediator with slope 2, mediator -> outcome with slope 3 and no
  # direct path: the indirect effect (ACME) is 2 * 3 = 6 and the direct one 0.
  treatment <- rep(c(0, 1), each = 60)
  mediator <- 2 * treatment + stats::rnorm(120, sd = 0.3)
  outcome <- 3 * mediator + stats::rnorm(120, sd = 0.3)
  data_frame <- data.frame(MEDIATOR = mediator, OUTCOME = outcome, TREATMENT = treatment)

  # the family's convention: mediator ~ outcome + treatment [+ covariates]
  run <- .dispatch_run("mediation-linear_50_50", data_frame, "MEDIATOR ~ OUTCOME + TREATMENT", "OUTCOME")
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  expect_equal(nrow(run$result), 1L)
  expect_equal(run$result$acme, 6, tolerance = 0.1)
  expect_equal(run$result$ade, 0, tolerance = 0.3)
  expect_lt(run$result$acme_pvalue, 0.05)
})

test_that("gaussian glm with plot = TRUE writes its chart through the dispatcher", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  set.seed(14)
  data_frame <- data.frame(BURDEN = stats::rnorm(30), EXPOSURE = stats::rnorm(30), AGE = stats::rnorm(30, mean = 50))

  run <- .dispatch_run("gaussian", data_frame, "BURDEN ~ EXPOSURE + AGE", "EXPOSURE", plot = TRUE)
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  expect_equal(nrow(run$result), 1L)
  charts <- list.files(run$result_folder, recursive = TRUE, pattern = "AGE")
  # the covariate names the chart, so a model with covariates does not
  # overwrite the chart of the same model without them
  expect_length(charts, 1L)
})

test_that("quantile-permutation compares the groups at the requested quantile, not at the median", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  # Same median, different upper tail: the control values are the normal
  # quantiles, the case values are the same with the upper half stretched four
  # times. At tau = 0.5 the groups do not differ; at tau = 0.9 they differ by
  # about 3.8. A statistic taken at the median against permutations taken at
  # 0.9 finds nothing.
  control_values <- stats::qnorm(stats::ppoints(60))
  case_values <- ifelse(control_values > 0, control_values * 4, control_values)
  data_frame <- data.frame(
    BURDEN = c(control_values, case_values),
    GROUP = factor(c(rep("ctrl", 60), rep("case", 60)))
  )

  run <- .dispatch_run("quantile-permutation_0.9_200_200_0.95", data_frame, "BURDEN ~ GROUP", "GROUP")
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  expect_equal(abs(run$result$statistic_parameter), 3.8, tolerance = 0.1)
  expect_lt(run$result$pvalue, 0.05)
})
