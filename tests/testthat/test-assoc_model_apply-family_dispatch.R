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

# Guards three defects of spearman-permutation, each of which stopped the
# family before any result:
# - the dispatcher passed the arguments by position, so key landed in plot and
#   the function stopped on a missing key;
# - alpha was read from a session the function never fetched;
# - the result started as an empty data frame, which refused its first column.
# A red test here means the family no longer runs end to end from the
# dispatcher; the expected values only say that a clear correlation is found.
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

# Guards the call of quantile-permutation: the dispatcher passed the arguments
# by position, so key landed in transformation_y and the function stopped on a
# missing key. At tau = 0.5 two groups five standard deviations apart differ
# at the median as well, so the p-value is small whatever the quantile handling
# does; the quantile itself is guarded by the last test of this file.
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

# Guards mediation-linear, which could not complete: the outcome model was
# built on utils::data instead of the data frame, alpha was read without the
# session, and the result of mediation::mediate() was indexed as a table. The
# effects are now read by name, so the test checks their values: a wrong
# column would give a number far from 6 or from 0.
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

# Guards the chart of the gaussian and binomial families: with plot = TRUE the
# file name was built from covariates the function never defined, so every
# call with a chart stopped. The covariate now names the file, so a model with
# covariates does not overwrite the chart of the same model without them.
test_that("gaussian glm with plot = TRUE writes its chart through the dispatcher", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  set.seed(14)
  data_frame <- data.frame(BURDEN = stats::rnorm(30), EXPOSURE = stats::rnorm(30), AGE = stats::rnorm(30, mean = 50))

  run <- .dispatch_run("gaussian", data_frame, "BURDEN ~ EXPOSURE + AGE", "EXPOSURE", plot = TRUE)
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  expect_equal(nrow(run$result), 1L)
  charts <- list.files(run$result_folder, recursive = TRUE, pattern = "AGE")
  expect_length(charts, 1L)
})

# Same defect as above, on the binomial branch, which draws its own chart.
# binomial inverts the roles: the 0/1 group is the response and the burden a
# regressor. The burden raises the log-odds of being a case, so its estimate
# is positive; the check on the sign keeps the test from passing on a chart
# alone.
test_that("binomial glm with plot = TRUE writes its chart through the dispatcher", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  set.seed(15)
  burden <- stats::rnorm(80)
  case_probability <- stats::plogis(2 * burden)
  data_frame <- data.frame(
    GROUP = stats::rbinom(80, size = 1, prob = case_probability),
    BURDEN = burden,
    AGE = stats::rnorm(80, mean = 50)
  )

  run <- .dispatch_run("binomial", data_frame, "GROUP ~ BURDEN + AGE", "BURDEN", plot = TRUE)
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  expect_equal(nrow(run$result), 1L)
  expect_gt(run$result$BURDEN_ESTIMATE, 0)
  charts <- list.files(run$result_folder, recursive = TRUE, pattern = "AGE")
  expect_length(charts, 1L)
})

# Guards two defects of quantile-permutation: tau was read as the last
# parameter, against the documented order (quantile first), and the observed
# difference was taken at the median while the permutations used tau.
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

# Guards the poisson family end to end and checks it against stats::glm on the
# same data (class III). The burden of epimutations is a count, so poisson is
# the plain model for it; the chart object of assoc_glm_fit() was defined only
# on the gaussian and binomial branches and read on every branch, so poisson
# could stop even with plot = FALSE.
test_that("poisson glm through the dispatcher matches stats::glm", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  set.seed(16)
  exposure <- stats::rnorm(60)
  data_frame <- data.frame(BURDEN = stats::rpois(60, lambda = exp(0.5 + 0.8 * exposure)), EXPOSURE = exposure)

  run <- .dispatch_run("poisson", data_frame, "BURDEN ~ EXPOSURE", "EXPOSURE")
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  reference <- summary(stats::glm(BURDEN ~ EXPOSURE, family = stats::poisson(), data = data_frame))$coefficients
  expect_equal(nrow(run$result), 1L)
  expect_equal(run$result$EXPOSURE_ESTIMATE, reference["EXPOSURE", "Estimate"], tolerance = 1e-8)
  expect_equal(run$result$EXPOSURE_PVALUE, reference["EXPOSURE", "Pr(>|z|)"], tolerance = 1e-8)
})

## Two-group and contingency tests, each checked against the stats function it
## wraps, called directly on the same data (class III). The Kruskal-Wallis data
## are rounded to three decimals because that branch rounds the burden before
## testing; on rounded data the rounding changes nothing.

# Two groups shifted by one standard deviation. The values are continuous and
# not rounded, so there are no ties: the exact Wilcoxon p-value is defined and
# the AUC is the plain share of pairs, with no half counts for ties.
.two_group_frame <- function(seed) {
  set.seed(seed)
  data.frame(
    BURDEN = c(stats::rnorm(20, mean = 0), stats::rnorm(20, mean = 1)),
    GROUP = factor(rep(c("ctrl", "case"), each = 20), levels = c("ctrl", "case"))
  )
}

# A 0/1 burden (epimutated or not) more frequent among cases: the shape on
# which a contingency test of burden against group has a meaning.
.binary_frame <- function() {
  data.frame(
    BURDEN = c(rep(1, 4), rep(0, 16), rep(1, 13), rep(0, 7)),
    GROUP = factor(rep(c("ctrl", "case"), each = 20), levels = c("ctrl", "case"))
  )
}

test_that("wilcoxon through the dispatcher matches stats::wilcox.test and its AUC", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  data_frame <- .two_group_frame(21)

  run <- .dispatch_run("wilcoxon", data_frame, "BURDEN ~ GROUP", "GROUP")
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  reference <- stats::wilcox.test(BURDEN ~ GROUP, data = data_frame, exact = TRUE)
  control_values <- data_frame$BURDEN[data_frame$GROUP == "ctrl"]
  case_values <- data_frame$BURDEN[data_frame$GROUP == "case"]
  expect_equal(run$result$pvalue, reference$p.value, tolerance = 1e-10)
  # AUC as its definition: the share of (control, case) pairs in which the
  # control value is the larger one, counted directly on the pairs
  expect_equal(run$result$C_STATISTIC_AUC, mean(outer(control_values, case_values, ">")), tolerance = 1e-10)
  expect_equal(run$result$RANK_BISERIAL_CORRELATION, 2 * mean(outer(control_values, case_values, ">")) - 1, tolerance = 1e-10)
})

test_that("t.test through the dispatcher matches the Welch test of stats::t.test", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  data_frame <- .two_group_frame(22)

  run <- .dispatch_run("t.test", data_frame, "BURDEN ~ GROUP", "GROUP")
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  reference <- stats::t.test(BURDEN ~ GROUP, data = data_frame)
  expect_equal(run$result$pvalue, reference$p.value, tolerance = 1e-10)
  # difference of the means, first level minus second
  expect_equal(run$result$statistic_parameter, mean(data_frame$BURDEN[data_frame$GROUP == "ctrl"]) - mean(data_frame$BURDEN[data_frame$GROUP == "case"]),
    tolerance = 1e-10)
})

test_that("fisher.test through the dispatcher matches stats::fisher.test on a 0/1 burden", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  data_frame <- .binary_frame()

  run <- .dispatch_run("fisher.test", data_frame, "BURDEN ~ GROUP", "GROUP")
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  reference <- stats::fisher.test(table(data_frame$BURDEN, data_frame$GROUP))
  expect_equal(run$result$pvalue, reference$p.value, tolerance = 1e-10)
  expect_equal(unname(run$result$statistic_parameter), unname(reference$estimate), tolerance = 1e-8)
})

test_that("chisq.test through the dispatcher matches stats::chisq.test on a 0/1 burden", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  data_frame <- .binary_frame()

  run <- .dispatch_run("chisq.test", data_frame, "BURDEN ~ GROUP", "GROUP")
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  reference <- stats::chisq.test(table(data_frame$BURDEN, data_frame$GROUP))
  expect_equal(run$result$pvalue, reference$p.value, tolerance = 1e-10)
  expect_equal(unname(run$result$statistic_parameter), unname(reference$statistic), tolerance = 1e-10)
})

test_that("kruskal.test through the dispatcher matches stats::kruskal.test and reports every pair", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  set.seed(23)
  data_frame <- data.frame(
    BURDEN = round(c(stats::rnorm(15, mean = 0), stats::rnorm(15, mean = 1), stats::rnorm(15, mean = 2)), 3),
    GROUP = factor(rep(c("A", "B", "C"), each = 15))
  )

  run <- .dispatch_run("kruskal.test", data_frame, "BURDEN ~ GROUP", "GROUP")
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  reference <- stats::kruskal.test(BURDEN ~ GROUP, data = data_frame)
  expect_equal(run$result$pvalue, reference$p.value, tolerance = 1e-10)
  expect_equal(unname(run$result$kw_runk_sum), unname(reference$statistic), tolerance = 1e-10)
  # three groups make three pairs: A-B, A-C and B-C, each with its own
  # pairwise Wilcoxon p-value (Holm adjusted, the default of the function)
  pairwise <- suppressWarnings(stats::pairwise.wilcox.test(data_frame$BURDEN, data_frame$GROUP))$p.value
  pair_columns <- grep("^PVALUE_KW_", colnames(run$result), value = TRUE)
  expect_setequal(pair_columns, c("PVALUE_KW_A_B", "PVALUE_KW_A_C", "PVALUE_KW_B_C"))
  expect_equal(run$result$PVALUE_KW_A_C, pairwise["C", "A"], tolerance = 1e-10)
})

# One test per correlation method: the dispatcher passes the method name to
# stats::cor.test, so a family string that reached the wrong method would give
# a different coefficient.
for (correlation_method in c("pearson", "spearman", "kendall")) {
  test_that(paste(correlation_method, "through the dispatcher matches stats::cor.test"), {
    on.exit(SEMseeker:::core_env_close(), add = TRUE)
    set.seed(24)
    exposure <- stats::rnorm(30)
    data_frame <- data.frame(BURDEN = exposure + stats::rnorm(30), EXPOSURE = exposure)

    run <- .dispatch_run(correlation_method, data_frame, "BURDEN ~ EXPOSURE", "EXPOSURE")
    on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

    reference <- stats::cor.test(data_frame$BURDEN, data_frame$EXPOSURE, method = correlation_method)
    expect_equal(run$result$pvalue, reference$p.value, tolerance = 1e-10)
    expect_equal(unname(run$result$rho), unname(reference$estimate), tolerance = 1e-10)
  })
}

## gaussian and binomial against stats::glm, with a covariate, so the test also
## sees which coefficient lands in which column: a model that wrote the
## covariate's estimate under the regressor's name would fail here.

test_that("gaussian glm with a covariate through the dispatcher matches stats::glm", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  set.seed(25)
  exposure <- stats::rnorm(50)
  age <- stats::rnorm(50, mean = 50, sd = 10)
  data_frame <- data.frame(BURDEN = 2 * exposure + 0.1 * age + stats::rnorm(50), EXPOSURE = exposure, AGE = age)

  run <- .dispatch_run("gaussian", data_frame, "BURDEN ~ EXPOSURE + AGE", "EXPOSURE")
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  reference_model <- stats::glm(BURDEN ~ EXPOSURE + AGE, family = stats::gaussian(), data = data_frame)
  reference <- summary(reference_model)$coefficients
  expect_equal(run$result$EXPOSURE_ESTIMATE, reference["EXPOSURE", "Estimate"], tolerance = 1e-8)
  expect_equal(run$result$EXPOSURE_PVALUE, reference["EXPOSURE", "Pr(>|t|)"], tolerance = 1e-8)
  expect_equal(run$result$AGE_ESTIMATE, reference["AGE", "Estimate"], tolerance = 1e-8)
  expect_equal(run$result$AGE_PVALUE, reference["AGE", "Pr(>|t|)"], tolerance = 1e-8)
  expect_equal(run$result$AIC_VALUE, stats::AIC(reference_model), tolerance = 1e-8)
})

test_that("binomial glm with a covariate through the dispatcher matches stats::glm", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  set.seed(26)
  burden <- stats::rnorm(120)
  age <- stats::rnorm(120, mean = 50, sd = 10)
  data_frame <- data.frame(
    GROUP = stats::rbinom(120, size = 1, prob = stats::plogis(1.5 * burden + 0.05 * (age - 50))),
    BURDEN = burden,
    AGE = age
  )

  run <- .dispatch_run("binomial", data_frame, "GROUP ~ BURDEN + AGE", "BURDEN")
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  reference_model <- stats::glm(GROUP ~ BURDEN + AGE, family = stats::binomial(), data = data_frame)
  reference <- summary(reference_model)$coefficients
  expect_equal(run$result$BURDEN_ESTIMATE, reference["BURDEN", "Estimate"], tolerance = 1e-8)
  expect_equal(run$result$BURDEN_PVALUE, reference["BURDEN", "Pr(>|z|)"], tolerance = 1e-8)
  expect_equal(run$result$AGE_ESTIMATE, reference["AGE", "Estimate"], tolerance = 1e-8)
  expect_equal(run$result$AGE_PVALUE, reference["AGE", "Pr(>|z|)"], tolerance = 1e-8)
  expect_equal(run$result$AIC_VALUE, stats::AIC(reference_model), tolerance = 1e-8)
})

## Paired families: the family string names the pairing variable after "@".
## The data are in long form, two rows per subject, in shuffled order, so the
## test also checks that the pairs are rebuilt by subject and not by row
## position. The reference is the stats function on the vectors matched by
## subject, first condition (the first one met in the data) minus the second.

# Twelve subjects measured before and after, the after value raised by about
# one unit; rows shuffled. Values not rounded, so there are no tied
# differences and the exact signed-rank p-value is defined.
.paired_frame <- function() {
  set.seed(27)
  before <- stats::rnorm(12)
  after <- before + 1 + stats::rnorm(12, sd = 0.5)
  long_frame <- data.frame(
    SUBJECT = rep(sprintf("S%02d", 1:12), times = 2),
    TIME = rep(c("before", "after"), each = 12),
    BURDEN = c(before, after)
  )
  long_frame[c(1, sample(2:24)), ]
}

# Values of one condition ordered by subject, for the reference call.
.paired_values <- function(long_frame, condition) {
  condition_rows <- long_frame[long_frame$TIME == condition, ]
  condition_rows$BURDEN[order(condition_rows$SUBJECT)]
}

test_that("wilcoxon.paired through the dispatcher matches stats::wilcox.test on pairs matched by subject", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  data_frame <- .paired_frame()

  run <- .dispatch_run("wilcoxon.paired@SUBJECT", data_frame, "BURDEN ~ TIME", "TIME")
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  reference <- stats::wilcox.test(.paired_values(data_frame, "before"), .paired_values(data_frame, "after"), paired = TRUE, exact = TRUE)
  expect_equal(run$result$pvalue, reference$p.value, tolerance = 1e-10)
  expect_equal(unname(run$result$Wilcox_Value), unname(reference$statistic), tolerance = 1e-10)
})

# Guards t.test.paired, listed as a known defect: stats::t.test refuses
# paired = TRUE with a formula since R 4.4, and the dispatcher's error handler
# dropped the row.
test_that("t.test.paired through the dispatcher matches stats::t.test on pairs matched by subject", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  data_frame <- .paired_frame()

  run <- .dispatch_run("t.test.paired@SUBJECT", data_frame, "BURDEN ~ TIME", "TIME")
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  before_values <- .paired_values(data_frame, "before")
  after_values <- .paired_values(data_frame, "after")
  reference <- stats::t.test(before_values, after_values, paired = TRUE)
  expect_equal(run$result$pvalue, reference$p.value, tolerance = 1e-10)
  # mean of the within-subject differences, before minus after
  expect_equal(run$result$statistic_parameter, mean(before_values - after_values), tolerance = 1e-10)
})

## multinomial against nnet::multinom. The family inverts the roles: the
## group is the response and the burden the predictor, so the formula reads
## GROUP ~ BURDEN.

# Guards the p-value of multinomial: the loop read coefficients[i, 4], a
# fourth column that a model with an intercept and one predictor does not
# have, so the family stopped on every call; and the Wald p-values computed
# from the coefficients and their standard errors were never used. Expected:
# one column per non-reference class with the Wald p-value of the burden
# coefficient for that class against the reference, and pvalue equal to the
# largest of them, the rule the family already applied. The result also named
# two columns after their own content (X.r_model., X.multinomial.) instead of
# writing r_model.
test_that("multinomial through the dispatcher matches the Wald p-values of nnet::multinom", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  set.seed(31)
  data_frame <- data.frame(
    BURDEN = c(stats::rnorm(20, mean = 0), stats::rnorm(20, mean = 1), stats::rnorm(20, mean = 2)),
    GROUP = factor(rep(c("A", "B", "C"), each = 20))
  )

  run <- .dispatch_run("multinomial", data_frame, "GROUP ~ BURDEN", "BURDEN")
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  reference_fit <- nnet::multinom(GROUP ~ BURDEN, data = data_frame, trace = FALSE)
  reference_summary <- summary(reference_fit)
  wald_z <- reference_summary$coefficients[, "BURDEN"] / reference_summary$standard.errors[, "BURDEN"]
  wald_pvalue <- 2 * stats::pnorm(-abs(wald_z))

  expect_equal(nrow(run$result), 1L)
  expect_equal(run$result$r_model, "nnet::multinom")
  expect_equal(run$result$PVALUE_B, unname(wald_pvalue["B"]), tolerance = 1e-6)
  expect_equal(run$result$PVALUE_C, unname(wald_pvalue["C"]), tolerance = 1e-6)
  expect_equal(run$result$pvalue, max(wald_pvalue), tolerance = 1e-6)
})

## quantreg against lqmm::lqm, the estimator the family calls, with the same
## quantile and the same convergence settings.

# The family wraps the fit in try(): a failure leaves a row with tau and
# r_model only, which looks like a result. The test therefore checks the
# coefficient, its p-value and the bounds, not that a row comes back, and
# puts a covariate in the model so that a coefficient read from the wrong row
# of the table would differ.
test_that("quantreg through the dispatcher matches lqmm::lqm at the requested quantile", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  set.seed(32)
  exposure <- stats::rnorm(60)
  age <- stats::rnorm(60, mean = 50, sd = 10)
  data_frame <- data.frame(BURDEN = 2 * exposure + 0.05 * age + stats::rnorm(60), EXPOSURE = exposure, AGE = age)

  run <- .dispatch_run("quantreg_0.75", data_frame, "BURDEN ~ EXPOSURE + AGE", "EXPOSURE")
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  reference_fit <- lqmm::lqm(BURDEN ~ EXPOSURE + AGE, tau = 0.75, data = data_frame,
    control = list(loop_tol_ll = 1e-5, loop_max_iter = 10000, verbose = FALSE))
  reference_table <- suppressMessages(summary(reference_fit)$tTable)

  expect_equal(nrow(run$result), 1L)
  expect_equal(run$result$tau, 0.75)
  expect_equal(run$result$regressor_coefficient, reference_table["EXPOSURE", "Value"], tolerance = 1e-6)
  # summary.lqm estimates the standard error by bootstrap, so two calls agree
  # only roughly; the coefficient is deterministic
  expect_equal(run$result$std.error, reference_table["EXPOSURE", "Std. Error"], tolerance = 0.2)
  expect_lt(run$result$pvalue, 1e-6)
  expect_lt(run$result$ci.lower, run$result$regressor_coefficient)
  expect_gt(run$result$ci.upper, run$result$regressor_coefficient)
})

## polynomial against stats::lm on the monomials of the regressor. With a
## partition of 1 the model is fitted on every sample, so the coefficients are
## those of lm on the whole frame.

# Guards the names and the values of the per-term columns: the estimate of a
# term once carried the literal string INDEPENDENT_VARIABLE in its name while
# its p-value carried the variable, and the standard error was never written.
# The covariate is there so that a value written under the wrong term would
# differ.
test_that("polynomial through the dispatcher matches stats::lm term by term", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  set.seed(33)
  exposure <- stats::rnorm(60)
  age <- stats::rnorm(60, mean = 50, sd = 10)
  data_frame <- data.frame(BURDEN = 1 + exposure - 0.5 * exposure^2 + 0.05 * age + stats::rnorm(60, sd = 0.3), EXPOSURE = exposure, AGE = age)

  run <- .dispatch_run("polynomial_2_1", data_frame, "BURDEN ~ EXPOSURE + AGE", "EXPOSURE")
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  reference <- stats::coef(summary(stats::lm(BURDEN ~ I(EXPOSURE^1) + I(EXPOSURE^2) + AGE, data = data_frame)))

  expect_equal(nrow(run$result), 1L)
  expect_equal(run$result$I_EXPOSURE_1_ESTIMATE, reference["I(EXPOSURE^1)", "Estimate"], tolerance = 1e-10)
  expect_equal(run$result$I_EXPOSURE_2_ESTIMATE, reference["I(EXPOSURE^2)", "Estimate"], tolerance = 1e-10)
  expect_equal(run$result$I_EXPOSURE_2_STD_ERROR, reference["I(EXPOSURE^2)", "Std. Error"], tolerance = 1e-10)
  expect_equal(run$result$I_EXPOSURE_2_PVALUE, reference["I(EXPOSURE^2)", "Pr(>|t|)"], tolerance = 1e-10)
  expect_equal(run$result$AGE_ESTIMATE, reference["AGE", "Estimate"], tolerance = 1e-10)
})

# Guards the p-value of the family as a whole: polynomial wrote one p-value
# per term and no pvalue column, so its rows never received the adjustments
# computed on PVALUE. The p-value is now the F test of all the polynomial terms
# together, the full model against the one without the regressor, which keeps
# the covariates; statistic_parameter is the F statistic. Without covariates
# the reduced model is the intercept alone.
test_that("polynomial through the dispatcher reports the joint F test of its terms", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  set.seed(38)
  exposure <- stats::rnorm(60)
  age <- stats::rnorm(60, mean = 50, sd = 10)
  data_frame <- data.frame(BURDEN = 0.3 * exposure - 0.2 * exposure^2 + 0.05 * age + stats::rnorm(60), EXPOSURE = exposure, AGE = age)

  with_covariate <- .dispatch_run("polynomial_2_1", data_frame, "BURDEN ~ EXPOSURE + AGE", "EXPOSURE")
  on.exit(unlink(with_covariate$result_folder, recursive = TRUE), add = TRUE)
  reference <- stats::anova(stats::lm(BURDEN ~ AGE, data = data_frame), stats::lm(BURDEN ~ EXPOSURE + I(EXPOSURE^2) + AGE, data = data_frame))
  expect_equal(with_covariate$result$pvalue, reference[2, "Pr(>F)"], tolerance = 1e-10)
  expect_equal(with_covariate$result$statistic_parameter, reference[2, "F"], tolerance = 1e-10)

  without_covariate <- .dispatch_run("polynomial_3_1", data_frame, "BURDEN ~ EXPOSURE", "EXPOSURE")
  on.exit(unlink(without_covariate$result_folder, recursive = TRUE), add = TRUE)
  reference <- stats::anova(stats::lm(BURDEN ~ 1, data = data_frame), stats::lm(BURDEN ~ EXPOSURE + I(EXPOSURE^2) + I(EXPOSURE^3), data = data_frame))
  expect_equal(without_covariate$result$pvalue, reference[2, "Pr(>F)"], tolerance = 1e-10)
})

## The non-linear families against stats::lm. Each fits
## BURDEN = a + b * f(EXPOSURE) + c * AGE with stats::nls; the model is linear
## in its parameters, so lm on f(EXPOSURE) gives the same estimates and is the
## reference. The partition of 1 fits every sample.

# Builds a frame whose burden follows f(EXPOSURE) plus an age effect.
#
# @param transform function applied to the exposure in the true model.
# @param exposure_range numeric of length 2, range of the uniform exposure.
# @param seed integer seed of the draw.
# @return data frame with BURDEN, EXPOSURE and AGE.
.nonlinear_frame <- function(transform, exposure_range, seed) {
  set.seed(seed)
  exposure <- stats::runif(60, exposure_range[1], exposure_range[2])
  age <- stats::rnorm(60, mean = 50, sd = 10)
  data.frame(BURDEN = 1 + 2 * transform(exposure) + 0.05 * age + stats::rnorm(60, sd = 0.2), EXPOSURE = exposure, AGE = age)
}

# Guards three defects:
# - log and log10 shifted the exposure by one whenever its minimum was not
#   below zero, so on a positive exposure they fitted log(x + 1), a model the
#   family string does not name;
# - pow10 called a function pow10 that R does not have, and stopped;
# - the starting values came from lm on f(AGE) while nls used AGE, so exp with
#   a covariate started from exp(50) and stopped on a singular gradient.
nonlinear_cases <- list(
  list(family = "log_1", transform = log, exposure_range = c(1, 5)),
  list(family = "log10_1", transform = log10, exposure_range = c(1, 5)),
  list(family = "pow10_1", transform = function(x) 10^x, exposure_range = c(0, 1)),
  list(family = "exp_1", transform = exp, exposure_range = c(0, 2))
)
for (nonlinear_case in nonlinear_cases) {
  test_that(paste(nonlinear_case$family, "with a covariate through the dispatcher matches stats::lm on the transformed exposure"), {
    on.exit(SEMseeker:::core_env_close(), add = TRUE)
    data_frame <- .nonlinear_frame(nonlinear_case$transform, nonlinear_case$exposure_range, seed = 35)

    run <- .dispatch_run(nonlinear_case$family, data_frame, "BURDEN ~ EXPOSURE + AGE", "EXPOSURE")
    on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

    reference_frame <- data.frame(BURDEN = data_frame$BURDEN, TRANSFORMED = nonlinear_case$transform(data_frame$EXPOSURE), AGE = data_frame$AGE)
    reference <- stats::coef(summary(stats::lm(BURDEN ~ TRANSFORMED + AGE, data = reference_frame)))

    expect_equal(nrow(run$result), 1L)
    expect_equal(run$result$EXPOSURE_ESTIMATE, reference["TRANSFORMED", "Estimate"], tolerance = 1e-6)
    expect_equal(run$result$EXPOSURE_PVALUE, reference["TRANSFORMED", "Pr(>|t|)"], tolerance = 1e-6)
    expect_equal(run$result$AGE_ESTIMATE, reference["AGE", "Estimate"], tolerance = 1e-6)
  })
}

# The other side of the shift: a regressor that reaches below zero is moved by
# the whole number that brings its minimum above zero, the fit is the one on
# the shifted regressor, and the shift is written to the result.
test_that("log_1 shifts a regressor that reaches below zero and reports the shift", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  data_frame <- .nonlinear_frame(function(x) log(x + 3), c(-2.5, 2), seed = 36)

  run <- .dispatch_run("log_1", data_frame, "BURDEN ~ EXPOSURE + AGE", "EXPOSURE")
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  # min(EXPOSURE) lies in (-2.5, -2], so ceiling() gives -2 and the shift is 3
  expect_equal(run$result$INDEPENDENT_VARIABLE_SHIFT, 3)
  reference_frame <- data.frame(BURDEN = data_frame$BURDEN, TRANSFORMED = log(data_frame$EXPOSURE + 3), AGE = data_frame$AGE)
  reference <- stats::coef(summary(stats::lm(BURDEN ~ TRANSFORMED + AGE, data = reference_frame)))
  expect_equal(run$result$EXPOSURE_ESTIMATE, reference["TRANSFORMED", "Estimate"], tolerance = 1e-6)
})

## jsd against the Jensen-Shannon divergence written from its definition:
## JSD(P, Q) = KL(P || M) / 2 + KL(Q || M) / 2 with M = (P + Q) / 2, in bits.
## The p-value comes from relabelling the groups.

# A count burden keeps the two distributions on a shared support; the
# divergence is then strictly between 0 and 1 and a value computed on the
# wrong pair of distributions, or in another unit, would differ.
test_that("jsd through the dispatcher matches the Jensen-Shannon divergence of the two groups", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  set.seed(37)
  data_frame <- data.frame(
    BURDEN = c(stats::rpois(40, lambda = 2), stats::rpois(40, lambda = 4)),
    GROUP = factor(c(rep("ctrl", 40), rep("case", 40)), levels = c("ctrl", "case"))
  )

  run <- .dispatch_run("jsd", data_frame, "BURDEN ~ GROUP", "GROUP")
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  support <- sort(unique(data_frame$BURDEN))
  first_distribution <- tabulate(match(data_frame$BURDEN[data_frame$GROUP == "ctrl"], support), nbins = length(support)) / 40
  second_distribution <- tabulate(match(data_frame$BURDEN[data_frame$GROUP == "case"], support), nbins = length(support)) / 40
  mixture <- (first_distribution + second_distribution) / 2
  kullback_leibler_bits <- function(distribution, reference) {
    kept <- distribution > 0
    sum(distribution[kept] * log2(distribution[kept] / reference[kept]))
  }
  expected_divergence <- kullback_leibler_bits(first_distribution, mixture) / 2 + kullback_leibler_bits(second_distribution, mixture) / 2

  expect_equal(nrow(run$result), 1L)
  expect_equal(unname(run$result$statistic_parameter), expected_divergence, tolerance = 1e-10)
  # two Poisson means two apart: no relabelling of the groups reaches the
  # observed divergence, so the permutation p-value sits at its floor
  expect_lt(run$result$pvalue, 0.01)
})

# Guards the support of a continuous burden and the p-value. The distributions
# were built on the distinct values rounded to three decimals: on a continuous
# burden the groups share almost none, so the divergence was close to 1 even
# for two samples of one distribution, and the family reported no p-value.
# Now a continuous burden is cut into classes shared by the two groups, as
# many as the Freedman-Diaconis rule gives on the pooled values, and the
# p-value comes from relabelling the groups.
test_that("jsd on a continuous burden compares shared classes and reports a permutation p-value", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  set.seed(39)
  same_distribution <- data.frame(
    BURDEN = stats::rnorm(80),
    GROUP = factor(rep(c("ctrl", "case"), each = 40), levels = c("ctrl", "case"))
  )
  shifted <- same_distribution
  shifted$BURDEN[shifted$GROUP == "case"] <- shifted$BURDEN[shifted$GROUP == "case"] + 2

  same_run <- .dispatch_run("jsd", same_distribution, "BURDEN ~ GROUP", "GROUP")
  on.exit(unlink(same_run$result_folder, recursive = TRUE), add = TRUE)
  shifted_run <- .dispatch_run("jsd", shifted, "BURDEN ~ GROUP", "GROUP")
  on.exit(unlink(shifted_run$result_folder, recursive = TRUE), add = TRUE)

  # the expected divergence on classes cut by the Freedman-Diaconis rule
  pooled <- same_distribution$BURDEN
  breaks <- seq(min(pooled), max(pooled), length.out = grDevices::nclass.FD(pooled) + 1)
  class_of <- cut(pooled, breaks = breaks, include.lowest = TRUE)
  first_distribution <- as.numeric(table(class_of[same_distribution$GROUP == "ctrl"])) / 40
  second_distribution <- as.numeric(table(class_of[same_distribution$GROUP == "case"])) / 40
  mixture <- (first_distribution + second_distribution) / 2
  kullback_leibler_bits <- function(distribution, reference) {
    kept <- distribution > 0
    sum(distribution[kept] * log2(distribution[kept] / reference[kept]))
  }
  expected_divergence <- kullback_leibler_bits(first_distribution, mixture) / 2 + kullback_leibler_bits(second_distribution, mixture) / 2

  expect_equal(unname(same_run$result$statistic_parameter), expected_divergence, tolerance = 1e-10)
  expect_lt(same_run$result$statistic_parameter, 0.5)
  expect_gt(same_run$result$pvalue, 0.05)
  expect_gt(shifted_run$result$statistic_parameter, same_run$result$statistic_parameter)
  expect_lt(shifted_run$result$pvalue, 0.01)
})

# wilcoxon reports the divergence of the same two groups next to its own
# statistic; it had its own copy of the computation, on unrounded values, so
# on a continuous burden it was 1 whatever the data.
test_that("wilcoxon reports the same divergence as jsd", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  set.seed(40)
  data_frame <- data.frame(
    BURDEN = c(stats::rnorm(40), stats::rnorm(40, mean = 0.5)),
    GROUP = factor(rep(c("ctrl", "case"), each = 40), levels = c("ctrl", "case"))
  )

  jsd_run <- .dispatch_run("jsd", data_frame, "BURDEN ~ GROUP", "GROUP")
  on.exit(unlink(jsd_run$result_folder, recursive = TRUE), add = TRUE)
  wilcoxon_run <- .dispatch_run("wilcoxon", data_frame, "BURDEN ~ GROUP", "GROUP")
  on.exit(unlink(wilcoxon_run$result_folder, recursive = TRUE), add = TRUE)

  expect_equal(unname(wilcoxon_run$result$jsd), unname(jsd_run$result$statistic_parameter), tolerance = 1e-12)
  expect_lt(wilcoxon_run$result$jsd, 1)
})

# Guards the chart of quantreg: the metric function warned that there was no
# permutation vector to draw a histogram of, on every area of every run with
# charts, although only quantreg-permutation ever has one. The chart of
# observed against predicted values is still drawn.
test_that("quantreg with plot = TRUE draws its chart without a warning about permutations", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  set.seed(41)
  exposure <- stats::rnorm(40)
  data_frame <- data.frame(BURDEN = 2 * exposure + stats::rnorm(40), EXPOSURE = exposure)

  expect_no_warning(
    run <- .dispatch_run("quantreg_0.5", data_frame, "BURDEN ~ EXPOSURE", "EXPOSURE", plot = TRUE),
    message = "histogram"
  )
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  charts <- list.files(run$result_folder, pattern = "^QUANTREG_0_5_EXPOSURE_VS_BURDEN", recursive = TRUE)
  expect_length(charts, 1L)
})

## The permutation families against the exact permutation test. With six
## samples per group there are choose(12, 6) = 924 ways to label them, and with
## seven samples 5040 orderings of the exposure: the exact two-sided p-value is
## the share of all of them whose statistic is, in absolute value, at least the
## observed one. The dispatcher draws 20000 permutations, so its p-value,
## (1 + count) / (1 + 20000), lies within about 0.01 of the exact one.

# Exact two-sided permutation p-value of a two-group statistic.
#
# @param burden_values numeric, the burden of the twelve samples.
# @param group_statistic function of (first_group_values, second_group_values)
#   returning the statistic.
# @return list with the observed statistic and the exact p-value.
.exact_two_group_pvalue <- function(burden_values, group_statistic) {
  sample_count <- length(burden_values)
  observed <- group_statistic(burden_values[1:(sample_count / 2)], burden_values[(sample_count / 2 + 1):sample_count])
  labellings <- utils::combn(sample_count, sample_count / 2)
  statistics <- apply(labellings, 2, function(first_group) group_statistic(burden_values[first_group], burden_values[-first_group]))
  list(observed = observed, pvalue = mean(abs(statistics) >= abs(observed) - 1e-12))
}

# Guards the p-value of mean-permutation: it was one-sided, with the side chosen
# after looking at where the observed difference fell, so it was about half the
# two-sided p-value of the other tests and could be 0.
test_that("mean-permutation through the dispatcher matches the exact two-sided permutation test", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  # this draw has an exact two-sided p-value of 0.21: a one-sided p-value is
  # about 0.10, far outside the tolerance
  set.seed(54)
  burden_values <- c(stats::rnorm(6), stats::rnorm(6, mean = 0.9))
  data_frame <- data.frame(BURDEN = burden_values, GROUP = factor(rep(c("ctrl", "case"), each = 6), levels = c("ctrl", "case")))

  run <- .dispatch_run("mean-permutation_20000_20000_0.95", data_frame, "BURDEN ~ GROUP", "GROUP")
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  exact <- .exact_two_group_pvalue(burden_values, function(first_values, second_values) mean(first_values) - mean(second_values))
  expect_equal(abs(run$result$statistic_parameter), abs(exact$observed), tolerance = 1e-10)
  expect_equal(run$result$pvalue, exact$pvalue, tolerance = 0.015, scale = 1)
})

# quantile-permutation already counted both sides; the test pins the +1 rule
# and the statistic at the requested quantile against the exact test.
test_that("quantile-permutation through the dispatcher matches the exact two-sided permutation test", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  set.seed(43)
  burden_values <- c(stats::rnorm(6), stats::rnorm(6, mean = 1))
  data_frame <- data.frame(BURDEN = burden_values, GROUP = factor(rep(c("ctrl", "case"), each = 6), levels = c("ctrl", "case")))

  run <- .dispatch_run("quantile-permutation_0.5_20000_20000_0.95", data_frame, "BURDEN ~ GROUP", "GROUP")
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  exact <- .exact_two_group_pvalue(burden_values, function(first_values, second_values) {
    unname(stats::quantile(first_values, 0.5) - stats::quantile(second_values, 0.5))
  })
  expect_equal(run$result$pvalue, exact$pvalue, tolerance = 0.015, scale = 1)
})

# Every ordering of 1..n, one per row.
#
# @param element_count integer, n.
# @return integer matrix with factorial(n) rows and n columns.
.all_orderings <- function(element_count) {
  if (element_count == 1)
    return(matrix(1L, 1, 1))
  smaller <- .all_orderings(element_count - 1)
  do.call(rbind, lapply(seq_len(element_count), function(first_element) {
    rest <- setdiff(seq_len(element_count), first_element)
    cbind(first_element, matrix(rest[smaller], nrow = nrow(smaller)))
  }))
}

# spearman-permutation against the exact test over all 5040 orderings.
test_that("spearman-permutation through the dispatcher matches the exact two-sided permutation test", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  set.seed(44)
  exposure <- stats::rnorm(7)
  data_frame <- data.frame(BURDEN = exposure + stats::rnorm(7), EXPOSURE = exposure)

  run <- .dispatch_run("spearman-permutation_20000_20000_0.95", data_frame, "BURDEN ~ EXPOSURE", "EXPOSURE")
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  observed <- stats::cor(data_frame$BURDEN, data_frame$EXPOSURE, method = "spearman")
  orderings <- .all_orderings(7)
  statistics <- apply(orderings, 1, function(ordering) stats::cor(data_frame$BURDEN, data_frame$EXPOSURE[ordering], method = "spearman"))
  exact_pvalue <- mean(abs(statistics) >= abs(observed) - 1e-12)
  expect_equal(run$result$statistic_parameter, observed, tolerance = 1e-10)
  expect_equal(run$result$pvalue, exact_pvalue, tolerance = 0.015, scale = 1)
})

# Guards the floor of the p-value and the names of the quantile columns. A
# permutation p-value of 0 claims that the observed labelling is impossible
# under the null, although it is one of the labellings; it counts among them, so
# the smallest p-value is 1 / (1 + permutations). The columns ci.lower and
# ci.upper held quantiles of the null distribution, not a confidence interval
# of the statistic; they are null_quantile_lower and null_quantile_upper. The
# number of permutations reported is the number drawn: quantile-permutation
# kept the first round's count after running the second.
test_that("the permutation families never report a p-value of 0 and name the null quantiles as such", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  set.seed(45)
  exposure <- stats::rnorm(40)
  correlated <- data.frame(BURDEN = exposure * 3 + stats::rnorm(40, sd = 0.3), EXPOSURE = exposure)
  separated <- data.frame(BURDEN = c(stats::rnorm(20), stats::rnorm(20, mean = 6)), GROUP = factor(rep(c("ctrl", "case"), each = 20)))

  cases <- list(
    list(family = "spearman-permutation_100_300_0.95", data = correlated, formula = "BURDEN ~ EXPOSURE", variable = "EXPOSURE"),
    list(family = "mean-permutation_100_300_0.95", data = separated, formula = "BURDEN ~ GROUP", variable = "GROUP"),
    list(family = "quantile-permutation_0.5_100_300_0.95", data = separated, formula = "BURDEN ~ GROUP", variable = "GROUP")
  )
  for (permutation_case in cases) {
    run <- .dispatch_run(permutation_case$family, permutation_case$data, permutation_case$formula, permutation_case$variable)
    on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)
    # the first round is significant, so the second round of 300 runs
    expect_equal(run$result$n_permutations, 300, label = permutation_case$family)
    expect_equal(run$result$pvalue, 1 / 301, label = permutation_case$family)
    expect_false(any(c("ci.lower", "ci.upper") %in% colnames(run$result)), label = permutation_case$family)
    expect_lt(run$result$null_quantile_lower, run$result$null_quantile_upper, label = permutation_case$family)
  }
})

# Guards the permutation scheme of quantreg-permutation with a covariate. The
# burden depends on AGE only and the exposure is AGE plus a little noise, so
# the exposure has no effect of its own: the null holds. Permuting the
# exposure alone also broke its link with AGE, so the permuted coefficients
# were four to five times less spread than the observed one and the p-value
# was below 0.01 on eight draws out of twelve of this design. The
# Freedman-Lane scheme permutes the residuals of the model without the
# exposure and keeps that link. The interval is the one of the coefficient,
# from lqmm; the quantiles of the null distribution have their own columns.
test_that("quantreg-permutation with a correlated covariate keeps the null and its interval", {
  on.exit(SEMseeker:::core_env_close(), add = TRUE)
  set.seed(5)
  age <- stats::rnorm(40)
  exposure <- age + stats::rnorm(40, sd = 0.2)
  data_frame <- data.frame(BURDEN = 2 * age + stats::rnorm(40), EXPOSURE = exposure, AGE = age)

  run <- .dispatch_run("quantreg-permutation_0.5_200_200_0.95", data_frame, "BURDEN ~ EXPOSURE + AGE", "EXPOSURE")
  on.exit(unlink(run$result_folder, recursive = TRUE), add = TRUE)

  # permuting the exposure alone gives 0.005 on this draw
  expect_gt(run$result$pvalue, 0.1)
  expect_lt(run$result$ci.lower, run$result$not_permutated_regression_coefficient)
  expect_gt(run$result$ci.upper, run$result$not_permutated_regression_coefficient)
  expect_lt(run$result$null_quantile_lower, 0)
  expect_gt(run$result$null_quantile_upper, 0)
  expect_equal(run$result$n_permutations, 200)
})
