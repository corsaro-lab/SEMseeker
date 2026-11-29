## Every family of the vocabulary that reaches the formula builder must get a
## formula. mediation-linear had no branch, so the formula was never built and
## every request with that family stopped on "object 'sig.formula' not found".
## The expected formulas are written out here, not computed by the builder.

test_that("every family that reaches the builder gets its formula", {
  build <- function(family) deparse(SEMseeker:::assoc_apply_stat_model_sig_formula(
    family, "BURDEN", "OUTCOME", c("TREATMENT", "AGE")))

  marker_on_variable <- c("wilcoxon", "jsd", "t.test", "chisq.test", "fisher.test", "kruskal.test",
                          "pearson", "kendall", "spearman", "wilcoxon.paired@SUBJECT", "t.test.paired@SUBJECT",
                          "mean-permutation_100_1000_0.95", "quantile-permutation_0.5_100_1000_0.95",
                          "spearman-permutation_100_1000_0.95")
  for (family in marker_on_variable)
    expect_identical(build(family), "BURDEN ~ OUTCOME", info = family)

  marker_on_variable_and_covariates <- c("gaussian", "poisson", "quantreg_0.5", "polynomial_2_0.8",
                                         "exp_0.8", "log_0.8", "log10_0.8", "pow10_0.8",
                                         "quantreg-permutation_0.5_100_1000_0.95",
                                         "mediation-ridge_0.1_100_1000", "mediation-quantreg_0.5_100_1000",
                                         "mediation-linear_100_1000")
  for (family in marker_on_variable_and_covariates)
    expect_identical(build(family), "BURDEN ~ OUTCOME + TREATMENT + AGE", info = family)

  for (family in c("binomial", "multinomial"))
    expect_identical(build(family), "OUTCOME ~ BURDEN + TREATMENT + AGE", info = family)
})

test_that("the mediation models read the outcome and the treatment where they expect them", {
  # "mediator ~ outcome + treatment + covariates": the marker is the mediator,
  # the independent variable the outcome, the first covariate the treatment.
  formula <- SEMseeker:::assoc_apply_stat_model_sig_formula("mediation-linear_100_1000", "BURDEN",
                                                            "OUTCOME", c("TREATMENT", "AGE"))
  expect_identical(all.vars(formula), c("BURDEN", "OUTCOME", "TREATMENT", "AGE"))
})
