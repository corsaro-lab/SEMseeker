# Tests for pure (side-effect-free) helper functions
#
# Covered:
#  - core_name_clean()                      string sanitiser
#  - assoc_family_dichotomous_is()                family-test classifier
#  - assoc_formula_var_list()                   formula parser
#  - assoc_model_formula_apply()       formula builder
#  - assoc_permutation_pvalue_compute()                       permutation p-value calculator
#  - assoc_performance_compute()                  regression metric calculator
#  - anno_chr_start_sort()              genomic-coordinate sorter
#  - assoc_permutation_mean_compute() mean-difference permutation statistic
#  - assoc_permutation_spearman_compute()       Spearman permutation statistic
#  - assoc_permutation_quantile_compute() quantile-difference permutation statistic
#  - util_data_frame_describe()                 per-column summary statistics
#  - assoc_polynomial_formula_build()           polynomial regression formula builder

# ---------------------------------------------------------------------------
# 1. core_name_clean
# ---------------------------------------------------------------------------

test_that("core_name_clean uppercases and replaces spaces/dots/dashes with underscores", {
  expect_equal(SEMseeker:::core_name_clean("hello world"), "HELLO_WORLD")
  expect_equal(SEMseeker:::core_name_clean("a.b.c"),       "A_B_C")
  expect_equal(SEMseeker:::core_name_clean("a-b-c"),       "A_B_C")
  expect_equal(SEMseeker:::core_name_clean("abc"),         "ABC")
})

test_that("core_name_clean replaces comparison operators", {
  expect_equal(SEMseeker:::core_name_clean("x>=1"),  "X_GTE_1")
  expect_equal(SEMseeker:::core_name_clean("x<=1"),  "X_LTE_1")
  expect_equal(SEMseeker:::core_name_clean("x==1"),  "X_EQ_1")
  expect_equal(SEMseeker:::core_name_clean("x!=1"),  "X_DISEQ_1")
  expect_equal(SEMseeker:::core_name_clean("x>1"),   "X_GT_1")
  expect_equal(SEMseeker:::core_name_clean("x<1"),   "X_LT_1")
})

test_that("core_name_clean strips leading and trailing underscores", {
  expect_false(startsWith(SEMseeker:::core_name_clean("_abc"), "_"))
  expect_false(endsWith(SEMseeker:::core_name_clean("abc_"),   "_"))
})

test_that("core_name_clean collapses double underscores", {
  result <- SEMseeker:::core_name_clean("a__b")
  expect_false(grepl("__", result))
})

test_that("core_name_clean handles empty strings with placeholder", {
  expect_equal(SEMseeker:::core_name_clean("", empty_place_holder = "EMPTY"), "EMPTY")
})

test_that("core_name_clean handles vectors", {
  result <- SEMseeker:::core_name_clean(c("hello world", "foo.bar"))
  expect_equal(result, c("HELLO_WORLD", "FOO_BAR"))
})

# ---------------------------------------------------------------------------
# 2. assoc_family_dichotomous_is
# ---------------------------------------------------------------------------

test_that("assoc_family_dichotomous_is returns FALSE for continuous families", {
  expect_false(SEMseeker:::assoc_family_dichotomous_is("gaussian"))
  expect_false(SEMseeker:::assoc_family_dichotomous_is("spearman"))
  expect_false(SEMseeker:::assoc_family_dichotomous_is("pearson"))
  expect_false(SEMseeker:::assoc_family_dichotomous_is("kendall"))
  expect_false(SEMseeker:::assoc_family_dichotomous_is("poisson"))
  expect_false(SEMseeker:::assoc_family_dichotomous_is("quantreg_0.5"))
  expect_false(SEMseeker:::assoc_family_dichotomous_is("quantreg-permutation_0.5_5_10_0.9"))
  expect_false(SEMseeker:::assoc_family_dichotomous_is("mean-permutation_100_1000_0.95"))
  expect_false(SEMseeker:::assoc_family_dichotomous_is("spearman-permutation"))
  expect_false(SEMseeker:::assoc_family_dichotomous_is("quantile-permutation"))
  expect_false(SEMseeker:::assoc_family_dichotomous_is("polynomial_4_1"))
  expect_false(SEMseeker:::assoc_family_dichotomous_is("log_1"))
})

test_that("assoc_family_dichotomous_is returns TRUE for dichotomous families", {
  expect_true(SEMseeker:::assoc_family_dichotomous_is("wilcoxon"))
  expect_true(SEMseeker:::assoc_family_dichotomous_is("t.test"))
  expect_true(SEMseeker:::assoc_family_dichotomous_is("kruskal.test"))
  expect_true(SEMseeker:::assoc_family_dichotomous_is("chisq.test"))
  expect_true(SEMseeker:::assoc_family_dichotomous_is("fisher.test"))
  expect_true(SEMseeker:::assoc_family_dichotomous_is("binomial"))
  expect_true(SEMseeker:::assoc_family_dichotomous_is("multinomial"))
  expect_true(SEMseeker:::assoc_family_dichotomous_is("jsd"))
})

# ---------------------------------------------------------------------------
# 3. assoc_formula_var_list
# ---------------------------------------------------------------------------

test_that("assoc_formula_var_list extracts dependent and independent variables", {
  f <- stats::as.formula("burden ~ group")
  res <- SEMseeker:::assoc_formula_var_list(f)
  expect_equal(res$dependent_variable,   "burden")
  expect_equal(res$independent_variable, "group")
  expect_length(res$covariates, 0)
})

test_that("assoc_formula_var_list extracts covariates correctly", {
  f <- stats::as.formula("burden ~ group + age + sex")
  res <- SEMseeker:::assoc_formula_var_list(f)
  expect_equal(res$dependent_variable,   "burden")
  expect_equal(res$independent_variable, "group")
  expect_equal(sort(res$covariates), c("age", "sex"))
})

# ---------------------------------------------------------------------------
# 4. assoc_model_formula_apply
# ---------------------------------------------------------------------------

test_that("assoc_model_formula_apply builds correct formula for wilcoxon", {
  f <- SEMseeker:::assoc_model_formula_apply("wilcoxon", "BURDEN", "GROUP", NULL)
  expect_equal(deparse(f), "BURDEN ~ GROUP")
})

test_that("assoc_model_formula_apply builds correct formula for gaussian with covariates", {
  f <- SEMseeker:::assoc_model_formula_apply("gaussian", "BURDEN", "GROUP", c("AGE", "SEX"))
  expect_true(grepl("GROUP", deparse(f)))
  expect_true(grepl("AGE",   deparse(f)))
  expect_true(grepl("SEX",   deparse(f)))
})

test_that("assoc_model_formula_apply inverts roles for binomial", {
  f <- SEMseeker:::assoc_model_formula_apply("binomial", "BURDEN", "GROUP", NULL)
  # for binomial: GROUP ~ BURDEN
  expect_equal(deparse(f), "GROUP ~ BURDEN")
})

test_that("assoc_model_formula_apply builds correct formula for pearson", {
  f <- SEMseeker:::assoc_model_formula_apply("pearson", "BURDEN", "PHENO", NULL)
  expect_equal(deparse(f), "BURDEN ~ PHENO")
})

test_that("assoc_model_formula_apply builds correct formula for mean-permutation", {
  f <- SEMseeker:::assoc_model_formula_apply("mean-permutation_100_1000_0.95", "CG_AREA", "SAMPLE_GROUP", NULL)
  expect_equal(deparse(f), "CG_AREA ~ SAMPLE_GROUP")
})

# ---------------------------------------------------------------------------
# 5. assoc_permutation_pvalue_compute
# ---------------------------------------------------------------------------

test_that("assoc_permutation_pvalue_compute returns vector of length 4", {
  set.seed(42)
  perm <- rnorm(1000, mean = 0, sd = 1)
  result <- SEMseeker:::assoc_permutation_pvalue_compute(perm, statistic_parameter = 3, conf.level = 0.95)
  expect_length(result, 4)
})

test_that("assoc_permutation_pvalue_compute: large statistic gives small p-value", {
  set.seed(42)
  perm <- rnorm(10000, mean = 0, sd = 1)
  result <- SEMseeker:::assoc_permutation_pvalue_compute(perm, statistic_parameter = 5, conf.level = 0.95)
  p_value <- result[3]
  expect_lt(p_value, 0.01)
})

# The p-value is two-sided and counts the observed labelling: of the six
# permuted statistics, four reach |2| (-3, -2, 2, 3), so it is (1 + 4) / (1 + 6).
# The rule it replaced took one side, chosen from where the statistic fell
# against the median of the permutations, and gave 2 / 6 here.
test_that("assoc_permutation_pvalue_compute: two-sided p-value counting the observed labelling", {
  result <- SEMseeker:::assoc_permutation_pvalue_compute(c(-3, -2, -1, 1, 2, 3), statistic_parameter = 2, conf.level = 0.95)
  expect_equal(unname(result[3]), 5 / 7)
  # a statistic beyond every permutation gets the floor, never 0
  result <- SEMseeker:::assoc_permutation_pvalue_compute(c(-3, -2, -1, 1, 2, 3), statistic_parameter = 10, conf.level = 0.95)
  expect_equal(unname(result[3]), 1 / 7)
})

test_that("assoc_permutation_pvalue_compute: lower null quantile < upper null quantile", {
  set.seed(42)
  perm <- rnorm(1000)
  result <- SEMseeker:::assoc_permutation_pvalue_compute(perm, statistic_parameter = 0, conf.level = 0.95)
  expect_lt(result[1], result[2])
})

test_that("assoc_permutation_pvalue_compute: pvalue_limit = 1 - conf.level", {
  set.seed(42)
  perm <- rnorm(1000)
  conf_level <- 0.90
  result <- SEMseeker:::assoc_permutation_pvalue_compute(perm, statistic_parameter = 0, conf.level = conf_level)
  expect_equal(unname(result[4]), 1 - conf_level)
})

# ---------------------------------------------------------------------------
# 6. assoc_performance_compute
# ---------------------------------------------------------------------------

test_that("assoc_performance_compute returns a data.frame with expected columns", {
  fitted   <- c(1.1, 2.0, 3.1, 4.0)
  expected <- c(1.0, 2.0, 3.0, 4.0)
  res <- SEMseeker:::assoc_performance_compute(fitted, expected, c(), c())
  expect_s3_class(res, "data.frame")
  expect_true(all(c("mse", "rmse", "mae", "r_squared") %in% colnames(res)))
})

test_that("assoc_performance_compute: perfect fit gives r_squared = 1", {
  x <- c(1, 2, 3, 4, 5)
  res <- SEMseeker:::assoc_performance_compute(x, x, c(), c())
  expect_equal(res$mse, 0)
  expect_equal(res$mae, 0)
  expect_equal(res$rmse, 0)
  expect_equal(res$r_squared, 1)
})

test_that("assoc_performance_compute: mse is mean of squared residuals", {
  fitted   <- c(2, 4)
  expected <- c(1, 3)
  res <- SEMseeker:::assoc_performance_compute(fitted, expected, c(), c())
  expect_equal(res$mse, 1)   # both residuals = -1, mean((1)^2) = 1
})

test_that("assoc_performance_compute: rmse = sqrt(mse)", {
  fitted   <- c(2, 2, 6)
  expected <- c(1, 3, 5)
  res <- SEMseeker:::assoc_performance_compute(fitted, expected, c(), c())
  expect_equal(res$rmse, sqrt(res$mse))
})

# ---------------------------------------------------------------------------
# 7. anno_chr_start_sort
# ---------------------------------------------------------------------------

test_that("anno_chr_start_sort orders chromosomes correctly", {
  df <- data.frame(
    CHR   = c("chr2", "chr1", "chr10", "chrX"),
    START = c(100, 200, 50, 300),
    VAL   = 1:4
  )
  sorted <- SEMseeker:::anno_chr_start_sort(df)
  expect_equal(as.character(sorted$CHR[1]), "chr1")
  expect_equal(as.character(sorted$CHR[2]), "chr2")
  expect_equal(as.character(sorted$CHR[3]), "chr10")
})

test_that("anno_chr_start_sort sorts by START within same chromosome", {
  df <- data.frame(
    CHR   = c("chr1", "chr1", "chr1"),
    START = c(300, 100, 200),
    VAL   = 1:3
  )
  sorted <- SEMseeker:::anno_chr_start_sort(df)
  expect_equal(sorted$START, c(100, 200, 300))
})

test_that("anno_chr_start_sort handles empty data.frame", {
  df <- data.frame(CHR = character(0), START = integer(0))
  result <- SEMseeker:::anno_chr_start_sort(df)
  expect_equal(nrow(result), 0)
})

# ---------------------------------------------------------------------------
# 8. assoc_permutation_mean_compute
# ---------------------------------------------------------------------------

test_that("assoc_permutation_mean_compute returns a numeric scalar", {
  df <- data.frame(
    burden = c(1.0, 1.2, 1.1, 2.0, 2.2, 2.1),
    group  = c(0, 0, 0, 1, 1, 1)
  )
  f   <- stats::as.formula("burden ~ group")
  res <- SEMseeker:::assoc_permutation_mean_compute(f, df, shuffle = FALSE)
  expect_length(res, 1)
  expect_true(is.numeric(res))
})

test_that("assoc_permutation_mean_compute: group 1 > group 0 gives negative delta", {
  # group 1 has higher values → mean(g1) - mean(g0) > 0 → function returns -1 * diff
  df <- data.frame(
    burden = c(1, 1, 1, 3, 3, 3),
    group  = c(0, 0, 0, 1, 1, 1)
  )
  f   <- stats::as.formula("burden ~ group")
  res <- SEMseeker:::assoc_permutation_mean_compute(f, df, shuffle = FALSE)
  expect_lt(res, 0)    # -1 * (mean(g1) - mean(g0)) = -1 * 2 = -2
})

test_that("assoc_permutation_mean_compute: shuffle changes the result", {
  set.seed(123)
  df <- data.frame(
    burden = c(1, 1, 1, 10, 10, 10),
    group  = c(0, 0, 0,  1,  1,  1)
  )
  f      <- stats::as.formula("burden ~ group")
  obs    <- SEMseeker:::assoc_permutation_mean_compute(f, df, shuffle = FALSE)
  perms  <- replicate(50, SEMseeker:::assoc_permutation_mean_compute(f, df, shuffle = TRUE))
  # Shuffled results should not all equal the observed statistic
  expect_false(all(perms == obs))
})

# ---------------------------------------------------------------------------
# 9. assoc_permutation_spearman_compute
# ---------------------------------------------------------------------------

test_that("assoc_permutation_spearman_compute returns a numeric scalar in [-1, 1]", {
  df <- data.frame(
    burden = 1:10,
    group  = 1:10
  )
  f   <- stats::as.formula("burden ~ group")
  res <- SEMseeker:::assoc_permutation_spearman_compute(f, df, shuffle = FALSE)
  expect_length(res, 1)
  expect_true(is.numeric(res))
  expect_gte(res, -1)
  expect_lte(res,  1)
})

test_that("assoc_permutation_spearman_compute: perfectly correlated data gives rho = 1", {
  df <- data.frame(
    burden = 1:20,
    group  = 1:20
  )
  f   <- stats::as.formula("burden ~ group")
  res <- SEMseeker:::assoc_permutation_spearman_compute(f, df, shuffle = FALSE)
  expect_equal(unname(res), 1, tolerance = 1e-10)
})

test_that("assoc_permutation_spearman_compute: shuffle changes the result", {
  set.seed(42)
  df <- data.frame(
    burden = 1:30,
    group  = 1:30
  )
  f     <- stats::as.formula("burden ~ group")
  obs   <- SEMseeker:::assoc_permutation_spearman_compute(f, df, shuffle = FALSE)
  perms <- replicate(30, SEMseeker:::assoc_permutation_spearman_compute(f, df, shuffle = TRUE))
  expect_false(all(perms == obs))
})

# ---------------------------------------------------------------------------
# 10. assoc_permutation_quantile_compute
# ---------------------------------------------------------------------------

test_that("assoc_permutation_quantile_compute returns a numeric scalar", {
  df <- data.frame(
    burden = c(1, 2, 3, 10, 11, 12),
    group  = c(0, 0, 0,  1,  1,  1)
  )
  f   <- stats::as.formula("burden ~ group")
  res <- SEMseeker:::assoc_permutation_quantile_compute(f, df, shuffle = FALSE, quantile = 0.5)
  expect_length(res, 1)
  expect_true(is.numeric(res))
})

test_that("assoc_permutation_quantile_compute: Q50 of group 1 > Q50 of group 0", {
  df <- data.frame(
    burden = c(1, 2, 3, 10, 11, 12),
    group  = c(0, 0, 0,  1,  1,  1)
  )
  f   <- stats::as.formula("burden ~ group")
  res <- SEMseeker:::assoc_permutation_quantile_compute(f, df, shuffle = FALSE, quantile = 0.5)
  expect_gt(res, 0)   # median(g1) - median(g0) = 11 - 2 = 9 > 0
})

test_that("assoc_permutation_quantile_compute: Q10 and Q90 give different results", {
  set.seed(1)
  df <- data.frame(
    burden = c(stats::rnorm(20, 0), stats::rnorm(20, 5)),
    group  = c(rep(0, 20), rep(1, 20))
  )
  f   <- stats::as.formula("burden ~ group")
  r10 <- SEMseeker:::assoc_permutation_quantile_compute(f, df, shuffle = FALSE, quantile = 0.10)
  r90 <- SEMseeker:::assoc_permutation_quantile_compute(f, df, shuffle = FALSE, quantile = 0.90)
  expect_false(isTRUE(all.equal(r10, r90)))
})

test_that("assoc_permutation_quantile_compute: shuffle changes the result", {
  set.seed(99)
  df <- data.frame(
    burden = c(1, 2, 3, 100, 101, 102),
    group  = c(0, 0, 0,   1,   1,   1)
  )
  f     <- stats::as.formula("burden ~ group")
  obs   <- SEMseeker:::assoc_permutation_quantile_compute(f, df, shuffle = FALSE, quantile = 0.5)
  perms <- replicate(30, SEMseeker:::assoc_permutation_quantile_compute(f, df, shuffle = TRUE, quantile = 0.5))
  expect_false(all(perms == obs))
})

# ---------------------------------------------------------------------------
# 11. util_data_frame_describe
# ---------------------------------------------------------------------------

test_that("util_data_frame_describe: returns one row per column", {
  df <- data.frame(x = 1:5, y = letters[1:5], z = c(1.1, NA, 2.2, NA, 3.3))
  res <- SEMseeker:::util_data_frame_describe(df)
  expect_s3_class(res, "data.frame")
  expect_equal(nrow(res), 3)
})

test_that("util_data_frame_describe: Variable column matches input column names", {
  df <- data.frame(alpha = 1:3, beta = c("a", "b", "c"))
  res <- SEMseeker:::util_data_frame_describe(df)
  expect_equal(as.character(res$Variable), c("alpha", "beta"))
})

test_that("util_data_frame_describe: Missing_Values counts NAs correctly", {
  df <- data.frame(x = c(1, NA, 3, NA, 5))
  res <- SEMseeker:::util_data_frame_describe(df)
  expect_equal(res$Missing_Values, 2)
})

test_that("util_data_frame_describe: Missing_Values_Percent is 100*NA/n", {
  df <- data.frame(x = c(NA, NA, 1, 1))  # 50% missing
  res <- SEMseeker:::util_data_frame_describe(df)
  expect_equal(res$Missing_Values_Percent, 50)
})

test_that("util_data_frame_describe: Mean/Median/Min/Max are NA for non-numeric columns", {
  df <- data.frame(label = c("a", "b", "c"))
  res <- SEMseeker:::util_data_frame_describe(df)
  expect_true(is.na(res$Mean))
  expect_true(is.na(res$Median))
  expect_true(is.na(res$Min))
  expect_true(is.na(res$Max))
})

test_that("util_data_frame_describe: numeric statistics are correct", {
  df <- data.frame(v = c(1, 2, 3, 4, 5))
  res <- SEMseeker:::util_data_frame_describe(df)
  expect_equal(res$Mean,   3)
  expect_equal(res$Median, 3)
  expect_equal(res$Min,    1)
  expect_equal(res$Max,    5)
})

# ---------------------------------------------------------------------------
# 12. assoc_polynomial_formula_build
# ---------------------------------------------------------------------------

test_that("assoc_polynomial_formula_build: degree-1 without covariates gives y ~ I(x^1)", {
  f <- SEMseeker:::assoc_polynomial_formula_build("y", "x", 1, character(0))
  expect_equal(deparse(f), "y ~ I(x^1)")
})

test_that("assoc_polynomial_formula_build: degree-3 without covariates has 3 terms", {
  f    <- SEMseeker:::assoc_polynomial_formula_build("y", "x", 3, character(0))
  fstr <- paste(deparse(f), collapse = " ")
  expect_true(grepl("I(x^1)", fstr, fixed = TRUE))
  expect_true(grepl("I(x^2)", fstr, fixed = TRUE))
  expect_true(grepl("I(x^3)", fstr, fixed = TRUE))
})

# The test that used to stand here asserted the defect. It read
#   expect_true(grepl("I(x^1):age", ...))
# and it passed, because it asked the code to confirm what the code did. An
# expected value taken from the implementation agrees with the implementation
# even when the implementation is wrong, which is why nothing flagged a model
# that adjusted for nothing. These assert the model instead.

test_that("assoc_polynomial_formula_build: covariates are main effects, not interactions", {
  f    <- SEMseeker:::assoc_polynomial_formula_build("y", "x", 2, c("age", "sex"))
  fstr <- paste(deparse(f), collapse = " ")  # deparse may split long formulas

  expect_equal(fstr, "y ~ I(x^1) + I(x^2) + age + sex")

  # Said as the property rather than as the string, so a reformatting of the
  # formula cannot make this pass while the model changes: no term multiplies a
  # covariate by a power of the predictor.
  expect_false(grepl(":", fstr, fixed = TRUE))
  expect_true(all(c("age", "sex") %in% labels(stats::terms(f))))
})

test_that("assoc_polynomial_formula_build: the covariate can shift the level at x = 0", {
  # The property the missing main effect took away, stated where it can be
  # checked: with a covariate term the fit at x = 0 depends on the covariate,
  # and under the interaction-only model it could not.
  f <- SEMseeker:::assoc_polynomial_formula_build("y", "x", 2, "cov")
  mm <- stats::model.matrix(f, data.frame(y = 0, x = 0, cov = c(0, 1)))

  expect_true("cov" %in% colnames(mm))
  # at x = 0 the two rows differ only through the covariate column
  expect_equal(unname(mm[, "cov"]), c(0, 1))
  expect_equal(unname(mm[, "I(x^1)"]), c(0, 0))
})

test_that("assoc_polynomial_formula_build: an empty covariate name is dropped, not pasted", {
  # assoc_formula_var_list() can return "". It used to reach the formula as a
  # bare "I(x^1):" and stop the run on a parse error, so this is a path that
  # failed rather than a cosmetic case.
  f <- SEMseeker:::assoc_polynomial_formula_build("y", "x", 2, "")
  expect_equal(paste(deparse(f), collapse = " "), "y ~ I(x^1) + I(x^2)")

  f2 <- SEMseeker:::assoc_polynomial_formula_build("y", "x", 2, c("age", ""))
  expect_equal(paste(deparse(f2), collapse = " "), "y ~ I(x^1) + I(x^2) + age")
})

test_that("assoc_polynomial_formula_build: returns a formula object", {
  f <- SEMseeker:::assoc_polynomial_formula_build("outcome", "predictor", 2, character(0))
  expect_s3_class(f, "formula")
})

test_that("assoc_polynomial_formula_build: LHS is the dependent variable", {
  f <- SEMseeker:::assoc_polynomial_formula_build("response", "x", 2, character(0))
  expect_equal(as.character(f[[2]]), "response")
})
