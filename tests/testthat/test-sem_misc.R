## test-sem_misc.R
## Unit tests for pure mathematical / statistical utility functions:
##   sem_metric_ssim_compute, sem_metric_voi_compute, io_text_numeric_convert,
##   util_string_split_clean, sem_metric_filter, sem_metric_minimize_normalize, sem_metric_maximize_normalize,
##   util_infinite_values_replace, assoc_predictor_collinearity_score
##
## These functions have no file I/O or network dependencies and can be
## exercised directly after devtools::load_all().

# -----------------------------------------------------------------------
# sem_metric_ssim_compute
# -----------------------------------------------------------------------
test_that("sem_metric_ssim_compute: identical vectors return value ~1", {
  x <- c(1, 2, 3, 4, 5)
  result <- SEMseeker:::sem_metric_ssim_compute(x, x)
  expect_true(result > 0.999)
})

test_that("sem_metric_ssim_compute: identical matrices return value ~1", {
  m <- matrix(1:9, nrow = 3)
  result <- SEMseeker:::sem_metric_ssim_compute(m, m)
  expect_true(result > 0.999)
})

test_that("sem_metric_ssim_compute: result is in a reasonable range for similar vectors", {
  x <- c(1, 2, 3, 4, 5)
  y <- c(1.1, 2.1, 2.9, 4.0, 5.1)
  result <- SEMseeker:::sem_metric_ssim_compute(x, y)
  expect_true(result > 0.9)
  expect_true(result <= 1.0)
})

test_that("sem_metric_ssim_compute: very different vectors return lower value than similar ones", {
  x <- c(1, 2, 3, 4, 5)
  y_similar  <- x + 0.1
  y_different <- rev(x) * 10
  ssim_similar  <- SEMseeker:::sem_metric_ssim_compute(x, y_similar)
  ssim_different <- SEMseeker:::sem_metric_ssim_compute(x, y_different)
  expect_true(ssim_similar > ssim_different)
})

test_that("sem_metric_ssim_compute: mismatched lengths raise an error", {
  expect_error(SEMseeker:::sem_metric_ssim_compute(1:3, 1:5))
})

test_that("sem_metric_ssim_compute: mismatched matrix dimensions raise an error", {
  expect_error(SEMseeker:::sem_metric_ssim_compute(matrix(1:4, 2), matrix(1:9, 3)))
})

# -----------------------------------------------------------------------
# sem_metric_voi_compute
# -----------------------------------------------------------------------
test_that("sem_metric_voi_compute: identical partitions return 0", {
  x <- c(1, 1, 2, 2, 3, 3)
  result <- SEMseeker:::sem_metric_voi_compute(x, x)
  expect_equal(result, 0, tolerance = 1e-10)
})

test_that("sem_metric_voi_compute: is non-negative", {
  x <- c(1, 1, 2, 2, 3, 3)
  y <- c(1, 2, 1, 3, 2, 3)
  result <- SEMseeker:::sem_metric_voi_compute(x, y)
  expect_true(result >= 0)
})

test_that("sem_metric_voi_compute: different partitions return >0", {
  x <- c(1, 1, 2, 2)
  y <- c("a", "b", "a", "b")
  result <- SEMseeker:::sem_metric_voi_compute(x, y)
  expect_true(result > 0)
})

test_that("sem_metric_voi_compute: symmetric (VI(x,y) == VI(y,x))", {
  x <- c(1, 1, 2, 2, 3, 3)
  y <- c(1, 2, 2, 3, 3, 1)
  expect_equal(
    SEMseeker:::sem_metric_voi_compute(x, y),
    SEMseeker:::sem_metric_voi_compute(y, x),
    tolerance = 1e-10
  )
})

test_that("sem_metric_voi_compute: perfectly correlated partitions give 0", {
  x <- c("a", "a", "b", "b")
  y <- c(1,   1,   2,   2  )
  result <- SEMseeker:::sem_metric_voi_compute(x, y)
  expect_equal(result, 0, tolerance = 1e-10)
})

# -----------------------------------------------------------------------
# io_text_numeric_convert
# -----------------------------------------------------------------------
test_that("io_text_numeric_convert: plain decimal with dot", {
  expect_equal(SEMseeker:::io_text_numeric_convert("3.14"), 3.14)
})

test_that("io_text_numeric_convert: European decimal comma", {
  expect_equal(SEMseeker:::io_text_numeric_convert("3,14"), 3.14)
})

test_that("io_text_numeric_convert: integer string", {
  expect_equal(SEMseeker:::io_text_numeric_convert("42"), 42)
})

test_that("io_text_numeric_convert: US thousands separator (1,200,000.34)", {
  result <- SEMseeker:::io_text_numeric_convert("1,200,000.34")
  expect_equal(result, 1200000.34)
})

test_that("io_text_numeric_convert: European thousands separator (1.200.000,34)", {
  result <- SEMseeker:::io_text_numeric_convert("1.200.000,34")
  expect_equal(result, 1200000.34)
})

# -----------------------------------------------------------------------
# util_string_split_clean
# -----------------------------------------------------------------------
test_that("util_string_split_clean: splits on default '+' delimiter", {
  result <- SEMseeker:::util_string_split_clean("a+b+c")
  expect_equal(sort(result), c("a", "b", "c"))
})

test_that("util_string_split_clean: single element returns itself", {
  expect_equal(SEMseeker:::util_string_split_clean("hello"), "hello")
})

test_that("util_string_split_clean: trims whitespace around parts", {
  result <- SEMseeker:::util_string_split_clean("a + b + c")
  expect_equal(sort(result), c("a", "b", "c"))
})

test_that("util_string_split_clean: removes duplicates", {
  result <- SEMseeker:::util_string_split_clean("x+x+y")
  expect_equal(sort(result), c("x", "y"))
})

test_that("util_string_split_clean: custom split character", {
  result <- SEMseeker:::util_string_split_clean("a,b,c", split = ",")
  expect_equal(sort(result), c("a", "b", "c"))
})

test_that("util_string_split_clean: empty string returns character(0) after whitespace filter", {
  result <- SEMseeker:::util_string_split_clean("")
  # "" is not NULL/NA-empty (length 1), so rlang::is_empty is FALSE;
  # trimws("") == "" is then removed → character(0)
  expect_equal(length(result), 0)
})

# -----------------------------------------------------------------------
# sem_metric_filter
# -----------------------------------------------------------------------
test_that("sem_metric_filter: 'none' transformation returns all metrics unchanged", {
  all_metrics <- c("MAE", "RMSE", "COUNT_SIGN", "R_SQUARED")
  result <- SEMseeker:::sem_metric_filter(all_metrics, "none")
  expect_equal(sort(result), sort(all_metrics))
})

test_that("sem_metric_filter: 'scale' transformation returns all metrics (sorted unique)", {
  all_metrics <- c("MAE", "COUNT_SIGN", "R_SQUARED", "MAE")  # duplicate
  result <- SEMseeker:::sem_metric_filter(all_metrics, "scale")
  expect_true(length(result) <= length(all_metrics))
  expect_true("MAE" %in% result)
})

test_that("sem_metric_filter: 'log' removes scale-affected metrics", {
  affected <- toupper(SEMseeker::metrics_properties[
    SEMseeker::metrics_properties$Affected_by_Scaling == TRUE, "Metric"])
  not_affected <- toupper(SEMseeker::metrics_properties[
    SEMseeker::metrics_properties$Affected_by_Scaling == FALSE, "Metric"])

  all_metrics <- c(affected[1], not_affected[1])
  result <- SEMseeker:::sem_metric_filter(all_metrics, "log")

  expect_false(affected[1] %in% result)
  expect_true(not_affected[1] %in% result)
})

test_that("sem_metric_filter: 'none' returns exactly the original vector (no reorder)", {
  metrics <- c("RMSE", "MAE", "COUNT_SIGN")
  result <- SEMseeker:::sem_metric_filter(metrics, "none")
  expect_equal(result, metrics)
})

test_that("sem_metric_filter: non-'none' transformations return a sorted unique result", {
  metrics <- c("RMSE", "MAE", "COUNT_SIGN", "MAE")   # duplicate
  result <- SEMseeker:::sem_metric_filter(metrics, "log")
  expect_equal(result, sort(unique(result)))
})

# -----------------------------------------------------------------------
# sem_metric_minimize_normalize / sem_metric_maximize_normalize
# -----------------------------------------------------------------------
test_that("sem_metric_minimize_normalize: min value maps to 1, max to 0", {
  x <- c(1, 2, 3, 4, 5)
  r <- SEMseeker:::sem_metric_minimize_normalize(x)
  expect_equal(r[which.min(x)], 1)
  expect_equal(r[which.max(x)], 0)
})

test_that("sem_metric_minimize_normalize: all values in [0, 1]", {
  x <- c(10, 20, 15, 5, 25)
  r <- SEMseeker:::sem_metric_minimize_normalize(x)
  expect_true(all(r >= 0 & r <= 1))
})

test_that("sem_metric_minimize_normalize: range is [0, 1]", {
  x <- c(3, 7, 1, 9, 5)
  r <- SEMseeker:::sem_metric_minimize_normalize(x)
  expect_equal(min(r), 0)
  expect_equal(max(r), 1)
})

test_that("sem_metric_minimize_normalize: monotonically decreasing with input", {
  x <- 1:10
  r <- SEMseeker:::sem_metric_minimize_normalize(x)
  expect_true(all(diff(r) < 0))
})

test_that("sem_metric_maximize_normalize: min value maps to 0, max to 1", {
  x <- c(1, 2, 3, 4, 5)
  r <- SEMseeker:::sem_metric_maximize_normalize(x)
  expect_equal(r[which.min(x)], 0)
  expect_equal(r[which.max(x)], 1)
})

test_that("sem_metric_maximize_normalize: all values in [0, 1]", {
  x <- c(10, 20, 15, 5, 25)
  r <- SEMseeker:::sem_metric_maximize_normalize(x)
  expect_true(all(r >= 0 & r <= 1))
})

test_that("sem_metric_maximize_normalize: range is [0, 1]", {
  x <- c(3, 7, 1, 9, 5)
  r <- SEMseeker:::sem_metric_maximize_normalize(x)
  expect_equal(min(r), 0)
  expect_equal(max(r), 1)
})

test_that("sem_metric_maximize_normalize: monotonically increasing with input", {
  x <- 1:10
  r <- SEMseeker:::sem_metric_maximize_normalize(x)
  expect_true(all(diff(r) > 0))
})

test_that("sem_metric_minimize_normalize and sem_metric_maximize_normalize are complementary", {
  x <- c(2, 5, 1, 8, 3)
  r_min <- SEMseeker:::sem_metric_minimize_normalize(x)
  r_max <- SEMseeker:::sem_metric_maximize_normalize(x)
  expect_equal(r_min + r_max, rep(1, length(x)))
})

# -----------------------------------------------------------------------
# util_infinite_values_replace  (calls core_log_event_write, so it needs a session)
# -----------------------------------------------------------------------
test_that("util_infinite_values_replace: no Inf values returns unchanged data frame", {
  SEMseeker:::core_env_init(result_folder = sem_test_folder(), start_fresh = TRUE)
  df <- data.frame(x = c(1, 2, 3), y = c(4, 5, 6))
  result <- SEMseeker:::util_infinite_values_replace(df)
  expect_equal(as.numeric(result$x), c(1, 2, 3))
  expect_equal(as.numeric(result$y), c(4, 5, 6))
  SEMseeker:::core_env_close()
})

test_that("util_infinite_values_replace: +Inf replaced by max finite value", {
  SEMseeker:::core_env_init(result_folder = sem_test_folder(), start_fresh = TRUE)
  df <- data.frame(x = c(1, Inf, 3))
  result <- SEMseeker:::util_infinite_values_replace(df)
  expect_false(any(is.infinite(as.numeric(result$x))))
  expect_equal(as.numeric(result$x[2]), 3)  # max finite = 3, sign(+Inf)=+1
  SEMseeker:::core_env_close()
})

test_that("util_infinite_values_replace: -Inf replaced by negative max finite value", {
  SEMseeker:::core_env_init(result_folder = sem_test_folder(), start_fresh = TRUE)
  df <- data.frame(x = c(1, -Inf, 3))
  result <- SEMseeker:::util_infinite_values_replace(df)
  expect_false(any(is.infinite(as.numeric(result$x))))
  expect_equal(as.numeric(result$x[2]), -3)  # max finite = 3, sign(-Inf)=-1
  SEMseeker:::core_env_close()
})

test_that("util_infinite_values_replace: returns a data.frame", {
  SEMseeker:::core_env_init(result_folder = sem_test_folder(), start_fresh = TRUE)
  df <- data.frame(x = c(1, Inf, 2), y = c(-Inf, 3, 4))
  result <- SEMseeker:::util_infinite_values_replace(df)
  expect_s3_class(result, "data.frame")
  SEMseeker:::core_env_close()
})

# -----------------------------------------------------------------------
# assoc_predictor_collinearity_score  (calls core_log_event_write, so it needs a session)
# -----------------------------------------------------------------------
test_that("assoc_predictor_collinearity_score: uncorrelated variables → no removal", {
  set.seed(42)
  SEMseeker:::core_env_init(result_folder = sem_test_folder(), start_fresh = TRUE)
  df <- data.frame(
    a = stats::rnorm(50),
    b = stats::rnorm(50),
    c = stats::rnorm(50)
  )
  result <- SEMseeker:::assoc_predictor_collinearity_score(df)
  expect_equal(length(result), 0)
  SEMseeker:::core_env_close()
})

test_that("assoc_predictor_collinearity_score: highly correlated variables flagged for removal", {
  set.seed(42)
  SEMseeker:::core_env_init(result_folder = sem_test_folder(), start_fresh = TRUE)
  base <- stats::rnorm(50)
  df <- data.frame(
    a = base,
    b = base + stats::rnorm(50, sd = 0.01),   # almost identical to a
    c = stats::rnorm(50)
  )
  result <- SEMseeker:::assoc_predictor_collinearity_score(df)
  expect_true(length(result) > 0)
  SEMseeker:::core_env_close()
})

test_that("assoc_predictor_collinearity_score: returns empty vector when no collinearity", {
  set.seed(1)
  SEMseeker:::core_env_init(result_folder = sem_test_folder(), start_fresh = TRUE)
  df <- data.frame(x = stats::rnorm(30), y = stats::rnorm(30))
  result <- SEMseeker:::assoc_predictor_collinearity_score(df)
  # No collinearity → returns c() (zero-length vector)
  expect_equal(length(result), 0)
  SEMseeker:::core_env_close()
})
