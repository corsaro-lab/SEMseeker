# =============================================================================
# The threshold rule, without the cache and the annotation around it.
#
# sem_thresholds_compute() is the calculator the thresholds with a subject left
# out call once per subject; it reads and writes nothing. The expected values
# are the hand-derived fences of the leave-one-out controller (probes P1 and
# P5), not a rerun of the function.
# =============================================================================

test_that("the fences of P1 are the hand-derived ones, with and without a subject", {
  p1 <- matrix(c(11, 1, 2, 3, 4, 5), nrow = 1,
               dimnames = list("1_1000", c("S1", "S2", "S3", "S4", "S5", "S6")))

  whole <- SEMseeker:::sem_thresholds_compute(p1, iqr_times = 3, beta_scale = FALSE)
  expect_equal(whole$q1, 2.25, tolerance = 1e-12)
  expect_equal(whole$q3, 4.75, tolerance = 1e-12)
  expect_equal(whole$signal_inferior_thresholds, -5.25, tolerance = 1e-12)
  expect_equal(whole$signal_superior_thresholds, 12.25, tolerance = 1e-12)
  expect_identical(rownames(whole), "1_1000")

  without_s1 <- SEMseeker:::sem_thresholds_compute(p1[, -1, drop = FALSE], iqr_times = 3, beta_scale = FALSE)
  expect_equal(without_s1$signal_inferior_thresholds, -4, tolerance = 1e-12)
  expect_equal(without_s1$signal_superior_thresholds, 10, tolerance = 1e-12)
})

test_that("on the beta scale the fences of P5 are truncated to [0, 1]", {
  p5 <- matrix(c(0.98, 0.60, 0.90, 0.92, 0.94, 0.96), nrow = 1,
               dimnames = list("1_5000", c("S1", "S2", "S3", "S4", "S5", "S6")))
  whole <- SEMseeker:::sem_thresholds_compute(p5, iqr_times = 3, beta_scale = TRUE)
  expect_equal(whole$signal_inferior_thresholds, 0.755, tolerance = 1e-12)
  expect_equal(whole$signal_superior_thresholds, 1, tolerance = 1e-12)

  # The same values read as M-values are not truncated: 1.105 stays.
  unbounded <- SEMseeker:::sem_thresholds_compute(p5, iqr_times = 3, beta_scale = FALSE)
  expect_equal(unbounded$signal_superior_thresholds, 1.105, tolerance = 1e-12)
})

test_that("the calculator writes nothing", {
  p1 <- matrix(c(11, 1, 2, 3, 4, 5), nrow = 1, dimnames = list("1_1000", paste0("S", 1:6)))
  folder <- tempfile("calculator_")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  withr::with_dir(folder, SEMseeker:::sem_thresholds_compute(p1, iqr_times = 3, beta_scale = FALSE))
  expect_length(list.files(folder, recursive = TRUE), 0L)
})
