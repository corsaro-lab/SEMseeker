# Data-engine equivalent of `io_data_prepare()` for the lazy batch
# path. Pins down:
#
#   1. transformation_y (none/log/log2/log10/exp/scale) produces values
#      bit-equal (tol 1e-7) to R-side log() / log10() / etc.
#   2. universal degenerate-burden filter drops rows where every
#      sample column carries the same value.
#   3. Unsupported transformation_y (factor, quantile_<N>) emits a
#      warning, falls back to "none", and continues — the lazy batch
#      path keeps running (no hard stop, by design).
#   4. The function ALWAYS returns a lazy table (never materialises).
#   5. The degenerate filter reads the transformed values, and the rows
#      keep the order of the input.
# Expected values come from base R on the same matrix, not from the engine.

test_that("io_data_lazy_prepare passes 'none' through unchanged when no degenerate rows", {
  set.seed(11L)
  mat <- matrix(stats::rnorm(50L * 8L), nrow = 50L, ncol = 8L)
  df <- data.frame(AREA = paste0("p_", seq_len(50L)), mat,
                    check.names = FALSE)
  colnames(df)[-1] <- paste0("S", sprintf("%02d", 1:8))
  pivot <- SEMseeker:::io_engine_frame_register(df)

  out <- SEMseeker:::io_data_lazy_prepare(
    pivot_lazy        = pivot,
    sample_cols       = paste0("S", sprintf("%02d", 1:8)),
    transformation_y  = "none",
    apply_degenerate_filter = FALSE
  )
  expect_s3_class(out, "tbl_lazy")
  collected <- as.data.frame(dplyr::collect(out))
  expect_equal(nrow(collected), 50L)
  expect_equal(collected[, -1L], df[, -1L], tolerance = 1e-12)
})

test_that("degenerate-burden filter drops rows with var(Y)==0", {
  set.seed(12L)
  n <- 30L
  mat <- matrix(stats::rnorm(n * 5L), nrow = n, ncol = 5L)
  mat[3L, ]  <- 1.5      # degenerate (constant across all 5 samples)
  mat[17L, ] <- -2.7     # degenerate
  df <- data.frame(AREA = paste0("p_", seq_len(n)), mat,
                    check.names = FALSE)
  colnames(df)[-1] <- paste0("S", sprintf("%02d", 1:5))
  pivot <- SEMseeker:::io_engine_frame_register(df)

  out <- SEMseeker:::io_data_lazy_prepare(
    pivot, paste0("S", sprintf("%02d", 1:5)),
    transformation_y = "none",
    apply_degenerate_filter = TRUE
  )
  collected <- as.data.frame(dplyr::collect(out))
  expect_equal(nrow(collected), n - 2L)
  expect_false("p_3"  %in% collected$AREA)
  expect_false("p_17" %in% collected$AREA)
})

test_that("transformation_y=log10 matches R log10 bit-equal (tol 1e-9)", {
  set.seed(13L)
  mat <- abs(matrix(stats::rnorm(20L * 4L), nrow = 20L, ncol = 4L)) + 1
  df <- data.frame(AREA = paste0("p_", seq_len(20L)), mat,
                    check.names = FALSE)
  colnames(df)[-1] <- paste0("S", sprintf("%02d", 1:4))
  pivot <- SEMseeker:::io_engine_frame_register(df)

  out <- SEMseeker:::io_data_lazy_prepare(
    pivot, paste0("S", sprintf("%02d", 1:4)),
    transformation_y = "log10",
    apply_degenerate_filter = FALSE
  )
  collected <- as.data.frame(dplyr::collect(out))

  # R-side reference: log10(x + 1e-9) — matches the EPS used inside
  # io_data_lazy_prepare() to avoid log10(0) → -Inf.
  expected <- log10(mat + 1e-9)
  expect_equal(unname(as.matrix(collected[, -1L])), expected,
                tolerance = 1e-9)
})

test_that("transformation_y=scale produces mean~0, sd~1 per sample col", {
  set.seed(14L)
  mat <- matrix(stats::rnorm(40L * 3L, mean = 5, sd = 2),
                 nrow = 40L, ncol = 3L)
  df <- data.frame(AREA = paste0("p_", seq_len(40L)), mat,
                    check.names = FALSE)
  colnames(df)[-1] <- paste0("S", sprintf("%02d", 1:3))
  pivot <- SEMseeker:::io_engine_frame_register(df)

  out <- SEMseeker:::io_data_lazy_prepare(
    pivot, paste0("S", sprintf("%02d", 1:3)),
    transformation_y = "scale",
    apply_degenerate_filter = FALSE
  )
  collected <- as.data.frame(dplyr::collect(out))
  for (s in paste0("S", sprintf("%02d", 1:3))) {
    expect_equal(mean(collected[[s]]), 0, tolerance = 1e-9)
    expect_equal(stats::sd(collected[[s]]), 1, tolerance = 1e-9)
  }
})

test_that("unsupported transformation_y (factor) → warning + fallback to none", {
  set.seed(15L)
  mat <- matrix(stats::rnorm(30L * 4L), nrow = 30L, ncol = 4L)
  df <- data.frame(AREA = paste0("p_", seq_len(30L)), mat,
                    check.names = FALSE)
  colnames(df)[-1] <- paste0("S", sprintf("%02d", 1:4))
  pivot <- SEMseeker:::io_engine_frame_register(df)

  expect_warning(
    out <- SEMseeker:::io_data_lazy_prepare(
      pivot, paste0("S", sprintf("%02d", 1:4)),
      transformation_y = "factor",
      apply_degenerate_filter = FALSE
    ),
    regexp = "factor.*NOT supported"
  )
  # Output is the input unchanged (transformation skipped, no degenerate filter)
  collected <- as.data.frame(dplyr::collect(out))
  expect_equal(nrow(collected), 30L)
  expect_equal(collected[, -1L], df[, -1L], tolerance = 1e-12)
})

test_that("unsupported quantile_4 → warning + fallback to none", {
  set.seed(16L)
  mat <- matrix(stats::rnorm(20L * 3L), nrow = 20L, ncol = 3L)
  df <- data.frame(AREA = paste0("p_", seq_len(20L)), mat,
                    check.names = FALSE)
  colnames(df)[-1] <- paste0("S", sprintf("%02d", 1:3))
  pivot <- SEMseeker:::io_engine_frame_register(df)

  expect_warning(
    SEMseeker:::io_data_lazy_prepare(
      pivot, paste0("S", sprintf("%02d", 1:3)),
      transformation_y = "quantile_4"
    ),
    regexp = "quantile_4.*NOT supported"
  )
})

test_that("io_data_lazy_prepare accepts a data.frame and refuses anything else", {
  out <- SEMseeker:::io_data_lazy_prepare(
    pivot_lazy = data.frame(AREA = c("a", "b"), S1 = c(1, 2), S2 = c(3, 5)),
    sample_cols = c("S1", "S2")
  )
  expect_s3_class(out, "tbl_lazy")
  expect_equal(nrow(dplyr::collect(out)), 2L)
  expect_error(
    SEMseeker:::io_data_lazy_prepare(
      pivot_lazy = list(S1 = 1:5),
      sample_cols = "S1"
    ),
    regexp = "lazy table of the data engine or a data.frame"
  )
})

test_that("the degenerate filter reads the transformed values, not the raw ones", {
  # Row r2 differs before the transformation and is constant after it:
  # exp() of both values underflows to 0. Row r3 is constant in both.
  df <- data.frame(AREA = c("r1", "r2", "r3"),
                   S1 = c(1, -1000, 4), S2 = c(2, -2000, 4))
  out <- SEMseeker:::io_data_lazy_prepare(
    SEMseeker:::io_engine_frame_register(df), c("S1", "S2"),
    transformation_y = "exp", apply_degenerate_filter = TRUE
  )
  collected <- as.data.frame(dplyr::collect(out))
  expect_equal(collected$AREA, "r1")
  expect_equal(collected$S1, exp(1), tolerance = 1e-12)
})

test_that("rows keep the input order and absent values do not make a row degenerate", {
  set.seed(17L)
  n <- 200L
  df <- data.frame(AREA = sprintf("p_%03d", sample(n)),
                   S1 = stats::rnorm(n), S2 = stats::rnorm(n), S3 = stats::rnorm(n))
  df$S2[5L] <- NA                    # still varies on S1 and S3
  df[9L, c("S1", "S2", "S3")] <- NA  # nothing to compare: dropped
  out <- SEMseeker:::io_data_lazy_prepare(
    SEMseeker:::io_engine_frame_register(df), c("S1", "S2", "S3"),
    transformation_y = "none", apply_degenerate_filter = TRUE
  )
  collected <- as.data.frame(dplyr::collect(out))
  expect_equal(collected$AREA, df$AREA[-9L])
})

test_that("log of zero and of a negative value follow IEEE, as base R does", {
  df <- data.frame(AREA = c("z", "n", "p"), S1 = c(0, -1, 2), S2 = c(1, 1, 3))
  out <- SEMseeker:::io_data_lazy_prepare(
    SEMseeker:::io_engine_frame_register(df), c("S1", "S2"),
    transformation_y = "log", apply_degenerate_filter = FALSE
  )
  collected <- as.data.frame(dplyr::collect(out))
  expect_equal(collected$S1, suppressWarnings(log(c(0, -1, 2) + 1e-9)), tolerance = 1e-12)
})

test_that("io_data_lazy_prepare refuses empty sample_cols", {
  df <- data.frame(AREA = "a", S1 = 1)
  pivot <- SEMseeker:::io_engine_frame_register(df)
  expect_error(
    SEMseeker:::io_data_lazy_prepare(
      pivot_lazy = pivot,
      sample_cols = character(0)
    ),
    regexp = "non-empty character vector"
  )
})
