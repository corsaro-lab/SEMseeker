## multiple_test_adj = "q" is the default. qvalue() cannot estimate pi0 on a
## small family, and the adjusted column used to stay NA: the save step then
## dropped it as an all-NA column, the significance flag built on it became
## -Inf through max(na.rm = TRUE), and filter_p_value = TRUE, also the default,
## emptied every result file of a small study without saying why. The q-value
## with pi0 = 1 is the Benjamini-Hochberg adjustment (qvalue manual, argument
## pi0; Storey 2002), so that is what a failed estimate falls back to, declared
## with a warning and recorded in a PI0_<LEVEL>_Q column.

.qvalue_session <- function(name) {
  folder <- file.path(tempdir(), name)
  unlink(folder, recursive = TRUE)
  SEMseeker:::core_init_env(result_folder = folder, start_fresh = TRUE,
                            multiple_test_adj = "q", alpha = 0.05)
  folder
}

# One key, four instances: small enough that the pi0 estimate fails.
.qvalue_results <- function() {
  data.frame(
    MARKER       = "MUTATIONS",
    FIGURE       = "HYPO",
    SCOPE        = "INSTANCE",
    AREA         = "GENE",
    SUBAREA      = "WHOLE",
    AGGREGATION  = "SUM",
    AREA_OF_TEST = c("GENE-A", "GENE-B", "GENE-C", "GENE-D"),
    FAMILY_TEST  = "t.test",
    TRANSFORMATION_Y = "none",
    R_MODEL      = "stats_t.test",
    PVALUE       = c(0.001, 0.004, 0.30, 0.80),
    stringsAsFactors = FALSE)
}

test_that("a large family keeps its estimated pi0 and is not marked", {
  skip_if_not_installed("qvalue")
  set.seed(11)
  pvalues <- c(stats::runif(150), stats::rbeta(50, 0.2, 5))
  adjusted <- suppressWarnings(SEMseeker:::.assoc_adjust_vector(pvalues, method = "q", alpha = 0.05))
  expect_lt(attr(adjusted, "pi0"), 1)
  expect_null(attr(adjusted, "pi0_fallback"))
  expected <- suppressWarnings(qvalue::qvalue(pvalues, fdr.level = 0.05, pi0.method = "bootstrap"))
  expect_equal(as.numeric(adjusted), as.numeric(expected$qvalues))
})

test_that("the non-q methods carry no pi0", {
  adjusted <- SEMseeker:::.assoc_adjust_vector(c(0.01, 0.2, 0.5), method = "BH", alpha = 0.05)
  expect_null(attr(adjusted, "pi0"))
})

test_that("the duplicate collapse returns NA, not -Inf, for a group without values", {
  expect_true(is.na(SEMseeker:::.assoc_max_or_na(c(NA_real_, NA_real_))))
  expect_true(is.na(SEMseeker:::.assoc_max_or_na(c(NA, NA))))
  expect_equal(SEMseeker:::.assoc_max_or_na(c(NA, 2, 5)), 5)
  expect_identical(SEMseeker:::.assoc_max_or_na(c("A", NA, "B")), "B")
})

test_that("a small study under q writes the adjusted columns, their pi0 and the flag", {
  folder <- .qvalue_session("test_qvalue_fallback")
  on.exit({ try(SEMseeker:::core_close_env(), silent = TRUE)
            unlink(folder, recursive = TRUE) }, add = TRUE)
  expect_identical(SEMseeker:::core_get_session_info()$multiple_test_adj, "q")

  result_file <- file.path(folder, "q_small.csv")
  raised <- character(0)
  withCallingHandlers(
    SEMseeker:::assoc_analysis_save_results(.qvalue_results(), result_file,
                                            family_test = "t.test", filter_p_value = FALSE),
    warning = function(condition) {
      raised <<- c(raised, conditionMessage(condition))
      invokeRestart("muffleWarning")
    })
  # One declaration per adjusted column, each naming its pi0 column.
  fallback_warnings <- grep("pi0 = 1", raised, value = TRUE)
  for (level in c("KEY", "SCOPE", "ALL"))
    expect_length(grep(paste0("PI0_", level, "_Q"), fallback_warnings), 1L)
  written <- utils::read.csv2(result_file, stringsAsFactors = FALSE)

  for (level in c("KEY", "SCOPE", "ALL")) {
    adjusted_column <- paste0("PVALUE_ADJ_", level, "_Q")
    expect_true(adjusted_column %in% colnames(written), info = adjusted_column)
    expect_true(paste0("PI0_", level, "_Q") %in% colnames(written), info = adjusted_column)
  }
  # Merit: one key, so the three families coincide, and pi0 = 1 is BH on the
  # four raw p-values, computed here independently of the code under test.
  raw <- .qvalue_results()
  expected <- stats::p.adjust(raw$PVALUE, method = "BH")[match(written$AREA_OF_TEST, raw$AREA_OF_TEST)]
  expect_equal(written$PVALUE_ADJ_ALL_Q, expected)
  expect_true(all(written$PI0_ALL_Q == 1))
  # A pi0 is not a p-value: its name must not be picked up as one downstream.
  expect_false(any(grepl("PVALUE", grep("^PI0_", colnames(written), value = TRUE))))
  # The flag is a 0/1 answer, never -Inf.
  expect_true(all(written$SIGNIFICATIVE_ADJ_ALL %in% c(0, 1, TRUE, FALSE)))
  expect_equal(as.logical(written$SIGNIFICATIVE_ADJ_ALL), expected < 0.05)
})

test_that("filter_p_value = TRUE under q keeps the significant rows of a small study", {
  folder <- .qvalue_session("test_qvalue_filter")
  on.exit({ try(SEMseeker:::core_close_env(), silent = TRUE)
            unlink(folder, recursive = TRUE) }, add = TRUE)

  result_file <- file.path(folder, "q_filtered.csv")
  suppressWarnings(SEMseeker:::assoc_analysis_save_results(.qvalue_results(), result_file,
                                                           family_test = "t.test", filter_p_value = TRUE))
  written <- utils::read.csv2(result_file, stringsAsFactors = FALSE)
  raw <- .qvalue_results()
  expect_setequal(written$AREA_OF_TEST, raw$AREA_OF_TEST[stats::p.adjust(raw$PVALUE, method = "BH") < 0.05])
})
