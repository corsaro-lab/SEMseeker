## The volcano drew nothing for most requests, silently:
##   - its default p-value column was PVALUE_ADJ_ALL_FDR, which a run writes
##     only when it asks for fdr, so the call association_analysis() makes after
##     every marker found no column;
##   - the two-group tests (t.test, wilcoxon) estimate no coefficient, and the
##     x axis looked only for <coefficient>_ESTIMATE;
##   - called on its own, after the association had closed its session, it could
##     not build the inference file name.
## The result file below has the columns association_analysis() writes for a
## t.test (the difference of the means in STATISTIC_PARAMETER, no coefficient,
## no rank-biserial correlation), at the path it writes it to.

.volcano_request <- function(scope, aggregation) {
  data.frame(independent_variable = "Sample_Group", family_test = "t.test",
             transformation_y = "none", scope = scope, aggregation = aggregation,
             stringsAsFactors = FALSE)
}

.volcano_results <- function() {
  instance <- data.frame(
    MARKER = "DELTARP", FIGURE = rep(c("HYPO", "HYPER"), each = 3), SCOPE = "INSTANCE",
    AREA = "GENE", SUBAREA = "WHOLE", AGGREGATION = "MEAN",
    AREA_OF_TEST = rep(c("KCNQ1", "H19", "IGF2"), 2), FAMILY_TEST = "t.test",
    PVALUE = c(0.001, 0.2, 0.6, 0.03, 0.4, 0.9),
    STATISTIC_PARAMETER = c(-0.40, -0.10, 0.02, 0.15, 0.05, -0.01),
    stringsAsFactors = FALSE)
  burden <- data.frame(
    MARKER = "DELTARP", FIGURE = c("HYPO", "HYPER", "HYPO", "HYPER"), SCOPE = "SAMPLE",
    AREA = c("GENE", "GENE", "PROBE", "PROBE"), SUBAREA = "WHOLE", AGGREGATION = "SUM",
    AREA_OF_TEST = "SUM", FAMILY_TEST = "t.test",
    PVALUE = c(0.004, 0.5, 0.006, 0.7), STATISTIC_PARAMETER = c(-3.1, 0.4, -2.8, 0.2),
    stringsAsFactors = FALSE)
  results <- rbind(instance, burden)
  results$PVALUE_ADJ_ALL_BH <- stats::p.adjust(results$PVALUE, method = "BH")
  results
}

.volcano_folder <- function(name) {
  folder <- file.path(tempdir(), name)
  unlink(folder, recursive = TRUE)
  SEMseeker:::core_env_init(result_folder = folder, start_fresh = TRUE, multiple_test_adj = "BH")
  result_file <- SEMseeker:::io_file_name_inference_compose(.volcano_request("INSTANCE", "MEAN"), "DELTARP",
                                                    SEMseeker:::core_env_get()$result_folderInference)
  utils::write.csv2(.volcano_results(), result_file, row.names = FALSE)
  folder
}

test_that("a two-group test is drawn on a signed effect that is zero under the null", {
  # t.test: the difference of the means, which it stores in STATISTIC_PARAMETER.
  df <- .volcano_results()
  expect_identical(SEMseeker:::.assoc_volcano_estimate_column_pick(df, "t.test"), "STATISTIC_PARAMETER")
  # Another family stores another statistic there, so it is not read.
  expect_null(SEMseeker:::.assoc_volcano_estimate_column_pick(df, "kruskal.test"))
  # wilcoxon: the rank-biserial correlation; Vargha-Delaney A, centred on 0.5,
  # is never the x axis although its name ends in _ESTIMATE.
  wilcoxon <- data.frame(PVALUE = 0.01, EFFECT_SIZE_ESTIMATE = 0.9, RANK_BISERIAL_CORRELATION = 0.8,
                         STATISTIC_PARAMETER = 12)
  expect_identical(SEMseeker:::.assoc_volcano_estimate_column_pick(wilcoxon, "wilcoxon"), "RANK_BISERIAL_CORRELATION")
  expect_null(SEMseeker:::.assoc_volcano_estimate_column_pick(data.frame(EFFECT_SIZE_ESTIMATE = 0.7), "wilcoxon"))
  # A regression coefficient wins when there is one.
  df$I_AGE_ESTIMATE <- 0.1
  expect_identical(SEMseeker:::.assoc_volcano_estimate_column_pick(df, "gaussian"), "I_AGE_ESTIMATE")
})

test_that("INSTANCE draws one plot per region class and figure, with the session's adjusted column", {
  skip_if_not_installed("ggplot2")
  folder <- .volcano_folder("test_volcano_instance")
  on.exit({ try(SEMseeker:::core_env_close(), silent = TRUE); unlink(folder, recursive = TRUE) }, add = TRUE)

  written <- SEMseeker:::assoc_volcano_plot_inference(.volcano_request("INSTANCE", "MEAN"), folder,
                                                      markers = "DELTARP", dpi = 72)
  expect_length(written, 2L)
  expect_true(all(file.exists(written)))
  expect_setequal(sub(".*_GENE_WHOLE_", "", basename(written)), c("HYPO.png", "HYPER.png"))
})

test_that("SAMPLE draws the burden as one plot whose points are the region classes", {
  skip_if_not_installed("ggplot2")
  folder <- .volcano_folder("test_volcano_burden")
  on.exit({ try(SEMseeker:::core_env_close(), silent = TRUE); unlink(folder, recursive = TRUE) }, add = TRUE)

  written <- SEMseeker:::assoc_volcano_plot_inference(.volcano_request("SAMPLE", "SUM"), folder,
                                                      markers = "DELTARP", dpi = 72)
  expect_length(written, 1L)
  expect_match(basename(written), "_SAMPLE_SUM\\.png$")
})

test_that("called after the session is closed, it opens one and closes it again", {
  skip_if_not_installed("ggplot2")
  folder <- .volcano_folder("test_volcano_no_session")
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  SEMseeker:::core_env_close()

  written <- SEMseeker:::assoc_volcano_plot_inference(.volcano_request("INSTANCE", "MEAN"), folder,
                                                      markers = "DELTARP", dpi = 72)
  expect_length(written, 2L)
  session_after <- tryCatch(SEMseeker:::core_env_get(), error = function(e) NULL)
  expect_true(is.null(session_after) || length(session_after) == 0L || is.null(session_after$result_folder))
})
