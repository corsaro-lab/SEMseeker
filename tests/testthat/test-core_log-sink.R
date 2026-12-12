# =============================================================================
# A run leaves the caller's console and connections as it found them.
#
# The session copies the console to its log with a sink. It used to drop any
# sink already active, the caller's included, and never removed its own: after
# a run the caller's output still went to the log of a finished analysis, and
# the log file stayed open. R CMD check stops on a connection an example
# leaves open, and it did after the volcano example.
# =============================================================================

.open_connections <- function() {
  connections <- showConnections()
  rownames(connections)
}

# Earlier test files open sessions and leave them open: a session closes when
# the next one opens. Each test starts from no session, so that what it counts
# is its own sink and its own log file.
.close_previous_session <- function() {
  SEMseeker:::.core_log_sink_close()
}

test_that("a session removes its log sink and closes its log file", {
  tf <- sem_test_folder()
  on.exit(unlink(tf, recursive = TRUE), add = TRUE)
  .close_previous_session()
  sinks_before <- sink.number()
  connections_before <- .open_connections()

  SEMseeker:::core_env_init(result_folder = tf, start_fresh = TRUE,
                            parallel_strategy = "sequential")
  expect_identical(sink.number(), sinks_before + 1L)
  SEMseeker:::core_env_close()

  expect_identical(sink.number(), sinks_before)
  expect_identical(.open_connections(), connections_before)
})

test_that("a sink of the caller survives a session", {
  tf <- sem_test_folder()
  caller_log <- tempfile(fileext = ".txt")
  on.exit(unlink(c(tf, caller_log), recursive = TRUE), add = TRUE)
  .close_previous_session()
  sink(caller_log)
  on.exit(if (sink.number() > 0L) sink(), add = TRUE, after = FALSE)
  sinks_with_caller <- sink.number()

  SEMseeker:::core_env_init(result_folder = tf, start_fresh = TRUE,
                            parallel_strategy = "sequential")
  SEMseeker:::core_env_close()

  expect_identical(sink.number(), sinks_with_caller)
  cat("written by the caller\n")
  sink()
  expect_true(any(grepl("written by the caller", readLines(caller_log))))
})

test_that("a nested open keeps one sink of the session", {
  tf <- sem_test_folder()
  on.exit(unlink(tf, recursive = TRUE), add = TRUE)
  .close_previous_session()
  sinks_before <- sink.number()

  SEMseeker:::core_env_init(result_folder = tf, start_fresh = TRUE,
                            parallel_strategy = "sequential")
  SEMseeker:::core_env_init(result_folder = tf, start_fresh = FALSE,
                            parallel_strategy = "sequential")
  expect_identical(sink.number(), sinks_before + 1L)
  SEMseeker:::core_env_close()

  expect_identical(sink.number(), sinks_before)
})

# In a fresh R process, as R CMD check runs an example.
test_that("association_analysis() leaves no connection open and no sink active", {
  demo_source <- system.file("extdata", "demo_results", package = "SEMseeker")
  skip_if(!nzchar(demo_source), "demo results not installed")
  work_folder <- sem_test_folder()
  on.exit(unlink(work_folder, recursive = TRUE), add = TRUE)
  file.copy(list.files(demo_source, full.names = TRUE), work_folder, recursive = TRUE)

  script_file <- tempfile(fileext = ".R")
  report_file <- tempfile(fileext = ".rds")
  on.exit(unlink(c(script_file, report_file)), add = TRUE)
  # Forward slashes: the paths are written inside R strings, where a Windows
  # backslash would start an escape.
  work_folder_literal <- normalizePath(work_folder, winslash = "/", mustWork = TRUE)
  report_file_literal <- normalizePath(report_file, winslash = "/", mustWork = FALSE)
  writeLines(c(
    "suppressPackageStartupMessages(library(SEMseeker))",
    "connections_before <- rownames(showConnections())",
    "sinks_before <- sink.number()",
    "request <- data.frame(independent_variable = 'Sample_Group', family_test = 't.test',",
    "                      transformation_y = 'none', scope = 'INSTANCE',",
    "                      aggregation = 'MEAN', filter_p_value = FALSE)",
    sprintf("invisible(suppressWarnings(association_analysis(request, result_folder = '%s',", work_folder_literal),
    "  parallel_strategy = 'sequential', markers = 'DELTARP', areas = 'GENE',",
    "  subareas = 'WHOLE', multiple_test_adj = 'BH')))",
    sprintf("saveRDS(list(connections_before = connections_before, connections_after = rownames(showConnections()), sinks_before = sinks_before, sinks_after = sink.number()), '%s')",
            report_file_literal)
  ), script_file)
  status <- system2(file.path(R.home("bin"), "Rscript"), script_file, stdout = FALSE, stderr = FALSE)

  expect_identical(status, 0L)
  report <- readRDS(report_file)
  expect_identical(report$connections_after, report$connections_before)
  expect_identical(report$sinks_after, report$sinks_before)
})
