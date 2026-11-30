# =============================================================================
# A run leaves the caller's search path as it found it.
#
# The parallel loops attach packages to the calling process: a sequential
# future attaches the backend's packages there, and foreach's sequential
# backend attaches the loop's packages with library(). After
# association_analysis() with parallel_strategy = "sequential" the session had
# doRNG, rngtools, doFuture, foreach and future on its search path, and
# R CMD check stopped when it tried to detach them after the volcano example.
# The session records the path when it opens and restores it when it closes.
# =============================================================================

# A package from the base distribution that is installed everywhere and not
# attached by default, so attaching it is a visible change of the path.
.probe_package <- "splines"

test_that("a package attached while the session is open is detached when it closes", {
  skip_if("package:splines" %in% search(), "splines is already attached in this process")
  tf <- sem_test_folder()
  on.exit(unlink(tf, recursive = TRUE), add = TRUE)
  before <- search()

  SEMseeker:::core_init_env(result_folder = tf, start_fresh = TRUE,
                            parallel_strategy = "sequential")
  library(.probe_package, character.only = TRUE)
  expect_true("package:splines" %in% search())
  SEMseeker:::core_close_env()

  expect_identical(search(), before)
})

test_that("a nested open keeps the path of the first one", {
  skip_if("package:splines" %in% search(), "splines is already attached in this process")
  tf <- sem_test_folder()
  on.exit(unlink(tf, recursive = TRUE), add = TRUE)
  before <- search()

  SEMseeker:::core_init_env(result_folder = tf, start_fresh = TRUE,
                            parallel_strategy = "sequential")
  library(.probe_package, character.only = TRUE)
  # A second open while the first is still open must not take the path with
  # splines on it as the one to go back to.
  SEMseeker:::core_init_env(result_folder = tf, start_fresh = FALSE,
                            parallel_strategy = "sequential")
  SEMseeker:::core_close_env()

  expect_identical(search(), before)
})

test_that("a package that was on the path before the open stays", {
  tf <- sem_test_folder()
  on.exit(unlink(tf, recursive = TRUE), add = TRUE)
  before <- search()

  SEMseeker:::core_init_env(result_folder = tf, start_fresh = TRUE,
                            parallel_strategy = "sequential")
  SEMseeker:::core_close_env()

  expect_identical(search(), before)
})

# In a fresh R process: this one already has future attached by tests/testthat.R,
# and possibly the loop packages from earlier files, which would make the
# comparison pass without proving anything.
test_that("association_analysis() in sequential mode attaches nothing to the caller", {
  demo_source <- system.file("extdata", "demo_results", package = "SEMseeker")
  skip_if(!nzchar(demo_source), "demo results not installed")
  work_folder <- sem_test_folder()
  on.exit(unlink(work_folder, recursive = TRUE), add = TRUE)
  file.copy(list.files(demo_source, full.names = TRUE), work_folder, recursive = TRUE)

  script_file <- tempfile(fileext = ".R")
  report_file <- tempfile(fileext = ".rds")
  # Forward slashes: the paths are written inside R strings, where a Windows
  # backslash would start an escape.
  work_folder_literal <- normalizePath(work_folder, winslash = "/", mustWork = TRUE)
  report_file_literal <- normalizePath(report_file, winslash = "/", mustWork = FALSE)
  on.exit(unlink(c(script_file, report_file)), add = TRUE)
  writeLines(c(
    "suppressPackageStartupMessages(library(SEMseeker))",
    "before <- search()",
    "request <- data.frame(independent_variable = 'Sample_Group', family_test = 't.test',",
    "                      transformation_y = 'none', scope = 'INSTANCE',",
    "                      aggregation = 'MEAN', filter_p_value = FALSE)",
    sprintf("invisible(suppressWarnings(association_analysis(request, result_folder = '%s',", work_folder_literal),
    "  parallel_strategy = 'sequential', markers = 'DELTARP', areas = 'GENE',",
    "  subareas = 'WHOLE', multiple_test_adj = 'BH')))",
    sprintf("saveRDS(list(before = before, after = search()), '%s')", report_file_literal)
  ), script_file)
  status <- system2(file.path(R.home("bin"), "Rscript"), script_file, stdout = FALSE, stderr = FALSE)

  expect_identical(status, 0L)
  report <- readRDS(report_file)
  expect_identical(report$after, report$before)
})
