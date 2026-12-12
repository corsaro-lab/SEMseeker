# The thresholds are read in one place and their cache knows what it was
# computed from.
#
# Three things are pinned here. A chart of a leave_one_out run used to open the
# common thresholds file by name, which such a run does not write, so it drew
# nothing; and for a sample with two roles it would have drawn the common
# fences, not the ones that judged it. A thresholds cache was reused whenever a
# file with the right name existed, even when the Reference had changed. And the
# per-sample consumers chose their threshold columns by name.
#
# The expected fences of the end-to-end test are derived by hand from the
# definitions (type-7 quartiles, k = 3, fences Q1 - 3 IQR and Q3 + 3 IQR), never
# by running SEMseeker:
#   position 1_1000, Reference S1..S6 = 11, 1, 2, 3, 4, 5
#   without S1: 1, 2, 3, 4, 5      -> Q1 2, Q3 4, IQR 2   -> fences -4 and 10
#   without S2: 2, 3, 4, 5, 11     -> Q1 3, Q3 5, IQR 2   -> fences -3 and 11
#   whole:      1, 2, 3, 4, 5, 11  -> Q1 2.25, Q3 4.75, IQR 2.5 -> fences -5.25 and 12.25
# S1 = 11 is above its own upper fence (10) by 1 and inside the common one.

# The geoms of the layers of a built plot, in layer order.
.reader_layer_geoms <- function(built) lapply(built$plot$layers, function(layer) layer$geom)

.reader_sheet <- data.frame(
  Sample_ID    = c(paste0("S", 1:6), "S1", "S2", "T1", "T2", "T3", "T4", "C1", "C2", "C3", "C4"),
  Sample_Group = c(rep("Reference", 6), rep("Case", 6), rep("Control", 4)),
  stringsAsFactors = FALSE)

.reader_values <- function() {
  sample_ids <- c("S1", "S2", "S3", "S4", "S5", "S6", "T1", "T2", "T3", "T4", "C1", "C2", "C3", "C4")
  values <- rbind("1_1000" = c(11, 1, 2, 3, 4, 5, 3, rep(3, 7)),
                  "1_2000" = c(6,  0, 7, 8, 9, 10, 8, rep(8, 7)))
  colnames(values) <- sample_ids
  values
}

# A session in a fresh folder, for the unit tests of the cache.
.reader_session <- function() {
  folder <- sem_test_folder()
  dir.create(file.path(folder, "Data"), recursive = TRUE, showWarnings = FALSE)
  SEMseeker:::core_env_init(folder, parallel_strategy = "sequential", iqrTimes = 3, verbosity = 1)
  folder
}

# A reference matrix of four samples on three positions, with its features.
.reader_reference <- function() {
  values <- rbind("1_1000" = c(0.10, 0.20, 0.30, 0.40),
                  "1_2000" = c(0.50, 0.55, 0.60, 0.65),
                  "1_3000" = c(0.70, 0.72, 0.74, 0.76))
  colnames(values) <- c("R1", "R2", "R3", "R4")
  values
}
.reader_features <- function() data.frame(PROBE = c("1_1000", "1_2000", "1_3000"), CHR = "1",
                                          START = c(1000L, 2000L, 3000L), END = c(1000L, 2000L, 3000L),
                                          stringsAsFactors = FALSE)

test_that("a sample without thresholds of its own reads the common table itself", {
  thresholds <- data.frame(CHR = "1", START = 1L, END = 1L,
                           signal_inferior_thresholds = 0.2, signal_superior_thresholds = 0.8,
                           signal_inferior_thresholds_without_S1 = 0.1, signal_superior_thresholds_without_S1 = 0.7)
  expect_identical(SEMseeker:::sem_thresholds_for_sample(thresholds, "T1", "S1"), thresholds)
  expect_identical(SEMseeker:::sem_thresholds_for_sample(thresholds, "S1"), thresholds)

  own <- SEMseeker:::sem_thresholds_for_sample(thresholds, "S1", "S1")
  expect_equal(own$signal_inferior_thresholds, 0.1)
  expect_equal(own$signal_superior_thresholds, 0.7)
  # the other sample's columns do not travel with the pair.
  expect_false(any(grepl("_without_", colnames(own))))

  expect_error(SEMseeker:::sem_thresholds_for_sample(thresholds, "S2", c("S1", "S2")), "without S2")
})

test_that("a thresholds cache records what it was computed from and is reused only for the same", {
  skip_on_cran()
  folder <- .reader_session()
  on.exit({ SEMseeker:::core_env_close(); unlink(folder, recursive = TRUE) }, add = TRUE)

  first <- SEMseeker:::sem_signal_range_values(.reader_reference(), 1, .reader_features())
  cache_path <- SEMseeker:::.sem_thresholds_cache_path(file.path(folder, "Data"), 1, leave_one_out = FALSE)
  identity_path <- SEMseeker:::.sem_thresholds_identity_path(cache_path)
  expect_true(file.exists(identity_path))
  recorded <- jsonlite::read_json(identity_path, simplifyVector = TRUE)
  expect_identical(recorded$reference_mode, "all")
  expect_setequal(recorded$reference_ids, c("R1", "R2", "R3", "R4"))
  expect_equal(recorded$iqr_times, 3)

  # the same Reference reuses the cache.
  expect_equal(SEMseeker:::sem_signal_range_values(.reader_reference(), 1, .reader_features()), first)

  # a Reference without R4 is not the Reference these thresholds came from.
  expect_error(SEMseeker:::sem_signal_range_values(.reader_reference()[, 1:3], 1, .reader_features()),
               "reference_ids: cached R1, R2, R3, R4; this run R1, R2, R3")
})

test_that("a cache written before identities is reused as before and gets one", {
  skip_on_cran()
  folder <- .reader_session()
  on.exit({ SEMseeker:::core_env_close(); unlink(folder, recursive = TRUE) }, add = TRUE)

  first <- SEMseeker:::sem_signal_range_values(.reader_reference(), 1, .reader_features())
  cache_path <- SEMseeker:::.sem_thresholds_cache_path(file.path(folder, "Data"), 1, leave_one_out = FALSE)
  identity_path <- SEMseeker:::.sem_thresholds_identity_path(cache_path)
  unlink(identity_path)

  expect_equal(SEMseeker:::sem_signal_range_values(.reader_reference(), 1, .reader_features()), first)
  expect_true(file.exists(identity_path))
})

test_that("the reader refuses thresholds of another reference_mode", {
  skip_on_cran()
  folder <- .reader_session()
  on.exit({ SEMseeker:::core_env_close(); unlink(folder, recursive = TRUE) }, add = TRUE)

  SEMseeker:::sem_signal_range_values(.reader_reference(), 1, .reader_features())
  cache_path <- SEMseeker:::.sem_thresholds_cache_path(file.path(folder, "Data"), 1, leave_one_out = FALSE)
  # a leave_one_out run without two-role samples writes the common file; read
  # by a session in mode "all", it is refused.
  SEMseeker:::.sem_thresholds_identity_write(
    SEMseeker:::sem_thresholds_identity(c("R1", "R2", "R3", "R4"), character(0), "leave_one_out", 3, "BETA"), cache_path)
  expect_error(SEMseeker:::sem_thresholds_read(), "reference_mode = 'leave_one_out'")
})

test_that("on a leave_one_out run the chart reads the fences that judged each sample", {
  skip_on_cran()
  folder <- sem_test_folder()
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  SEMseeker::semseeker(input = .reader_values(), sample_sheet = .reader_sheet, result_folder = folder,
                       parallel_strategy = "sequential", areas = "POSITION",
                       markers = c("DELTAS", "DELTAR", "MUTATIONS"),
                       start_fresh = TRUE, genome_build = "hg38", reference_mode = "leave_one_out")

  # the chart is drawn: before, it looked for the common file and found none.
  written <- SEMseeker::sem_signal_threshold_per_sample_plot("1_1000", .reader_sheet, result_folder = folder)
  expect_false(is.null(written))
  expect_true(file.exists(written))

  SEMseeker:::core_result_folder_open(folder)
  on.exit(SEMseeker:::core_env_close(), add = TRUE, after = FALSE)
  envelope <- SEMseeker:::.sem_probe_thresholds_get("1_1000")
  expect_equal(envelope$superior, 12.25)
  expect_equal(envelope$inferior, -5.25)
  own <- envelope$per_sample[order(envelope$per_sample$SAMPLE), ]
  expect_identical(own$SAMPLE, c("S1", "S2"))
  expect_equal(own$HIGH, c(10, 11))
  expect_equal(own$LOW, c(-4, -3))

  # S1 is judged, not drawn as a reference, and its excursion is 1 against its
  # own upper fence; against the common one it would be inside.
  signal <- data.frame(SAMPLE = c("S1", "S2", "S3", "T1"), VALUE = c(11, 1, 2, 3), stringsAsFactors = FALSE)
  palette <- c(Hyper = "blue", Hypo = "red", "Non-outlier" = "grey", Reference = "cyan")
  built <- ggplot2::ggplot_build(SEMseeker:::.sem_signal_threshold_plot_build(signal, envelope, .reader_sheet, "1_1000", palette))
  labels <- unlist(lapply(built$data, function(layer) layer$label))
  deltas <- labels[!is.na(labels) & grepl("^delta~", labels)]
  expect_length(deltas, 1L)
  expect_equal(as.numeric(sub('^delta~"(.*)"$', "\\1", deltas)), 1)
  fills <- built$data[[2]]$fill
  expect_equal(sum(fills == "blue"), 1L)
  expect_equal(sum(fills == "cyan"), 1L)
  # each limit is a broken line with one level per column: S1 and S2 on their
  # own fences, S3 and T1 on the common ones.
  step_layers <- which(vapply(.reader_layer_geoms(built), function(geom) inherits(geom, "GeomStep"), logical(1)))
  expect_length(step_layers, 1L)
  step_levels <- unique(built$data[[step_layers]]$y)
  expect_setequal(step_levels, c(10, 11, 12.25, -4, -3, -5.25))
  # and no straight limit is left: the horizontal lines are median, Q1 and Q3.
  yintercepts <- unlist(lapply(built$data, function(layer) layer$yintercept))
  expect_false(any(c(12.25, -5.25) %in% yintercepts[!is.na(yintercepts)]))
})
