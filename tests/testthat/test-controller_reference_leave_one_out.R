# =============================================================================
# Controller: thresholds with the subject left out (class II, analytic).
#
# The specification, with the derivation of every value, is kept with the
# method documents of the project. Every expected value below was derived by hand from
# the definitions (type-7 quartiles, k = 3, fences U = Q3 + 3 IQR and
# L = Q1 - 3 IQR, strict comparisons, beta fences truncated to [0, 1]) and
# cross-checked with base R quantile(type = 7), never by running SEMseeker.
# The researcher approved probes P1, P2, P3 and P5, the refusals, the bias
# message, the tolerances and the seeded defect. Probe P4 (zero IQR) waits for
# a decision on how a position with a zero IQR is judged, and is not here.
#
# This file is frozen: it was committed before any change to the threshold
# code, and it is changed only when the specification changes. When it fails,
# the code is wrong, not the expected values.
#
# Sample sheet. S1 and S2 have two roles (Reference and Case), S3 to S6 are
# pure reference, T1 is study only. T2-T4 (Case) and C1-C4 (Control) are
# study-only samples added because semseeker() asks for at least four Case and
# four Control samples; their values sit in the middle of the whole-reference
# fences, so they change no threshold and no expected value of the others, and
# they must give no call, identically in the two modes.
# =============================================================================

.loo_study_neutral <- c("T2", "T3", "T4", "C1", "C2", "C3", "C4")
.loo_sample_ids <- c("S1", "S2", "S3", "S4", "S5", "S6", "T1", .loo_study_neutral)
.loo_sheet <- data.frame(
  Sample_ID    = c(paste0("S", 1:6), "S1", "S2", "T1", "T2", "T3", "T4", "C1", "C2", "C3", "C4"),
  Sample_Group = c(rep("Reference", 6), rep("Case", 6), rep("Control", 4)),
  stringsAsFactors = FALSE)

# P1 to P3, M-values (no truncation). Rows are positions, columns samples.
.loo_mvalues <- function() {
  values <- rbind(
    "1_1000" = c(11, 1, 2, 3, 4, 5, 13,    rep(3, 7)),   # P1
    "1_2000" = c(6,  0, 7, 8, 9, 10, -2,   rep(8, 7)),   # P2
    "1_3000" = c(10, 1, 2, 3, 4, 5, 12.25, rep(3, 7)))   # P3
  colnames(values) <- .loo_sample_ids
  values
}

# P5, beta values: a run of its own, because a run has a single scale.
.loo_betas <- function() {
  values <- rbind("1_5000" = c(0.98, 0.60, 0.90, 0.92, 0.94, 0.96, 0.93, rep(0.93, 7)))
  colnames(values) <- .loo_sample_ids
  values
}

# One semseeker() run in a fresh folder; returns the folder. Extra arguments
# (reference_mode, bulk_population) go to semseeker() as given.
.loo_run <- function(values, sheet = .loo_sheet, ...) {
  result_folder <- sem_test_folder()
  SEMseeker::semseeker(input = values, sample_sheet = sheet,
                       result_folder = result_folder,
                       parallel_strategy = "sequential", areas = "POSITION",
                       markers = c("DELTAS", "DELTAR", "MUTATIONS"),
                       start_fresh = TRUE, genome_build = "hg38", ...)
  result_folder
}

# The per-position pivot of one marker and figure, as a matrix of positions
# (named <CHR>_<START>) by samples.
.loo_pivot <- function(result_folder, marker, figure) {
  files <- list.files(file.path(result_folder, "Data", "Pivots", marker),
                      pattern = paste0("^", marker, "_", figure, "_INSTANCE_POSITION_WHOLE_VALUE_.*\\.parquet$"),
                      full.names = TRUE)
  expect_length(files, 1L)
  frame <- as.data.frame(nanoparquet::read_parquet(files[1]))
  sample_columns <- setdiff(colnames(frame), c("CHR", "START", "END"))
  values <- as.matrix(frame[, sample_columns, drop = FALSE])
  rownames(values) <- paste0(frame$CHR, "_", frame$START)
  values
}

# A value of the pivot, with an absent sample or position read as 0 (no call).
.loo_value <- function(pivot, position, sample_id) {
  if (!(position %in% rownames(pivot)) || !(sample_id %in% colnames(pivot)))
    return(0)
  # Calls are stored as integers and deviations as doubles: read both as numbers.
  value <- as.numeric(pivot[position, sample_id])
  if (is.na(value)) 0 else value
}

# The expected calls: one row per sample, probe and figure that is called;
# every other (sample, probe, figure) must have no call.
.loo_expected <- list(
  leave_one_out = data.frame(
    sample   = c("S1",   "S2",   "T1",    "T1",    "S2"),
    position = c("1_1000", "1_2000", "1_1000", "1_2000", "1_5000"),
    figure   = c("HYPER", "HYPO", "HYPER", "HYPO",  "HYPO"),
    deltas   = c(1,       1,      0.75,    0.75,    0.20),
    deltar   = c(1 / 14,  1 / 14, 3 / 70,  3 / 70,  1),
    stringsAsFactors = FALSE),
  all = data.frame(
    sample   = c("T1",    "T1",    "S2"),
    position = c("1_1000", "1_2000", "1_5000"),
    figure   = c("HYPER", "HYPO",  "HYPO"),
    deltas   = c(0.75,    0.75,    0.155),
    deltar   = c(3 / 70,  3 / 70,  31 / 49),
    stringsAsFactors = FALSE))

# Checks every study sample, probe and figure of a run against the expected
# rows; positions restricts the check to the probes the run contains.
.loo_check_run <- function(result_folder, expected, positions) {
  study_samples <- c("S1", "S2", "T1", .loo_study_neutral)
  for (figure in c("HYPER", "HYPO")) {
    deltas    <- .loo_pivot(result_folder, "DELTAS", figure)
    deltar    <- .loo_pivot(result_folder, "DELTAR", figure)
    mutations <- .loo_pivot(result_folder, "MUTATIONS", figure)
    # Pure reference samples build the thresholds and are not reported.
    for (pure_reference in c("S3", "S4", "S5", "S6"))
      expect_false(pure_reference %in% colnames(deltas),
                   label = paste(pure_reference, "absent from", figure, "DELTAS"))
    for (sample_id in study_samples) for (position in positions) {
      row <- expected[expected$sample == sample_id & expected$position == position &
                        expected$figure == figure, ]
      context <- paste(sample_id, position, figure)
      if (nrow(row) == 1L) {
        expect_identical(.loo_value(mutations, position, sample_id), 1, label = paste(context, "call"))
        expect_equal(.loo_value(deltas, position, sample_id), row$deltas, tolerance = 1e-12,
                     label = paste(context, "DELTAS"))
        expect_equal(.loo_value(deltar, position, sample_id), row$deltar, tolerance = 1e-12,
                     label = paste(context, "DELTAR"))
      } else {
        expect_identical(.loo_value(mutations, position, sample_id), 0, label = paste(context, "no call"))
        expect_identical(.loo_value(deltas, position, sample_id), 0, label = paste(context, "DELTAS 0"))
      }
    }
  }
}

test_that("leave_one_out: P1 to P3 give the hand-derived calls and deviations", {
  folder <- .loo_run(.loo_mvalues(), reference_mode = "leave_one_out")
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  .loo_check_run(folder, .loo_expected$leave_one_out, c("1_1000", "1_2000", "1_3000"))
})

test_that("all: P1 to P3 give the hand-derived calls and deviations", {
  folder <- .loo_run(.loo_mvalues(), reference_mode = "all")
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  .loo_check_run(folder, .loo_expected$all, c("1_1000", "1_2000", "1_3000"))
})

test_that("leave_one_out and all: P5 on the beta scale, truncation included", {
  folder_loo <- .loo_run(.loo_betas(), reference_mode = "leave_one_out")
  folder_all <- .loo_run(.loo_betas(), reference_mode = "all")
  on.exit(unlink(c(folder_loo, folder_all), recursive = TRUE), add = TRUE)
  .loo_check_run(folder_loo, .loo_expected$leave_one_out, "1_5000")
  .loo_check_run(folder_all, .loo_expected$all, "1_5000")
})

test_that("a study-only sample is judged identically in the two modes", {
  folder_loo <- .loo_run(.loo_mvalues(), reference_mode = "leave_one_out")
  folder_all <- .loo_run(.loo_mvalues(), reference_mode = "all")
  on.exit(unlink(c(folder_loo, folder_all), recursive = TRUE), add = TRUE)
  for (marker in c("DELTAS", "DELTAR", "MUTATIONS")) for (figure in c("HYPER", "HYPO")) {
    loo <- .loo_pivot(folder_loo, marker, figure)
    all <- .loo_pivot(folder_all, marker, figure)
    for (sample_id in c("T1", .loo_study_neutral))
      expect_identical(loo[, sample_id], all[, sample_id], label = paste(marker, figure, sample_id))
  }
})

test_that("the bias of the whole reference is reported for every two-role sample", {
  folder <- sem_test_folder()
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  messages <- character(0)
  withCallingHandlers(
    SEMseeker::semseeker(input = .loo_mvalues(), sample_sheet = .loo_sheet,
                         result_folder = folder, parallel_strategy = "sequential",
                         areas = "POSITION", markers = c("DELTAS", "DELTAR", "MUTATIONS"),
                         start_fresh = TRUE, genome_build = "hg38",
                         reference_mode = "leave_one_out"),
    message = function(m) { messages <<- c(messages, conditionMessage(m)); invokeRestart("muffleMessage") })
  bias <- paste(messages[grepl("two roles", messages, ignore.case = TRUE)], collapse = "\n")
  # Two two-role samples, effective size 5; S1 and S2 each have 1 call with the
  # thresholds without them and 0 with the whole reference; median loss 100%.
  expect_match(bias, "S1")
  expect_match(bias, "S2")
  expect_match(bias, "effective size 5", ignore.case = TRUE)
  expect_match(bias, "100%")
})

# Refusals: each stops before any output is written.
.loo_expect_refused <- function(values, sheet, pattern, ...) {
  folder <- sem_test_folder()
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  refusal <- tryCatch({
    SEMseeker::semseeker(input = values, sample_sheet = sheet, result_folder = folder,
                         parallel_strategy = "sequential", areas = "POSITION",
                         markers = c("DELTAS", "DELTAR", "MUTATIONS"),
                         start_fresh = TRUE, genome_build = "hg38", ...)
    NA_character_
  }, error = function(e) conditionMessage(e))
  expect_false(is.na(refusal), label = "the run was refused")
  # The generic refusal of an unknown argument names the argument and its value,
  # so it would match most patterns: it is not the refusal asked for.
  expect_false(grepl("Unrecognised argument", refusal), label = "refused for its own reason")
  expect_match(refusal, pattern, ignore.case = TRUE)
  expect_false(dir.exists(file.path(folder, "Data", "Pivots")))
}

test_that("a sheet with two-role samples and no reference_mode is refused", {
  .loo_expect_refused(.loo_mvalues(), .loo_sheet, "reference_mode")
})

test_that("a sample listed twice in the Reference is refused", {
  sheet <- rbind(.loo_sheet, data.frame(Sample_ID = "S1", Sample_Group = "Reference"))
  .loo_expect_refused(.loo_mvalues(), sheet, "S1", reference_mode = "leave_one_out")
})

test_that("a sample in two groups other than the Reference is refused", {
  sheet <- rbind(.loo_sheet, data.frame(Sample_ID = "S1", Sample_Group = "Control"))
  .loo_expect_refused(.loo_mvalues(), sheet, "S1", reference_mode = "leave_one_out")
})

test_that("a reference whose effective size is below 2 is refused", {
  # Reference of S1 and S2; S1 has two roles, so it is judged on S2 alone.
  sheet <- data.frame(
    Sample_ID    = c("S1", "S2", "S1", "T1", "T2", "T3", "C1", "C2", "C3", "C4"),
    Sample_Group = c("Reference", "Reference", rep("Case", 4), rep("Control", 4)),
    stringsAsFactors = FALSE)
  values <- .loo_mvalues()[, c("S1", "S2", "T1", "T2", "T3", "C1", "C2", "C3", "C4")]
  .loo_expect_refused(values, sheet, "effective size", reference_mode = "leave_one_out")
})

test_that("the per-sample engine refuses leave_one_out", {
  .loo_expect_refused(.loo_mvalues(), .loo_sheet, "leave_one_out",
                      reference_mode = "leave_one_out", bulk_population = FALSE)
})
