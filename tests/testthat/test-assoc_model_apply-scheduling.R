## How the per-area loop hands its areas to the workers.
##
## The loop used to cut the areas into one contiguous block per worker. With
## the adaptive permutation families the cost of an area varies by two orders
## of magnitude, so the block holding the significant areas kept one worker
## busy for hours while the others sat idle: 8 workers out of 57 were still
## running after an hour on a gene table of 19585 areas. Smaller blocks let a
## free worker take the next one. Each block also carried a copy of the whole
## table, which made small blocks expensive (measured: 400 blocks of a 46 MB
## table took 21 s against 0.2 s for 2 blocks), so a block now carries only the
## columns of its own areas.

# Key of the test instance, as the pipeline passes it to the loop.
.scheduling_key <- function() {
  list(MARKER = "MUTATIONS", FIGURE = "HYPER", AREA = "GENE", SUBAREA = "WHOLE")
}

# Builds a table laid out as assoc_marker_run() lays it out: the independent
# variable first, then one column per area. Half of the areas follow the
# exposure, so the permutation family reaches its second, longer round on some
# areas and not on others, as in a real run.
#
# @param n_areas number of area columns.
# @param n_samples number of rows (samples).
# @return a data frame with EXPOSURE followed by AREA_1 .. AREA_<n_areas>.
.scheduling_table <- function(n_areas, n_samples = 24L) {
  set.seed(31)
  exposure <- stats::rnorm(n_samples)
  areas <- lapply(seq_len(n_areas), function(area_index) {
    signal_weight <- if (area_index %% 2L == 0L) 2 else 0
    signal_weight * exposure + stats::rnorm(n_samples)
  })
  names(areas) <- paste0("AREA_", seq_len(n_areas))
  data.frame(EXPOSURE = exposure, areas)
}

# Runs the per-area loop once, collecting the debug lines doFuture writes while
# it splits the areas into blocks and measures what it ships to the workers.
#
# @param data_frame table built by .scheduling_table().
# @param blocks_per_worker how many blocks each worker receives; NULL leaves
#   the argument out, so the default of assoc_model_apply() applies.
# @return list with `result`, the rows of the loop, and `debug_lines`, the
#   messages doFuture wrote during the call.
.scheduling_run <- function(data_frame, blocks_per_worker = NULL) {
  call_arguments <- list(tempDataFrame = data_frame, g_start = 2L, family_test = "quantreg-permutation_0.5_20_200_0.95",
                         covariates = NULL, key = .scheduling_key(), transformation_y = "none",
                         session_folder = SEMseeker:::core_env_get()$session_folder,
                         independent_variable = "EXPOSURE", samples_sql_condition = "")
  call_arguments$blocks_per_worker <- blocks_per_worker
  old_options <- options(doFuture.debug = TRUE)
  on.exit(options(old_options), add = TRUE)
  result <- NULL
  # The quantile regression of this family warns "NaNs produced" when it
  # estimates its standard error on two dozen samples; that warning belongs to
  # the family, not to how the areas are scheduled, and is muffled here only.
  muffle_nan_warning <- function(warning_condition) {
    if (identical(conditionMessage(warning_condition), "NaNs produced")) invokeRestart("muffleWarning")
  }
  debug_lines <- utils::capture.output(
    withCallingHandlers(result <- do.call(SEMseeker:::assoc_model_apply, call_arguments), warning = muffle_nan_warning),
    type = "message")
  list(result = result, debug_lines = debug_lines)
}

# Number of blocks doFuture made, read from its debug line "Number of futures
# (= number of chunks): N", which it writes once per loop (the shorter "Number
# of chunks" line comes twice).
#
# @param debug_lines messages returned by .scheduling_run().
# @return integer, the number of blocks.
.scheduling_block_count <- function(debug_lines) {
  block_line <- grep("Number of futures \\(= number of chunks\\): [0-9]+", debug_lines, value = TRUE)
  expect_length(block_line, 1L)
  as.integer(sub(".*number of chunks\\): ([0-9]+).*", "\\1", block_line))
}

# Bytes of the objects shipped to every block, read from the debug line
# 'attr(*, "total_size")= num N' that follows the list of globals.
#
# @param debug_lines messages returned by .scheduling_run().
# @return numeric, the size in bytes of the shared globals.
.scheduling_shared_bytes <- function(debug_lines) {
  size_lines <- grep("total_size\")= num [0-9.e+]+", debug_lines, value = TRUE)
  expect_gt(length(size_lines), 0L)
  max(as.numeric(sub(".*total_size\")= num ([0-9.e+]+).*", "\\1", size_lines)))
}

test_that("the areas go to the workers in many small blocks, not one block each", {
  tempFolder <- sem_test_folder()
  on.exit({ SEMseeker:::core_env_close(); unlink(tempFolder, recursive = TRUE) }, add = TRUE)
  SEMseeker:::core_env_init(tempFolder, parallel_strategy = "sequential")

  # One worker in a sequential session: the old split made one block of all
  # 60 areas, the new one makes 20 blocks for that worker.
  run_default <- .scheduling_run(.scheduling_table(60L))
  expect_identical(.scheduling_block_count(run_default$debug_lines), 20L)

  # Pinned at the other end, so the count above can fail: one block per worker
  # is still reachable and gives one block.
  run_single <- .scheduling_run(.scheduling_table(60L), blocks_per_worker = 1L)
  expect_identical(.scheduling_block_count(run_single$debug_lines), 1L)
})

test_that("what every block carries does not grow with the number of areas", {
  tempFolder <- sem_test_folder()
  on.exit({ SEMseeker:::core_env_close(); unlink(tempFolder, recursive = TRUE) }, add = TRUE)
  SEMseeker:::core_env_init(tempFolder, parallel_strategy = "sequential")

  # Ten times the areas. When every block carried the whole table, the shared
  # objects grew with it (about 8 bytes per sample and area); now the area
  # columns travel with their own block and the shared part holds the
  # exposure and a few names only.
  shared_small <- .scheduling_shared_bytes(.scheduling_run(.scheduling_table(40L, n_samples = 400L))$debug_lines)
  shared_large <- .scheduling_shared_bytes(.scheduling_run(.scheduling_table(400L, n_samples = 400L))$debug_lines)
  area_table_growth <- 360 * 400 * 8
  expect_lt(shared_large - shared_small, area_table_growth / 10)
})

test_that("a permutation family gives the same table with one block per worker and with small blocks", {
  # multisession workers attach the INSTALLED package, so under
  # devtools::load_all() they run another version of the loop and stop on the
  # first internal function. R CMD check and the installed suite run it.
  skip_if(isNamespaceLoaded("pkgload") && pkgload::is_dev_package("SEMseeker"),
          "multisession workers need the installed package, not load_all()")
  tempFolder <- sem_test_folder()
  on.exit({ SEMseeker:::core_env_close(); unlink(tempFolder, recursive = TRUE) }, add = TRUE)
  # The subject is parallelism, so real workers: two, whatever the machine,
  # since the share of cores is what core_env_init() takes.
  two_workers_share <- ceiling(200 / future::availableCores())
  SEMseeker:::core_env_init(tempFolder, parallel_strategy = "multisession", maxResources = two_workers_share)

  data_frame <- .scheduling_table(30L)
  set.seed(41)
  run_one_block <- .scheduling_run(data_frame, blocks_per_worker = 1L)
  set.seed(41)
  run_small_blocks <- .scheduling_run(data_frame, blocks_per_worker = 20L)

  # The two runs did split the areas differently, so the equality below is
  # evidence and not two copies of the same run.
  expect_lt(.scheduling_block_count(run_one_block$debug_lines), .scheduling_block_count(run_small_blocks$debug_lines))

  one_block <- run_one_block$result[order(run_one_block$result$AREA_OF_TEST), ]
  small_blocks <- run_small_blocks$result[order(run_small_blocks$result$AREA_OF_TEST), ]
  rownames(one_block) <- rownames(small_blocks) <- NULL
  expect_identical(nrow(one_block), 30L)
  # Some areas went to the second round of permutations and some did not, so
  # the comparison covers both paths of the adaptive family.
  expect_gt(length(unique(one_block$N_PERMUTATIONS)), 1L)
  expect_identical(small_blocks, one_block)
})
