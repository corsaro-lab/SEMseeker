# Tests for .core_env_init_args_validate() diagnostic error message.
# These tests pin the user-facing wording of the error so a regression
# would be caught immediately.

test_that(".core_env_init_args_validate is a no-op when there are no leftover args", {
  expect_no_error(SEMseeker:::.core_env_init_args_validate(list()))
})

test_that(".core_env_init_args_validate ignores NULL and empty-character args", {
  args <- list(foo = NULL, bar = character(0))
  expect_no_error(SEMseeker:::.core_env_init_args_validate(args))
})

test_that(".core_env_init_args_validate errors on an unrecognised named arg", {
  args <- list(phenolyser = FALSE)
  expect_error(
    SEMseeker:::.core_env_init_args_validate(args),
    "Unrecognised argument"
  )
})

test_that(".core_env_init_args_validate shows the argument NAME (not just value)", {
  # Pre-the error said "ERROR: This options are not recognized: FALSE"
  # (only the value), which made the typo invisible. Now it must contain the name.
  args <- list(phenolyser = FALSE)
  err <- tryCatch(
    SEMseeker:::.core_env_init_args_validate(args),
    error = identity
  )
  expect_s3_class(err, "error")
  expect_match(conditionMessage(err), "phenolyser")
})

test_that(".core_env_init_args_validate mentions all unrecognised names", {
  args <- list(foo = "x", bar = 1L)
  err <- tryCatch(
    SEMseeker:::.core_env_init_args_validate(args),
    error = identity
  )
  expect_match(conditionMessage(err), "foo")
  expect_match(conditionMessage(err), "bar")
})

test_that(".core_env_init_args_validate truncates very long argument values", {
  args <- list(myparam = paste(rep("X", 200), collapse = ""))
  err <- tryCatch(
    SEMseeker:::.core_env_init_args_validate(args),
    error = identity
  )
  expect_match(conditionMessage(err), "myparam")
  # full 200-X string MUST NOT appear verbatim
  expect_false(grepl(paste(rep("X", 200), collapse = ""), conditionMessage(err), fixed = TRUE))
  # truncation marker should be present
  expect_match(conditionMessage(err), "\\.\\.\\.")
})

# The assemblies are declared once, as the names of the organism table, and the
# array manifests point into them: a manifest on an assembly with no organism
# would pass the door and stop at the first organism-specific resource.
test_that("every assembly the door accepts has an organism, and every array manifest sits on one", {
  organism_table <- SEMseeker:::.ORGANISM_BY_BUILD
  accepted_builds <- SEMseeker:::.SS_DEFAULTS$genome_build$choices
  expect_identical(accepted_builds, names(organism_table))
  expect_true(all(unname(SEMseeker:::.ANNO_BUILD) %in% accepted_builds))
  expect_setequal(names(SEMseeker:::.ANNO_BUILD), names(SEMseeker:::.ANNO_PKGS))
  expect_true(all(SEMseeker:::.ANNO_AREAS_FROM_ASSEMBLY %in% names(SEMseeker:::.ANNO_PKGS)))
  expect_true(all(names(SEMseeker:::.TXDB_PKGS) %in% accepted_builds))
  expect_true(all(names(SEMseeker:::.AREAS_UNAVAILABLE_BY_BUILD) %in% accepted_builds))
})

# The GPU option of the mean permutation test was removed: a session asking for
# it must stop at the door, not run on the CPU while the caller believes the
# GPU was used.
test_that("core_env_init refuses the removed opencl option by name", {
  result_folder <- sem_test_folder()
  on.exit({ SEMseeker:::core_env_close(); unlink(result_folder, recursive = TRUE) }, add = TRUE)
  expect_false("opencl" %in% names(SEMseeker:::.SS_DEFAULTS))
  expect_error(SEMseeker:::core_env_init(result_folder = result_folder, start_fresh = TRUE, opencl = TRUE), "opencl")
})
