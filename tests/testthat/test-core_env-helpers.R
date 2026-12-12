## Coverage for previously-untested core session/env helpers.
##
## Covered:
##   core_folder_empty_remove()      recursive prune of empty subdirectories
##   .core_log_info_write()                 INFO logging wrapper (no-op w/o session)
##   .core_env_init_kwargs_check()    explicit-args guard (pass-through)
##   .core_env_defaults_apply()           apply a defaults spec onto the session
##

# ---------------------------------------------------------------------------
# core_folder_empty_remove
# ---------------------------------------------------------------------------

test_that("core_folder_empty_remove prunes empty dirs recursively but keeps non-empty ones", {
  root <- tempfile("emptyprune")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)

  dir.create(file.path(root, "empty1"))
  dir.create(file.path(root, "nested"))
  dir.create(file.path(root, "nested", "empty2"))
  dir.create(file.path(root, "keep"))
  writeLines("x", file.path(root, "keep", "f.txt"))

  SEMseeker:::core_folder_empty_remove(root)

  expect_false(dir.exists(file.path(root, "empty1")))
  expect_false(dir.exists(file.path(root, "nested", "empty2")))
  expect_false(dir.exists(file.path(root, "nested")))       # emptied after child removed
  expect_true (dir.exists(file.path(root, "keep")))         # holds a file -> kept
  expect_true (file.exists(file.path(root, "keep", "f.txt")))
})

# ---------------------------------------------------------------------------
# .core_log_info_write  /  .core_env_init_kwargs_check
# ---------------------------------------------------------------------------

test_that(".core_log_info_write logs without error when no session is active", {
  expect_no_error(SEMseeker:::.core_log_info_write("coverage smoke message"))
})

test_that(".core_env_init_kwargs_check passes explicit args through unchanged", {
  expect_equal(SEMseeker:::.core_env_init_kwargs_check(list(a = 1, b = "x")),
               list(a = 1, b = "x"))
})

# ---------------------------------------------------------------------------
# .core_env_defaults_apply
# ---------------------------------------------------------------------------

test_that(".core_env_defaults_apply writes default values into the session", {
  tf <- sem_test_folder()
  SEMseeker:::core_env_init(result_folder = tf, start_fresh = TRUE)
  on.exit({ SEMseeker:::core_env_close(); unlink(tf, recursive = TRUE) }, add = TRUE)

  defaults <- list(cov_test_flag = list(value = TRUE))
  args <- SEMseeker:::.core_env_defaults_apply(list(), defaults)

  ssEnv <- SEMseeker:::core_env_get()
  expect_true(isTRUE(ssEnv$cov_test_flag) || ssEnv$cov_test_flag == "TRUE")
  # the consumed default is not left dangling in the returned argument list
  expect_null(args[["cov_test_flag"]])
})
