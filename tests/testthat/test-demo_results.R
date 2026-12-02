## The shipped demo folder (inst/extdata/demo_results) is reopened by the
## vignettes and the help-page examples instead of running semseeker() again.
## A folder built once and never checked would keep describing an older
## version of the code: this test runs the recipe of
## inst/scripts/build_demo_results.R again and compares every shipped pivot
## with the one the code produces now. When it fails, rebuild the folder with
##     Rscript inst/scripts/build_demo_results.R
## and review the diff before committing it.

test_that("the shipped demo results match what the code produces", {
    skip_on_cran()
    skip_if_not_installed("nanoparquet")
    shipped_folder <- system.file("extdata", "demo_results", package = "SEMseeker")
    recipe_file <- system.file("scripts", "build_demo_results.R", package = "SEMseeker")
    skip_if(!nzchar(shipped_folder) || !nzchar(recipe_file), "demo folder or recipe not installed")

    recipe_env <- new.env()
    sys.source(recipe_file, envir = recipe_env)
    rebuilt_folder <- file.path(sem_test_folder(), "demo_results")
    on.exit(unlink(dirname(rebuilt_folder), recursive = TRUE), add = TRUE)
    suppressMessages(recipe_env$demo_results_build(rebuilt_folder))

    shipped_pivots <- sort(list.files(file.path(shipped_folder, "Data", "Pivots"), pattern = "\\.parquet$", recursive = TRUE))
    rebuilt_pivots <- sort(list.files(file.path(rebuilt_folder, "Data", "Pivots"), pattern = "\\.parquet$", recursive = TRUE))
    expect_gt(length(shipped_pivots), 0L)
    expect_identical(rebuilt_pivots, shipped_pivots)

    for (pivot_path in intersect(shipped_pivots, rebuilt_pivots)) {
        shipped_pivot <- as.data.frame(nanoparquet::read_parquet(file.path(shipped_folder, "Data", "Pivots", pivot_path)))
        rebuilt_pivot <- as.data.frame(nanoparquet::read_parquet(file.path(rebuilt_folder, "Data", "Pivots", pivot_path)))
        expect_equal(rebuilt_pivot, shipped_pivot, info = pivot_path)
    }
})
