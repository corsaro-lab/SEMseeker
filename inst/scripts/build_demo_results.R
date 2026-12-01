#!/usr/bin/env Rscript
## ============================================================================
## inst/scripts/build_demo_results.R
##
## Build inst/extdata/demo_results, the result folder of a small semseeker()
## run that the help-page examples and the vignettes reopen with
## result_folder instead of running the pipeline again.
##
## The run uses the probes of the KCNQ1OT1:TSS-DMR and H19_IGF2:IG-DMR
## imprinting regions in the bundled GSE133774 fixture (real EPIC beta
## values, 16 sample-sheet rows: 6 Reference, 6 Control, 4 Case of a
## Beckwith-Wiedemann family). Areas PROBE and GENE, every marker,
## sequential.
##
## The six controls are the Reference too, so reference_mode is
## "leave_one_out": each control is judged on thresholds computed from the
## other five. On the whole reference a control would be judged on
## thresholds it helped build and would lose most of its calls.
##
## What is kept: Data/ (pivots, thresholds, the result sample sheet) and
## Log/session_info.rds, the file that makes the folder a SEMseeker result
## folder. What is dropped: charts, the console logs and the dated copies of
## the session, which only describe the machine that built the folder.
##
## tests/testthat/test-demo_results.R sources this file, runs
## demo_results_build() again and compares every pivot with the shipped
## one, so the folder cannot drift from what the code produces.
##
## Run from the package root, with the package installed:
##     Rscript inst/scripts/build_demo_results.R
## ============================================================================

#' Run the demo semseeker() call into a folder and trim it to what ships.
#'
#' The recipe is a function, not a script body, so that the test can run the
#' same call and compare its output with the shipped folder.
#'
#' @param result_folder character path of the folder to build; it is deleted
#'   first when it exists.
#' @return result_folder, invisibly.
demo_results_build <- function(result_folder) {
    utils::data("test_signal_gse133774", "test_samplesheet_gse133774", "test_master_features",
                package = "SEMseeker", envir = environment())
    demo_probes <- subset(test_master_features,
                          DMR_LABEL %in% c("KCNQ1OT1:TSS-DMR", "H19_IGF2:IG-DMR") &
                              PROBE %in% rownames(test_signal_gse133774))
    beta_matrix <- test_signal_gse133774[demo_probes$PROBE, , drop = FALSE]

    unlink(result_folder, recursive = TRUE)
    SEMseeker::semseeker(input = beta_matrix, reference_mode = "leave_one_out", sample_sheet = test_samplesheet_gse133774,
                         result_folder = result_folder, parallel_strategy = "sequential",
                         areas = c("PROBE", "GENE"))

    unlink(file.path(result_folder, "Chart"), recursive = TRUE)
    log_files <- list.files(file.path(result_folder, "Log"), full.names = TRUE)
    unlink(log_files[basename(log_files) != "session_info.rds"])
    invisible(result_folder)
}

# Run only when called with Rscript; source() from the test defines the
# function and stops here.
if (sys.nframe() == 0L) {
    target <- file.path("inst", "extdata", "demo_results")
    unlink(target, recursive = TRUE)
    dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
    built <- demo_results_build(file.path(tempdir(), "demo_results"))
    stopifnot(file.copy(built, dirname(target), recursive = TRUE))
    shipped <- list.files(target, recursive = TRUE, full.names = TRUE)
    message("written ", target, ": ", length(shipped), " files, ", round(sum(file.size(shipped)) / 1024), " KB")
}
