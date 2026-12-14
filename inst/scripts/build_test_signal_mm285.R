#!/usr/bin/env Rscript
## ============================================================================
## inst/scripts/build_test_signal_mm285.R
##
## Build two package data fixtures from GSE297193 (Infinium Mouse Methylation
## BeadChip, MM285, GPL35806):
##
##   data/test_signal_gse297193.rda      - beta matrix, chromosome 18 (mm10),
##                                         10 samples, probe ids WITH the suffix
##   data/test_samplesheet_gse297193.rda - sample sheet (16 rows, Reference reuse)
##
## Source data (downloaded once from the NCBI FTP server, see
## documents/00_project_management/DATA_SOURCES.md):
##   semseeker_validationE2E/data/GSE297193/GSE297193_merged_beta_values.csv.gz
##   (29 MB; 296,069 rows, 20 mouse prostate tumour samples, SKO and DKO).
##
## Why chromosome 18: 8,606 rows of the MM285 manifest (rs probes left out),
## 193 of them replicate probes and 129 of them probes whose base id has
## replicates on different loci, so the fixture exercises both cases of the
## per-locus mean. The chromosome is read from the manifest of sesameData.
##
## Sample design: the first 10 sample columns of the matrix, renamed M01-M10 in
## that order (the original names are kept in the attribute "source_ids").
## Reference M01-M06, Control M01-M06 (reused, SEMseeker pattern), Case
## M07-M10. The split is STRUCTURAL, not the SKO/DKO design of the series, so no
## test may read a biological result from these groups.
##
## Run from package root:
##     Rscript inst/scripts/build_test_signal_mm285.R
##
## Requirements: data.table, usethis, sesameData (ExperimentHub cache), SEMseeker.
## ============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(usethis)
})

source_folder <- "~/Documents/Progetti/RICERCA/semseeker_validationE2E/data/GSE297193"
matrix_file   <- file.path(source_folder, "GSE297193_merged_beta_values.csv.gz")
fixture_chromosome <- "chr18"
sample_count       <- 10L

stopifnot(file.exists(matrix_file))

## -- 1. Probe ids of the chromosome, from the manifest ----------------------
manifest_locations <- SEMseeker:::.anno_manifest_location_list("MM285")
chromosome_ids <- rownames(manifest_locations)[manifest_locations$chr == fixture_chromosome]
cat("[fixture]", length(chromosome_ids), "manifest rows on", fixture_chromosome, "\n")

## -- 2. Columns of the first samples -----------------------------------------
header <- names(fread(matrix_file, nrows = 0L))
sample_columns <- header[-1L][seq_len(sample_count)]
full_matrix <- fread(matrix_file, select = c(header[1L], sample_columns))
setnames(full_matrix, header[1L], "PROBE")
fixture_rows <- full_matrix[PROBE %in% chromosome_ids]
cat("[fixture]", nrow(fixture_rows), "rows of the matrix on", fixture_chromosome, "\n")

## -- 3. Matrix with readable sample ids -------------------------------------
test_signal_gse297193 <- as.matrix(fixture_rows[, ..sample_columns])
rownames(test_signal_gse297193) <- fixture_rows$PROBE
sample_ids <- sprintf("M%02d", seq_len(sample_count))
colnames(test_signal_gse297193) <- sample_ids
attr(test_signal_gse297193, "source_ids") <- setNames(sample_columns, sample_ids)
stopifnot(all(test_signal_gse297193 >= 0 & test_signal_gse297193 <= 1, na.rm = TRUE))
collapse_keys <- SEMseeker:::anno_probe_id_collapse_key_get("MM285")[rownames(test_signal_gse297193)]
cat("[fixture] loci:", length(unique(collapse_keys)), "; multi-locus rows:", sum(grepl("@", collapse_keys)), "\n")

## -- 4. Sample sheet ---------------------------------------------------------
test_samplesheet_gse297193 <- data.frame(
  Sample_ID    = c(sample_ids[1:6], sample_ids[1:6], sample_ids[7:10]),
  Sample_Group = c(rep("Reference", 6), rep("Control", 6), rep("Case", 4)),
  stringsAsFactors = FALSE
)

usethis::use_data(test_signal_gse297193, test_samplesheet_gse297193, overwrite = TRUE, compress = "xz")
cat("[fixture] written: data/test_signal_gse297193.rda, data/test_samplesheet_gse297193.rda\n")
