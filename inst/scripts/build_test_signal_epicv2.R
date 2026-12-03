#!/usr/bin/env Rscript
## ============================================================================
## inst/scripts/build_test_signal_epicv2.R
##
## Build two package data fixtures from GSE228820 (Infinium MethylationEPIC
## v2.0, GPL33022):
##
##   data/test_signal_gse228820.rda      - beta matrix, chromosome 21, 10 samples,
##                                         probe ids WITH the EPIC v2 suffix
##   data/test_samplesheet_gse228820.rda - sample sheet (16 rows, Reference reuse)
##
## Source data (downloaded once from the NCBI FTP server, see
## documents/00_project_management/DATA_SOURCES.md):
##   semseeker_validationE2E/data/GSE228820/
##     GSE228820_20230331_GEO_processed_matrix_GPL33022.csv.gz (581 MB)
##   38 samples; per sample a normalised beta column (SeSAMe) followed by a
##   Detection.Pval column; row ids carry the manifest suffix (cg00000029_TC21).
##
## Why GSE228820: the only series found on GPL33022 that ships the probe ids as
## the manifest writes them, suffix and replicates included, so the fixture
## exercises recognition and replicate collapse on real values.
##
## Why chromosome 21: 11,163 rows of the EPIC v2 manifest, 142 of them replicate
## probes, small enough for the package and with every area class represented.
##
## Sample design: the first 10 beta columns of the matrix, renamed E01-E10 in
## that order (the original Sentrix ids are kept in the attribute
## "sentrix_ids"). Reference E01-E06, Control E01-E06 (reused, SEMseeker
## pattern), Case E07-E10. The split is STRUCTURAL: the series evaluates the
## array, it has no case/control design, so no test may read a biological
## result from these groups.
##
## Detection p-values are dropped: the fixture tests the input path, and the
## series already distributes normalised values.
##
## Run from package root:
##     Rscript inst/scripts/build_test_signal_epicv2.R
##
## Requirements: data.table, usethis, IlluminaHumanMethylationEPICv2anno.20a1.hg38.
## ============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(usethis)
})

source_folder <- "~/Documents/Progetti/RICERCA/semseeker_validationE2E/data/GSE228820"
matrix_file   <- file.path(source_folder, "GSE228820_20230331_GEO_processed_matrix_GPL33022.csv.gz")
annotation_package <- "IlluminaHumanMethylationEPICv2anno.20a1.hg38"
fixture_chromosome <- "chr21"
sample_count       <- 10L

stopifnot(file.exists(matrix_file))

## -- 1. Probe ids of the chromosome, from the manifest ----------------------
locations_env <- new.env()
utils::data("Locations", package = annotation_package, envir = locations_env)
manifest_locations <- as.data.frame(locations_env$Locations)
chromosome_ids <- rownames(manifest_locations)[manifest_locations$chr == fixture_chromosome]
cat("[fixture]", length(chromosome_ids), "manifest rows on", fixture_chromosome, "\n")

## -- 2. Beta columns of the first samples ------------------------------------
header <- names(fread(matrix_file, nrows = 0L))
beta_columns <- header[-1L][!grepl("^Detection", header[-1L])][seq_len(sample_count)]
full_matrix <- fread(matrix_file, select = c(header[1L], beta_columns))
setnames(full_matrix, header[1L], "PROBE")
fixture_rows <- full_matrix[PROBE %in% chromosome_ids]
cat("[fixture]", nrow(fixture_rows), "rows of the matrix on", fixture_chromosome, "\n")

## -- 3. Matrix with readable sample ids -------------------------------------
test_signal_gse228820 <- as.matrix(fixture_rows[, ..beta_columns])
rownames(test_signal_gse228820) <- fixture_rows$PROBE
sample_ids <- sprintf("E%02d", seq_len(sample_count))
colnames(test_signal_gse228820) <- sample_ids
attr(test_signal_gse228820, "sentrix_ids") <- setNames(beta_columns, sample_ids)
stopifnot(all(test_signal_gse228820 >= 0 & test_signal_gse228820 <= 1, na.rm = TRUE))
cat("[fixture] replicate rows kept:",
    sum(duplicated(sub("_[TB][CO][0-9]+$", "", rownames(test_signal_gse228820))) |
        duplicated(sub("_[TB][CO][0-9]+$", "", rownames(test_signal_gse228820)), fromLast = TRUE)), "\n")

## -- 4. Sample sheet ---------------------------------------------------------
test_samplesheet_gse228820 <- data.frame(
  Sample_ID    = c(sample_ids[1:6], sample_ids[1:6], sample_ids[7:10]),
  Sample_Group = c(rep("Reference", 6), rep("Control", 6), rep("Case", 4)),
  stringsAsFactors = FALSE
)

usethis::use_data(test_signal_gse228820, test_samplesheet_gse228820, overwrite = TRUE, compress = "xz")
cat("[fixture] written: data/test_signal_gse228820.rda, data/test_samplesheet_gse228820.rda\n")
