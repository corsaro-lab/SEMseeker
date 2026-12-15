# EPIC v2 and Methylation Screening Array: recognition, replicates, assembly.
#
# The EPIC v2 manifest suffixes every probe id ("cg25324105_BC11") and measures
# about 5,000 loci with more than one probe; the MSA package ships unsuffixed
# ids. Both manifests are hg38, while the 27k, 450k and EPIC v1 are hg19, so
# recognising the array also fixes the assembly of the run.
#
# Expected values are written by hand (the means of the collapse) or taken from
# the annotation packages themselves (which ids belong to which array), never
# computed by the functions under test.

.EPICV2_PKG <- "IlluminaHumanMethylationEPICv2anno.20a1.hg38"
.MSA_PKG    <- "IlluminaHumanMethylationMSAanno.ilm10a1.hg38"
.EPICV1_PKG <- "IlluminaHumanMethylationEPICanno.ilm10b4.hg19"
.K450_PKG   <- "IlluminaHumanMethylation450kanno.ilmn12.hg19"
.K27_PKG    <- "IlluminaHumanMethylation27kanno.ilmn12.hg19"

# Raw ids of the Locations table of one annotation package.
#
# Args:
#   annotation_package: name of an installed IlluminaHumanMethylation*anno package.
.manifest_ids <- function(annotation_package) {
  locations_env <- new.env()
  utils::data("Locations", package = annotation_package, envir = locations_env)
  rownames(as.data.frame(locations_env$Locations))
}

# ---------------------------------------------------------------------------
# Pure helpers: no annotation package needed
# ---------------------------------------------------------------------------

test_that("the base id drops the EPIC v2 design and replicate suffix only", {
  expect_identical(SEMseeker:::anno_probe_id_base_get(c("cg25324105_BC11", "cg00002033_TC12", "ch.1.1234R_TO21", "cg00000029")),
                   c("cg25324105", "cg00002033", "ch.1.1234R", "cg00000029"))
  expect_identical(SEMseeker:::anno_probe_id_suffix_has(c("cg25324105_BC11", "cg00000029", "1_10468")), c(TRUE, FALSE, FALSE))
})

test_that("coordinate ids are told apart from suffixed probe ids", {
  expect_true(SEMseeker:::anno_probe_id_coordinate_is(c("1_10468", "chrX_543200", "MT_100")))
  expect_false(SEMseeker:::anno_probe_id_coordinate_is(c("cg25324105_BC11", "cg00002033_TC12")))
  expect_false(SEMseeker:::anno_probe_id_coordinate_is(c("cg00000029", "1_10468")))
  expect_false(SEMseeker:::anno_probe_id_coordinate_is(character(0)))
})

test_that("replicates collapse onto the base id by mean, missing values left out", {
  replicate_values <- matrix(c(0.10, 0.30, 0.50, NA,
                               0.20, NA,   0.60, NA),
                             ncol = 2, dimnames = list(c("cg00000001_TC11", "cg00000001_TC12", "cg00000002_BC11", "cg00000003_BC11"),
                                                       c("S1", "S2")))
  collapsed <- SEMseeker:::anno_replicate_collapse(as.data.frame(replicate_values))

  expect_s3_class(collapsed, "data.frame")
  expect_identical(rownames(collapsed), c("cg00000001", "cg00000002", "cg00000003"))
  expect_equal(collapsed$S1, c(0.20, 0.50, NA))
  expect_equal(collapsed$S2, c(0.20, 0.60, NA))
  expect_identical(attr(collapsed, "replicates_collapsed"), 1L)
})

test_that("a matrix without suffixes is returned unchanged", {
  plain_values <- matrix(c(0.1, 0.2), ncol = 1, dimnames = list(c("cg00000001", "cg00000002"), "S1"))
  unchanged <- SEMseeker:::anno_replicate_collapse(plain_values)
  expect_equal(unchanged, plain_values, ignore_attr = TRUE)
  expect_identical(attr(unchanged, "replicates_collapsed"), 0L)
})

test_that("the array flag columns cover every technology key, in both spellings", {
  flag_columns <- SEMseeker:::anno_probe_id_flag_column_list()
  expect_true(all(c("K27", "K450", "K850", "K935", "MSA", "k935", "msa") %in% flag_columns))
  expect_true(all(flag_columns %in% SEMseeker:::core_service_columns_get()))
})

# ---------------------------------------------------------------------------
# Recognition on the real ids of the manifests
# ---------------------------------------------------------------------------

test_that("EPIC v2 ids are recognised with and without their suffix", {
  skip_if_not_installed(.EPICV2_PKG)
  skip_if_not_installed(.EPICV1_PKG)
  epicv2_ids <- .manifest_ids(.EPICV2_PKG)
  epicv2_only <- epicv2_ids[!sub("_[TB][CO][0-9]+$", "", epicv2_ids) %in% .manifest_ids(.EPICV1_PKG)]

  # suffixed: even a block of ids shared with EPIC v1 cannot come from EPIC v1
  expect_identical(SEMseeker:::.anno_manifest_tech_detect(epicv2_ids[1:5000]), "K935")
  # collapsed: the ids that exist only on EPIC v2 decide
  expect_identical(SEMseeker:::.anno_manifest_tech_detect(sub("_[TB][CO][0-9]+$", "", epicv2_only[1:5000])), "K935")
})

test_that("MSA and EPIC v1 ids keep their own manifest", {
  skip_if_not_installed(.MSA_PKG)
  skip_if_not_installed(.EPICV2_PKG)
  skip_if_not_installed(.EPICV1_PKG)
  expect_identical(SEMseeker:::.anno_manifest_tech_detect(.manifest_ids(.MSA_PKG)), "MSA")
  expect_identical(SEMseeker:::.anno_manifest_tech_detect(.manifest_ids(.EPICV1_PKG)), "K850")
})

test_that("ids on both EPIC v1 and EPIC v2 only are refused, unless the assembly is declared", {
  for (annotation_package in c(.EPICV2_PKG, .EPICV1_PKG, .MSA_PKG, .K450_PKG, .K27_PKG)) skip_if_not_installed(annotation_package)
  shared_ids <- intersect(.manifest_ids(.EPICV1_PKG), sub("_[TB][CO][0-9]+$", "", .manifest_ids(.EPICV2_PKG)))
  shared_ids <- setdiff(shared_ids, c(.manifest_ids(.MSA_PKG), .manifest_ids(.K450_PKG), .manifest_ids(.K27_PKG)))[1:2000]

  expect_error(SEMseeker:::.anno_manifest_tech_detect(shared_ids), "different assemblies")
  expect_identical(SEMseeker:::.anno_manifest_tech_detect(shared_ids, "hg38"), "K935")
  expect_identical(SEMseeker:::.anno_manifest_tech_detect(shared_ids, "hg19"), "K850")
})

test_that("a declared assembly never overrides a count", {
  skip_if_not_installed(.EPICV2_PKG)
  skip_if_not_installed(.EPICV1_PKG)
  expect_identical(SEMseeker:::.anno_manifest_tech_detect(.manifest_ids(.EPICV1_PKG), "hg38"), "K850")
})

# ---------------------------------------------------------------------------
# Assembly of the run
# ---------------------------------------------------------------------------

# A matrix that carries the given probe ids; the resolver reads ids only.
#
# Args:
#   probe_ids: row names of the matrix.
.ids_matrix <- function(probe_ids) {
  matrix(NA_real_, nrow = length(probe_ids), ncol = 2, dimnames = list(probe_ids, c("S1", "S2")))
}

test_that("an EPIC v2 matrix runs on hg38 and refuses hg19", {
  skip_if_not_installed(.EPICV2_PKG)
  epicv2_matrix <- .ids_matrix(.manifest_ids(.EPICV2_PKG)[1:5000])

  expect_identical(SEMseeker:::.sem_input_source_kind_get(epicv2_matrix, "auto", NULL), "illumina")
  expect_identical(SEMseeker:::.sem_genome_build_resolve(epicv2_matrix, "auto", NULL, NULL), "hg38")
  expect_error(SEMseeker:::.sem_genome_build_resolve(epicv2_matrix, "auto", NULL, "hg19"), "does not match the Illumina manifest")
})

test_that("an EPIC v1 matrix and an EPIC v2 matrix cannot share a run", {
  skip_if_not_installed(.EPICV2_PKG)
  skip_if_not_installed(.EPICV1_PKG)
  both_arrays <- list(.ids_matrix(.manifest_ids(.EPICV2_PKG)[1:5000]), .ids_matrix(.manifest_ids(.EPICV1_PKG)))
  expect_error(SEMseeker:::.sem_genome_build_resolve(both_arrays, "auto", NULL, NULL), "different assemblies")
})

# ---------------------------------------------------------------------------
# Annotation keyed by base id
# ---------------------------------------------------------------------------

test_that("the EPIC v2 annotation has one row per base id, on hg38", {
  skip_on_cran()
  skip_if_not_installed(.EPICV2_PKG)
  result_folder <- sem_test_folder()
  on.exit({ SEMseeker:::core_env_close(); unlink(result_folder, recursive = TRUE) }, add = TRUE)
  SEMseeker:::core_env_init(result_folder = result_folder, parallel_strategy = "sequential", genome_build = "hg38",
                            tech = "K935", start_fresh = TRUE)

  epicv2_annotation <- SEMseeker:::anno_probe_annotation_build("K935")
  expect_false(anyDuplicated(epicv2_annotation$PROBE) > 0L)
  expect_false(any(grepl("_[TB][CO][0-9]+$", epicv2_annotation$PROBE)))
  # cg25324105 on hg38, as in the Locations table of the package
  locations_env <- new.env()
  utils::data("Locations", package = .EPICV2_PKG, envir = locations_env)
  expected_location <- as.data.frame(locations_env$Locations)["cg25324105_BC11", ]
  annotated_row <- epicv2_annotation[epicv2_annotation$PROBE == "cg25324105", ]
  expect_identical(annotated_row$CHR, sub("^chr", "", expected_location$chr))
  expect_identical(annotated_row$START, as.integer(expected_location$pos))
})

test_that("EPIC v2 areas come from the assembly, not from the manufacturer's labels", {
  skip_on_cran()
  skip_if_not_installed(.EPICV2_PKG)
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")
  result_folder <- sem_test_folder()
  on.exit({ SEMseeker:::core_env_close(); unlink(result_folder, recursive = TRUE) }, add = TRUE)
  SEMseeker:::core_env_init(result_folder = result_folder, parallel_strategy = "sequential", genome_build = "hg38",
                            tech = "K935", start_fresh = TRUE)

  gene_body <- SEMseeker:::anno_probe_features_get("GENE_BODY")
  expect_gt(nrow(gene_body), 0L)
  expect_false(any(is.na(gene_body$GENE_BODY)))
  expect_false(any(grepl("_[TB][CO][0-9]+$", gene_body$PROBE)))

  # The EPIC v2 manifest labels no intron, so a gene body built from its labels
  # would hold no probe without a label; one built on the gene models holds many.
  other_env <- new.env()
  utils::data("Other", package = .EPICV2_PKG, envir = other_env)
  manifest_groups <- as.data.frame(other_env$Other)
  unlabelled_ids <- unique(sub("_[TB][CO][0-9]+$", "", rownames(manifest_groups)[manifest_groups$UCSC_RefGene_Group == ""]))
  expect_gt(sum(unique(gene_body$PROBE) %in% unlabelled_ids), 1000L)

  # nor does the annotation table carry the manufacturer's area columns
  expect_identical(colnames(SEMseeker:::anno_probe_annotation_build("K935")), c("PROBE", "CHR", "START", "END", "K935"))
})

# ---------------------------------------------------------------------------
# End to end on real EPIC v2 values (GSE228820, chromosome 21)
# ---------------------------------------------------------------------------

test_that("semseeker() runs an EPIC v2 matrix with suffixed ids on hg38, one row per locus", {
  skip_on_cran()
  skip_if_not_installed(.EPICV2_PKG)
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")
  utils::data("test_signal_gse228820", "test_samplesheet_gse228820", package = "SEMseeker", envir = environment())
  result_folder <- sem_test_folder()
  on.exit({ SEMseeker:::core_env_close(); unlink(result_folder, recursive = TRUE) }, add = TRUE)

  SEMseeker::semseeker(reference_mode = "all", input = test_signal_gse228820, sample_sheet = test_samplesheet_gse228820,
                       result_folder = result_folder, parallel_strategy = "sequential", areas = c("PROBE", "GENE"),
                       subareas = c("WHOLE", "BODY"))

  session <- readRDS(file.path(result_folder, "Log", "session_info.rds"))
  expect_identical(session$tech, "K935")
  expect_identical(session$genome_build, "hg38")

  # The PROBE pivot is keyed by position (CHR_START) for every technology: the
  # manifest only places each probe. The expected keys are the hg38 positions
  # the manifest gives the fixture's probes, replicates of a locus on one
  # position, read from the package and not from the code under test.
  base_ids <- unique(sub("_[TB][CO][0-9]+$", "", rownames(test_signal_gse228820)))
  locations_env <- new.env()
  utils::data("Locations", package = .EPICV2_PKG, envir = locations_env)
  manifest_locations <- as.data.frame(locations_env$Locations)[rownames(test_signal_gse228820), ]
  expected_positions <- unique(paste0(sub("^chr", "", manifest_locations$chr), "_", manifest_locations$pos))
  probe_pivot <- nanoparquet::read_parquet(file.path(result_folder, "Data", "Pivots", "SIGNAL",
                                                     "SIGNAL_BETA_INSTANCE_PROBE_WHOLE_VALUE_HG38.parquet"))
  expect_setequal(probe_pivot$AREA, expected_positions)
  expect_false(anyDuplicated(probe_pivot$AREA) > 0L)
  # the gene areas exist, built on hg38
  expect_true(file.exists(file.path(result_folder, "Data", "Pivots", "SIGNAL", "SIGNAL_BETA_INSTANCE_GENE_BODY_MEAN_HG38.parquet")))

  # the collapse is in the journal, with the count the fixture implies
  journal_text <- paste(readLines(file.path(result_folder, "Log", "lab_journal.log")), collapse = "\n")
  expect_match(journal_text, paste(nrow(test_signal_gse228820) - length(base_ids), "replicate probe rows collapsed by mean"))
})
