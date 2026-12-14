# Mouse Methylation BeadChip (MM285) on mm10, and the organism of a run.
#
# The organism is derived from the assembly and gives each service its own
# code; the MM285 manifest comes from sesameData; replicates are averaged per
# locus, and the MM285 has base ids whose replicates sit on different loci.
#
# Expected values are written by hand: the organism codes from the services'
# documentation, the loci of cg37166802 read from the manifest when the choice
# was made (2026-12-03), the means of the collapse computed on paper.

# The MM285 manifest lives in the sesameData cache, which installing the
# package does not fill: tests that read it skip when it is not cached.
skip_if_mm285_manifest_missing <- function() {
  skip_if_not_installed("sesameData")
  skip_if_not(SEMseeker:::.anno_manifest_available_check("MM285"), "MM285 manifest not in the sesameData cache")
}

# ---------------------------------------------------------------------------
# Organism of a run
# ---------------------------------------------------------------------------

test_that("the organism and its service codes follow the assembly", {
  expect_identical(SEMseeker:::anno_organism_get("hg38")[c("name", "symbol_db", "webgestalt", "taxonomy_id")],
                   list(name = "Homo sapiens", symbol_db = "org.Hs.eg.db", webgestalt = "hsapiens", taxonomy_id = 9606L))
  expect_identical(SEMseeker:::anno_organism_get("mm10")[c("name", "symbol_db", "webgestalt", "taxonomy_id")],
                   list(name = "Mus musculus", symbol_db = "org.Mm.eg.db", webgestalt = "mmusculus", taxonomy_id = 10090L))
  expect_error(SEMseeker:::anno_organism_get("rn6"), "no organism is known")
})

test_that("mouse gene ids map to mouse symbols", {
  skip_if_not_installed("org.Mm.eg.db")
  # Entrez 497097 is Xkr4 and 20683 is Sp1, read in org.Mm.eg.db on 2026-12-03
  expect_identical(SEMseeker:::.anno_entrez_symbol_map(c("497097", "20683"), "mm10"), c("Xkr4", "Sp1"))
})

# ---------------------------------------------------------------------------
# Islands have no source on mm10
# ---------------------------------------------------------------------------

test_that("ISLAND on mm10 is refused, and ALL leaves it out", {
  expect_error(SEMseeker:::.sem_regions_check(c("GENE", "ISLAND"), NULL, "mm10"), "cannot be built on mm10")
  expect_silent(SEMseeker:::.sem_regions_check(c("GENE", "ISLAND"), NULL, "hg38"))

  result_folder <- sem_test_folder()
  on.exit({ SEMseeker:::core_env_close(); unlink(result_folder, recursive = TRUE) }, add = TRUE)
  SEMseeker:::core_env_init(result_folder = result_folder, parallel_strategy = "sequential", genome_build = "mm10",
                            areas = "ALL", start_fresh = TRUE)
  run_areas <- unique(SEMseeker:::core_env_get()$keys_areas_subareas$AREA)
  expect_false("ISLAND" %in% run_areas)
  expect_true("GENE" %in% run_areas)
})

# ---------------------------------------------------------------------------
# Replicates averaged per locus
# ---------------------------------------------------------------------------

test_that("replicates on the same locus are averaged, replicates on different loci stay apart", {
  collapse_keys <- c(cg00000001_TC11 = "cg00000001", cg00000001_TC12 = "cg00000001",
                     cg00000002_BC11 = "cg00000002@1_100", cg00000002_BC21 = "cg00000002@1_900")
  replicate_values <- matrix(c(0.10, 0.30, 0.50, 0.70), ncol = 1, dimnames = list(names(collapse_keys), "S1"))
  collapsed <- SEMseeker:::anno_replicate_collapse(replicate_values, collapse_keys)

  expect_identical(rownames(collapsed), c("cg00000001", "cg00000002@1_100", "cg00000002@1_900"))
  expect_equal(collapsed[, "S1"], c(0.20, 0.50, 0.70), ignore_attr = TRUE)
  expect_identical(attr(collapsed, "replicates_collapsed"), 1L)
})

test_that("the MM285 collapse keys name each locus of a multi-locus id", {
  skip_on_cran()
  skip_if_mm285_manifest_missing()
  collapse_keys <- SEMseeker:::anno_probe_id_collapse_key_get("MM285")
  # read from the manifest on 2026-12-03: TO11 and TO21 share chr1:84959276,
  # BC11 sits on chr1:85033192, BC21 and TC11 share chr1:85545396
  expect_identical(unname(collapse_keys[c("cg37166802_TO11", "cg37166802_TO21", "cg37166802_BC11", "cg37166802_BC21",
                                          "cg37166802_TC11")]),
                   c("cg37166802@1_84959276", "cg37166802@1_84959276", "cg37166802@1_85033192", "cg37166802@1_85545396",
                     "cg37166802@1_85545396"))
  expect_false(any(grepl("^rs", names(collapse_keys))))
})

# ---------------------------------------------------------------------------
# Recognition and assembly
# ---------------------------------------------------------------------------

test_that("MM285 ids are recognised and run on mm10", {
  skip_on_cran()
  skip_if_mm285_manifest_missing()
  utils::data("test_signal_gse297193", package = "SEMseeker", envir = environment())
  mouse_ids <- rownames(test_signal_gse297193)
  expect_identical(SEMseeker:::.anno_manifest_tech_detect(mouse_ids), "MM285")
  expect_identical(SEMseeker:::.sem_genome_build_resolve(test_signal_gse297193, "auto", NULL, NULL), "mm10")
  expect_error(SEMseeker:::.sem_genome_build_resolve(test_signal_gse297193, "auto", NULL, "hg38"), "does not match")
})

# ---------------------------------------------------------------------------
# End to end on real MM285 values (GSE297193, chromosome 18)
# ---------------------------------------------------------------------------

test_that("semseeker() runs an MM285 matrix on mm10, one row per locus, mouse gene areas", {
  skip_on_cran()
  skip_if_mm285_manifest_missing()
  skip_if_not_installed("TxDb.Mmusculus.UCSC.mm10.knownGene")
  skip_if_not_installed("org.Mm.eg.db")
  utils::data("test_signal_gse297193", "test_samplesheet_gse297193", package = "SEMseeker", envir = environment())
  result_folder <- sem_test_folder()
  on.exit({ SEMseeker:::core_env_close(); unlink(result_folder, recursive = TRUE) }, add = TRUE)

  SEMseeker::semseeker(reference_mode = "all", input = test_signal_gse297193, sample_sheet = test_samplesheet_gse297193,
                       result_folder = result_folder, parallel_strategy = "sequential", areas = c("PROBE", "GENE"),
                       subareas = c("WHOLE", "BODY"))

  session <- readRDS(file.path(result_folder, "Log", "session_info.rds"))
  expect_identical(session$tech, "MM285")
  expect_identical(session$genome_build, "mm10")
  metadata <- jsonlite::fromJSON(file.path(result_folder, "session_metadata.json"))
  expect_identical(metadata$organism, "Mus musculus")

  # the run drops all-missing rows before collapsing, so the counts depend on
  # the missing values of the fixture and are not fixed here
  journal_text <- paste(readLines(file.path(result_folder, "Log", "lab_journal.log")), collapse = "\n")
  expect_match(journal_text, "replicate probe rows collapsed by mean onto [0-9]+ loci")
  expect_match(journal_text, "organism Mus musculus")
  probe_pivot <- nanoparquet::read_parquet(file.path(result_folder, "Data", "Pivots", "SIGNAL",
                                                     "SIGNAL_BETA_INSTANCE_PROBE_WHOLE_VALUE_MM10.parquet"))
  expect_false(anyDuplicated(probe_pivot$AREA) > 0L)
  expect_true(file.exists(file.path(result_folder, "Data", "Pivots", "SIGNAL", "SIGNAL_BETA_INSTANCE_GENE_BODY_MEAN_MM10.parquet")))
})

# ---------------------------------------------------------------------------
# A missing MM285 cache never stops a human run
# ---------------------------------------------------------------------------

test_that("without the MM285 manifest, human and coordinate ids are detected as before", {
  local_mocked_bindings(.anno_manifest_available_check = function(tech) tech != "MM285", .package = "SEMseeker")
  expect_identical(SEMseeker:::.anno_manifest_tech_detect("ZZZ_not_a_probe"), "")
  expect_identical(SEMseeker:::.anno_manifest_tech_detect(c("chr1_10468", "chr1_10470")), "")
  skip_if_not_installed("IlluminaHumanMethylation450kanno.ilmn12.hg19")
  # three ids of the 450K manifest and one unknown: the human manifests hold
  # most of them, so the mouse manifest is not needed
  expect_identical(SEMseeker:::.anno_manifest_tech_detect(c("cg00000029", "cg00000108", "cg00000109", "ZZZ_not_a_probe")),
                   "K450")
})

test_that("without the MM285 manifest, a run that may be mouse stops and names the resource to cache", {
  local_mocked_bindings(.anno_manifest_available_check = function(tech) tech != "MM285", .package = "SEMseeker")
  expect_error(SEMseeker:::.anno_manifest_tech_detect(c("cg37166802_TO11", "cg37166802_BC11")),
               "sesameDataCache\\(\"MM285.address\"\\)")
  expect_error(SEMseeker:::.anno_manifest_tech_detect("ZZZ_not_a_probe", "mm10"), "sesameDataCache")
  mouse_values <- matrix(0.5, nrow = 2, ncol = 1, dimnames = list(c("cg37166802_TO11", "cg37166802_BC11"), "M01"))
  expect_error(SEMseeker:::.sem_genome_build_resolve(mouse_values, "auto", "MM285", NULL), "sesameDataCache")
})
