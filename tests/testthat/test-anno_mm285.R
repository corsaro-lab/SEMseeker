# Mouse Methylation BeadChip (MM285) on mm10, and the organism of a run.
#
# The organism is derived from the assembly and gives each service its own
# code; the MM285 manifest comes from sesameData; replicates are averaged per
# locus, and the MM285 has base ids whose replicates sit on different loci.
#
# Expected values are written by hand: the organism codes from the services'
# documentation, the loci of cg37166802 read from the manifest when the choice
# was made (2026-12-03), the means of the collapse computed on paper.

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
  expect_identical(SEMseeker:::.anno_entrez_to_symbol(c("497097", "20683"), "mm10"), c("Xkr4", "Sp1"))
})

# ---------------------------------------------------------------------------
# Islands have no source on mm10
# ---------------------------------------------------------------------------

test_that("ISLAND on mm10 is refused, and ALL leaves it out", {
  expect_error(SEMseeker:::.sem_regions_check(c("GENE", "ISLAND"), NULL, "mm10"), "cannot be built on mm10")
  expect_silent(SEMseeker:::.sem_regions_check(c("GENE", "ISLAND"), NULL, "hg38"))

  result_folder <- sem_test_folder()
  on.exit({ SEMseeker:::core_close_env(); unlink(result_folder, recursive = TRUE) }, add = TRUE)
  SEMseeker:::core_init_env(result_folder = result_folder, parallel_strategy = "sequential", genome_build = "mm10",
                            areas = "ALL", start_fresh = TRUE)
  run_areas <- unique(SEMseeker:::core_get_session_info()$keys_areas_subareas$AREA)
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
  collapsed <- SEMseeker:::anno_replicates_collapse(replicate_values, collapse_keys)

  expect_identical(rownames(collapsed), c("cg00000001", "cg00000002@1_100", "cg00000002@1_900"))
  expect_equal(collapsed[, "S1"], c(0.20, 0.50, 0.70), ignore_attr = TRUE)
  expect_identical(attr(collapsed, "replicates_collapsed"), 1L)
})

test_that("the MM285 collapse keys name each locus of a multi-locus id", {
  skip_on_cran()
  skip_if_not_installed("sesameData")
  collapse_keys <- SEMseeker:::anno_probe_collapse_keys("MM285")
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
  skip_if_not_installed("sesameData")
  utils::data("test_signal_gse297193", package = "SEMseeker", envir = environment())
  mouse_ids <- rownames(test_signal_gse297193)
  expect_identical(SEMseeker:::.anno_detect_tech_from_anno(mouse_ids), "MM285")
  expect_identical(SEMseeker:::.sem_genome_build_resolve(test_signal_gse297193, "auto", NULL, NULL), "mm10")
  expect_error(SEMseeker:::.sem_genome_build_resolve(test_signal_gse297193, "auto", NULL, "hg38"), "does not match")
})

# ---------------------------------------------------------------------------
# End to end on real MM285 values (GSE297193, chromosome 18)
# ---------------------------------------------------------------------------

test_that("semseeker() runs an MM285 matrix on mm10, one row per locus, mouse gene areas", {
  skip_on_cran()
  skip_if_not_installed("sesameData")
  skip_if_not_installed("TxDb.Mmusculus.UCSC.mm10.knownGene")
  skip_if_not_installed("org.Mm.eg.db")
  utils::data("test_signal_gse297193", "test_samplesheet_gse297193", package = "SEMseeker", envir = environment())
  result_folder <- sem_test_folder()
  on.exit({ SEMseeker:::core_close_env(); unlink(result_folder, recursive = TRUE) }, add = TRUE)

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
