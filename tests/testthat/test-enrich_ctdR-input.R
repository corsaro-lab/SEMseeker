# What the ctdR backend hands to ctdR, and how gene names become Entrez ids.
#
# Four defects lived here: the table reached ctdR under column names it refuses
# (entrez_ids/pvalue instead of EntrezID), only the significant genes reached it
# (so the background fell back on every gene in CTD), the figure filter threw the
# subarea filter away, and names that are aliases on old manifests never got an
# Entrez id. Expected values are written by hand from the fixtures, never computed
# by calling the code under test again.

.ctdR_results_fixture <- function() {
  data.frame(
    AREA_OF_TEST = c("G1", "G1", "G2", "G3", "G4", "G5"),
    ENTREZID     = c("101", "101", "102", "103", NA, "105"),
    SUBAREA      = c("BODY", "TSS200", "BODY", "WHOLE", "BODY", "BODY"),
    FIGURE       = c("HYPER", "HYPER", "HYPO", "HYPER", "HYPER", "HYPER"),
    PVALUE_ADJ_ALL_BH = c(0.01, 0.03, 0.20, 0.001, 0.02, 0.90),
    stringsAsFactors = FALSE)
}

test_that("the ctdR input keeps every tested gene of the key, under the columns ctdR requires", {
  results_inference <- .ctdR_results_fixture()

  # BODY + HYPER: G1 (0.01), G5 (0.90, not significant but tested, so background);
  # G2 is HYPO, G3 is WHOLE, G4 has no Entrez id.
  ctd_input <- SEMseeker:::.enrich_ctdR_input_build(results_inference, data.frame(SUBAREA = "BODY", FIGURE = "HYPER"), "PVALUE_ADJ_ALL_BH")
  expect_identical(colnames(ctd_input), c("EntrezID", "PValue"))
  expect_identical(ctd_input$EntrezID, c("101", "105"))
  expect_equal(ctd_input$PValue, c(0.01, 0.90))
})

test_that("the figure filter does not undo the subarea filter", {
  results_inference <- .ctdR_results_fixture()

  # TSS200 + HYPER_HYPO: only the TSS200 row of G1. Before the fix the figure
  # filter restarted from the whole table and returned G1, G2, G3 and G5.
  ctd_input <- SEMseeker:::.enrich_ctdR_input_build(results_inference, data.frame(SUBAREA = "TSS200", FIGURE = "HYPER_HYPO"), "PVALUE_ADJ_ALL_BH")
  expect_identical(ctd_input$EntrezID, "101")
  expect_equal(ctd_input$PValue, 0.03)
})

test_that("a gene tested in several subareas enters once, with the mean of its p-values", {
  results_inference <- .ctdR_results_fixture()

  # ALL_SUBAREAS excludes WHOLE; G1 appears in BODY (0.01) and TSS200 (0.03).
  ctd_input <- SEMseeker:::.enrich_ctdR_input_build(results_inference, data.frame(SUBAREA = "ALL_SUBAREAS", FIGURE = "HYPER"), "PVALUE_ADJ_ALL_BH")
  expect_identical(ctd_input$EntrezID, c("101", "105"))
  expect_equal(ctd_input$PValue, c(0.02, 0.90))
})

test_that("no tested gene with an Entrez id gives no input", {
  results_inference <- .ctdR_results_fixture()
  results_inference$ENTREZID <- NA_character_
  expect_null(SEMseeker:::.enrich_ctdR_input_build(results_inference, data.frame(SUBAREA = "BODY", FIGURE = "HYPER"), "PVALUE_ADJ_ALL_BH"))
  expect_null(SEMseeker:::.enrich_ctdR_input_build(data.frame(), data.frame(SUBAREA = "BODY", FIGURE = "HYPER"), "PVALUE_ADJ_ALL_BH"))
})

test_that("gene names resolve to Entrez through the symbol, then through an alias that names one gene only", {
  skip_if_not_installed("org.Hs.eg.db")
  skip_if_not_installed("AnnotationDbi")

  result_folder <- sem_test_folder()
  SEMseeker:::core_env_init(result_folder, parallel_strategy = "sequential", genome_build = "hg19")
  on.exit({ SEMseeker:::core_env_close(); unlink(result_folder, recursive = TRUE) }, add = TRUE)

  # TP53 official symbol (7157); P53 and HER2 aliases of one gene each (TP53
  # 7157, ERBB2 2064); NEU alias of both ERBB2 and NEU1, so left unresolved;
  # a WGBS coordinate and NA are not genes.
  gene_names <- c("TP53", "P53", "HER2", "NEU", "chr1_100_200", NA, "TP53")
  expect_identical(SEMseeker:::assoc_result_entrez_get(gene_names),
                   c("7157", "7157", "2064", NA, NA, NA, "7157"))
})

test_that("a table of aliases only still resolves: the lookup does not fail on its invalid symbols", {
  skip_if_not_installed("org.Hs.eg.db")
  skip_if_not_installed("AnnotationDbi")

  result_folder <- sem_test_folder()
  SEMseeker:::core_env_init(result_folder, parallel_strategy = "sequential", genome_build = "hg19")
  on.exit({ SEMseeker:::core_env_close(); unlink(result_folder, recursive = TRUE) }, add = TRUE)

  expect_identical(SEMseeker:::assoc_result_entrez_get(c("P53", "chr1_100_200")), c("7157", NA))
})

test_that("ctdR accepts the input and returns the columns SEMseeker ranks on", {
  skip_if_not_installed("ctdR")
  skip_if_not_installed("org.Hs.eg.db")
  ctd_namespace <- asNamespace("ctdR")
  ctd_cache_present <- tryCatch(ctd_namespace$.ctd_cache_has(ctd_namespace$.ctd_bfc(ctd_namespace$.ctd_cache_dir()), "ChemicalName_GeneEntrezIds"),
                                error = function(e) FALSE)
  skip_if_not(isTRUE(ctd_cache_present), "the CTD data are not imported in this ctdR cache")

  result_folder <- sem_test_folder()
  ssEnv <- SEMseeker:::core_env_init(result_folder, parallel_strategy = "sequential", genome_build = "hg19")
  on.exit({ SEMseeker:::core_env_close(); unlink(result_folder, recursive = TRUE) }, add = TRUE)

  # 400 tested genes, the first 40 below alpha.
  tested_entrez <- head(AnnotationDbi::keys(org.Hs.eg.db::org.Hs.eg.db, keytype = "ENTREZID"), 400)
  results_inference <- data.frame(ENTREZID = tested_entrez, SUBAREA = "BODY", FIGURE = "HYPER",
                                  PVALUE_ADJ_ALL_BH = c(rep(0.001, 40), rep(0.5, 360)), stringsAsFactors = FALSE)
  ctd_input <- SEMseeker:::.enrich_ctdR_input_build(results_inference, data.frame(SUBAREA = "BODY", FIGURE = "HYPER"), "PVALUE_ADJ_ALL_BH")

  result_pathway <- suppressMessages(ctdR::enrichment_CTD(ctd_input, method = "ORA", gene_id_type = "entrez", alpha = 0.05, alpha_column = "PValue"))
  ctd_format <- ssEnv$key_enrichment_format[ssEnv$key_enrichment_format$label == "ctdR", ]
  expect_true(all(c(ctd_format$column_of_id, ctd_format$column_of_description, ctd_format$column_of_adj_pvalue,
                    ctd_format$column_of_enrichment, ctd_format$column_of_pvalue) %in% colnames(result_pathway)))
})
