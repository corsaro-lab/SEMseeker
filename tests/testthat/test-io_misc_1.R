## Coverage for previously-untested IO / PIVOT helpers.
##
## Covered:
##   io_text_decimal_separator_guess()   comma-vs-period heuristic on first 5 lines
##   .io_coord_cols_find()          CHR/START/END column detection + aliases
##   .io_coord_probe_id_make()            synthetic "{CHR}_{START}" probe id
##   io_file_name_inference_compose()       inference-result path assembly (session)
##   io_latex_table_save()          data.frame -> .tex via xtable
##

# ---------------------------------------------------------------------------
# io_text_decimal_separator_guess
# ---------------------------------------------------------------------------

test_that("io_text_decimal_separator_guess picks the majority separator", {
  f_comma  <- tempfile(fileext = ".csv")
  f_period <- tempfile(fileext = ".csv")
  on.exit(unlink(c(f_comma, f_period)), add = TRUE)
  writeLines(c("1,5", "2,3", "4,1"), f_comma)
  writeLines(c("1.5", "2.3", "4.1"), f_period)

  expect_equal(SEMseeker:::io_text_decimal_separator_guess(f_comma),  ",")
  expect_equal(SEMseeker:::io_text_decimal_separator_guess(f_period), ".")
})

# ---------------------------------------------------------------------------
# .io_coord_cols_find
# ---------------------------------------------------------------------------

test_that(".io_coord_cols_find detects coordinate columns and aliases", {
  d1 <- data.frame(CHR = "chr1", START = 100L, s1 = 0.5)
  expect_equal(SEMseeker:::.io_coord_cols_find(d1),
               list(chr = "CHR", start = "START", end = NA_character_))

  d2 <- data.frame(CHR = "chr1", START = 100L, END = 101L, s1 = 0.5)
  expect_equal(SEMseeker:::.io_coord_cols_find(d2)$end, "END")

  d3 <- data.frame(seqnames = "chr1", pos = 100L, s1 = 0.5)  # bedmethyl-style aliases
  cols <- SEMseeker:::.io_coord_cols_find(d3)
  expect_equal(cols$chr,   "seqnames")
  expect_equal(cols$start, "pos")

  d_none <- data.frame(s1 = 0.5, s2 = 0.3)
  expect_null(SEMseeker:::.io_coord_cols_find(d_none))
})

# ---------------------------------------------------------------------------
# .io_coord_probe_id_make
# ---------------------------------------------------------------------------

test_that(".io_coord_probe_id_make strips the chr prefix and joins with START", {
  expect_equal(
    SEMseeker:::.io_coord_probe_id_make(c("chr1", "chrX"), c(10000L, 543200L)),
    c("1_10000", "X_543200"))
})

# ---------------------------------------------------------------------------
# io_file_name_inference_compose
# ---------------------------------------------------------------------------

test_that("io_file_name_inference_compose assembles a marker path", {
  tf <- sem_test_folder()
  SEMseeker:::core_env_init(result_folder = tf, start_fresh = TRUE)
  on.exit({ SEMseeker:::core_env_close(); unlink(tf, recursive = TRUE) }, add = TRUE)

  detail <- list(
    covariates            = "",
    covariates_dummy      = "",
    covariates_pca        = FALSE,
    family_test           = "gaussian",
    transformation_y      = "",
    independent_variable  = "AGE",
    transformation_x      = "",
    samples_sql_condition = NULL
  )

  path <- SEMseeker:::io_file_name_inference_compose(detail, marker = "MUTATIONS",
                                             folder = tf, file_extension = "csv")

  expect_type(path, "character")
  expect_length(path, 1L)
  # DEPTH left the path with the concept it named.
  expect_false(grepl("DEPTH", path, ignore.case = TRUE))
  expect_match(path, "MUTATIONS", ignore.case = TRUE)
  expect_match(path, "\\.csv$", ignore.case = TRUE)
})

# transformation_x is optional. The schema validator fills an absent optional
# column with NA, and this function compared it with "scale" inside an if(),
# which stops on NA ("missing value where TRUE/FALSE needed"). Every other test
# passed the column, so a request that left it out failed only in use. The
# request here is the validator's own output, not a hand-built list, because
# that is what the analysis hands to this function.
test_that("io_file_name_inference_compose accepts a request without transformation_x", {
  tf <- sem_test_folder()
  SEMseeker:::core_env_init(result_folder = tf, start_fresh = TRUE)
  on.exit({ SEMseeker:::core_env_close(); unlink(tf, recursive = TRUE) }, add = TRUE)

  request <- SEMseeker:::assoc_validate_inference_schema(data.frame(
    independent_variable = "AGE",
    family_test          = "gaussian",
    transformation_y     = "none",
    scope                = "INSTANCE",
    aggregation          = "SUM",
    stringsAsFactors     = FALSE))
  expect_true(is.na(request$transformation_x))

  path <- SEMseeker:::io_file_name_inference_compose(request[1, ], marker = "MUTATIONS",
                                             folder = tf, file_extension = "csv",
                                             skip_dir_create = TRUE)
  expect_match(basename(path), "^MUTATIONS_AGE_", ignore.case = TRUE)
  expect_false(grepl("_SCALED", path, ignore.case = TRUE))

  # A request that asks for scaling still gets the scaled name.
  request$transformation_x <- "scale"
  scaled <- SEMseeker:::io_file_name_inference_compose(request[1, ], marker = "MUTATIONS",
                                               folder = tf, file_extension = "csv",
                                               skip_dir_create = TRUE)
  expect_match(basename(scaled), "AGE_SCALED", ignore.case = TRUE)
})

# ---------------------------------------------------------------------------
# io_latex_table_save
# ---------------------------------------------------------------------------

test_that("io_latex_table_save writes a .tex table with the caption", {
  skip_if_not_installed("xtable")
  csv <- tempfile(fileext = ".csv")
  tex <- sub("\\.csv$", ".tex", csv)
  on.exit(unlink(c(csv, tex)), add = TRUE)

  df <- data.frame(GENE_NAME = c("TP53", "BRCA1"), P_VALUE = c("0.01", "0.20"))
  SEMseeker:::io_latex_table_save(df, csv, caption = "My caption")

  expect_true(file.exists(tex))
  contents <- paste(readLines(tex), collapse = "\n")
  expect_match(contents, "\\\\begin\\{table\\}")
  expect_match(contents, "My caption")
})
