test_that("anno_chr_start_sort", {


  tempFolder <- sem_test_folder()
  probe_features$ABSOLUTE <- paste(probe_features$CHR, probe_features$START, sep="_")

  #order not matching
  second <- SEMseeker:::anno_chr_start_sort( probe_features[order(probe_features$START),])

  testthat::expect_true( SEMseeker:::util_order_match_check( SEMseeker:::anno_chr_start_sort(probe_features)$ABSOLUTE,second$ABSOLUTE))

  ####################################################################################

  # SEMseeker:::core_env_close()
}
)
