test_that("sem_population_analyze", {

  tempFolder <- sem_test_folder()
  ssEnv <- SEMseeker:::core_env_init(tempFolder, parallel_strategy = parallel_strategy, inpute="median")

  ####################################################################################

  tt <- SEMseeker:::core_meth_tech_get(signal_data)

  ####################################################################################

  if (!exists("signal_thresholds"))
  {
    signal_data <- SEMseeker:::sem_missing_value_impute(signal_data)
    signal_thresholds <<- SEMseeker:::sem_threshold_range_get(signal_data, batch_id)
  }
  probe_features <<- probe_features[probe_features$PROBE %in% rownames(signal_data), ]

  mySampleSheet <- mySampleSheet[mySampleSheet$Sample_Group!="Reference",]
  sp <- SEMseeker:::sem_population_analyze(
    signal_data=signal_data,
    signal_thresholds = signal_thresholds,
    sample_sheet = mySampleSheet,
    probe_features = probe_features
  )

  # sem_population_analyze writes bed files rather than returning a data.frame; verify output was created
  data_dir <- file.path(tempFolder, "Data")
  testthat::expect_true(dir.exists(data_dir))
  testthat::expect_true(length(list.files(data_dir, recursive = TRUE)) > 0)


  ####################################################################################

  SEMseeker:::core_env_close()
  unlink(tempFolder,recursive = TRUE)

})

