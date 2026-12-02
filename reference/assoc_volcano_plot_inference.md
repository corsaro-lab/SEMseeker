# Volcano plot of association results for one inference_detail row.

Reads the inference CSV that corresponds to the given
\`inference_detail\` row (already written by \`association_analysis()\`
into \`\<result_folder\>/Inference/\`), keeps the rows of the request's
\`scope\` and \`aggregation\`, and writes PNG volcanoes under
\`\<result_folder\>/Chart/VOLCANO/\`. The y axis is the adjusted p-value
(\`-log10\`); the x axis is the estimate of the tested coefficient for
the regression families and, for the two-group tests, which estimate no
coefficient, the difference of the means (`t.test`) or the rank-biserial
correlation, 2A - 1 (`wilcoxon`): both are zero under the null.

## Usage

``` r
assoc_volcano_plot_inference(
  inference_detail,
  result_folder,
  markers = NULL,
  pvalue_column = NULL,
  alpha = 0.05,
  top_n_label = 20L,
  width = 9,
  height = 9,
  units = "in",
  dpi = NULL,
  overwrite = FALSE
)
```

## Arguments

- inference_detail:

  A single row of \`inference_details\` (data.frame or list) - the same
  shape consumed by \`association_analysis()\`. Must carry
  \`independent_variable\`, \`family_test\`, \`covariates\`,
  \`covariates_dummy\`, \`transformation_y\`, \`areas_sql_condition\`,
  \`samples_sql_condition\`.

- result_folder:

  Project results folder (e.g. \`~/.../results/GSE225845\`). The
  function reads CSVs from \`\<result_folder\>/Inference/\` and writes
  PNGs under \`\<result_folder\>/Chart/VOLCANO/\`.

- markers:

  Character vector of marker names to plot for this scheda (e.g.
  \`c("SIGNAL","DELTARP","DELTARQ")\` for limma_2 PROBE). If NULL,
  inferred from the CSVs that exist in \`Inference/\` matching this
  scheda's metadata.

- pvalue_column:

  Name of the p-value column to plot on the y axis. NULL lets the
  function pick the adjusted column matching the inference request

- alpha:

  Significance threshold drawn as a horizontal dashed line at
  \`-log10(alpha)\`. Points with \`PVALUE_ADJ \<= alpha\` are coloured
  red (significant), the rest grey (non-significant). Default 0.05.

- top_n_label:

  How many of the top-significant points (by lowest \`PVALUE_ADJ\`) get
  an \`AREA_OF_TEST\` text label. Default 20. Set to 0 to disable
  labels.

- width, height, units:

  Passed to \`ggplot2::ggsave()\`. Default 9 × 9 inches.

- dpi:

  Plot resolution. Defaults to \`ssEnv\$plot_resolution_ppi\` (typically
  600).

- overwrite:

  If FALSE (default) skip PNGs that already exist.

## Value

Invisibly, a character vector of the PNG paths written (or that would
have been written, when \`overwrite = FALSE\` and the file already
exists).

## Details

The two scopes are drawn differently. At \`scope = "INSTANCE"\` (a
differential analysis) there is one plot per region class and figure,
and a point per instance (gene, island, probe), named

\`\<inference file name\>\_\<AREA\>\_\<SUBAREA\>\_\<FIGURE\>.png\`

At \`scope = "SAMPLE"\` (the epimutation burden) there is one plot per
marker, and a point per region class and figure, named

\`\<inference file name\>\_SAMPLE\_\<AGGREGATION\>.png\`

(passed through \`core_name_cleaning()\` which uppercases + replaces
comparison operators with \`\_GT\_\` / \`\_LT\_\` / \`\_EQ\_\` etc.)

## Examples

``` r
# \donttest{
# The demo result folder ships with the package; work on a copy.
result_folder <- file.path(tempdir(), "volcano_example")
dir.create(result_folder, showWarnings = FALSE)
file.copy(system.file("extdata", "demo_results", package = "SEMseeker"),
          result_folder, recursive = TRUE)
#> [1] TRUE
result_folder <- file.path(result_folder, "demo_results")
request <- data.frame(independent_variable = "Sample_Group",
                      family_test = "t.test", transformation_y = "none",
                      scope = "INSTANCE", aggregation = "MEAN",
                      filter_p_value = FALSE)
association_analysis(request, result_folder = result_folder,
                     parallel_strategy = "sequential", markers = "DELTARP",
                     areas = "GENE", subareas = "WHOLE",
                     multiple_test_adj = "BH")
#> Warning: future::availableCores() is deprecated. Please use the identical parallelly::availableCores() instead [pkgdown::build_site_github_pages() -> pkgdown::build_site() -> pkgdown::build_site_local() -> pkgdown::build_reference() -> pkgdown::unwrap_purrr_error() -> base::withCallingHandlers() -> purrr::map() -> purrr::map_() -> purrr::with_indexed_errors() -> base::withCallingHandlers() -> purrr::call_with_cleanup() -> pkgdown::.f() -> base::withCallingHandlers() -> pkgdown::data_reference_topic() -> pkgdown::run_examples() -> pkgdown::highlight_examples() -> downlit::evaluate_and_highlight() -> evaluate::evaluate() -> base::withRestarts() -> withRestartList() -> withOneRestart() -> doWithOneRestart() -> withRestartList() -> withOneRestart() -> doWithOneRestart() -> evaluate::with_handlers() -> base::eval() -> eval() -> base::withCallingHandlers() -> base::withVisible() -> base::eval() -> eval() -> SEMseeker::association_analysis() -> SEMseeker::core_init_env() -> SEMseeker::core_parallel_session() -> future::availableCores()]
#> ##############################################################################
#> Wed Dec 02 11:49:20 2026 SEMseeker will perform the association analysys for project 
#>  in /private/var/folders/q2/p1t6rgxj5fj32g1dc7dmd49r0000gn/T/Rtmp6qoTeF/volcano_example/demo_results/Data 
#> ##############################################################################
#> Setting options('download.file.method.GEOquery'='auto')
#> Setting options('GEOquery.inmemory.gpl'=FALSE)
#> Warning: Detected a foreach(..., .export = c(“cols”, “family_test”, “covariates”, “independent_variable”, “tempDataFrame”, “independent_variable1stLevel”, “independent_variable2ndLevel”, “key”, “transformation_y”, “assoc_exact_pvalue”, “g_end”, “io_data_preparation”, “apply_stat_model_sig.formula”, “assoc_quantreg_permutation_model”, “assoc_apply_stat_model_sig_formula”, “data_distribution_info”, “assoc_glm_model”, “assoc_test_model”, “assoc_test_model_paired”, “Breusch_Pagan_pvalue”, “progress_bar”, “progression_index”, “progression”, “progressor_uuid”, “owner_session_uuid”, “trace”, “signal_values”, “ssEnv”, “g_start”, “assoc_execute_model”, “assoc_is_family_dicotomic”, “core_log_event”, “mediate”, “mediation”, “core_get_session_info”, “core_update_session_info”, “samples_sql_condition”, “safe_to_real”)) call where '.export' might lack one or more variables of which some might be false positives: “n_burden”
#> Warning: `aes_string()` was deprecated in ggplot2 3.0.0.
#> ℹ Please use tidy evaluation idioms with `aes()`.
#> ℹ See also `vignette("ggplot2-in-packages")` for more information.
#> ℹ The deprecated feature was likely used in the SEMseeker package.
#>   Please report the issue at <https://github.com/corsaro-lab/SEMseeker/issues>.
#> Warning: Computation failed in `stat_summary()`.
#> Caused by error in `fun.data()`:
#> ! The package "Hmisc" is required.
#> Warning: Computation failed in `stat_summary()`.
#> Caused by error in `fun.data()`:
#> ! The package "Hmisc" is required.
#> Warning: Computation failed in `stat_summary()`.
#> Caused by error in `fun.data()`:
#> ! The package "Hmisc" is required.
#> Warning: Computation failed in `stat_summary()`.
#> Caused by error in `fun.data()`:
#> ! The package "Hmisc" is required.
#> Warning: Computation failed in `stat_summary()`.
#> Caused by error in `fun.data()`:
#> ! The package "Hmisc" is required.
#> Warning: Computation failed in `stat_summary()`.
#> Caused by error in `fun.data()`:
#> ! The package "Hmisc" is required.
#> Warning: Computation failed in `stat_summary()`.
#> Caused by error in `fun.data()`:
#> ! The package "Hmisc" is required.
#> Warning: Computation failed in `stat_summary()`.
#> Caused by error in `fun.data()`:
#> ! The package "Hmisc" is required.
#> Warning: Detected a foreach(..., .export = c(“cols”, “family_test”, “covariates”, “independent_variable”, “tempDataFrame”, “independent_variable1stLevel”, “independent_variable2ndLevel”, “key”, “transformation_y”, “assoc_exact_pvalue”, “g_end”, “io_data_preparation”, “apply_stat_model_sig.formula”, “assoc_quantreg_permutation_model”, “assoc_apply_stat_model_sig_formula”, “data_distribution_info”, “assoc_glm_model”, “assoc_test_model”, “assoc_test_model_paired”, “Breusch_Pagan_pvalue”, “progress_bar”, “progression_index”, “progression”, “progressor_uuid”, “owner_session_uuid”, “trace”, “signal_values”, “ssEnv”, “g_start”, “assoc_execute_model”, “assoc_is_family_dicotomic”, “core_log_event”, “mediate”, “mediation”, “core_get_session_info”, “core_update_session_info”, “samples_sql_condition”, “safe_to_real”)) call where '.export' might lack one or more variables of which some might be false positives: “n_burden”
#> Warning: Computation failed in `stat_summary()`.
#> Caused by error in `fun.data()`:
#> ! The package "Hmisc" is required.
#> Warning: Computation failed in `stat_summary()`.
#> Caused by error in `fun.data()`:
#> ! The package "Hmisc" is required.
#> Warning: Computation failed in `stat_summary()`.
#> Caused by error in `fun.data()`:
#> ! The package "Hmisc" is required.
#> Warning: Computation failed in `stat_summary()`.
#> Caused by error in `fun.data()`:
#> ! The package "Hmisc" is required.
#> Warning: Computation failed in `stat_summary()`.
#> Caused by error in `fun.data()`:
#> ! The package "Hmisc" is required.
#> Warning: Computation failed in `stat_summary()`.
#> Caused by error in `fun.data()`:
#> ! The package "Hmisc" is required.
# association_analysis() draws the volcano already; called again, it
# redraws it and returns the paths.
assoc_volcano_plot_inference(request, result_folder = result_folder,
                             markers = "DELTARP", overwrite = TRUE)
#> Warning: future::availableCores() is deprecated. Please use the identical parallelly::availableCores() instead [pkgdown::build_site_github_pages() -> pkgdown::build_site() -> pkgdown::build_site_local() -> pkgdown::build_reference() -> pkgdown::unwrap_purrr_error() -> base::withCallingHandlers() -> purrr::map() -> purrr::map_() -> purrr::with_indexed_errors() -> base::withCallingHandlers() -> purrr::call_with_cleanup() -> pkgdown::.f() -> base::withCallingHandlers() -> pkgdown::data_reference_topic() -> pkgdown::run_examples() -> pkgdown::highlight_examples() -> downlit::evaluate_and_highlight() -> evaluate::evaluate() -> base::withRestarts() -> withRestartList() -> withOneRestart() -> doWithOneRestart() -> withRestartList() -> withOneRestart() -> doWithOneRestart() -> evaluate::with_handlers() -> base::eval() -> eval() -> base::withCallingHandlers() -> base::withVisible() -> base::eval() -> eval() -> SEMseeker::assoc_volcano_plot_inference() -> SEMseeker::core_init_env() -> SEMseeker::core_parallel_session() -> future::availableCores()]
# }
```
