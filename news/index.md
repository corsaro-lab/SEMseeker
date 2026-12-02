# Changelog

## semseeker 0.99.6

### Breaking changes

- **[`assoc_bayes_analysis()`](https://corsaro-lab.github.io/SEMseeker/reference/assoc_bayes_analysis.md),
  [`diagnostic_performance()`](https://corsaro-lab.github.io/SEMseeker/reference/diagnostic_performance.md)
  and
  [`meta_association_across_studies()`](https://corsaro-lab.github.io/SEMseeker/reference/meta_association_across_studies.md)
  are no longer exported.** None of the three worked on a result folder
  of this version.
  [`assoc_bayes_analysis()`](https://corsaro-lab.github.io/SEMseeker/reference/assoc_bayes_analysis.md)
  looked for the pivots as CSV files, which have been parquet since the
  move to DuckDB, so it wrote nothing; besides, the probability it
  reported, that a sample is a case given that it is epimutated, was a
  frequency in the study and depends on how many cases and controls the
  design enrolled.
  [`diagnostic_performance()`](https://corsaro-lab.github.io/SEMseeker/reference/diagnostic_performance.md)
  stopped on the argument its own help page described, and ranked
  regions by a score that adds sensitivity, specificity and a divergence
  measured on the same samples.
  [`meta_association_across_studies()`](https://corsaro-lab.github.io/SEMseeker/reference/meta_association_across_studies.md)
  refused every call. They stay in the package as internal code until
  they are rebuilt on a method that can be defended.

- **[`meta_association_overlaps_studies()`](https://corsaro-lab.github.io/SEMseeker/reference/meta_association_overlaps_studies.md),
  [`meta_association_overlaps_subsamples()`](https://corsaro-lab.github.io/SEMseeker/reference/meta_association_overlaps_subsamples.md),
  [`meta_association_replication()`](https://corsaro-lab.github.io/SEMseeker/reference/meta_association_replication.md),
  [`meta_enrichment_overlaps_subsamples()`](https://corsaro-lab.github.io/SEMseeker/reference/meta_enrichment_overlaps_subsamples.md)
  and
  [`sem_coverage_analysis_report()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_coverage_analysis_report.md)
  are no longer exported.** Run on a result folder of this version, none
  of them produced a result.
  [`meta_association_overlaps_studies()`](https://corsaro-lab.github.io/SEMseeker/reference/meta_association_overlaps_studies.md)
  stopped on the `studies` argument its help page described, wrote
  nothing for the default areas, and reported a missing combined
  p-value.
  [`meta_association_overlaps_subsamples()`](https://corsaro-lab.github.io/SEMseeker/reference/meta_association_overlaps_subsamples.md)
  and
  [`meta_association_replication()`](https://corsaro-lab.github.io/SEMseeker/reference/meta_association_replication.md)
  stopped with an error, and
  [`meta_enrichment_overlaps_subsamples()`](https://corsaro-lab.github.io/SEMseeker/reference/meta_enrichment_overlaps_subsamples.md)
  depends on the same subsample runs.
  [`sem_coverage_analysis_report()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_coverage_analysis_report.md)
  found no region to report on a default run; the coverage charts it was
  meant to draw are written by every
  [`semseeker()`](https://corsaro-lab.github.io/SEMseeker/reference/semseeker.md)
  run. They stay in the package as internal code until they are rebuilt.

- **[`core_check_session_compatibility()`](https://corsaro-lab.github.io/SEMseeker/reference/core_check_session_compatibility.md)
  and
  [`util_exploratory_analysis()`](https://corsaro-lab.github.io/SEMseeker/reference/util_exploratory_analysis.md)
  are no longer exported.** Neither belongs to the three steps the
  package offers (epimutation detection, association, enrichment).
  [`core_check_session_compatibility()`](https://corsaro-lab.github.io/SEMseeker/reference/core_check_session_compatibility.md)
  served the cross-study functions, which are no longer exported, and is
  still called inside the package before results of different studies
  are compared.
  [`util_exploratory_analysis()`](https://corsaro-lab.github.io/SEMseeker/reference/util_exploratory_analysis.md)
  is a general exploration of a sample sheet and a signal matrix,
  outside the scope of the package.

- **A model that fails on every area stops the run.** An area whose
  model failed was skipped with a line in the log, so a model that
  failed on all of them left a run that ended normally with an empty
  result. The run now stops with the first error and the number of
  areas; when only some areas fail, a warning gives their number and
  they are missing from the result. The change showed that a
  per-position analysis (`scope = "INSTANCE"`, `areas = "PROBE"`) of
  sequencing data had never produced a result: the position ids
  (`1_10000`) start with a digit and did not parse in a model formula.
  They are prefixed internally now, and the result keeps the real id.

- **`mediation-linear` and `mediation-quantreg` are refused.** Neither
  had ever produced a result: the first read the wrong data and misread
  the output of `mediation::mediate()`, the second failed on every area,
  and the empty result went unnoticed for the reason above. A request
  naming either stops at the door and points to `mediation-ridge`, which
  works.

- **A sample in the Reference and in a compared group needs
  `reference_mode`.** A sample listed both in the Reference and in a
  group compared with it was judged on thresholds it had helped build,
  and lost calls: with six reference samples most of them, and with four
  or fewer it could never be called.
  [`semseeker()`](https://corsaro-lab.github.io/SEMseeker/reference/semseeker.md)
  now asks how to judge such a sample:
  `reference_mode = "leave_one_out"` computes its thresholds on the
  Reference without it, `reference_mode = "all"` keeps the whole
  Reference and reproduces earlier results. A sheet with such samples
  and no `reference_mode` is refused before anything is written, and
  every run reports, for each of them, the calls it has with the two
  sets of thresholds. Samples only in the Reference build the thresholds
  and are no longer written to the marker pivots. A sample listed twice
  in the Reference, or in two groups other than the Reference, is
  refused. The Reference no longer needs four samples: two values left
  to compute the quartiles are enough, and the run reports the cost of a
  small Reference instead of refusing it. `leave_one_out` runs in the
  default bulk engine; with `bulk_population = FALSE` it is refused. A
  result folder keeps the mode of its first run.

- **SEMseeker no longer depends on `polars`.** Every query over the
  pivots, the population markers and the association batch path now runs
  in DuckDB, which is on CRAN; `polars` and the extra repository it
  needed are gone from DESCRIPTION, and SEMseeker installs with
  [`remotes::install_github()`](https://remotes.r-lib.org/reference/install_github.html)
  alone. The files on disk are unchanged: pivots are still parquet, so
  results written by earlier versions are read as they are.

- **`start_fresh = TRUE` deletes only folders SEMseeker created.** It
  used to delete whatever `result_folder` named, so a mistyped path or a
  folder holding other work was removed without a question. A result
  folder is now deleted only when it is empty or carries the session
  file SEMseeker writes (`Log/session_info.rds`); otherwise the run
  stops before anything is touched, naming the folder. The home
  directory, the working directory, the root and any folder containing
  them are always refused. The examples in the help pages write under
  [`tempdir()`](https://rdrr.io/r/base/tempfile.html).

- **The DMR area and the CYTOBAND subarea of CHR are gone.** Both were
  built from data bundled in the package and fixed on hg19, whatever the
  assembly of the run: the DMR labels were tied to EPIC probe ids and
  took their coordinates from the hg19 manifest, and the band boundaries
  were approximated from EPIC probe positions. A run on hg38 crossed
  hg38 positions with hg19 regions. The datasets `dmr_annotation` and
  `cytoband_hg19` are removed with them. Asking for either area, or for
  any area or subarea SEMseeker does not build, now stops before the
  result folder is created, naming the values allowed; it used to stop
  at the end of the session setup with an “unrecognised argument”
  message, after the folder had been created.

- **The genome assembly is fixed once per result folder.**
  `genome_build` has no default any more. For coordinate input
  (bedmethyl files, WGBS or long-read data frames) it must be given,
  because only whoever aligned the reads knows it; a silent hg19 used to
  label the coordinates of another assembly. For an Illumina matrix it
  is taken from the array manifest (hg19) and a different value is
  refused: the probe coordinates kept the manifest’s assembly while the
  areas were built on the declared one. A result folder keeps the
  assembly of its first run: a later run on it that declares another one
  is refused before anything is written, `start_fresh = TRUE` included,
  where it used to rewrite the folder on the new assembly.
  `strict_build_check` is gone, together with the warning it controlled.

- **SQL conditions run in DuckDB, not SQLite.** The WHERE fragments
  given in the inference details and in the sample, area and pathway
  selections used to run through `sqldf`. Three things now behave
  differently: double quotes name a column, so a string must be written
  in single quotes (`Sample_Group = 'Case'`), and a condition holding
  double quotes stops with a message saying so; `LIKE` is
  case-sensitive, and `ILIKE` ignores case; and dividing two integers
  keeps the fraction (`5 / 2` is 2.5, not 2). `sqldf` is no longer a
  dependency, and with it XQuartz is no longer needed on macOS: it was
  required only because `sqldf` loaded `tcltk`.

- **Results are indexed by coordinates only.** The SIGNAL pivot at PROBE
  level and the signal thresholds (`1_SIGNAL_THRESHOLDS.parquet`) kept
  the Illumina probe id, while every marker pivot at PROBE level was
  already keyed by the position `CHR_START`: a probe picked on one could
  not be looked up on the other. Both are now keyed by position and the
  thresholds no longer carry a `PROBE` column, so nothing SEMseeker
  writes depends on how a manufacturer names its probes.
  [`sem_marker_value_per_sample_plot()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_marker_value_per_sample_plot.md),
  [`sem_signal_threshold_per_sample_plot()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_signal_threshold_per_sample_plot.md)
  and the `probes_selection` of
  [`sem_marker_value_per_probe_plot()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_marker_value_per_probe_plot.md)
  take positions such as `11_2721619`, and refuse a probe id such as
  `cg11680158` instead of drawing nothing.

- **[`meta_enrichment_compare_studies()`](https://corsaro-lab.github.io/SEMseeker/reference/meta_enrichment_compare_studies.md)
  is removed.** It stopped on its first line in every call: it read the
  enrichment results to compare from an object nothing supplied, and
  four of the arguments it used were not in its signature. Comparing
  enrichment across cohorts will come back as a designed function once
  the enrichment backends are settled;
  [`meta_enrichment_overlaps_subsamples()`](https://corsaro-lab.github.io/SEMseeker/reference/meta_enrichment_overlaps_subsamples.md)
  is unchanged.

- **SEMseeker requires `polars` below 2.0.** polars 2.0 gives different
  names to the columns of files read without a header, which made the
  construction of the position pivots stop with “unable to find column”,
  and it makes the streaming engine the default, which may change the
  order of rows. Installing SEMseeker today pulled polars 2.1 from
  community.r-multiverse.org, which keeps only the latest release. The
  README and the getting-started vignette show how to install polars
  1.16.0 from its GitHub tag before SEMseeker.

- **[`plot_manhattan_plot_per_area()`](https://corsaro-lab.github.io/SEMseeker/reference/plot_manhattan_plot_per_area.md)
  is now
  [`sem_marker_value_per_area_plot()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_marker_value_per_area_plot.md),
  and it draws for the first time.** It was exported, documented and
  reachable by nobody: no function, vignette or test in the package
  called it, and it could not have produced a chart if one had.

  It was also not a Manhattan plot. A Manhattan plot puts genomic
  position on the x axis and a significance on the y; this puts a
  categorical region-class instance on the x and a marker value on the
  y, jittered and filled by phenotype. The name promised one chart and
  the body drew another.

  Why it could not draw, in the order the failures occurred:

      io_pivot_to_long_format(marker, figure, area, subarea)   four arguments of six,
                                                               and the two missing ones
                                                               have no default and are used
      pivot_data[, area]        area is "GENE"; the long frame has AREA / VALUE / phenotype
      scale_fill_gradient()     continuous, against a phenotype that is usually a group
      color = as.numeric(...)   gene symbols coerced to a vector of NA

  `family` and `adjust_method` were in the signature and never used.
  `only_significant_areas` had an empty body: a documented parameter
  that did nothing. And the documentation promised a PNG saved under
  `Charts/MARKER_PER_AREA/` while the body returned the plot object and
  saved nothing - which is why calling it appeared to succeed, because a
  ggplot object is lazy and the error waited for something to render it.

  **The new signature takes what it needs**, `phenotype_column` and
  `sample_sheet`, which have to be passed down and were the first thing
  missing. `family` and `adjust_method` are gone.
  `only_significant_areas` is gone rather than implemented: restricting
  to the significant instances means reading the inference file and
  choosing which adjustment family defines significance, which is a
  different piece of work, and to look at a chosen set of instances
  there is already `areas_selection`.

  **Two changes of behaviour beyond the repair.** The fill scale follows
  the type of the phenotype, discrete for a group and a gradient for a
  number. And negative values are drawn where they are: the old body
  floored them with `ifelse(VALUE < 0, 0, VALUE)`, which is dead for
  every count and delta marker because those are non-negative by
  construction, but `SIGNAL` on the `MVALUE` figure is negative over
  about half its range and that flooring drew all of it at zero.

  It saves, as its documentation always said it did, under
  `Charts/MARKER_VALUE_PER_AREA/`, with the marker, the figure and the
  region class in the file name so two charts of the same class cannot
  overwrite each other, and returns the path invisibly.

- **`RANK_BISERIAL_CORRELATION` held the AUC, not the rank-biserial
  correlation.** The wilcoxon branch computed it as `W/(n1*n2)`, which
  is the common-language effect size A, that is the area under the
  curve. The rank-biserial correlation is `2A - 1`. Measured on a worked
  example:

      Vargha-Delaney A        0.2667
      W/(n1*n2)               0.2667    the column, identical to A
      AUC computed by hand    0.2667    the same quantity again
      2A - 1                 -0.4667    the statistic the column was named after

  Not a rescaling a reader can undo in their head: a different number
  with, in that example, the opposite sign, so the column reported a
  positive association where the statistic it is named after is
  negative. It also duplicated `effect_size_estimate`, which is
  [`effsize::VD.A()`](https://rdrr.io/pkg/effsize/man/VD.A.html) of the
  same split and therefore the same number under a second name.

  It is now `2A - 1`. **Anyone who read that column as what it is called
  was reading the wrong number, and anyone who read it as an AUC should
  now read `C_STATISTIC_AUC`.**

  Its sign depends on which group comes first, that is on the order of
  the levels, which `independent_variable_order` now makes the request’s
  to declare: the sign of the effect is decided by the question rather
  than by the alphabet.

- **The reported power was computed from the wrong effect size, in two
  families.**
  [`pwr::pwr.t2n.test()`](https://rdrr.io/pkg/pwr/man/pwr.t2n.test.html)
  takes Cohen’s `d`, a standardised difference, and neither branch was
  giving it one.

  The wilcoxon branch passed A, which is bounded in `[0, 1]`. At
  `A = 0.5`, the exact null, that reads as `d = 0.5`, a medium effect,
  and the reported power was **0.532 where the truth is the significance
  level, 0.05**. Since most positions carry no effect, that column sat
  above a half across the genome.

  The t.test branch passed the raw difference of the means, which
  carries the units of the data. The same comparison read on two scales,
  Cohen’s `d = -1.50` either way and the true power `1.000`:

      beta scale      mean difference -0.0424    power reported 0.053
      M-value scale   mean difference -0.2462    power reported 0.171

  A large effect read as no power, and the number moved with the scale,
  which is the one thing standardising exists to prevent. Both now
  standardise first, `d = sqrt(2) * qnorm(A)` for the rank comparison
  and
  [`effsize::cohen.d()`](https://rdrr.io/pkg/effsize/man/cohen.d.html)
  for the t test. **Every reported power changes.**

- **The two Manhattan functions are gone, and the charts they were meant
  to draw now exist.** Neither of them could run.
  [`sem_manhattan_plot_marker_per_sample()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_manhattan_plot_marker_per_sample.md)
  was exported and documented and called
  [`core_init_env()`](https://corsaro-lab.github.io/SEMseeker/reference/core_init_env.md)
  from inside a chart, asking the session for a figure named `BOTH` that
  the figure vocabulary refuses, so it stopped before reading anything;
  past that it read CSV pivots, which nothing has written since the move
  to parquet, so every marker would have been dropped and the function
  would have returned having drawn nothing and said nothing.
  [`anno_manhattan_plot_marker_per_probe()`](https://corsaro-lab.github.io/SEMseeker/reference/anno_manhattan_plot_marker_per_probe.md)
  stopped inside `io_get_pivot_both()`. Both also dropped markers with
  `tempKeys[-k]` while indexing a different vector by `k`, so after the
  first removal they removed the wrong entries, and the first read
  `ssEnv` five lines before assigning it and passed
  `dpi = as.numeric("print")`, which is `NA`.

  They are replaced by three doors over one shared layout:
  [`sem_marker_value_per_sample_plot()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_marker_value_per_sample_plot.md)
  (one probe, a point per sample),
  [`sem_marker_value_per_probe_plot()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_marker_value_per_probe_plot.md)
  (one sample, a point per probe) and
  [`sem_signal_threshold_per_sample_plot()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_signal_threshold_per_sample_plot.md)
  (the raw signal of one probe against its reference envelope). The
  names say what one point is, which is the x axis, and the subject the
  chart holds fixed is an argument - so `per_sample` and `per_probe` now
  mean the opposite of what the old names meant, and agree with
  [`sem_marker_value_per_area_plot()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_marker_value_per_area_plot.md).

- **Choosing a representative probe is no longer part of drawing a
  chart.** Asking the old function for one chart was not possible: it
  scanned every marker, computed five probe statistics, wrote them to
  `PROBES_STAT.csv` and drew ten charts. The statistics are now their
  own exported step,
  [`sem_probe_select_by_statistic()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_probe_select_by_statistic.md),
  which returns the probe at the minimum, first quartile, median, third
  quartile or maximum of the cohort burden distribution, together with
  the total it sits at - so a caller can see how near the nearest probe
  was before reading a chart as representative.

- **The four remaining chart functions are gone, and three doors replace
  them.** None of the four could run, and none of them had a caller. The
  two circos functions were one chart written twice:
  `enrich_pathfindR_circlize()` built its data and drew, and
  `plot_area_plot_circlize()` held the same thirteen drawing lines and
  nothing else - an extraction left half done, whose link frame
  `results` was never assigned and was never a parameter, so it raised
  on the line that chose the link colours. `enrich_lollipop_plot()` used
  `performance_category` six times and assigned it nowhere; it exists
  nowhere in the package.
  [`plot_create_heatmap()`](https://corsaro-lab.github.io/SEMseeker/reference/plot_create_heatmap.md)
  had a manual page and six independent reasons it could not run.

  They are replaced by
  [`enrich_circos_plot()`](https://corsaro-lab.github.io/SEMseeker/reference/enrich_circos_plot.md),
  [`enrich_term_lollipop_plot()`](https://corsaro-lab.github.io/SEMseeker/reference/enrich_term_lollipop_plot.md)
  and
  [`sem_marker_heatmap_plot()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_marker_heatmap_plot.md),
  all exported, all reading what the pipeline already writes. The two
  enrichment charts take the **enricher as a parameter** and resolve its
  column names through the enrichment format table, the way
  [`enrichment_analysis()`](https://corsaro-lab.github.io/SEMseeker/reference/enrichment_analysis.md)
  takes its enrichers, so one door serves every enricher instead of one
  function per enricher.

- **Choosing which probes or terms a chart shows is the caller’s, by
  name.** The heatmap and the circos take a selection of areas or of
  terms. The old charts either drew everything or selected by position
  in the row order of a file.

### New features

- **A demo result folder ships with the package.**
  `inst/extdata/demo_results` is the output of a small
  [`semseeker()`](https://corsaro-lab.github.io/SEMseeker/reference/semseeker.md)
  run on the bundled GSE133774 fixture (the probes of two imprinting
  regions, 16 sample-sheet rows of a Beckwith-Wiedemann family and
  controls), so the vignettes and the help-page examples can show
  [`association_analysis()`](https://corsaro-lab.github.io/SEMseeker/reference/association_analysis.md)
  and its plots on real results without running the pipeline first.
  `inst/scripts/build_demo_results.R` rebuilds it, and a test runs the
  same recipe and compares every pivot with the shipped one, so the
  folder cannot drift from what the code produces.

- **Charts and readers reopen a previous run with `result_folder`.**
  [`sem_marker_heatmap_plot()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_marker_heatmap_plot.md),
  [`sem_marker_value_per_area_plot()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_marker_value_per_area_plot.md),
  [`sem_marker_value_per_probe_plot()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_marker_value_per_probe_plot.md),
  [`sem_marker_value_per_sample_plot()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_marker_value_per_sample_plot.md),
  [`sem_signal_threshold_per_sample_plot()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_signal_threshold_per_sample_plot.md),
  [`sem_probe_select_by_statistic()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_probe_select_by_statistic.md),
  [`enrich_term_lollipop_plot()`](https://corsaro-lab.github.io/SEMseeker/reference/enrich_term_lollipop_plot.md)
  and
  [`enrich_circos_plot()`](https://corsaro-lab.github.io/SEMseeker/reference/enrich_circos_plot.md)
  used the session left in memory by
  [`semseeker()`](https://corsaro-lab.github.io/SEMseeker/reference/semseeker.md),
  so in a new R session they stopped with “called without result
  folder!”. Naming the folder opens its session; the folder may have
  been moved or copied, and the options of the run, such as the plot
  format, are kept. A folder SEMseeker did not write is refused. Without
  the argument they behave as before.

- **The enrichment format table says where each enricher keeps its
  genes**, as `column_of_genes`, `+`-separated for an enricher that
  splits them across columns as pathfindR does with `Up_regulated` and
  `Down_regulated`. It is what lets one circos door serve any enricher.
  Six of the seven have it empty, because nothing in the package had
  ever read a gene list out of any report but pathfindR’s, and the chart
  refuses those six **by name** rather than drawing a circle with an
  ideogram and nothing on it - which is indistinguishable from a study
  whose enrichment found nothing. Filling one in is a single table
  entry, and it belongs to someone looking at that enricher’s report.

- **The circos drawing lives once**, with the ideogram, the outside
  labels and the links between pairs in one place, and the preparation
  of what it draws in three pure functions in front of it. `circlize` is
  base graphics and cannot hand back an object, so what is asserted on
  is the preparation, which is where the defects were.

- **The AUC is reported with a confidence interval**, as
  `C_STATISTIC_AUC` with `C_STATISTIC_AUC_CI_LOWER` and
  `C_STATISTIC_AUC_CI_UPPER`. The name is the one the metric registry
  already carried for it and that nothing produced.

  The variance is the Hanley-McNeil closed form and the interval is
  built on the logit, which was a measured choice and not a convention.
  Against a known AUC over 4000 replicates:

      n1/n2    effect    symmetric          logit
      10/9     null      90.4% (w 0.508)    95.8% (w 0.472)
      10/9     medium    89.7%              97.4%
      30/40    medium    94.0%              95.9%
      100/100  small     94.9%              95.3%

  The logit form covers its nominal level where the symmetric one does
  not, and at ten per group under the null it is both better covering
  and narrower. It also cannot leave `[0, 1]`, so nothing is clipped
  back. What neither fixes, and it is documented rather than left to be
  discovered: ten per group with the groups almost separated covers
  86.6%, because the estimate is at the edge of its range with nine
  observations.

  A summary carries the two bounds past the metric registry the way it
  already carries p-value columns: an interval bound is an attribute of
  a metric and not a metric to rank, so it is not registered. Without
  that the AUC would appear in a summary and its interval would vanish
  from it.

- **`transformation_x` applies to the independent variable and to
  nothing else.** It also scaled every covariate, which is a
  transformation asked for one variable and applied to several: a
  request for `scale` on the predictor scaled age and body mass index
  with it. A request that uses `transformation_x = "scale"` together
  with covariates therefore changes: the covariates are no longer scaled
  unless the request says so, per covariate, in the new field below.

- **The polynomial family adjusts for its covariates, which it did
  not.** The model was built as

      y ~ I(x^1) + ... + I(x^d) + I(x^1):cov + ... + I(x^d):cov

  with no `cov` term of its own. That is not less adjustment, it is
  none. The covariate appears at the first power either way, so neither
  form is more linear in it than the other; what was missing was the
  term able to shift the level. Writing the two out, with one covariate:

      was   y = b0 + b1 x + b2 x^2 + c1 (x cov) + c2 (x^2 cov)
      is    y = b0 + b1 x + b2 x^2 + a cov

  the old derivative with respect to the covariate was `c1 x + c2 x^2`,
  which is zero at `x = 0` and grows with x: the covariate was
  constrained to have no effect at the bottom of the scale, and nobody
  chose that. And with no other place to enter, it entered the slopes,
  so the polynomial coefficients were the curve at `cov = 0` - age zero,
  reference sex - an extrapolation outside the data reported as an
  adjusted estimate.

  **Every polynomial result computed with covariates changes**, and not
  by a little. On simulated data whose true linear coefficient is
  positive, the old model returned it with the opposite sign while the
  corrected one lands next to the unadjusted fit, which is where an
  adjustment for a covariate independent of the predictor belongs.
  Results produced with earlier versions are not comparable with these.
  The same applies to `covariates_dummy`, whose columns reach the same
  formula.

  Fitting a curve whose shape varies by covariate is a different
  question, and it is no longer reachable: the interaction form was
  removed rather than kept behind a flag, because nothing was asking for
  it deliberately.

- **A polynomial coefficient and its p-value are named for the same
  term.** The p-value went through three name substitutions and the
  estimate through none, so one term’s numbers ended up in
  `..._STAGE_DEGREE_1_PVALUE` and
  `..._INDEPENDENT_VARIABLE_DEGREE_RAW_EQ_TRUE_1_ESTIMATE`: the estimate
  carried the literal string `INDEPENDENT_VARIABLE` rather than the name
  of the variable, so two runs on two different predictors wrote the
  same column name, and a term’s estimate could not be found from the
  name of its p-value. The first of those substitutions never fired at
  all - its pattern began with an underscore and the text it was meant
  to remove began the name.

  Both are now `I_<VARIABLE>_<degree>_PVALUE` and
  `I_<VARIABLE>_<degree>_ESTIMATE`. **Scripts reading the old column
  names will not find them.**

  This follows from the model, not from a renaming: the covariate-free
  case used to build its own `stats::poly(..., raw = TRUE)`
  specification instead of the shared formula, and the old names were
  the deparsed call. One formula now serves both cases. A raw polynomial
  is the monomials, so the design matrix is the same one and **the
  numbers of a covariate-free result do not move** - the coefficients,
  their standard errors and their p-values are identical, which the
  tests assert as identity rather than as closeness.

- **The levels of a variable with no declared order are now sorted
  alphanumerically, so a number written as text reads as a number.**
  Levels `1, 2, 3, 10` used to stand in the order `1 < 10 < 2 < 3`,
  because they were sorted as text. They now stand in the order
  `1 < 2 < 3 < 10`.

  Two things move with them, for any request whose independent variable
  has levels of that shape and that does not declare an order:

      consecutive comparisons   1-10, 10-2, 2-3    ->    1-2, 2-3, 3-10
      reference category        with levels 2 and 10: 10 ->  2

  The reference category is `levels()[1]` and every regression on the
  variable is expressed against it, so where it moves the coefficients
  change meaning. A request that declares its order is unaffected, and
  so is one whose levels are words: for those the sort was wrong before
  and is wrong now in a different way, which is what the declaration is
  for.

- **A transformation per covariate, declared**, as
  `inference_details$covariates_transformation`: `+`-separated, paired
  with `covariates` by position, one entry each, `"none"` for a
  covariate used as it is.

  ``` r

  covariates                = "AGE + BMI + SMOKING"
  covariates_transformation = "exp + pow_2 + none"
  ```

  Every regression family composed its formula as the predictor plus a
  **sum of untransformed covariates**, so each covariate was linear and
  additive. That was not a constraint anyone chose: the formula is built
  by string concatenation and nothing but bare column names had ever
  been written in that field. And it is not a cosmetic limit. If the
  burden grows exponentially with age, adjusting a second-degree
  polynomial in stage with a linear term in age does not leave small
  residuals: it leaves a curvature in age inside the residual, and the
  model attributes it to stage, because stage is the only term in the
  formula that can curve. The approximation does not blur the covariate,
  it contaminates the estimate the request is about.

  A single value could not answer for several covariates, which is why
  this is a field of its own rather than a widening of
  `transformation_x`: the reason to transform age is rarely the reason
  to transform body mass index.

  The values are transformed **before the formula sees them**, so a
  transformed covariate is a new column named
  `<COVARIATE>_<TRANSFORMATION>` - `AGE_EXP`, `BMI_POW2` - and its
  coefficient is reported under that name. This follows the shape
  `scale` already had, where the column became `<COVARIATE>_SCALED`, and
  it is what keeps the name of a number the name of that number.

  The two fields are **not recycled**. Lengths that disagree are
  refused, naming both: R would have applied one covariate’s
  transformation to another’s values and labelled the result for the
  column it came from.

- **`pow_<n>` joins the transformation vocabulary**, for the dependent
  variable, the independent one and the covariates alike: `pow_2` for
  the square, `pow_0.5` for the square root.

  The vocabulary now lives in one place. It was written twice, once for
  the dependent variable and once for the independent one, with
  `quantile_<n>` handled beside the second copy rather than inside it,
  so the two lists had already drifted apart before a third caller
  existed.

  **An unknown transformation is refused at the door**, by
  `assoc_validate_transformation()`, run beside the scope and
  aggregation checks before anything is computed. It used to fall
  through [`switch()`](https://rdrr.io/r/base/switch.html) and return
  the values untouched, so a request naming `"lgo10"` was analysed on
  untransformed data; what kept that from being invisible was a guard
  that renames the recorded transformation to `NA_<name>` when the
  values come back unchanged, which is a weak signal in a column of a
  result file and only after the whole analysis has run. The refusal
  names the row, the field and the vocabulary.

  `"factor"` is refused for a covariate, and the message says what to
  use instead: `covariates_dummy` encodes a categorical covariate, where
  relabelling it as a factor does not.

- **A polynomial coefficient reports its standard error**, as
  `I_<VARIABLE>_<degree>_STD_ERROR`. The value was always in the fit and
  was never written, which left a cross-study pooling of these
  coefficients with nothing to weight them by.

- **The order of an ordinal independent variable can be declared**, as
  `inference_details$independent_variable_order`, `+`-separated and
  optional:

  ``` r

  independent_variable_order = "reference + in situ + I + II + III + IV"
  ```

  Until now there was no way to say it, and an order is not a
  presentation detail: it decides which comparisons are consecutive, the
  sign of a difference between two levels, and `levels()[1]`, the
  reference category of every regression fitted on the variable. Sorting
  the labels answers a different question from the one being asked. The
  stage above sorts to `I, II, III, in situ, IV, reference` - the Roman
  numerals happen to land correctly and the words do not - so the two
  comparisons that matter, reference against in situ and in situ against
  I, were not adjacent at all while two that mean nothing were.

  **It removes a column that had to be built by hand.** The regression
  families coerce their data to numeric, so a labelled ordinal variable
  became `NA` and the only way to analyse it was to add a second column
  holding the same thing as a number, sorted the way the analysis
  expected. With a declared order the labels have positions and the
  position is the number, so the variable is used as it is. A request
  that declares no order is unchanged: a labelled variable still does
  not become numbers.

  The order is recorded in the result as `INDEPENDENT_VARIABLE_ORDER`,
  for the same reason `TRANSFORMATION_X` is: a guessed order and a
  declared one read the same in a result, and a direction reported
  downstream is only checkable if the order it was computed against is
  written down.

  A level present in the data that the declaration does not place is
  refused, and the message names it: appending it would invent a
  position and dropping it would remove samples from the analysis
  without saying so. The other direction is allowed, because a samples
  filter legitimately removes a level a request still names, and the
  request should not have to be rewritten for each subset.

### Bug fixes

- **A run no longer takes over the caller’s console.** The session
  copies the console to its log with a sink, and it removed any sink
  already active, the caller’s included, and never removed its own:
  after a run the caller’s output still went to the log of a finished
  analysis, and the log file stayed open. The session now adds its sink
  on top of any other and removes exactly that one when it closes.

- **A run no longer attaches packages to the caller’s session.** With
  `parallel_strategy = "sequential"`,
  [`association_analysis()`](https://corsaro-lab.github.io/SEMseeker/reference/association_analysis.md)
  left `doRNG`, `rngtools`, `doFuture`, `foreach` and `future` on the
  search path: a sequential future runs in the calling process, and the
  packages of its backend were attached there. The search path is now
  recorded when a session opens and restored when it closes.

- **The functions that read the results find them with the request as
  the user wrote it.** A request without the optional `covariates_dummy`
  column named a result file ending in `_DUMMY`, which the analysis
  never writes, so a reader called with that request, for example an
  overlap or an enrichment, found no results and wrote nothing without
  saying so. A request with `covariates_dummy` but without `covariates`
  wrote the dummy covariates twice in the name, because the column was
  matched partially. Both now name the file
  [`association_analysis()`](https://corsaro-lab.github.io/SEMseeker/reference/association_analysis.md)
  writes.

- **The default `q` correction no longer empties the results of a small
  study.** When `qvalue()` cannot estimate pi0, the proportion of true
  nulls, because a family holds too few p-values, the adjusted column
  was left `NA`; the save step then dropped it as empty, the
  significance flag became `-Inf`, and `filter_p_value = TRUE`, also a
  default, discarded every row. The q-value is now computed with pi0 = 1
  in that case, which is the Benjamini-Hochberg adjustment (Storey 2002,
  as the `qvalue` manual states for its `pi0` argument). A warning names
  the column and the number of families concerned, and the pi0 used is
  written in `PI0_KEY_Q`, `PI0_SCOPE_Q` and `PI0_ALL_Q`. An adjusted
  column that cannot be computed is kept as `NA` instead of being
  dropped, and a flag without values is `NA`, not `-Inf`.

- **The volcano plot is drawn for the two-group tests and for the
  burden.**
  [`association_analysis()`](https://corsaro-lab.github.io/SEMseeker/reference/association_analysis.md)
  draws a volcano after every marker, and for most requests it drew
  nothing: its default p-value column was `PVALUE_ADJ_ALL_FDR`, which a
  run writes only when it asks for `fdr`, and the x axis looked only for
  a regression coefficient, which `t.test` and `wilcoxon` do not
  estimate. The default column is now the widest adjusted one of the
  run’s method, and the two-group tests are drawn on a signed effect
  that is zero under the null: the difference of the means for `t.test`,
  the rank-biserial correlation for `wilcoxon`. At `scope = "INSTANCE"`
  a plot holds one region class and one figure, so hypo and hyper calls
  of the same gene are no longer mixed; at `scope = "SAMPLE"` the burden
  is one plot whose points are the region classes and figures. The rows
  of the request’s scope and aggregation are the only ones drawn, and
  [`assoc_volcano_plot_inference()`](https://corsaro-lab.github.io/SEMseeker/reference/assoc_volcano_plot_inference.md)
  called on its own opens the session it needs. The example of its help
  page runs on the demo results.

- **A request without `transformation_x` no longer stops
  [`association_analysis()`](https://corsaro-lab.github.io/SEMseeker/reference/association_analysis.md).**
  The column is optional, and an absent optional column is filled with
  `NA`; building the result file name compared that `NA` with `"scale"`
  and stopped with “missing value where TRUE/FALSE needed”. Only
  requests that wrote the column worked.

- **A request without `filter_p_value` or `samples_sql_condition`
  completes, and its results land in `Inference/`.** Both columns are
  optional and arrive as `NA` when absent. `filter_p_value` was tested
  for `NULL` only, so the `NA` reached the save step and stopped the run
  at its end with “missing value where TRUE/FALSE needed”: a request
  with only the required columns, like the example of
  [`?association_analysis`](https://corsaro-lab.github.io/SEMseeker/reference/association_analysis.md),
  could not finish. An absent `filter_p_value` now means `TRUE`, its
  documented default. An absent `samples_sql_condition` was taken for a
  condition, so the results were written under `Inference/NA/` and the
  extraction of results compared the `NA` inside an `if()`; it now names
  no folder, as an empty condition always did. The same `NA` became a
  folder named `NA` under `Chart/` (comparison, correlation and
  fitted-model plots), `Enrichment/`, `Phenotype/` and the overlap
  analyses, for any of the three optional conditions
  (`samples_sql_condition`, `areas_sql_condition`,
  `association_results_sql_condition`); an absent condition now adds no
  folder there either. Enrichment results written by an earlier version
  under those `NA` folders are not found by this one and are computed
  again.

- **The signal threshold chart draws its delta labels in PDF.**
  [`sem_signal_threshold_per_sample_plot()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_signal_threshold_per_sample_plot.md)
  labels each excursion with a Greek delta, which the default PDF device
  cannot encode: with `plot_format = "pdf"` the label came out with a
  substituted glyph and a warning, or the call stopped where warnings
  are errors. The delta is now drawn as a plotmath symbol, which every
  graphics device can render, so a PDF is correct on any system without
  cairo or XQuartz; the other formats are unchanged.

- **An object called `existing_db` in the workspace no longer stops the
  enrichment.** The ctdR, STRINGdb, Phenolyzer with STRINGdb and
  pathfindR backends of
  [`enrichment_analysis()`](https://corsaro-lab.github.io/SEMseeker/reference/enrichment_analysis.md)
  looked for a name `existing_db` up to the global environment and, when
  they found one, read a table that nothing defined. The branch is
  removed; resuming an enrichment already on disk works as before.

- **bedMethyl input reads the 5mC rows only.** `modkit pileup` writes
  one row per modification at the same position, 5mC (`m`) and 5hmC
  (`h`). Every row was read, so a file holding both gave a position two
  values, and joining several such files multiplied the rows. SEMseeker
  measures methylation: the reader now keeps the rows with code `m` and
  ignores the others, so a standard `modkit pileup` output is read as it
  is. A file with no 5mC row, a 5mC position repeated within one file,
  and two files given the same sample id now stop the run with a message
  naming the sample. Results computed from bedMethyl files that
  contained 5hmC rows must be run again.

- **`transformation_x` now reaches the model.** It was applied in
  [`io_data_preparation()`](https://corsaro-lab.github.io/SEMseeker/reference/io_data_preparation.md),
  written into the table, and lost when the table was rebuilt from a
  copy taken before the transformation. Only `scale` worked, by another
  road. `log`, `log2`, `log10`, `exp`, `pow_<n>` and `quantile_<n>` of
  the independent variable never reached a model, in any released
  version. They are now applied upstream, into a column of their own
  (`<IV>_LOG10`, `<IV>_POW2`, …) as each covariate already was, and the
  model is fitted on that column. Results requested with one of these
  transformations must be run again.

- **`transformation_x = "factor"` is refused for the families that fit
  the independent variable as a number** (gaussian, polynomial,
  spearman, …). It was accepted and ignored, so the model ran on the
  variable as a number under the name of a factor. The two-group and
  k-group families (t.test, wilcoxon, kruskal.test, binomial, …) take it
  as categorical and still accept it.

- **The burden columns are found by name.** Every column but the
  independent variable, the covariates and the service columns is a
  burden; the positional `g_start:g_end` the callers pass is checked
  against that and a mismatch stops the run. A model with a single
  burden column (always the case at scope SAMPLE) no longer reports its
  area as `burden_values`. The service columns (`CHR`, `START`, `END`,
  `PROBE`, `AREA`, `Sample_ID`, …) are now declared in one place,
  `core_service_columns()`.

- **NaN produced by `transformation_y` is found also when the
  independent variable is a factor.** The check ran over the whole
  table, which a factor turned into a character matrix where nothing is
  NaN; it now runs on the burden columns only.

- **At scope SAMPLE,
  [`association_analysis()`](https://corsaro-lab.github.io/SEMseeker/reference/association_analysis.md)
  lost the first sample of every test.** A SAMPLE pivot carries `AREA`
  as its last column; the association loop took the first column as the
  area name and dropped it. The first sample’s column vanished, came
  back from the merge with the sample sheet as `NA`, and the `NA` was
  turned into 0. Nothing failed: every statistic at scope SAMPLE was
  computed with that sample’s burden set to zero. On the bundled
  GSE133774 fixture, LESIONS HYPO against a phenotype gave a Spearman
  rho of 0.335 where the data give 0.175.

  Affected: every SAMPLE-scope result of 0.99.5, for every family except
  the limma/voom ones, which select the area by name. INSTANCE-scope
  results are not affected (there `AREA` is the first column).
  **SAMPLE-scope inference produced with 0.99.5 must be run again.**

  The area is now found by name, and the loop refuses a pivot without
  `AREA` or with any other non-numeric column. A sample of the request
  with no column in the pivot now stops the run: a missing column is a
  lost sample, not a zero.

- **An empty cell is read as 0 by one rule, and only in pivot values.**
  For the counted and derived markers an empty cell means nothing was
  found and is read as 0; for SIGNAL it is a missing measurement and the
  run stops instead of reading a beta of 0. The rule is applied to the
  pivot values only, before the merge with the sample sheet, instead of
  to the merged table.

- **The two population engines call the same lesions.** The window test
  of the per-sample engine corrected by the span its probes actually
  cover, the bulk engine by the nominal window, twice `LESIONS_BP`. On a
  sparse array the first correction is lighter, so the per-sample engine
  could call lesions the bulk engine did not. Both now use the nominal
  window, which is what every result of the default bulk engine was
  computed with.

- **[`association_analysis()`](https://corsaro-lab.github.io/SEMseeker/reference/association_analysis.md)
  stops cleanly when no burden column is left to test.** When every
  burden column is constant and dropped, the per-area loop was called on
  an empty set and the run stopped with an error from the parallel
  backend.

- **The per-sample path writes a column for every sample.** A sample
  that found nothing for a marker writes no bed file, so its column was
  missing from the POSITION pivot instead of being all zeros. The pivot
  builder now adds it.

- **Both circos charts drew the wrong genome whenever a study was not
  hg19.** They called `circlize::read.cytoband()` with no species, which
  defaults to hg19, while the session has recorded `genome_build` all
  along: every gene was placed at the wrong cytoband and nothing
  anywhere said so. The build is now required and passed through.

- **The circos gap count was correct only for exactly 25 sectors.**
  `gap.after = c(rep(1, 23), 5, 5)` was written out by hand, and
  `circos.par()` recycles rather than complaining, so a different build
  or a second pseudo-sector silently mismatched. The gaps are derived
  from the sectors present.

- **The term slices ran one unit past the pseudo-chromosome they sit
  on**, because a start of 1 plus the width n times ends at the width
  plus one. `circlize` answers that with a warning about regions past
  the end of the chromosome, not an error.

- **The lollipop saved whichever chart had last been displayed.** Its
  `ggplot` object was never assigned - the whole chart was an expression
  statement inside a `for` loop, where a value is not printed - and
  `ggsave()` was called with no `plot` argument, so it wrote
  `last_plot()`.

- **A term whose adjusted p-value is exactly zero left the chart.** Zero
  means “below what this run can represent”, and `-log10(0)` is an
  infinity, so the most significant term was silently dropped. Zeroes
  are floored at the smallest positive value in the same report, which
  says the term is at least that significant.

- **The heatmap could not be reached even with its other five defects
  fixed.** Its reshape cast on a column the line above had just set to a
  single constant, producing one column, and the guard three lines later
  required more than two. Its loop over the pairs of sample groups never
  iterated - [`seq_len()`](https://rdrr.io/r/base/seq.html) of the
  matrix [`combn()`](https://rdrr.io/r/utils/combn.html) returns fails
  on characters and returns `1` on numbers - its file name did not
  depend on the iteration, so every pass would have written the same
  file, it called a reader that does not exist in the package, and it
  divided 2480 by a field holding the string `"print"`.

- **A chart that writes a file no longer leaves a half-written one
  behind.** The circos closes its device on the way out whatever
  happens, so a drawing that raises part way through does not leave the
  device open with every later plot in the session landing in that file.

- **The chart could be repaired and still had nothing to read: the pivot
  reader raised on its second line.**
  [`io_pivot_to_long_format()`](https://corsaro-lab.github.io/SEMseeker/reference/io_pivot_to_long_format.md),
  the one path from a stored pivot to the long frame a chart needs,
  called `io_read_pivot()` - which returns a lazy frame - and then used
  the result as a data.frame.
  `subset(area_pivot, area_pivot$SAMPLEID == ...)` raises
  `SAMPLEID is not a member of this polars object`, so no caller had
  ever drawn anything from a real pivot. Four further defects sat behind
  that one, each of which would have turned the error into a quietly
  empty answer: it filtered on a column called `SAMPLEID` where pivots
  have `AREA`, it dropped the first row unconditionally,
  `areas_selection = NULL` - the documented way to ask for every area -
  filtered with `%in% NULL` and therefore kept nothing, and it
  accumulated with `exists("res")`, which searches the calling frames
  and would have joined a caller’s unrelated `res` to the result.

- **The pivot reader carried four of the six coordinates, so no real
  area class could be read.** `aggregation` says how a block holding
  more than one position was reduced, and it is part of the identity of
  the file. Without it the name cannot even be built: reading a `GENE`
  pivot ended in `aggregation is required for scope 'INSTANCE'`. It is
  now a parameter of both the reader and
  [`sem_marker_value_per_area_plot()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_marker_value_per_area_plot.md),
  and it is part of the name of the chart written, so the `SUM` and the
  `MEAN` of the same class no longer land on the same file. The
  per-position classes, where the aggregation resolves on its own, are
  unaffected.

- **`io_get_pivot_both()` built the BOTH pivot and then failed to cache
  it.** The write target was a bare `pivot_file_name_both`, a variable
  the function never assigned, so the branch that builds BOTH from HYPER
  and HYPO - the normal branch, taken whenever no BOTH pivot is cached -
  raised `object not found` after doing all of its work. The name now
  comes from `io_pivot_file_name_parquet()`, the same function the cache
  is looked up with.

- **An empty covariate name stopped the run with a parse error.**
  `assoc_sig_formula_vars()` can return an empty string, and it reached
  the formula as a bare `I(x^1):`, which does not parse. Empty names are
  dropped, so the request becomes the one it describes: a model without
  covariates.

- **The distance of each excursion had never been drawn.** The delta
  annotation of the threshold chart was built with
  `ifelse(delta_label_value, "")`, a two-argument call. It raises
  nothing: the character vector coerces to `NA`, `ifelse` returns `NA`
  and `geom_text` draws nothing, so the only quantitative content of the
  chart, and the reason it carries a `label_font_size` parameter, had
  never appeared on a single image. The labels are drawn, and the
  segment now starts at the threshold that was crossed rather than at
  zero, so its length is the excursion and the same number the label
  states.

- **The x axis of both charts showed indices instead of names.** They
  plotted `as.numeric(factor(samples))`, a continuous axis labelled
  1..n, while keeping the 90-degree rotated text that only makes sense
  for names: there was no way to tell which sample or which probe a
  point belonged to. The axis carries the names, in the order the caller
  gives, and the text is dropped only once the categories outnumber what
  can be read - a Manhattan-style chart legitimately carries thousands
  of probes.

- **A class with no colour was drawn as another class.**
  `scale_fill_manual()` does not refuse a class it has no colour for: it
  draws it in `grey50`, which is indistinguishable from a legitimate
  grey non-outlier. The shared drawing checks and names the offending
  class instead.

- **A probe selection that no one could reproduce.** The old signature
  took `probes_range = 1000:2000`, positions in the row order of a file,
  which changes with the order the pivot happens to be written in. The
  selection names the probes.

### Repository

- **The repository holds only the package.** The pkgdown site
  configuration and its workflow moved to the `docs-site` branch, from
  which the site is built and published; the development tools (test
  harness, local CI container, dependency analysis, benchmarks) moved
  out of the repository. `README.md` is now edited directly, without
  `README.Rmd`. The scripts that build the example datasets are in
  `inst/scripts/`, and the curated probe-to-DMR table they read is in
  `inst/extdata/`. No function changes.

### Documentation

- **The demo results judge the controls on thresholds without them.** In
  the result folder that the help examples and the vignettes reopen, the
  six controls are also the Reference. They were judged on the whole
  Reference and had almost no calls; the folder is now built with
  `reference_mode = "leave_one_out"`, so each control is judged on the
  other five. The calls of the cases do not change.

- **The README matches the code.** The quick example calls
  [`semseeker()`](https://corsaro-lab.github.io/SEMseeker/reference/semseeker.md)
  with `input`, the argument the function takes, and loads the package
  as `SEMseeker`; the coordinate example gives `genome_build`, which
  coordinate inputs require. The sample sheet section states the two
  required columns and the minimum of four samples per group, and the
  output section describes the Parquet pivots under `Data/Pivots/`
  instead of per-sample BED files, which the default engine does not
  write. The dependency list, which no longer matched `DESCRIPTION`, is
  gone: the installer resolves the dependencies.

- **The getting-started vignette matches the code.** The table of
  [`semseeker()`](https://corsaro-lab.github.io/SEMseeker/reference/semseeker.md)
  parameters gives the real defaults (`parallel_strategy`
  `"sequential"`, `sex_chromosome_remove` `FALSE`, every area and every
  marker) and the argument name `markers`, where `marker` was refused as
  unknown; it adds `subareas`, `LESIONS_BP` and `coverage_minimum`. The
  output section describes what a run writes, without the per-sample BED
  files the default engine does not produce, and the examples read the
  pivots by their real names with `nanoparquet`. The association example
  uses `scope` and `aggregation` in place of the removed
  `depth_analysis`, and names the marker through `markers`. The sample
  sheet section drops `Sample_Name`, which is not required, and states
  the minimum of four samples per group.

## semseeker 0.99.5

### Breaking changes

- **[`association_analysis()`](https://corsaro-lab.github.io/SEMseeker/reference/association_analysis.md)
  runs one aggregation per request, and it has to be named.** `SCOPE`
  has two values: `SAMPLE` reduces the positions of a region class to
  one number per sample, `INSTANCE` reduces them to one number per
  instance of that class: one row per gene, per island, per probe. Until
  now every request produced **both** and wrote them into the same file,
  so each result was the union of two different questions, with no way
  to have asked for only one.

  `inference_details` therefore gains a required `scope` column,
  `"SAMPLE"` or `"INSTANCE"`. It has no default: any default would
  answer half of what a previous script asked and say nothing about the
  other half.

  ``` r

  inference_details <- data.frame(
    independent_variable = "Phenotest",
    family_test          = "spearman",
    aggregation          = "SUM",
    scope                = "SAMPLE"      # or "INSTANCE"
  )
  ```

  **Migration.** A request that wants both branches writes two rows, one
  per scope; both still land in the same result file, told apart by the
  `SCOPE` column. `limma_`/`voom_` families are refused at
  `scope = "SAMPLE"`: they estimate a prior variance across instances,
  and a collapsed artefact holds one row, whereas before the collapsed
  keys were skipped and the run continued on the per-instance ones.

- **`inference_details$scopes` is removed.** It named the region classes
  a second time. They are the `(AREA, SUBAREA)` pairs of the run,
  declared with the `areas` and `subareas` arguments of
  [`association_analysis()`](https://corsaro-lab.github.io/SEMseeker/reference/association_analysis.md)
  and built at runtime; both scopes range over the same pairs. A request
  still carrying `scopes` stops with a message naming the column and
  what replaced it.

- **A p-value adjustment now names the family it was controlled over,
  and there are three.** `PVALUE_ADJ` said nothing about its family, and
  at `SCOPE = SAMPLE` that family holds a single row — so the column
  equalled the raw p-value by arithmetic while its name promised a
  correction. It is replaced by three columns, nested, each named after
  its own family:

      PVALUE_ADJ_KEY_<m>    the identity key: MARKER, FIGURE, SCOPE, AREA,
                            SUBAREA, AGGREGATION — members are the instances
      PVALUE_ADJ_SCOPE_<m>  every row of the same SCOPE — members are its region
                            classes, figures and aggregations
      PVALUE_ADJ_ALL_<m>    the whole file — members are everything tested on this
                            marker under this model (unchanged)

  The middle level is the one that was missing: a collapsed artefact had
  only a correction over one row, or one shared with the tens of
  thousands of per-instance rows in the same file, and neither answers
  how many things were tested on that sample.

  `<m>` is the method the run declared. All three now honour
  `multiple_test_adj`; the narrow level had `BH` written into it, so a
  run asking for another estimator got a column computed as BH and named
  for it. Where an estimator cannot work on a family — `qvalue` needs
  enough p-values to estimate pi0 — the answer is `NA` and a line in the
  log, rather than a silently substituted estimator that would make the
  column name wrong.

  **Migration.** Read `PVALUE_ADJ_KEY_<m>` wherever you read
  `PVALUE_ADJ`. Files written by an earlier release keep their
  `PVALUE_ADJ` column until the folder is recomputed, and it is dropped
  when they are. The three answer three different questions and are
  **not** a severity ladder: Benjamini-Hochberg is adaptive, so a wider
  family is usually but not necessarily more conservative.

- **The extent a number is valid over is a coordinate of its own,
  `SCOPE`.** A burden over the whole sample and a burden per gene are
  the same marker reduced over different extents. They used to live in
  artefacts of different *shape* — a sibling CSV with samples down the
  rows, and a pivot with areas down the rows — and that difference in
  shape is what hid the difference in meaning. Both are now pivots, and
  the name says which is which:

      <MARKER>_<FIGURE>_<SCOPE>_<AREA>_<SUBAREA>_<AGGREGATION>_<GENOME_BUILD>

      MUTATIONS_HYPER_SAMPLE_PROBE_WHOLE_SUM_HG19     burden of the whole sample
      MUTATIONS_HYPER_SAMPLE_GENE_WHOLE_SUM_HG19      same, over gene probes only
      DELTAS_HYPO_INSTANCE_GENE_TSS200_MEDIAN_HG19    median per gene, TSS200 window
      SIGNAL_BETA_INSTANCE_PROBE_WHOLE_VALUE_HG19     the beta value per probe

  `SCOPE = SAMPLE` collapses the region class to one number per sample —
  such an artefact is one row tall — while `SCOPE = INSTANCE` keeps one
  row per gene, island or probe.

- **The aggregation requested at `SCOPE = INSTANCE` is now the one you
  get.** It was validated and then dropped on the way to the read, so
  asking for the median of a region returned its mean: the file existed,
  its name said nothing about which operator had produced it, and
  nothing complained. Result folders from earlier versions do not match
  the new names and recompute once.

- **`VALUE` names the identity.** A `PROBE` or `POSITION` row already
  holds a single position, so there is nothing to reduce; `VALUE` says
  so, where before the aggregation segment was simply absent. Its
  absence is again an error everywhere else.

- **`SAMPLE_STATS_RESULT.csv` is gone.** Its content is the
  `SCOPE = SAMPLE` artefacts, and the readable per-sample table is
  composed on read by `sem_study_summary_get(regions = ...)`, which
  joins them onto the sample sheet. `sem_study_summary_get()` with no
  arguments behaves as before.

- **`semseeker(sample_stats_scopes = ...)` was removed.** Which region
  classes you want is no longer a decision to be made before the run:
  the artefacts are built when they are asked for. The error that used
  to say *“produce it with `semseeker(sample_stats_scopes = ...)` and
  rerun the analysis”* is gone: changing your mind now costs one scan of
  the position pivot instead of a whole SEM run. Ask for a region class
  at analysis time, with the `areas` and `subareas` arguments of
  [`association_analysis()`](https://corsaro-lab.github.io/SEMseeker/reference/association_analysis.md)
  at `scope = "SAMPLE"`, or with `sem_study_summary_get(regions = ...)`
  to read the table.

  The cost moved rather than vanished: the call that asks for a region
  class has to know it, so testing the burden over `GENE`/`TSS1500`
  means naming that pair in `areas` and `subareas`, and a run that does
  not register the pair refuses the request instead of silently testing
  nothing. Where a class is named by its joined form, as in
  `sem_study_summary_get(regions = "GENE_TSS1500")`, it is the registry
  that resolves it into its two coordinates: splitting the string cannot
  be done safely, because `N_SHORE` carries an underscore of its own.

- **`MODE_LOW` / `MODE_HIGH` are spelled `MODELOW` / `MODEHIGH`**, and
  they are admissible only at `SCOPE = SAMPLE`. Per instance a gene
  holds about nineteen probes and a TSS200 window two to five: a
  two-peak density estimate on those is shaped by the bandwidth rather
  than by the data, and the old code returned that number instead of
  refusing. A minimum-numerosity guard now returns `NA` rather than a
  plausible-looking value.

- **`depth_analysis` is gone, and so is the `DEPTH` column.** Not
  derived, not deprecated: removed. Once every artefact has the same
  shape — a key column and one column per sample — a model handed a row
  does not know, and has no reason to ask, whether the key of that row
  is a gene symbol or `PROBE_WHOLE`. It fits. The two consumers merged
  into one
  ([`assoc_run_marker()`](https://corsaro-lab.github.io/SEMseeker/reference/assoc_run_marker.md),
  which replaces `sem_run_depth1_marker()` and
  `sem_run_depth_n_marker()`), and the granularity is said by `SCOPE`,
  `AREA` and `SUBAREA` — which say more, because those pairs are only
  *partially* ordered and an integer scale projected a lattice onto a
  line.

- **The `TOTAL` column is gone.** It was `sum` of the per-area
  aggregates, and `depth_analysis == 2` meant “test only that” — but the
  partition into areas is not disjoint, so a probe the annotation maps
  onto three genes entered that total three times. It was the
  composition of aggregates this release forbids, in the one place
  nobody looked for it. What it meant to compute — the whole region
  class, one number per sample — is now an artefact of its own:
  `SCOPE = SAMPLE` on that `(AREA, SUBAREA)`, derived from the masked
  position pivot where every position counts once.

- **`AREA_OF_TEST` names the aggregate for collapsed artefacts.** At
  `SCOPE = SAMPLE` a row is the whole region class reduced to one
  number, and which class that is is already said by `AREA` and
  `SUBAREA`; what the row needs to say is *which aggregate*. So it
  carries `MEAN`, `MEDIAN`, `SUM`, … Previously it repeated the region
  class, leaving the mean and the median of the same class with the same
  `AREA_OF_TEST`.

- **The taxonomy key leads the result file**, in the order `MARKER`,
  `FIGURE`, `SCOPE`, `AREA`, `SUBAREA`, `AGGREGATION`, `AREA_OF_TEST`,
  and a missing value in any of them stops the write. The key is the
  identity of a row: two rows with a hole in the same place cannot be
  told apart. The old code filled such holes instead — `SUBAREA` became
  the literal `"TOTAL"`, a value outside its own vocabulary — which is
  how a defect hides inside a key.

- **`N_PROBES` moved to `SAMPLE_SHEET_RESULT.csv`.** It is a property of
  the imputation — how many positions of that sample survived the
  treatment of missing values — not an aggregation of a marker, so it
  sits with the descriptive properties of the sample. Nothing is lost
  for the density: the `MEAN` of a binary marker *is* the density,
  denominator included.

- **Every computed quantity is now named by four coordinates.** A number
  produced by SEMseeker is the reduction of a set of genomic positions,
  and until now the operator that reduced them was implicit — one per
  marker, so the marker and its direction identified the value. A scope
  can carry several reductions, so the operator became an axis of its
  own and the names changed accordingly:

      <SCOPE>_<MARKER>_<FIGURE>_<AGGREGATION>

  | before | after |
  |----|----|
  | `SAMPLE_MUTATIONS_HYPER` | `SAMPLE_MUTATIONS_HYPER_SUM` |
  | `SAMPLE_DELTAS_HYPO` | `SAMPLE_DELTAS_HYPO_MEAN` |
  | `SAMPLE_MEDIAN` | `SAMPLE_SIGNAL_BETA_MEDIAN` |
  | `SAMPLE_MODE_LOW` | `SAMPLE_SIGNAL_BETA_MODELOW` |
  | `SAMPLE_N_PROBES` | moved to `SAMPLE_SHEET_RESULT.csv` as `N_PROBES` — see the entry above |

- **The figure of `SIGNAL` is the scale of the values, `BETA` or
  `MVALUE`.** It used to be `MEAN`, a placeholder that made the key
  unique while describing a way of aggregating — which now has an axis
  of its own. Pivot files carry it, so a beta run and an M-value run no
  longer write the same file name and overwrite each other in one
  folder. WGBS, ONT and PacBio stay `BETA`: a methylation fraction from
  reads is the same bounded scale as an array beta value, and the
  package compares the two on purpose.

- **Pivot file names carry the aggregation**, e.g.
  `MUTATIONS_HYPER_CHR_CYTOBAND_SUM_HG19.parquet`. Result folders
  produced by earlier versions do not match the new names and recompute
  once. This buys a guarantee that did not exist: the name used to say
  nothing about which operator had produced the file, so an existing
  pivot was reused on trust.

- **`inference_details$aggregation` is required.** A request that does
  not name the reduction does not identify what it wants tested. A
  malformed request (no aggregation, or a name outside the taxonomy)
  stops the run; a request that no marker of the run admits — the median
  of a 0/1 marker, say — drops that row with a warning naming it and
  lets the other rows proceed.

- **Results carry an `AGGREGATION` column**, part of the row identity
  along with marker, figure, area and subarea, in the deduplication, in
  the resume match and in the cross-study overlaps.

- **The second-order analyses are grouped under a `meta_` prefix and
  renamed.** Six functions read the results of previous runs rather than
  the signal, which no other function in the package does, and they were
  scattered across the association and enrichment prefixes as if they
  belonged with the analyses that produce those results. They now say
  what they aggregate over, studies or subsamples, in the suffix:

  | was | is |
  |----|----|
  | `assoc_inter_study_association_meta_analysis()` | [`meta_association_across_studies()`](https://corsaro-lab.github.io/SEMseeker/reference/meta_association_across_studies.md) |
  | `assoc_inter_study_association_overlaps()` | [`meta_association_overlaps_studies()`](https://corsaro-lab.github.io/SEMseeker/reference/meta_association_overlaps_studies.md) |
  | `assoc_intra_study_association_subsamples_overlaps()` | [`meta_association_overlaps_subsamples()`](https://corsaro-lab.github.io/SEMseeker/reference/meta_association_overlaps_subsamples.md) |
  | `assoc_intra_study_association_replication()` | [`meta_association_replication()`](https://corsaro-lab.github.io/SEMseeker/reference/meta_association_replication.md) |
  | `enrich_inter_study_enrichment_compare()` | [`meta_enrichment_compare_studies()`](https://corsaro-lab.github.io/SEMseeker/reference/meta_enrichment_compare_studies.md) |
  | `enrich_intra_study_enrichment_subsamples_overlaps()` | [`meta_enrichment_overlaps_subsamples()`](https://corsaro-lab.github.io/SEMseeker/reference/meta_enrichment_overlaps_subsamples.md) |

  The old names are gone rather than deprecated. A deprecated alias
  keeps a name alive so that working code goes on working, and none of
  these six could run: each of them read at least one variable that was
  never assigned.

### Bug fixes

- **The row filter wrote into the workspace of whoever was using the
  package.** `assoc_filter_sql()` registered the table it was about to
  query in the global environment under a fixed name, queried it, and
  removed it. An object of that name belonging to the caller was
  overwritten and then deleted, so what was lost was not a name but its
  contents; and the removal was not protected against failure, so the
  one case that left the workspace dirty was the case where the query
  had already failed. The query is handed an environment of its own now,
  holding nothing but the table, living only as long as the call, and
  with an empty parent so that the only name it resolves is the table.
  It was the last assignment to the global environment in the package.

  A second defect sat next to it: the documented `TABLE` placeholder,
  for a condition carrying a sub-statement, was replaced with the name
  of a local variable rather than with the name the table is registered
  under, so that branch asked for a table nobody had registered. No
  caller passes a sub-statement, which is how it stayed broken.

- **An annotation cache written by a different version of the package.**
  The probe annotation is cached under
  `tools::R_user_dir("SEMseeker", "cache")`. It now records which
  columns it was built for, so a file written before a region class
  joined the vocabulary counts as a miss and is rebuilt, instead of
  being read and then used for a column it does not carry.

  That settles one direction only. The version that gets the other one
  wrong is a version already installed, which cannot be taught a format
  that postdates it: it reads the file, uses the result as a table, and
  stops on an undefined column far from anything it can see as a cause.
  So the name carries the shape as well,
  `probe_annotation_v2_<key>.rds`, and the two never open the same file.
  The file in the previous shape is left where it is, for the version
  still using it.

  On upgrade the annotation is therefore rebuilt once, about a minute,
  and read from the cache in about two seconds from then on.

- **A session outlived both the folder it was opened on and the call
  that closed it.** The session was read from memory first and the
  folder consulted only when memory was empty, so while a session was
  standing the folder decided nothing; and closing an analysis left that
  session in memory. Two consequences, both silent. An analysis opened
  on a new folder in the same R session inherited the previous one’s
  options, because a default is applied only to a value that is still
  unset, so an option the second analysis never named arrived with
  nothing to announce it. And a read taken after a close was answered
  with the closed session rather than refused.

  The folder now identifies the session: a session in memory that
  belongs to a different folder is not returned, and the folder’s own
  file is read instead, or an empty session when that file is absent.
  Resuming is unaffected, since resuming means the same folder and the
  folders then match. Closing empties the session, and closing one that
  is already closed is not an error. A read that names no folder when no
  session is open now fails with the message the package writes for it,
  rather than with an error about an argument of length zero.

  No exported function changes behaviour: each one opens its own session
  and closes it. What changes is that state no longer crosses from one
  analysis to the next. Most inherited values happened to equal the
  defaults, which is why this stayed out of sight: seeing it takes two
  analyses in one process, in that order, with the first naming an
  option the second does not.

- **A request for `multicore` on a platform without `fork()` was granted
  with a single worker.** `future::plan(multicore)` does not refuse such
  a platform: it accepts the request and degrades to one worker. Windows
  has no `fork()`, so a run taking the default
  `parallel_strategy = "multicore"` executed the whole pipeline in
  series while believing it was parallel, and nothing in the log said
  so. macOS already had an explicit conversion, for an unrelated reason
  (fork is unsafe there alongside Polars); a platform that simply lacks
  `fork()` had none. `core_parallel_session()` now converts `multicore`
  to `multisession` wherever
  [`parallelly::supportsMulticore()`](https://parallelly.futureverse.org/reference/supportsMulticore.html)
  is false, and logs the substitution the way the macOS path does.
  Measured on CI, same commit and same suite: 285 minutes on Windows
  against 134 on Linux. The ratio was the number of workers, not the
  speed of the platform.

- **A per-sample burden restricted to a region class was computed over
  the whole sample.** At `SCOPE = SAMPLE` the mask that selects the
  positions of a class was built from the full probe annotation table,
  including the probes with no annotation for that class. On a 450k run
  the mask covered all 485,512 positions whatever the class was, against
  365,860 for `GENE_WHOLE`, 84,342 for `GENE_TSS1500` and 62,870 for
  `ISLAND_N_SHORE`, so every restricted burden equalled the burden of
  the whole sample, and all classes returned the same number.
  Per-instance results were never affected, and neither were
  WGBS/long-read runs, where the annotation is resolved by coordinate
  overlap and carries only the positions of the class.

  **Migration.** Recompute the collapsed artefacts and any inference run
  on them: delete the `SCOPE = SAMPLE` pivots of the result folder, or
  rerun the analysis with `start_fresh = TRUE`. Per-instance results and
  the SEM layer need no action.

- **A consumer wrote over the file it was consuming.**
  `assoc_data_extractor()` read the canonical inference CSV, applied
  three filters — the figures of the marker, the `areas_sql_condition`
  of the request, the dropped `SAMPLES_SQL_CONDITION` columns — and
  wrote the filtered frame back over the same path. Extracting was
  therefore destructive: a narrow `areas_sql_condition` permanently
  reduced the result of the run, and the next iteration of its own loop
  read a file a previous iteration had truncated. It writes only to
  `destination_folder` now. `sem_metrics_name_collect()` left the read
  path with it — its body is commented out in full, but what it used to
  do is why it does not belong there: it wrote a registry to disk while
  a consumer was reading.

- **`assoc_results_get()` guessed which region class and which extent to
  read.** `area` defaulted to `"GENE"` and `scope` to `NULL`, which
  meant no filter at all. Both are required now, and removing the
  defaults immediately showed what they had been hiding: two enrichment
  backends declared neither, so they were reading every extent — the
  collapsed `SCOPE = SAMPLE` rows included — into a gene set, and four
  cross-study overlap call sites mixed the collapsed row of a region
  class with its per-instance rows. All seven now declare what they
  read.

- **Two dead adjustment flags removed.** `adjust_per_area` and
  `adjust_globally` re-ran
  [`p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) at read time on
  top of an already adjusted column — `pvalue_column` defaults to
  `PVALUE_ADJ_ALL_BH`, so either one meant BH over BH. No call site
  passed `TRUE`. `adjust_per_area` also reused the name `area` as its
  loop counter, shadowing the parameter, so the filter that followed
  selected the last area of the loop rather than the requested one.

- **The significance flags matched the method string, not the level.**
  `SIGNIFICATIVE_ADJ_ALL` and `SIGNIFICATIVE_ADJ` were computed over
  *every* column whose name contained the method —
  `grepl("BH", colnames)` — so a second adjusted level would have turned
  them into “significant at every level at once” without a visible
  change. They now select the `ALL` level by name. An empty selection
  yields `NA` instead of `TRUE`, which is what `all(logical(0))` used to
  return.

- **`filter_p_value` filtered on a column that is never created.**
  `assoc_analysis_save_results()` subset on `SIGNIFICATIVE_ADJ`, which
  is built by `assoc_results_get()` on the way out and never exists on
  the way in. The parameter defaults to `TRUE`, so the default path
  could not complete; every fixture in the suite sets it to `FALSE`,
  which is why nothing caught it. It filters on `SIGNIFICATIVE_ADJ_ALL`,
  the flag that exists at that point.

- **Two models adjusted p-values over a batch.**
  [`assoc_apply_stat_model()`](https://corsaro-lab.github.io/SEMseeker/reference/assoc_apply_stat_model.md)
  and `assoc_glm_model_bulk()` each wrote a `PVALUE_ADJ` over whatever
  chunk they had been handed, making the family a memory parameter; the
  value was then recomputed downstream anyway. Both removed. The one in
  [`assoc_apply_stat_model()`](https://corsaro-lab.github.io/SEMseeker/reference/assoc_apply_stat_model.md)
  also split its rows on `grepl("TOTAL", AREA_OF_TEST)`, and `TOTAL` was
  removed in this release — the predicate had been false on every row
  since, so its two branches had quietly become one.

### New features

- **`PROMOTER` is a region class of its own, masked once instead of
  grouped on read.** `AREA = GENE` gains `SUBAREA = PROMOTER`: the
  positions annotated to `TSS200`, `TSS1500` or `1stExon` are selected
  together, so one gene receives one measure of the promoter. Grouping
  the three windows when reading results instead put the same gene in
  three families, and a gene with three p-values has none, which is why
  the backends that require one per gene could not be used on this
  question at all.

  The class is a union, not a partition, and it is not alone in that:
  `GENE_WHOLE` has always been the union of every gene of a probe
  whatever the window. A probe annotated `TSS200` for one transcript and
  `TSS1500` for another is in the promoter of both genes and names each
  of them once, so no position is counted twice when the class is
  masked.

  The definition is the RefGene groups of the manifest. The regulatory
  column of the same manifest was considered and set aside: the two
  agree for about a third of the probes, that column is empty for three
  quarters of them, and it is not a rule about position relative to the
  transcription start, so it cannot be reproduced from coordinates
  alone.

  **What this changes in results you already have.** Nothing within a
  class: the values of `GENE_TSS1500`, `GENE_BODY` and every other class
  are untouched, since each masks the positions independently. What
  grows is the family a correction for multiple testing ranges over.
  `PVALUE_ADJ_KEY` is unaffected, because it lives inside one key;
  `PVALUE_ADJ_SCOPE_` and `PVALUE_ADJ_ALL` change, because the family
  gained a member. A run asking `subareas = "ALL"` also gains one region
  class per marker and figure, and the time and the artefacts that go
  with it. A comparison against an earlier analysis therefore holds on
  the raw p-values and on the per-key adjusted ones, and does not hold
  on the adjusted values whose scope spans region classes.

  The class is built on both annotation paths. On the array it is a
  column of the per-probe table, read from the RefGene groups of the
  manifest. On the coordinate path it is the three windows of the gene
  model put together and kept labelled by gene, which is the part that
  matters: the whole-gene class reduces its overlapping ranges and
  therefore carries coordinates instead of gene names, and a promoter
  labelled that way would answer nothing. Overlaps between the three
  windows of one gene are left standing on purpose, because a position
  is counted once per gene downstream.

  On the enrichment side `gene_region = "PROMOTER"` now stands for the
  single window of the same name instead of naming the three. The
  grouping it used to do when reading results is what the class removes:
  it reached one gene from three families, and the backends that need
  one p-value per gene could not be used.

- **Descriptors on any scope.** The signal descriptors are no longer a
  separate path: `SIGNAL` is a marker like the others, so a request at
  `SCOPE = SAMPLE` produces its median, mean, variance, IQR and, on the
  beta scale, its two modes restricted to a region class,
  e.g. `GENE_TSS1500_SIGNAL_BETA_MEDIAN`.

- **Density.** The mean of a binary marker over a scope is the fraction
  of its positions classified as epimutations. Unlike the raw burden it
  is comparable between region classes of different size, which the
  burden is not.

- Which reductions a marker admits is declared in one place. Continuous
  markers (`SIGNAL`, `DELTAS`, `DELTAR`) take the full descriptor set;
  counts take the sum and the mean, because their median and IQR are
  degenerate on a vector of zeros and ones. The two modes assume a
  bounded bimodal scale and are therefore restricted to the signal on
  the beta scale.

- **Per-sample burden restricted to a region class.** A per-sample
  number no longer has to be computed over every position of the sample.
  At `scope = "SAMPLE"` the region classes of the call are each reduced
  to one number per sample, so

  ``` r

  association_analysis(
    areas     = "GENE",
    subareas  = "TSS1500",
    inference_details = data.frame(
      independent_variable = "Phenotest",
      family_test          = "spearman",
      aggregation          = "SUM",
      scope                = "SAMPLE"))
  ```

  tests the burden carried by the TSS1500 probes alone, against the
  burden over the whole sample that `areas = "SAMPLE"` gives. The result
  rows say which one they are in `AREA`, `SUBAREA` and `SCOPE` rather
  than in a name squashed into one column, and the readable per-sample
  table is composed on read with
  `sem_study_summary_get(regions = c("SAMPLE", "GENE_TSS1500"))`, which
  joins `GENE_TSS1500_<MARKER>_<FIGURE>_<AGG>` onto the sample sheet. A
  class the run does not register refuses the request instead of
  answering with an empty result.

  Each position is counted **once**, even when the annotation maps it to
  several genes. The burden is computed from the POSITION pivot
  restricted to the probes of the region, not by summing the per-gene
  pivot: summing the latter would count a multi-gene probe once per
  gene.

### Dependencies

- **Nine declared dependencies the package never called are gone.**
  `FSA`, `fst`, `future.apply`, `gridExtra` and `zoo` leave `Imports`;
  `fitdistrplus`, `openai`, `pkgdown` and `wordcloud` leave `Suggests`.
  With `methods` added to `Imports`, which the package does use, and
  `ggrepel` and `memuse` to `Suggests`, the declared counts go from 47
  and 40 to 43 and 38. A declared import is installed whether or not
  anything reaches it, so what this removes is install time for every
  user rather than source lines.

### Documentation

- The vignettes now show the names this version writes: `SIGNAL` pivots
  carry the scale of the run (`SIGNAL_BETA_*`, or `SIGNAL_MVALUE_*`),
  file names are uppercase, and the optional `AGGREGATION` segment is
  part of the documented pattern.
  [`sem_coverage_analysis_report()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_coverage_analysis_report.md)
  describes its `signal_data` path the same way.

## semseeker 0.99.4

### Breaking changes

- **The per-sample burden moved out of `SAMPLE_SHEET_RESULT.csv` into a
  new sibling file, `SAMPLE_STATS_RESULT.csv`.** The columns that used
  to be appended to the sample sheet (`MUTATIONS_HYPER`, `DELTAS_HYPO`,
  …, and `PROBES_COUNT`) were aggregated over every probe with no
  genomic filter — that is the *sample* scope of the new artefact — and
  are now written there as `SAMPLE_<MARKER>_<FIGURE>` and
  `SAMPLE_N_PROBES`. The sample sheet stays the description of the
  study; the two files join on `Sample_ID`, and
  `sem_study_summary_get()` performs that join for you, so analyses
  inside the package are unaffected. Code that read the burden straight
  from `SAMPLE_SHEET_RESULT.csv` must read the sibling instead.
  *(Superseded in 0.99.5: the sibling file no longer exists, the join is
  composed from the `SCOPE = SAMPLE` artefacts, and `N_PROBES` returned
  to the sample sheet.)*

### New features

- **Per-sample signal descriptors.** Alongside the burden, the new
  sibling carries `SAMPLE_MEDIAN`, `SAMPLE_MEAN`, `SAMPLE_VARIANCE`,
  `SAMPLE_IQR` and `SAMPLE_N_PROBES` for every sample. On the beta scale
  it also carries the two modes of the bimodal distribution,
  `SAMPLE_MODE_LOW` and `SAMPLE_MODE_HIGH`, estimated as the highest
  density peak on each side of 0.5. On M-values the distribution is
  unimodal and the split carries no meaning, so the two columns are
  omitted rather than filled with a meaningless number. Column names are
  composed by a single shared helper, so producer and consumer cannot
  drift apart. Region scopes (`<AREA>[_<SUBAREA>]_*`) are the next step;
  the naming already accommodates them.

- **Coverage is now a mandatory pre-step of every SEM analysis.**
  Coverage used to be an opt-in report, so a run could go straight to
  SEM detection on input that barely overlaps the reference annotation
  (long-read positions against an Illumina manifest, a batch with a
  probe mismatch, the wrong genome build) and produce thresholds
  computed on a handful of probes. Every run now: writes the coverage
  charts, logs a coverage banner (`input_positions` /
  `covered_by_reference` / percentage), writes a `COVERAGE_GATE.json`
  sidecar for audit, and **stops** when coverage falls below the new
  `coverage_minimum` parameter (default 80%). The charts are produced
  even when the gate rejects the run — they are what shows which regions
  were missing. Coordinate-based technologies (WGBS, long reads) derive
  their annotation from the positions themselves, so the threshold is
  not applied there. Lower `coverage_minimum` explicitly for deliberate
  cross-technology runs.

- The coverage charts are now computed over the full annotation set
  instead of the areas selected for the run. `areas` defaults to
  `POSITION` only, which the coverage report skips, so on a default run
  the charts were previously never produced.

### Documentation

- `inst/CITATION` now carries the Zenodo DOI `10.5281/zenodo.5095416`
  instead of a Bioconductor DOI that does not resolve (the package is
  not on Bioconductor yet), and the README no longer says a Zenodo DOI
  “will be registered” — the archive has existed since 2021.

### Bug fixes

- **A sample sheet that shares no identifier with the computed pivots no
  longer produces a silently empty result.** `sem_study_summary_total()`
  merged the per-sample burden onto the sample sheet by name with
  `all.x = TRUE`: when the two sides had no identifier in common, every
  burden column landed as `NA` while `PROBES_COUNT` stayed populated,
  and each `depth = 1` inference downstream then failed with “data are
  not the same size”. The merge now stops with a message naming both
  sides, and reports partially missing samples as a warning. The
  accumulator inside the function is also a proper local binding now: it
  was resolved with [`exists()`](https://rdrr.io/r/base/exists.html),
  which reaches the global environment.

- The same [`exists()`](https://rdrr.io/r/base/exists.html) pattern was
  removed from `sem_coverage_analysis()`, which could also raise “object
  ‘tot_result’ not found” when no area produced a usable table.

- **Sample identifiers containing `-`, `.` or spaces are now handled
  correctly.** Sample-column names of the signal matrix are normalised
  (uppercase, non-alphanumeric characters replaced by `_`), but the
  sample sheet identifiers were used as-is when selecting those columns.
  With identifiers such as `C3L-00001-06` the two sides never matched:
  [`util_exploratory_analysis()`](https://corsaro-lab.github.io/SEMseeker/reference/util_exploratory_analysis.md)
  wrote a cleaned signal parquet holding the `PROBE` column only, and
  the SEM pipeline stopped with `undefined columns selected`. Datasets
  whose identifiers are already alphanumeric (e.g. `GSM123456`) were
  unaffected. Both sides are now normalised through a single, idempotent
  internal helper before any name-based column selection; distinct
  identifiers that would collapse onto the same normalised name, and
  identifiers without a matching signal column, are reported explicitly
  instead of failing later.

## semseeker 0.99.3

### Documentation

- Aligned the delta-metric documentation in the vignettes and README
  with the implementation: the
  `DELTAS`/`DELTAR`/`DELTAP`/`DELTARP`/`DELTAQ`/`DELTARQ` descriptions
  now reflect the relative-delta ratio and its equal-width and quantile
  ranked variants. Corrected the pivot file-name examples to
  `Data/Pivots/<MARKER>/<MARKER>_<FIGURE>_<AREA>_<SUBAREA>_<build>.parquet`
  and updated a stale
  [`enrichment_analysis()`](https://corsaro-lab.github.io/SEMseeker/reference/enrichment_analysis.md)
  reference.

### Bug fixes

- **`plot_box_plot()`: fixed R CMD check ERROR under ggplot2 \>= 4.0.**
  `ggpubr::stat_compare_means(label = "p.format")` builds an internal
  `after_stat(create_p_label(...))` expression that ggplot2 \>= 4.0
  cannot resolve when ggpubr is loaded via `::` but not attached,
  causing “could not find function ‘create_p_label’”
  (test-2-box-plot.R). The comparison p-value is now computed directly
  from `stats` (`t.test`/`wilcox.test`/`kruskal.test`/`anova`) and drawn
  with
  [`ggplot2::annotate()`](https://ggplot2.tidyverse.org/reference/annotate.html),
  removing the ggpubr rendering-path dependency. Behaviour change: the
  `kruskal.test` branch now shows the overall test p-value only; the
  per-pair `ggpubr` brackets have been dropped. Also fixed the
  `unit=`/`units=` partial-argument-match warning in `ggsave()`.

### Dependencies

- Bumped pinned GitHub Actions: `actions/cache` 4→6,
  `actions/upload-artifact` 4→7, `actions/dependency-review-action` 4→5,
  `codecov/codecov-action` 4→7.

## semseeker 0.99.2

### Breaking changes

- **LESIONS detection now uses genomic distance, not probe count.** The
  legacy `sliding_window_size` parameter (probe-count based, default 11)
  has been REMOVED. It is replaced by `LESIONS_BP` (default 2000), the
  maximum bp distance for two probes to be considered part of the same
  enrichment window. Same registration pattern as `DELTAQ_Q` /
  `DELTAP_B`: registered in
  [`core_init_env()`](https://corsaro-lab.github.io/SEMseeker/reference/core_init_env.md),
  surfaces through the `Q` column of `keys_markers_default_discrete`,
  exposed via `semseeker(LESIONS_BP = ...)`. Rationale: probe-density
  varies dramatically across the genome and across array platforms (450K
  ~485k probes, EPIC ~865k, LONGREAD bedmethyl variable). A fixed
  11-probe window covers ~70kb on average on 450K but ~500bp inside a
  CpG island — biologically incomparable. `LESIONS_BP=2000` matches the
  typical span of a CpG island or DMR and yields a single semantics
  across platforms. Migration: any caller passing
  `sliding_window_size=N` must replace it with `LESIONS_BP=M` (no
  equivalence formula; the metric has changed). Multi-window sensitivity
  will be tackled in a later release (vector-valued `LESIONS_BP`).

### New features

- **CpG-island subareas aligned to Illumina `Relation_to_Island`.** The
  `ISLAND` area now exposes all six Illumina contexts plus the whole
  neighbourhood: `WHOLE`, `ISLAND`, `N_SHORE`, `S_SHORE`, `N_SHELF`,
  `S_SHELF`, `OPENSEA`. Previously the island core (`Island`) and the
  open-sea compartment (`OpenSea`) were lost. `ISLAND_WHOLE` is
  **redefined** to mean the whole island neighbourhood (core + shores +
  shelves, ±4 kb), mirroring `GENE_WHOLE`; use the new `ISLAND` subarea
  for the core alone. `OPENSEA` groups each open-sea CpG by the
  inter-neighbourhood genomic gap that contains it, labelled
  `chr:start-end` (never spanning a chromosome). Semantics are
  centralised in `island_opensea.R` and shared by both the Illumina
  (`anno_probe_annotation_build`) and coordinate/AnnotationHub
  (`anno_area_granges_build`) backends. See the getting-started
  vignette.

- **`binomial_bulk` family + goodness-of-fit metrics extension.** New
  `family_test = "binomial_bulk"` dispatches to `assoc_glm_model_bulk()`
  for bulk per-probe logistic regression via `Rfast::glm_logistic`
  (parallelised with `foreach %dorng%`), ~10-20× faster than the
  per-probe [`stats::glm`](https://rdrr.io/r/stats/glm.html) path.
  Drop-in replacement for `family_test = "binomial"` at PROBE-level
  inference details (LESIONS, MUTATIONS). Same legacy schema: per-coef
  PVALUE/ESTIMATE columns plus top-level PVALUE/PVALUE_ADJ.

  Standard errors are derived from the Fisher information at the MLE
  (`Var(β̂) = (X' diag(p(1-p)) X)^{-1}`), matching
  [`stats::glm`](https://rdrr.io/r/stats/glm.html) Wald output.

  [`io_data_preparation()`](https://corsaro-lab.github.io/SEMseeker/reference/io_data_preparation.md)
  gains a universal degenerate-burden filter: columns with `var(Y) == 0`
  are dropped before reaching the model. Critical for LESIONS @ PROBE
  where ~92% of probes are all-zero across samples (manifest-aligned
  pivot, retained for positional join with annotations). The filter
  applies to every family — binomial GLM no longer diverges on constant
  Y, limma/voom no longer produces NaN t-stats, polynomial no longer
  fits rank-deficient designs.

  Ten new metrics registered in `metrics_properties.rda`:

  | Metric | Engine | Direction | Notes |
  |----|----|----|----|
  | `T_STAT_MODERATED` | limma_2, voom_2 | Higher better | eBayes-moderated t-stat per coef |
  | `B_STATISTIC` | limma_2, voom_2 | Higher better | log-odds of differential expression (lods) |
  | `F_STAT_MODERATED` | limma_2, voom_2 | Higher better | joint F across non-intercept coefs (parabolic test) |
  | `POSTERIOR_RESIDUAL_VAR` | limma_2, voom_2 | Lower better | s2.post diagnostic |
  | `MCFADDEN_R2` | binomial_bulk | Higher better | 1 − devi/null_devi pseudo-R² |
  | `NAGELKERKE_R2` | binomial_bulk | Higher better | scaled Cox-Snell pseudo-R² |
  | `C_STATISTIC_AUC` | binomial_bulk | Higher better | discrimination (= AUC) |
  | `DEVIANCE_RATIO` | binomial_bulk | Lower better | devi / null_devi |
  | `AIC_VALUE` | all GLM | Lower better | uppercase canonical of legacy `aic_value` |
  | `BIC_VALUE` | all GLM | Lower better | new |

  The metrics replace R²/R²_adj for limma/voom (lmFit doesn’t return R²
  natively, and the eBayes-moderated diagnostics are more informative)
  and provide the analogous goodness-of-fit signal for binomial logistic
  regression (R² doesn’t apply to {0,1} outcomes).

- **Session provenance metadata** (C-06). Every
  [`semseeker()`](https://corsaro-lab.github.io/SEMseeker/reference/semseeker.md)
  run now writes `session_metadata.json` to the result folder at the
  start of analysis:
  `{"genome_build":"hg19","tech":"K850","semseeker_version":"0.99.0","created":"...","sample_n":120}`
  The file is human-readable and parseable without R, suitable for
  pipeline auditing and automated compatibility checks. Pivot files
  (parquet) additionally receive a sidecar `*_meta.json` with the same
  build/tech stamp; pivot file names now include the genome build as a
  suffix before the extension
  (e.g. `MUTATIONS_HYPER_GENE_TSS1500_hg19.parquet`) as
  belt-and-suspenders provenance. Inference CSV outputs gain two
  constant columns — `GENOME_BUILD` and `TECH` — that survive any
  downstream merge or stack operation. New exported function
  `core_check_session_compatibility(session_list)`: **stops** if
  `genome_build` differs across sessions (physically incomparable
  coordinates); **warns** if `tech` differs (cross-array meta-analysis
  is valid on the probe intersection but must be explicit).
  `assoc_intra_study_association_replication()` now calls this guard
  internally: stops with a clear message when origin results carry a
  different `GENOME_BUILD` than the current session.

### Breaking changes

- **[`semseeker()`](https://corsaro-lab.github.io/SEMseeker/reference/semseeker.md)
  no longer auto-converts M-values to beta.** The `auto_convert_mvalues`
  parameter has been removed and the `.looks_like_mvalues()` helper
  deleted. Input values are now passed through unchanged; if you need
  conversion, call
  [`sem_mvalue_to_beta()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_mvalue_to_beta.md)
  explicitly before
  [`semseeker()`](https://corsaro-lab.github.io/SEMseeker/reference/semseeker.md).
  The beta-vs-M-value flag is still detected and stored in `ssEnv$beta`
  by
  [`core_get_meth_tech()`](https://corsaro-lab.github.io/SEMseeker/reference/core_get_meth_tech.md),
  so downstream code that consults that flag continues to work.

- **`start_fresh` defaults to `FALSE`.**
  [`core_init_env()`](https://corsaro-lab.github.io/SEMseeker/reference/core_init_env.md)
  no longer deletes the result folder before starting. Existing results
  are preserved unless the caller explicitly passes
  `start_fresh = TRUE`. The Shiny UI exposes this as a checkbox (“Delete
  result folder before running”, unchecked by default).

### Bug fixes

- **macOS: tests default to `multisession` instead of `multicore`**
  (E-14). `multicore` (fork) is unsafe on macOS with Polars’ C++ thread
  pool — forked children can be killed by Mach exceptions. `setup.R` now
  selects `multisession` on Darwin, `multicore` on Linux. All `%dorng%`
  foreach bodies now call `core_update_session_info(ssEnv)` as their
  first statement to populate the worker’s `.pkgglobalenv` — required
  because `multisession` workers are fresh R processes where the session
  singleton is empty.

- **`chr` prefix mismatch in Polars join** (E-13).
  [`io_dump_sample_as_bed_file()`](https://corsaro-lab.github.io/SEMseeker/reference/io_dump_sample_as_bed_file.md)
  prepends `chr` to chromosome names, but `signal_thresholds` retains
  bare numbers from probe annotations. The inner join in
  `util_join_values_to_thresholds()` returned 0 rows → no mutations
  detected. Fix: `util_join_values_to_thresholds()` now strips the `chr`
  prefix from both sides before joining.

- **`exists("signal_data")` scoped to local environment in
  `sem_analyze_batch()` and
  [`sem_analyze_population()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_analyze_population.md)**
  (E-01). The previous `exists("signal_data")` used `inherits = TRUE` (R
  default), which walked all the way up to `.GlobalEnv`. If the user had
  a `signal_data` object in their session (the normal case — they load
  data before calling
  [`semseeker()`](https://corsaro-lab.github.io/SEMseeker/reference/semseeker.md)),
  the guard fired even though the local copy had already been freed, and
  the subsequent `rm(signal_data)` produced a spurious
  `"object not found"` warning. In the worst case (interactive session
  where local and global scopes coincide) it could silently delete the
  user’s data. Fix:
  `exists("signal_data", envir = environment(), inherits = FALSE)` +
  `rm("signal_data", envir = environment())` in both files.

- **Polars inner join replaces positional zip in
  [`sem_mutations_get()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_mutations_get.md),
  [`sem_delta_single_sample()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_delta_single_sample.md),
  [`sem_deltar_single_sample()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_deltar_single_sample.md);
  coverage banner in
  [`sem_analyze_population()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_analyze_population.md)**
  (A-10). The previous implementation sorted both `values` and
  `thresholds` by CHR/START/END and then compared them row-by-row
  (positional zip). When `signal_thresholds` came from a different run
  (cross-run analysis, e.g. Nanopore sample vs Illumina reference batch
  passed via `populationControlRangeBetaValues`), the two position sets
  could differ in size or overlap, producing silently wrong
  mutation/delta calls or an out-of-bounds crash. Changes:

  - Added `util_join_values_to_thresholds()` — a private helper that
    performs a Polars lazy inner join on `(CHR, START, END)`. Shared by
    all three per-sample functions to ensure consistent intersection
    logic. Required for Nanopore bedmethyl files (28M+ rows where base-R
    [`merge()`](https://rdrr.io/r/base/merge.html)/[`match()`](https://rdrr.io/r/base/match.html)
    is too slow).
  - [`sem_mutations_get()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_mutations_get.md),
    [`sem_delta_single_sample()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_delta_single_sample.md),
    [`sem_deltar_single_sample()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_deltar_single_sample.md)
    now use the helper; zero-overlap guard returns an empty result
    rather than crashing.
  - Coverage banner moved from per-sample (inside
    [`sem_mutations_get()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_mutations_get.md))
    to per-batch (at the start of
    [`sem_analyze_population()`](https://corsaro-lab.github.io/SEMseeker/reference/sem_analyze_population.md)
    before the per-sample loop). Emitted once per batch:
    `input_positions | beta_range_positions | covered_by_inner_join`.

### Bug fixes (A-09: assoc_bayes_analysis rewrite)

- **[`assoc_bayes_analysis()`](https://corsaro-lab.github.io/SEMseeker/reference/assoc_bayes_analysis.md):
  9 bugs fixed** (A-09).
  - **Loop off-by-one** (bug 1): `for (a in length(markers))` iterated
    only once (`a = 2`, only “LESIONS”), silently skipping “MUTATIONS”.
    Fixed with [`seq_along()`](https://rdrr.io/r/base/seq.html).
  - **Wrong file path** (bug 2): `read_delim(io_pivot_file_name)` passed
    the function object instead of the local variable `pivot_filename` →
    runtime connection error.
  - **Missing assignment** (bug 3): `tempDataFrame` used before being
    assigned from `pivot` → “object not found” crash. Added
    `tempDataFrame <- pivot`.
  - **[`subset()`](https://rdrr.io/r/base/subset.html) with string
    literal** (bug 4): `subset(df, "Sample_Group" != "Reference")` is
    always `TRUE` → Reference samples never filtered → contaminated
    Bayes estimates. Fixed to bare column reference
    `subset(df, Sample_Group != "Reference")`.
  - **Column drop off-by-one** (bug 3 cont.): `[, c(-1,-3)]` dropped the
    first data column or the `independent_variable` column depending on
    session config. Replaced with `colnames != "Sample_ID"` (remove only
    the merge key).
  - **[`exists()`](https://rdrr.io/r/base/exists.html) without scope**
    (bug 5): same pattern as E-01; fixed with
    `inherits = FALSE, envir = environment()`.
  - **Duplicate [`max()`](https://rdrr.io/r/base/Extremes.html)
    computation** (bug 6): `max_P_case` was computed twice,
    `max_P_control` never computed → filtered output missed Control
    criterion.
  - **Output filename typo** (bug 7): `"bayes_analisys"` →
    `"assoc_bayes_analysis"`.
  - **`c` as loop variable** (bug 8): foreach variable named `c`
    shadowed the base [`c()`](https://rdrr.io/r/base/c.html) function.
    Renamed to `col_idx`.
  - **Hardcoded thresholds** (bug 9): 0.9 / 0.1 are now
    `bayes_case_threshold` and `bayes_control_threshold` parameters with
    the original values as defaults.

### Statistical model changes

- **`sem_lesions_get()`: replaced hypergeometric with binomial test**
  (A-01). The sliding window advances one probe at a time, so each probe
  participates in up to `sliding_window_size` consecutive windows —
  sampling with replacement. The hypergeometric distribution assumes
  sampling without replacement and produced inflated (too-small)
  p-values. The new test is:
  `P(X ≥ ENRICHMENT | Binomial(sliding_window_size, p0))` where
  `p0 = MUTATIONS_COUNT / PROBES_COUNT` is the empirical background
  mutation rate for the grouping unit (gene, chromosome, …). Expected
  impact: more conservative lesion calls, better calibration for samples
  with low or high global methylation variation.

## semseeker 0.11.0

### New features

- Added three pkgdown vignettes: Getting started, Association analysis
  (all 15+ model families), Pathway and enrichment analysis (all 6
  backends).
- Added GitHub Actions CI matrix: macOS, Ubuntu, Windows
  (`R-CMD-check.yml`).
- Added test coverage workflow (`test-coverage.yml`) with Codecov
  upload.
- Added `./ci-local.sh` for local Docker-based CI reproduction (`check`
  and `coverage` modes).

### Bug fixes

- Fixed `future::plan(multicore, workers = 0)` crash when
  `availableCores()` returns 1 (e.g. in covr subprocess): added
  `max(1L, nCore)` guard in `parallel_session.R`.

### Documentation

- Corrected SEM citations: replaced Teschendorff with correct
  attribution to Gentilini et al. 2015 (<doi:10.18632/aging.100792>) and
  Corsaro et al. 2023 (<doi:10.3390/cancers15164109>).
- Added differential signal analysis section (SIGNAL_MEAN) to
  getting-started vignette.

## semseeker 0.10.0 and earlier

See git log for earlier changes.
