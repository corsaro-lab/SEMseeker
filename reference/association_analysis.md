# Association analysis of SEMseeker results

Run statistical association models between SEM metrics and a phenotype
variable. Supports group tests (Wilcoxon, t-test), GLM families
(gaussian, poisson, binomial), quantile regression, correlations
(Pearson, Kendall, Spearman), and multi-covariate formulas (e.g.
`MUTATIONS_* ~ covariate1 + covariate2`).

## Usage

``` r
association_analysis(
  inference_details,
  result_folder,
  maxResources = 90,
  parallel_strategy = "multisession",
  start_fresh = FALSE,
  ...
)
```

## Arguments

- inference_details:

  data.frame. Each row defines one analysis run. Required columns:

  independent_variable

  :   Sample sheet column used as grouping / covariate variable.

  independent_variable_order

  :   Optional. The levels of an ordinal independent variable in the
      order the request intends, `"+"`-separated, e.g.
      `"reference + in situ + I + II + III + IV"`.

      It is not a presentation detail. The order decides which
      comparisons are consecutive, the sign of a difference between two
      levels, and `levels()[1]`, which is the reference category every
      regression on the variable is expressed against. Sorting the
      labels answers a different question: the stage above sorts to
      `I, II, III, in situ, IV, reference`, so the two comparisons that
      matter are not adjacent and two that mean nothing are.

      It also removes the need for a hand-built numeric column. The
      regression families coerce their data to numeric, so a labelled
      ordinal variable became `NA` and the only way to analyse it was to
      add a second column holding the same thing as a number. With a
      declared order the labels have positions and the position is the
      number.

      A level present in the data that the order does not place is
      refused and named: appending it would invent a position and
      dropping it would remove samples silently. A declared level absent
      from the subset is dropped, because a samples filter legitimately
      removes one.

      Absent, the levels are sorted with
      [`gtools::mixedsort`](https://rdrr.io/pkg/gtools/man/mixedsort.html),
      which reads embedded numbers as numbers (`"2"` before `"10"`).
      That helps levels that are numbers written as text and does
      nothing for words. The order used is recorded in the result as
      `INDEPENDENT_VARIABLE_ORDER`.

  family_test

  :   Statistical model: `"wilcoxon"`, `"stats::t.test"`, `"gaussian"`,
      `"poisson"`, `"binomial"`, `"pearson"`, `"kendall"`, `"spearman"`,
      or quantile regression as `"quantreg_<tau>_<runs>"` (e.g.
      `"quantreg_0.25_2000"`).

  covariates

  :   Sample sheet columns to adjust for, `"+"`-separated. They enter
      the model as main effects, which is what holding them constant
      means.

  covariates_transformation

  :   Optional. One transformation per covariate, `"+"`-separated and
      paired with `covariates` by position, e.g. `"exp + pow_2 + none"`
      for three covariates of which the third is used as it is. The
      vocabulary is the one `transformation_y` uses, plus `"pow_<n>"`.

      A single value cannot answer for several covariates: asking for
      `log10` of the covariates would mean `log10` of age and of body
      mass index alike, and the reason to transform one is rarely the
      reason to transform another. If the burden grows exponentially
      with age, adjusting a second-degree polynomial in stage with a
      LINEAR term in age does not leave small residuals: it leaves a
      curvature in age inside the residual, and the model attributes it
      to stage, because stage is the only term that can curve. The
      approximation does not blur the covariate, it contaminates the
      estimate the request is about.

      The values are transformed before the formula sees them, so a
      transformed covariate is a new column named
      `<COVARIATE>_<TRANSFORMATION>` and its coefficient is reported
      under that name. The lengths of the two fields have to agree; they
      are not recycled.

  transformation_y

  :   Transformation applied to the dependent variable: `"none"`,
      `"scale"`, `"log"`, `"log2"`, `"log10"`, `"exp"`, or
      `"quantile_<n>"` (e.g. `"quantile_3"`).

  scope

  :   Required. Which of the two aggregations to run, over the region
      classes of the call (`areas`, `subareas`). `"SAMPLE"` reduces the
      positions of each class to one number per sample: the burden, or
      its density, or a descriptor of the signal. `"INSTANCE"` reduces
      them to one number per instance of the class: one row per gene,
      per island, per cytoband, per probe.

      The two are **mutually exclusive**. They used to be produced
      together and written into the same file, which made every result
      the union of two different questions; a request that wants both
      now writes two rows, and each carries its own `SCOPE` in the
      output.

      It has no default on purpose. Any default would answer half of
      what was asked and say nothing about the other half.

  aggregation

  :   Required. How the positions are reduced to the one number the
      model is fitted on: `"SUM"`, `"MEAN"`, `"MEDIAN"`, `"VARIANCE"`,
      `"IQR"`, `"MODELOW"` or `"MODEHIGH"`. While every marker admitted
      exactly one operator this could stay implicit; a scope now carries
      several, so the request has to name the one it wants. Which are
      admissible depends on the marker: a count carries `SUM` (the
      burden) and `MEAN` (the density, the form comparable across
      regions of different size), while its median and IQR are
      degenerate; the two modes exist only for the signal on the beta
      scale. A request no marker of the run admits is dropped with a
      warning naming it, not answered with an empty result.

  The markers are **not** named in `inference_details` either. They are
  chosen by the `markers` argument of this call and every row of the
  request is tested on all of them, one result file per marker. A
  `marker` column was documented here for a long time and never existed
  in the vocabulary, so a request written from that description was
  rejected as carrying an unknown column.

  The region classes are **not** named in `inference_details`: they are
  the `(AREA, SUBAREA)` pairs of the run, declared with the `areas` and
  `subareas` arguments of this call and built at runtime. Both scopes
  range over the same pairs, so `scope = "SAMPLE"` with
  `areas = c("GENE", "PROBE")` gives the burden over the gene probes and
  the burden over the whole sample, and `scope = "INSTANCE"` gives one
  row per gene and one row per probe. The artefact is built on the way
  in if it does not exist yet, so a class no previous run foresaw costs
  one scan of the position pivot rather than a rerun.

  Result rows carry the coordinates as columns: `MARKER`, `FIGURE`,
  `SCOPE`, `AREA`, `SUBAREA`, `AGGREGATION`, never a class name squashed
  into one of them.

- result_folder:

  character. Path to the SEMseeker result folder.

- maxResources:

  numeric. Maximum percentage of CPU cores to use (default 90).

- parallel_strategy:

  character. Parallelisation backend; one of `"multisession"`,
  `"sequential"`, `"cluster"` (default `"multisession"`). Asking for
  `"multicore"` is accepted and converted to `"multisession"`: it means
  fork(), which is unsafe with this package's native thread pool on
  every platform that offers it, and absent on Windows. The conversion
  is logged.

- start_fresh:

  logical. If `TRUE`, delete the previous inference results (the
  `Inference` folder inside `result_folder`) before running (default
  `FALSE`). The deletion is refused, and the run stops, when
  `result_folder` is not a folder SEMseeker created (it holds no
  `Log/session_info.rds`).

- ...:

  Additional arguments passed to
  [`core_init_env()`](https://corsaro-lab.github.io/SEMseeker/reference/core_init_env.md).

## Value

Invisibly `NULL`. Inference result CSV files are written to the
`Inference/` sub-folder of `result_folder`, one file per
marker/area/family combination defined in `inference_details`.

## Examples

``` r
result_dir <- tempdir()
if (FALSE) { # \dontrun{
association_analysis(
  inference_details = data.frame(
    independent_variable = "Sample_Group",
    family_test          = "wilcoxon",
    transformation_y     = "none",
    aggregation          = "MEAN",
    scope                = "INSTANCE"
  ),
  result_folder     = file.path(tempdir(), "semseeker_results"),
  markers           = "DELTARP",
  areas             = "GENE",
  subareas          = "WHOLE",
  multiple_test_adj = "BH"
)
} # }
```
