# Run SEMseeker on methylation data from any supported source

Public entry point. Accepts a wide range of inputs - bedmethyl files
(modkit / nanopolish), coordinate-based data frames (WGBS / long-read),
Illumina probe-indexed matrices, or already-loaded data frames -
normalises them to the internal format, fixes the assembly of the run
(see `genome_build`), and delegates to the core pipeline
[`sem_core`](https://corsaro-lab.github.io/SEMseeker/reference/sem_core.md).
Input values are passed through unchanged: if you need to convert
M-values to beta, call
[`sem_mvalue_to_beta`](https://corsaro-lab.github.io/SEMseeker/reference/sem_mvalue_to_beta.md)
explicitly before `semseeker()`.

## Usage

``` r
semseeker(
  input,
  sample_sheet,
  result_folder,
  input_type = c("auto", "bedmethyl", "coord_df", "matrix"),
  tech = NULL,
  genome_build = NULL,
  reference_mode = NULL,
  ...
)
```

## Arguments

- input:

  Input signal data. See details for supported forms.

- sample_sheet:

  Data frame (or list of data frames) with a `Sample_ID` column
  identifying samples.

- result_folder:

  Output directory.

- input_type:

  One of `"auto"` (default), `"bedmethyl"`, `"coord_df"`, `"matrix"`.
  When `"auto"`, the type is inferred from the object class / file
  extension.

- tech:

  Optional technology label (`"K850"`, `"K450"`, `"K27"`, `"WGBS"`,
  `"LONGREAD"`). If `NULL` (default) it is auto-detected downstream by
  [`core_get_meth_tech()`](https://corsaro-lab.github.io/SEMseeker/reference/core_get_meth_tech.md).

- genome_build:

  Reference assembly of the coordinates: `"hg19"`, `"hg38"`, `"mm10"` or
  `"legacy"`. A run works on one assembly, which names every pivot and
  is recorded in the session. For coordinate inputs (bedmethyl files,
  WGBS or long-read data frames) only whoever aligned the reads knows
  it, so it has no default and must be given. For an Illumina matrix it
  is the assembly of the array manifest (hg19 for the 27k, 450k and EPIC
  manifests) and can be omitted; a different value is refused, because
  the probe coordinates would keep the manifest's assembly while the
  areas were built on the declared one. A result folder keeps the
  assembly of its first run for good: a later run on the same folder
  that declares another one is refused, `start_fresh = TRUE` included,
  and one that declares none uses the recorded one. SEMseeker never
  converts coordinates from one assembly to another. Every refusal comes
  before anything is written.

- reference_mode:

  How a sample that is both in the Reference and in a group compared
  with it (a two-role sample) is judged: `"leave_one_out"` on thresholds
  computed from the Reference without it, `"all"` on thresholds computed
  from the whole Reference, itself included. A sample judged on
  thresholds it helped build loses calls: with six reference samples
  most of them, and with four or fewer it can have none. The sample
  sheet says who has two roles (the same `Sample_ID` in the Reference
  and in another group); when it has any, `reference_mode` is required
  and has no default, and `"all"` reproduces the results of earlier
  versions. For each two-role sample the run reports the calls it has
  with each set of thresholds. Samples only in the Reference build the
  thresholds and are not in the results; samples only in other groups
  are judged on the whole Reference in both modes. The run is refused,
  before anything is written, when the Reference lists a sample twice,
  when a sample is in two groups other than the Reference, when fewer
  than two reference values are left to compute the quartiles, and, for
  `"leave_one_out"`, with `bulk_population = FALSE`. A result folder
  keeps the mode of its first run.

- ...:

  Additional arguments forwarded to
  [`sem_core`](https://corsaro-lab.github.io/SEMseeker/reference/sem_core.md)
  and
  [`core_init_env()`](https://corsaro-lab.github.io/SEMseeker/reference/core_init_env.md)
  (e.g. `parallel_strategy`, `alpha`, `LESIONS_BP`, `marker`, `areas`).
  `LESIONS_BP` (default 2000) is the maximum bp distance between two
  probes for them to be in the same LESIONS enrichment window - replaces
  the legacy `sliding_window_size` probe-count parameter (removed in
  0.99.2). `coverage_minimum` (default 80) is the minimum percentage of
  input positions that must be present in the reference annotation: the
  coverage charts are written on every run, and the run stops below this
  threshold Lower it explicitly for deliberate cross-technology runs.
  The per-sample statistics are no longer selected here: they are built
  on demand by `sem_study_summary_get(regions = ...)` and by
  `association_analysis(scope = "SAMPLE")` over the region classes that
  call declares, so a region class that was not foreseen at run time
  costs one scan instead of a whole rerun. Each position is counted
  once, even when it is annotated to several genes.

## Value

Invisibly `NULL`; writes output files to `result_folder`.

## Details

Supported `input` forms:

- Character vector of bedmethyl file paths (`.bed`/`.tsv`/
  `.bedmethyl`) - parsed via
  [`io_bedmethyl_read`](https://corsaro-lab.github.io/SEMseeker/reference/io_bedmethyl_read.md).

- Data frame with `CHR`/`START`\[`/END`\] columns (WGBS / long-read
  coordinate format) - normalised via
  [`io_normalize_signal_input`](https://corsaro-lab.github.io/SEMseeker/reference/io_normalize_signal_input.md).

- Matrix or data frame with probe-ID rownames (Illumina array) - passed
  through unchanged.

- List of any of the above, one element per batch.

## Examples

``` r
# Stub: see vignette('imprinting-disorders', package = 'SEMseeker') for a
# runnable Beckwith-Wiedemann workflow on the GSE133774 subset.
invisible(NULL)
if (FALSE) { # \dontrun{
# Bedmethyl (Nanopore / modkit):
semseeker(
  input = list.files("bedmethyl/", pattern = "\\.bed$", full.names = TRUE),
  sample_sheet = ss,
  result_folder = tempdir(),
  tech = "LONGREAD",
  genome_build = "hg38"
)

# Illumina beta matrix:
semseeker(
  input = beta_matrix,
  sample_sheet = ss,
  result_folder = tempdir()
)

# WGBS coordinate data frame:
semseeker(
  input = wgbs_df,              # columns: CHR, START, END, sample1, ...
  sample_sheet = ss,
  result_folder = tempdir(),
  tech = "WGBS",
  genome_build = "hg38"
)
} # }
```
