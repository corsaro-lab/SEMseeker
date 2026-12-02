# SEMseeker

<!-- badges: start -->

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.5095416.svg)](https://doi.org/10.5281/zenodo.5095416)
[![](https://img.shields.io/badge/devel%20version-0.99.6-blue.svg)](https://github.com/corsaro-lab/SEMseeker)
[![](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![](https://codecov.io/gh/corsaro-lab/SEMseeker/branch/main/graph/badge.svg)](https://app.codecov.io/gh/corsaro-lab/SEMseeker)
[![](https://img.shields.io/github/last-commit/corsaro-lab/SEMseeker.svg)](https://github.com/corsaro-lab/SEMseeker/commits/main)
[![R build status](https://github.com/corsaro-lab/SEMseeker/actions/workflows/R-CMD-check.yml/badge.svg)](https://github.com/corsaro-lab/SEMseeker/actions/workflows/R-CMD-check.yml)
[![Project Status: Active. The project has reached a stable, usable state and is being actively developed.](https://www.repostatus.org/badges/latest/active.svg)](https://www.repostatus.org/#active)

<!-- badges: end -->

**SEMseeker** detects **Stochastic Epigenetic Mutations (SEMs)**: aberrant,
sample-specific methylation changes that fall outside the range of a reference
population. Starting from a methylation signal (beta values), SEMseeker calls
hypomethylated and hypermethylated mutations at single-position resolution,
groups them into lesions (genomic windows of co-occurring mutations), and
computes per-region deviation metrics: the signed deviation beyond the
reference interval (`DELTAS`), its ratio to the interval width (`DELTAR`), and
their equal-width and quantile ranked variants (`DELTAP`/`DELTARP`,
`DELTAQ`/`DELTARQ`).

The package has three entry points:

- `semseeker()` calls the markers and writes them to a result folder;
- `association_analysis()` tests the markers against sample phenotypes;
- `enrichment_analysis()` runs pathway and term enrichment on the significant
  results.

Supported inputs:

- **Illumina arrays** (EPIC 850k, 450k, 27k): a matrix with probe IDs as row
  names; the array is detected automatically.
- **Bisulfite sequencing (WGBS / RRBS)** and **long-read sequencing
  (Oxford Nanopore, PacBio)**: bedmethyl files (modkit, nanopolish) or data
  frames indexed by coordinates (`CHR`, `START`, optionally `END`).

Documentation and vignettes: <https://corsaro-lab.github.io/SEMseeker/>

---

## Installation

```r
install.packages("remotes")
remotes::install_github("corsaro-lab/SEMseeker")
```

### Linux, building from source

The `fs` package, a dependency of `rmarkdown`, needs `libuv` at build time.
Install it system-wide:

```sh
sudo apt-get install libuv1-dev          # Debian / Ubuntu
sudo dnf install libuv-devel             # Fedora / RHEL
```

or export `USE_BUNDLED_LIBUV=1` before installing, and `fs` builds its own
copy.

---

## Quick example

The input values are used as they are: the scale (beta values or M-values)
is detected from their range.

```r
library(SEMseeker)

beta_matrix  <- readRDS("~/normalized_beta.rds")   # probes x samples
sample_sheet <- read.csv2("~/sample_sheet.csv")

semseeker(
  input         = beta_matrix,
  sample_sheet  = sample_sheet,
  result_folder = "~/semseeker_result/"
)
```

For coordinate inputs (bedmethyl files, WGBS or long-read data frames) the
assembly of the coordinates is known only to whoever aligned the reads, so
`genome_build` is required:

```r
semseeker(
  input         = list.files("bedmethyl/", pattern = "\\.bed$", full.names = TRUE),
  sample_sheet  = sample_sheet,
  result_folder = "~/semseeker_result/",
  tech          = "LONGREAD",
  genome_build  = "hg38"
)
```

A complete worked example on public GEO data (GSE133774, Beckwith-Wiedemann
syndrome) is in the vignette:

```r
vignette("getting-started", package = "SEMseeker")
```

---

## Input requirements

### Signal

- Rows are positions (Illumina probe IDs such as `cg00000029`, or genomic
  coordinates); columns are samples.
- Values are beta values in [0, 1] or M-values; the scale is detected from
  the range of the values.

### Sample sheet

A data frame with at least these columns:

| Column | Description |
|---|---|
| `Sample_ID` | Sample identifier, matching the column names of the signal |
| `Sample_Group` | One of `"Reference"`, `"Control"`, `"Case"` |

`Case` and `Control` need at least four samples each. The `Reference` group
defines the expected range of each position; it needs at least two values to
compute the quartiles, and the more samples it has, the less each of them
weighs on the thresholds. If no separate reference population is available,
the Control rows can be repeated with `Sample_Group = "Reference"`. Such a
sample has two roles, and `semseeker()` then asks how to judge it:
`reference_mode = "leave_one_out"` (recommended) computes its thresholds on
the Reference without it, `reference_mode = "all"` uses the whole Reference,
itself included, as earlier versions did, at the cost of losing calls. The run
reports, for each two-role sample, its calls with the two sets of thresholds.
Samples only in the Reference build the thresholds and are not in the results.

The names of the output files are uppercase.

---

## Output

`semseeker()` writes into `result_folder`:

- `Data/Pivots/<MARKER>/`: one Parquet pivot per marker, figure (`HYPO`,
  `HYPER`), region and aggregation, with one column per sample; the
  file name ends with the assembly of the run, for example
  `MUTATIONS_HYPER_INSTANCE_GENE_BODY_SUM_HG19.parquet`;
- `Data/SAMPLE_SHEET_RESULT.csv`: the sample sheet of the run;
- `Data/1_SIGNAL_THRESHOLDS.parquet`: the reference interval of each position;
- `Data/COVERAGE_GATE.json` and the coverage charts in `Chart/`: the share of
  input positions found in the annotation (the run stops below
  `coverage_minimum`, 80% by default);
- `Log/`: the session, which makes the folder reusable by
  `association_analysis()` and `enrichment_analysis()`.

---

## Citation

If you use SEMseeker in published work, please cite the package:

```r
citation("SEMseeker")
```

The package is archived on Zenodo under the concept DOI
[10.5281/zenodo.5095416](https://doi.org/10.5281/zenodo.5095416), which always
resolves to the latest archived version; every release tag also gets its own
version DOI.
