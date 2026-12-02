# Getting started: epimutations and delta metrics

## What is SEMseeker?

**SEMseeker** is an R package for detecting, quantifying and analysing
**Stochastic Epigenetic Mutations (SEMs)** from DNA methylation data
(Corsaro 2025).

### Background: what is a SEM?

A **Stochastic Epigenetic Mutation** is a rare, sample-specific
aberration in DNA methylation at a single CpG site: a position that
deviates from the population-level signal in an individual sample beyond
what can be explained by normal biological or technical variability
(Gentilini et al. 2015).

SEMs were first formally defined and quantified by Gentilini *et al.*
(2015), who showed that SEM burden increases exponentially with age
(Gentilini et al. 2015). Subsequent work (Corsaro et al. 2023; Spada et
al. 2020) extended the framework to disease association studies,
introducing the concept of *lesions* (genomic clusters of co-occurring
SEMs) and *delta metrics* for population-level variability summaries.

**SEMseeker** implements this methodology and wraps it into a fully
reproducible R workflow, from raw beta-value matrix to association
analysis and pathway enrichment (Corsaro 2025; Corsaro et al. 2023).

### What SEMseeker computes

Starting from a normalised beta-value (or M-value) matrix, SEMseeker:

1.  Derives **signal thresholds** (IQR-based) per position from the
    reference population.
2.  Identifies **hypomethylated** and **hypermethylated** SEMs at
    single-position resolution.
3.  Aggregates adjacent SEMs into **lesions** (genomic clusters of
    co-occurring mutations).
4.  Computes per-region **delta metrics**: the signed deviation beyond
    the reference interval (`DELTAS`), its ratio to the interval width
    (`DELTAR`), and their binned/ranked variants (`DELTAP`/`DELTARP`,
    `DELTAQ`/`DELTARQ`).
5.  Optionally analyses the **raw methylation signal** directly (the
    `SIGNAL` marker, reduced per region the way you ask) for
    differential methylation without mutation calling.

Supported inputs: Illumina EPIC (850k), 450k and 27k arrays (detected
automatically from the probe IDs), and bisulfite or long-read sequencing
given as bedmethyl files or as data frames indexed by coordinates
(`CHR`, `START`, optionally `END`).

------------------------------------------------------------------------

## Installation

``` r

# Install remotes if needed
install.packages("remotes")

# Install SEMseeker from GitHub
remotes::install_github("corsaro-lab/SEMseeker")
```

### System dependencies

**Linux, libuv.** Building from source on Linux pulls `fs`, which needs
`libuv` at compile time. Install via `sudo apt-get install libuv1-dev`
(Debian/Ubuntu) or `sudo dnf install libuv-devel` (Fedora/RHEL), or set
`USE_BUNDLED_LIBUV=1` to compile against a bundled copy.

------------------------------------------------------------------------

## Step 1: prepare your data

### Beta-value matrix

For an Illumina array, SEMseeker takes a **probe x sample** matrix of
beta values (0 to 1) or M-values, with Illumina CpG identifiers
(e.g. `cg00000029`) as row names. The scale is detected from the range
of the values, which are used as they are.

``` r

# Example: a pre-normalised matrix (rows = probes, columns = samples).
# Here it is the subset of real EPIC beta values (GSE133774) prepared in the
# hidden setup chunk above; in practice you would readRDS("normalised_beta.rds").

dim(beta_matrix)       # e.g. 866895 x 50 on a real EPIC dataset
#> [1] 77 10
beta_matrix[1:3, 1:3]
#>               CTRL01    CTRL02    CTRL03
#> cg11753499 0.4156308 0.3945168 0.4139144
#> cg13210239 0.6379258 0.6371134 0.6563844
#> cg17985533 0.5566887 0.5739348 0.5200354
```

If you are starting from raw IDAT files, normalise first with
[ChAMP](https://bioconductor.org/packages/ChAMP/):

``` r

library(ChAMP)

myLoad <- champ.load(
  directory  = "path/to/idat/",
  arraytype  = "EPIC"
)

myNorm <- champ.norm(
  beta      = myLoad$beta,
  rgSet     = myLoad$rgSet,
  mset      = myLoad$mset,
  method    = "SWAN",
  arraytype = "EPIC"
)

beta_matrix <- myNorm
```

### Sample sheet

A data frame with at least these columns:

| Column | Description |
|----|----|
| `Sample_ID` | Sample identifier, matching the column names of the beta matrix |
| `Sample_Group` | One of `"Reference"`, `"Control"`, `"Case"` |

`Case` and `Control` need at least four samples each; the `Reference`
needs at least two values to compute the quartiles. Further columns
(phenotypes, covariates) are kept and are what
[`association_analysis()`](https://corsaro-lab.github.io/SEMseeker/reference/association_analysis.md)
tests.

``` r

# Example: the sample sheet of the same subset, prepared in the hidden setup
# chunk; in practice you would read.csv2("sample_sheet.csv").
head(sample_sheet[, c("Sample_ID", "Sample_Group")])
#>   Sample_ID Sample_Group
#> 1    CTRL01    Reference
#> 2    CTRL02    Reference
#> 3    CTRL03    Reference
#> 4    CTRL04    Reference
#> 5    CTRL05    Reference
#> 6    CTRL06    Reference
table(sample_sheet$Sample_Group)
#> 
#>      Case   Control Reference 
#>         4         6         6
```

If you have no independent reference population, repeat the Control rows
with `Sample_Group = "Reference"`, as this sheet does: CTRL01 to CTRL06
are both Reference and Control. A sample with two roles would be judged
on thresholds it helped build, and lose calls: with six reference
samples most of them, with four or fewer all of them.
[`semseeker()`](https://corsaro-lab.github.io/SEMseeker/reference/semseeker.md)
therefore asks how to judge it, and refuses the run until
`reference_mode` says:

- `"leave_one_out"`: each two-role sample is judged on thresholds
  computed from the Reference without it. This is the recommended
  choice.
- `"all"`: every sample is judged on the whole Reference, itself
  included. It reproduces the results of earlier versions.

Either way the run reports, for each two-role sample, how many calls it
has with the two sets of thresholds. Samples only in the Reference build
the thresholds and are not in the results; samples only in `Case` or
`Control` are judged on the whole Reference in both modes.

------------------------------------------------------------------------

## Step 2: detect epimutations

The main entry point is
[`semseeker()`](https://corsaro-lab.github.io/SEMseeker/reference/semseeker.md).
A single call runs the whole pipeline: reference thresholds, mutation
calling, lesion aggregation, delta metrics and the pivots per region.
Normalisation is not part of it: the input is expected to be normalised
already.

``` r

library(SEMseeker)

semseeker(
  input          = beta_matrix,
  sample_sheet   = sample_sheet,
  result_folder  = "~/semseeker_results/",
  reference_mode = "leave_one_out"
)
```

### Key parameters

| Parameter | Default | Description |
|----|----|----|
| `reference_mode` | none | `"leave_one_out"` or `"all"`; required when a sample is both in the Reference and in another group |
| `parallel_strategy` | `"sequential"` | Parallelisation backend (`"sequential"`, `"multisession"`, `"cluster"`) |
| `maxResources` | `90` | % of CPU cores to use |
| `iqrTimes` | `3` | IQR multiplier for the reference thresholds |
| `alpha` | `0.05` | Significance threshold |
| `areas` | all: `GENE`, `ISLAND`, `CHR`, `PROBE` | Genomic aggregation levels |
| `subareas` | all of the chosen areas | Subareas of the areas (table below) |
| `markers` | all: `MUTATIONS`, `LESIONS`, `DELTAS`, `DELTAR`, `DELTAP`, `DELTARP`, `DELTAQ`, `DELTARQ`, `SIGNAL` | Which markers to compute |
| `LESIONS_BP` | `5000` | Maximum distance in bp between two mutations of the same lesion window |
| `coverage_minimum` | `80` | Minimum % of input positions found in the annotation; below it the run stops |
| `sex_chromosome_remove` | `FALSE` | Remove sex chromosomes from the analysis |

An argument SEMseeker does not know is refused, with its name.

Example: only the mutations and the lesions, at probe level,
sequentially:

``` r

semseeker(
  input             = beta_matrix,
  sample_sheet      = sample_sheet,
  result_folder     = "~/semseeker_results/",
  reference_mode    = "leave_one_out",
  parallel_strategy = "sequential",
  areas             = "PROBE",
  markers           = c("MUTATIONS", "LESIONS")
)
```

### Genome assembly

SEMseeker keys every result by its coordinates, so the assembly is part
of what each position means. Four rules follow.

- **One assembly per run.** It names every pivot (`..._HG19.parquet`)
  and is recorded in the session of the result folder.
- **Who sets it depends on the input.** Illumina probe ids are placed on
  their coordinates through the Bioconductor manifest of the array, and
  the manifest fixes the assembly: hg19 for the 27k, 450k and EPIC
  manifests, so `genome_build` can be omitted, and a different value is
  refused. Coordinate input (bedmethyl files, WGBS or long-read data
  frames) carries no assembly SEMseeker could read: only whoever aligned
  the reads knows it, so `genome_build` has no default and must be
  given.
- **A result folder keeps its assembly for good.** A later run on the
  same folder that declares another assembly is refused before anything
  is written, `start_fresh = TRUE` included; another assembly takes
  another folder. A run that declares none uses the recorded one.
- **No conversion between assemblies.** SEMseeker never lifts
  coordinates over from one assembly to another. Data on another
  assembly are lifted over before the run and passed as coordinates.

``` r

# Long reads aligned to GRCh38: the assembly is declared.
semseeker(
  input         = list.files("bedmethyl/", pattern = "\\.bed$", full.names = TRUE),
  sample_sheet  = sample_sheet,
  result_folder = "~/semseeker_longreads/",
  tech          = "LONGREAD",
  genome_build  = "hg38"
)
```

### Genomic areas & subareas

After per-probe markers are computed, SEMseeker annotates each probe to
the genomic **areas** (and their **subareas**) it belongs to, so that
epimutations can be aggregated region-by-region. The available subareas
per area:

| Area | Subareas |
|----|----|
| `GENE` | `BODY`, `TSS1500`, `TSS200`, `1STEXON`, `5UTR`, `3UTR`, `EXONBND`, `PROMOTER`, `WHOLE` |
| `ISLAND` | `ISLAND`, `N_SHORE`, `S_SHORE`, `N_SHELF`, `S_SHELF`, `OPENSEA`, `WHOLE` |
| `CHR` | `WHOLE` |
| `PROBE` | `WHOLE` |

#### CpG-island context mapping (`ISLAND`)

The `ISLAND` subareas mirror Illumina’s `Relation_to_Island`, which
classifies every probe into one of six mutually exclusive categories.
SEMseeker maps them as follows; and, exactly as `GENE_WHOLE` covers the
**whole gene**, `ISLAND_WHOLE` covers the **whole island
neighbourhood**:

| Illumina `Relation_to_Island` | SEMseeker subarea | Region label |
|----|----|----|
| `Island` | `ISLAND` | island coordinate (`chr:start-end`) |
| `N_Shore` / `S_Shore` | `N_SHORE` / `S_SHORE` | island coordinate (2 kb flank) |
| `N_Shelf` / `S_Shelf` | `N_SHELF` / `S_SHELF` | island coordinate (2 to 4 kb flank) |
| `OpenSea` | `OPENSEA` | gap coordinate (`chr:start-end`) |
| *(union of the above except OpenSea)* | `WHOLE` | island coordinate |

Notes:

- **`WHOLE` = `ISLAND` + shores + shelves** (the whole CpG-island
  neighbourhood, island core plus 4 kb on each side). It is **not** the
  island core alone: use `ISLAND` for the core.
- **`OPENSEA`** are the CpGs outside every neighbourhood. Each open-sea
  probe is grouped by the genomic **gap** between neighbourhoods that
  contains it, labelled by that gap’s coordinate `chr:start-end`. A gap
  never crosses a chromosome boundary, so no open-sea region spans
  chromosomes.
- The same definitions apply to WGBS / long-read data, where the island
  neighbourhoods are reconstructed from UCSC CpG-island coordinates
  instead of the Illumina manifest, so array and sequencing analyses
  share identical region semantics.

------------------------------------------------------------------------

## Step 3: understand the output

Results are written under `result_folder/Data/`:

    Data/
      SAMPLE_SHEET_RESULT.csv           the sample sheet of the run
      1_SIGNAL_THRESHOLDS.parquet       the reference interval of each position
      COVERAGE_GATE.json                the share of positions found in the annotation
      Pivots/                           one folder per marker

The pivot tables hold all samples, one column per sample:

    Data/Pivots/
      SIGNAL/SIGNAL_BETA_INSTANCE_PROBE_WHOLE_VALUE_HG19.parquet     one row per probe
      MUTATIONS/MUTATIONS_HYPO_INSTANCE_PROBE_WHOLE_VALUE_HG19.parquet
      DELTARP/DELTARP_HYPER_INSTANCE_GENE_WHOLE_SUM_HG19.parquet     one row per gene
      MUTATIONS/MUTATIONS_HYPER_SAMPLE_PROBE_WHOLE_SUM_HG19.parquet  one row: the whole sample
      ...

The coverage charts are in `Chart/COVERAGE/`, and `Log/` holds the
session, which
[`association_analysis()`](https://corsaro-lab.github.io/SEMseeker/reference/association_analysis.md)
and
[`enrichment_analysis()`](https://corsaro-lab.github.io/SEMseeker/reference/enrichment_analysis.md)
read back.

Pivot file names follow
`<MARKER>_<FIGURE>_<SCOPE>_<AREA>_<SUBAREA>_<AGGREGATION>_<GENOME_BUILD>.parquet`
under `Data/Pivots/<MARKER>/`, uppercased. Read them as a sentence:
*DELTARP hyper, over each instance, for GENE WHOLE, by SUM*. Six
coordinates, and each one answers a different question:

| coordinate | what it fixes |
|----|----|
| `MARKER` | which quantity |
| `FIGURE` | which side of it (`HYPER`/`HYPO`), or for `SIGNAL` the **scale** of the value: `BETA` for a proportion bounded in \[0,1\], `MVALUE` for the logit-transformed one |
| `SCOPE` | `SAMPLE` = one number per sample, so the file is **one row tall**; `INSTANCE` = one row per gene, island, chromosome or probe |
| `AREA`, `SUBAREA` | the region class: which positions take part |
| `AGGREGATION` | how those positions are reduced: `SUM`, `MEAN`, `MEDIAN`, `VARIANCE`, `IQR`, and `VALUE` when the row is already a single position so nothing is reduced |

The two that differ by one token are worth reading together:

    MUTATIONS_HYPER_SAMPLE_PROBE_WHOLE_SUM_HG19    the sample's total burden
    MUTATIONS_HYPER_SAMPLE_GENE_WHOLE_SUM_HG19     the same total, over gene probes only

### Reading results

``` r

# Read the DELTARP pivot table (the marker name is identical at every
# aggregation level; only the AREA segment changes, e.g. GENE vs PROBE).
# Pivots are plain parquet files: any parquet reader opens them. Each row is
# one instance, named in the AREA column; the other columns are the samples.
deltarp <- nanoparquet::read_parquet(
  "~/semseeker_results/Data/Pivots/DELTARP/DELTARP_HYPER_INSTANCE_GENE_WHOLE_SUM_HG19.parquet"
)

head(deltarp[, 1:6])
```

------------------------------------------------------------------------

## Step 4: delta metrics explained

SEMseeker computes delta metrics for each genomic position relative to a
reference signal interval `[inferior, superior]`, derived per position
from the Reference population as IQR-based lower and upper thresholds:

| Marker | Full name | Captures |
|----|----|----|
| `DELTAS` | Delta Signal | Signed deviation beyond the reference threshold (`value - superior` for hyper, `inferior - value` for hypo) |
| `DELTAR` | Delta Ratio | `DELTAS` divided by the reference interval width (`superior - inferior`): the deviation as a proportion of the reference range |
| `DELTAP` / `DELTARP` | Delta (ratio) ranked, equal-width | `DELTAS` / `DELTAR` discretised into equal-width bins; each position gets an integer rank weight `1..B` (default `B = 4`) |
| `DELTAQ` / `DELTARQ` | Delta (ratio) ranked, quantile | `DELTAS` / `DELTAR` discretised into quantile bins; each position gets an integer rank weight `1..Q` (default `Q = 4`) |

`DELTARP` is the recommended metric for downstream analysis: by ranking
the relative deviation (`DELTAR`) into equal-width bins it is robust to
outliers and directly comparable across regions. The marker name is the
same at every aggregation level (locus, gene, island, …): only the AREA
segment of the pivot file name changes.

``` r

# Load DELTARP at gene level (hyper figure)
deltarp_gene <- as.data.frame(nanoparquet::read_parquet(
  "~/semseeker_results/Data/Pivots/DELTARP/DELTARP_HYPER_INSTANCE_GENE_WHOLE_SUM_HG19.parquet"
))

# Top genes by mean DELTARP across the Case samples of the sample sheet
case_cols <- intersect(sample_sheet$Sample_ID[sample_sheet$Sample_Group == "Case"],
                       names(deltarp_gene))
deltarp_gene$mean_deltarp <- rowMeans(deltarp_gene[, case_cols, drop = FALSE], na.rm = TRUE)

head(deltarp_gene[order(-deltarp_gene$mean_deltarp), c("AREA", "mean_deltarp")], 10)
```

------------------------------------------------------------------------

## Step 5: differential signal analysis

Beyond mutation calling, SEMseeker also tracks the **raw methylation
signal** per region via the `SIGNAL` marker:

| Marker | File pattern | Description |
|----|----|----|
| `SIGNAL` | `Pivots/SIGNAL/SIGNAL_BETA_INSTANCE_*.parquet` | Per-region signal per sample, on the scale of the session (`BETA`, or `MVALUE`) |

This pivot table has the same structure as the mutation and delta
tables, and
[`association_analysis()`](https://corsaro-lab.github.io/SEMseeker/reference/association_analysis.md)
reads it like the others: the same call tests whether the mean
methylation of a region differs by phenotype, without any mutation
calling.

``` r

# inference_details names the predictor and the test, not a model formula.
# `independent_variable` is the phenotype column, `family_test` the statistical
# test, `scope` and `aggregation` the number the test is fitted on: here one
# number per region instance (INSTANCE), the mean of its positions (MEAN).
# The marker is not named here: the `markers` argument of the call chooses it,
# and every row of the request is tested on each marker.
inference_details <- data.frame(
  independent_variable = "Sample_Group",
  family_test          = "wilcoxon",   # two independent groups, non-parametric
  transformation_y     = "none",
  scope                = "INSTANCE",
  aggregation          = "MEAN"
)

association_analysis(
  inference_details = inference_details,
  result_folder     = "~/semseeker_results/",
  markers           = "SIGNAL",
  areas             = "GENE",
  subareas          = "WHOLE"
)
```

The full request vocabulary (covariates, transformations, filters) is in
the [Association analysis
vignette](https://corsaro-lab.github.io/SEMseeker/articles/association-analysis.md).

This is particularly useful when you want to detect **differential
methylation** at the region level (classic EWAS-style analysis)
alongside the epimutation burden analysis, using a single unified
framework.

------------------------------------------------------------------------

## Subset rationale & full-pipeline runnable

The runnable demo above uses a **subset** of probes (only those around
the BWS-related imprinting DMRs `KCNQ1OT1:TSS-DMR` and
`H19_IGF2:IG-DMR`) so the vignette builds in seconds during Bioconductor
checks. This is **not** representative of a real-world workflow: a
production analysis would normalise IDAT files for an entire cohort,
correct for biological confounders (age, cell composition for
whole-blood samples), and then run
[`semseeker()`](https://corsaro-lab.github.io/SEMseeker/reference/semseeker.md)
on the full beta matrix.

The block below, kept as an `eval = FALSE` reference, shows the
**complete end-to-end pipeline** as you would run it on a real GEO
dataset such as Beckwith-Wiedemann GSE95486. Uncomment and adapt to your
study.

``` r

# --- Full pipeline from raw GEO data (30 to 60 min on a laptop) ---

## Step 0: download IDAT files from GEO (e.g. BWS GSE95486)
library(GEOquery)
gse <- getGEO("GSE95486", GSEMatrix = FALSE, destdir = "./raw")
GEOquery::getGEOSuppFiles("GSE95486", baseDir = "./raw", makeDirectory = TRUE)
# (then extract the IDATs into ./raw/GSE95486/IDATs/)

## Step 1: load and SWAN-normalise IDAT files via ChAMP
library(ChAMP)
myLoad <- champ.load(
  directory      = "./raw/GSE95486/IDATs",
  arraytype      = "EPIC",
  filterDetP     = TRUE,
  filterSNPs     = TRUE,
  filterMultiHit = TRUE,
  filterXY       = TRUE
)
myNorm <- champ.norm(
  beta       = myLoad$beta,
  rgSet      = myLoad$rgSet,
  mset       = myLoad$mset,
  method     = "SWAN",
  arraytype  = "EPIC",
  cores      = parallel::detectCores() - 1L
)

## Step 2: age correction
##   Confounding by chronological age is the strongest known driver of SEM
##   burden (Gentilini et al., 2015: SEMs accumulate exponentially with
##   age). Always regress age out before disease-vs-control comparison.
library(limma)
age_residuals <- removeBatchEffect(
  myNorm,
  covariates = sample_sheet$Age   # numeric, years
)

## Step 3: cell composition deconvolution (whole-blood samples ONLY)
##   In peripheral whole blood, methylation is strongly confounded by the
##   relative proportions of B cells, CD4/CD8 T, monocytes, NK and granulocytes.
##   For tissues other than whole blood, skip this step.
library(FlowSorted.Blood.EPIC)
cells <- estimateCellCounts2(
  myLoad$rgSet,
  compositeCellType = "Blood",
  referencePlatform = "IlluminaHumanMethylationEPIC"
)
# Regress out the cell-fraction covariates from the (age-residualised) matrix
adjusted <- removeBatchEffect(
  age_residuals,
  covariates = cells$counts
)

## Step 4: run SEMseeker on the fully preprocessed matrix
SEMseeker::semseeker(
  input         = adjusted,
  sample_sheet  = sample_sheet,
  result_folder = "./bws_full_results/"
)
# ---
```

**Pre-processing checklist** before running
[`semseeker()`](https://corsaro-lab.github.io/SEMseeker/reference/semseeker.md):

Cohort normalisation (SWAN / BMIQ / Functional Normalisation)

Detection-p filter, multi-hit/SNP/cross-reactive probe removal

**Age** residualisation (mandatory if cohort age range \> a few years)

**Cell composition** deconvolution (whole-blood only,
`FlowSorted.Blood.EPIC`)

Batch / processing-date correction (if known)

Sample QC pass (detection rate, bead count, predicted-sex check)

SEMseeker assumes upstream preprocessing has already been performed.
Skipping these steps inflates the false-positive SEM rate, particularly
in older cohorts and whole-blood studies.

------------------------------------------------------------------------

## References

------------------------------------------------------------------------

## Next steps

- **Association analysis** (all statistical models): see the
  [Association analysis
  vignette](https://corsaro-lab.github.io/SEMseeker/articles/association-analysis.md).
- **Pathway and enrichment analysis**: see the [Pathway analysis
  vignette](https://corsaro-lab.github.io/SEMseeker/articles/pathway-analysis.md).
- **Full function reference**:
  [`help(package = "SEMseeker")`](https://rdrr.io/pkg/SEMseeker/man), or
  the [reference
  pages](https://corsaro-lab.github.io/SEMseeker/reference/index.html)
  of the package site.

------------------------------------------------------------------------

## Session info

``` r

sessionInfo()
#> R version 4.6.2 (2026-10-29)
#> Platform: aarch64-apple-darwin23
#> Running under: macOS Tahoe 26.7.2
#> 
#> Matrix products: default
#> BLAS:   /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRblas.0.dylib 
#> LAPACK: /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1
#> 
#> locale:
#> [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8
#> 
#> time zone: UTC
#> tzcode source: internal
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> loaded via a namespace (and not attached):
#>  [1] digest_0.6.39     desc_1.4.3        R6_2.6.1          fastmap_1.2.0    
#>  [5] xfun_0.63         cachem_1.1.0      knitr_1.52        htmltools_0.5.9  
#>  [9] rmarkdown_2.32    lifecycle_1.0.5   cli_3.6.6         sass_0.5.0       
#> [13] pkgdown_2.2.1     textshaping_1.1.0 jquerylib_0.1.4   systemfonts_1.3.4
#> [17] compiler_4.6.2    tools_4.6.2       ragg_1.5.2        bslib_0.12.0     
#> [21] evaluate_1.0.5    yaml_2.3.12       otel_0.3.0        jsonlite_2.0.0   
#> [25] rlang_1.3.0       fs_2.1.0          htmlwidgets_1.6.4
```

Corsaro, Luigi. 2025. “SEMSeeker: Un Pacchetto R Per Condurre Studi Di
Associazione Epigenetici Basati Su Epimutazione Stocastica.” PhD thesis,
Università degli Studi di Pavia.
<https://hdl.handle.net/20.500.14242/189932>.

Corsaro, Luigi, Davide Gentilini, Luciano Calzari, and Vincenzo Gambino.
2023. “Notch, SUMOylation, and ESR-Mediated Signalling Are the Main
Molecular Pathways Showing Significantly Different Epimutation Scores
Between Expressing or Not Oestrogen Receptor Breast Cancer in Three
Public EWAS Datasets.” *Cancers* 15 (16): 4109.
<https://doi.org/10.3390/cancers15164109>.

Gentilini, Davide, Paolo Garagnani, Serena Pisoni, et al. 2015.
“Stochastic Epigenetic Mutations (DNA Methylation) Increase
Exponentially in Human Aging and Correlate with X Chromosome
Inactivation Skewing in Females.” *Aging* 7 (8): 568–78.
<https://doi.org/10.18632/aging.100792>.

Spada, Elena, Luciano Calzari, Luigi Corsaro, et al. 2020. “Epigenome
Wide Association and Stochastic Epigenetic Mutation Analysis on Cord
Blood of Preterm Birth.” *International Journal of Molecular Sciences*
21 (14): 5044. <https://doi.org/10.3390/ijms21145044>.
