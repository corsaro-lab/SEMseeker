# Build the Illumina probe annotation table

Internal helper. Assembles the per-probe annotation (genomic position,
gene and CpG island context) for an Illumina methylation array platform,
from its Bioconductor manifest alone.

## Usage

``` r
anno_probe_annotation_build(tech, force = FALSE)
```

## Arguments

- tech:

  Illumina platform identifier (e.g. "EPIC", "450k", "27k").

- force:

  Logical; rebuild even when a cached annotation is available.

## Value

A data frame of per-probe annotation columns.

## Details

The result is cached on disk under
`tools::R_user_dir("SEMseeker", "cache")`, keyed by technology and
genome build, and memoised in the package environment for the rest of
the process. It is deliberately NOT stored in `ssEnv` - see the note
above this function.
