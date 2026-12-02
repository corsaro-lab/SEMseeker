# init ssEnvonment

init ssEnvonment

## Usage

``` r
core_init_env(result_folder, maxResources = 90, ...)
```

## Arguments

- result_folder:

  where result of semseeker will be stored

- maxResources:

  percentage of how many available cores will be used (default 90
  percent, rounded to lowest integer)

- ...:

  additional session options, including:

  `parallel_strategy`

  :   parallelisation strategy for future: `"sequential"` (default),
      `"multisession"`, `"multicore"`, `"cluster"`

  `genome_build`

  :   reference genome assembly: `"hg19"`, `"hg38"`, `"mm10"` or
      `"legacy"`.
      [`semseeker()`](https://corsaro-lab.github.io/SEMseeker/reference/semseeker.md)
      fixes it from the manifest or from the user's declaration; called
      directly, the default is `"hg19"`. A folder that already holds a
      session keeps its recorded assembly: a different one is refused,
      `start_fresh` included. Stored in `ssEnv$genome_build` and written
      to session provenance metadata.

  `tech`

  :   override technology auto-detection: `"K850"`, `"K450"`, `"K27"`,
      `"WGBS"`, `"LONGREAD"`. Required for long-read data because
      LONGREAD cannot be distinguished from WGBS by probe-ID pattern
      alone. Example:
      `core_init_env(folder, tech = "LONGREAD", genome_build = "hg38")`

  `memory_limit`

  :   memory limit of the data engine, in DuckDB syntax: `"50%"`
      (default, half of the physical memory), `"8GB"`, `"500MiB"`.
      DuckDB can exceed it by up to 130%, so it is not a hard ceiling.
      Each parallel worker takes an equal share of it.

## Value

the working ssEnvonment
