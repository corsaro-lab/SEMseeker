# Fix the one assembly a run works on

Every position SEMseeker writes is a coordinate, so the assembly is part
of its identity. An Illumina manifest carries its own assembly; a
coordinate input carries none that SEMseeker could read, and a silent
default would label the coordinates of another assembly.

## Usage

``` r
.sem_genome_build_resolve(
  input,
  input_type,
  tech,
  genome_build,
  result_folder = NULL
)
```

## Arguments

- input:

  the `input` of
  [`semseeker()`](https://corsaro-lab.github.io/SEMseeker/reference/semseeker.md):
  one source or a list of sources, one per batch.

- input_type:

  the `input_type` of
  [`semseeker()`](https://corsaro-lab.github.io/SEMseeker/reference/semseeker.md),
  already matched; `"auto"` is resolved here per source.

- tech:

  the declared technology, or `NULL` when it is left to auto-detection.

- genome_build:

  the assembly the user declared, or `NULL`.

- result_folder:

  the result folder of the run; when it already holds a run, its
  recorded assembly stands for an undeclared one, and core_init_env()
  refuses a different one.

## Value

The assembly of the run, a single string.
