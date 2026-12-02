# Tell an Illumina source from a coordinate source

Tell an Illumina source from a coordinate source

## Usage

``` r
.sem_source_kind(one_input, input_type, tech)
```

## Arguments

- one_input:

  one source of
  [`semseeker()`](https://corsaro-lab.github.io/SEMseeker/reference/semseeker.md):
  file paths, a data frame or a matrix.

- input_type:

  as in
  [`.sem_genome_build_resolve()`](https://corsaro-lab.github.io/SEMseeker/reference/dot-sem_genome_build_resolve.md).

- tech:

  as in
  [`.sem_genome_build_resolve()`](https://corsaro-lab.github.io/SEMseeker/reference/dot-sem_genome_build_resolve.md).

## Value

`"illumina"` or `"coordinates"`.
