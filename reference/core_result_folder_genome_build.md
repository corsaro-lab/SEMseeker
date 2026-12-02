# Assembly recorded by a result folder

A result folder works on one assembly for its whole life: the first run
records it in the session, and every position written there is a
coordinate of that assembly.

## Usage

``` r
core_result_folder_genome_build(result_folder)
```

## Arguments

- result_folder:

  a folder that may hold the results of a previous run.

## Value

The recorded assembly, or `NULL` when the folder holds no session or the
session records none.
