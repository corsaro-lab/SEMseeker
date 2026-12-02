# Refuse to change the assembly of a result folder

Runs before the session is opened, so before start_fresh deletes
anything: a folder begun on one assembly is never reused, wiped or
rewritten on another; another assembly takes another folder.

## Usage

``` r
.core_init_env_check_build(result_folder, declared_build)
```

## Arguments

- result_folder:

  the folder the session is opened on.

- declared_build:

  the genome_build passed to core_init_env(), or `NULL` when none was
  passed (the recorded one is then kept).

## Value

Invisibly `NULL`; stops on a mismatch.
