# Refuse region classes SEMseeker does not build

Checked before any folder exists: an unknown area or subarea used to
reach the end of core_init_env() as an unrecognised argument, after the
folder and its session had been created.

## Usage

``` r
.sem_regions_check(areas, subareas)
```

## Arguments

- areas:

  the `areas` passed to
  [`semseeker()`](https://corsaro-lab.github.io/SEMseeker/reference/semseeker.md),
  or `NULL` for the default set; `"ALL"` asks for every area.

- subareas:

  the `subareas` passed to
  [`semseeker()`](https://corsaro-lab.github.io/SEMseeker/reference/semseeker.md),
  or `NULL`; `"ALL"` asks for every subarea.

## Value

Invisibly `NULL`; stops naming the unknown values and the values
allowed.
