# The region classes a run can ask for

One table, read both by the keys of a session and by the door of
semseeker(), so that what the door accepts and what the keys can build
are the same list by construction.

## Usage

``` r
util_areas_subareas_allowed()
```

## Value

A data frame with one row per allowed (AREA, SUBAREA) pair.

## Details

PROMOTER is a window of its own here, not a shorthand read back later:
the positions of TSS200, TSS1500 and 1STEXON are masked once, so one
gene gets one measure. Grouped at read time it would reach three
families of results, and a gene with three p-values has none. ISLAND
follows the Relation_to_Island context: WHOLE is the whole neighbourhood
(core, shores and shelves, like GENE_WHOLE), ISLAND is the core only,
OPENSEA the positions outside every neighbourhood (see
island_opensea.R).
