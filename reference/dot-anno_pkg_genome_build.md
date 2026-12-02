# Assembly of an Illumina annotation package

The probe coordinates of a manifest belong to one assembly, which the
Bioconductor name of the package states as its last token
(`IlluminaHumanMethylation450kanno.ilmn12.hg19`). A run on an array
works on that assembly and no other.

## Usage

``` r
.anno_pkg_genome_build(pkg)
```

## Arguments

- pkg:

  Character vector of annotation package names.

## Value

Character vector of assemblies, one per package (e.g. `"hg19"`).
