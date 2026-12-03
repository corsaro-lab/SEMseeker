# Internal utilities for accessing Illumina methylation annotation packages.
#
# The IlluminaHumanMethylation*anno packages expose their data as *separate*
# lazy data objects ("Locations", "Islands.UCSC", "Other") that must be loaded
# individually with data().  The top-level S4 wrapper object (which has the
# same name as the package) only contains lazy-loading descriptors in its @data
# slot - accessing slot(obj, "data")$Locations directly returns a list of the
# form list(what="Locations", envir="package:...") rather than the actual table.
#
# Correct access pattern (no minfi required):
#   env <- new.env(parent = emptyenv())
#   utils::data("Locations", package = pkg, envir = env)
#   locs <- as.data.frame(get("Locations", envir = env), stringsAsFactors = FALSE)

# Map from SEMseeker technology key to Bioconductor annotation package name.
# The order is the order of precedence when two manifests of the SAME assembly
# match the same number of probe ids (a 450K subset is also an EPIC subset):
# the older keys come first so that the detection of existing runs does not move.
# K935 is the EPIC v2 (about 930,000 probe ids, 937,000 on the product sheet),
# MSA the Infinium Methylation Screening Array; both manifests are hg38.
.ANNO_PKGS <- c(
  K850 = "IlluminaHumanMethylationEPICanno.ilm10b4.hg19",
  K450 = "IlluminaHumanMethylation450kanno.ilmn12.hg19",
  K27  = "IlluminaHumanMethylation27kanno.ilmn12.hg19",
  K935 = "IlluminaHumanMethylationEPICv2anno.20a1.hg38",
  MSA  = "IlluminaHumanMethylationMSAanno.ilm10a1.hg38"
)

# Arrays whose manifest serves only to turn a probe id into a genomic position.
# Their areas (GENE, ISLAND) are built from the reference sources of the
# assembly, as for sequencing data, never from the manufacturer's labels: the
# EPIC v2 labels no intron (no "Body"), numbers exons ("exon_1" ... "exon_N"),
# has no "ExonBnd" and no side for shores and shelves; the MSA gives several
# island relations per probe. Measured on the 20a1 and ilm10a1 packages on
# 2026-12-03. The 27k, 450k and EPIC v1 keep the manufacturer's labels until the
# whole package moves to areas from the assembly.
.ANNO_AREAS_FROM_ASSEMBLY <- c("K935", "MSA")

# Suffix the EPIC v2 manifest appends to every probe id: two letters for the
# design (T/B top or bottom strand, C/O converted or opposite) and a replicate
# number, as in "cg25324105_BC11". Replicates of one locus share the base id.
.ANNO_REPLICATE_SUFFIX <- "_[TB][CO][0-9]+$"

#' Array membership columns, in both spellings the manifests use
#'
#' One flag column per Illumina technology key ("K850", "k850", ...). They are
#' service columns: every list that separates data columns from annotation
#' columns reads them from here, so a new array cannot be forgotten in one list.
#'
#' @return Character vector of column names.
#' @keywords internal
anno_array_flag_columns <- function() {
  c(names(.ANNO_PKGS), tolower(names(.ANNO_PKGS)))
}

#' Base id of an Illumina probe id
#'
#' Strips the design and replicate suffix of the EPIC v2 manifest
#' ("cg25324105_BC11" becomes "cg25324105"), the id the 450K and EPIC v1
#' manifests use for the same locus. Ids without the suffix are returned as
#' they are.
#'
#' @param probe_ids Character vector of probe identifiers.
#' @return Character vector of the same length.
#' @keywords internal
anno_probe_id_base <- function(probe_ids) {
  sub(.ANNO_REPLICATE_SUFFIX, "", probe_ids)
}

#' Whether probe ids carry the EPIC v2 replicate suffix
#'
#' @param probe_ids Character vector of probe identifiers.
#' @return Logical vector of the same length.
#' @keywords internal
anno_probe_id_has_suffix <- function(probe_ids) {
  grepl(.ANNO_REPLICATE_SUFFIX, probe_ids)
}

#' Whether row ids are genomic coordinates rather than probe ids
#'
#' Coordinate input is keyed by synthetic ids "<chr>_<start>" (see
#' io_coord_to_semseeker()). An underscore alone does not tell them apart from
#' Illumina ids since the EPIC v2 suffix ("cg25324105_BC11") carries one too, so
#' the whole id is matched.
#'
#' @param row_ids Character vector of row identifiers; only the first 1000 are
#'   read.
#' @return \code{TRUE} when every id read has the coordinate shape.
#' @keywords internal
anno_ids_are_coordinates <- function(row_ids) {
  if (length(row_ids) == 0L) return(FALSE)
  probe_sample <- row_ids[seq_len(min(1000L, length(row_ids)))]
  all(grepl("^(chr)?([0-9]+|X|Y|M|MT)_[0-9]+$", probe_sample, ignore.case = TRUE))
}

#' Assembly of an Illumina annotation package
#'
#' The probe coordinates of a manifest belong to one assembly, which the
#' Bioconductor name of the package states as its last token
#' (\code{IlluminaHumanMethylation450kanno.ilmn12.hg19}). A run on an array
#' works on that assembly and no other.
#'
#' @param pkg Character vector of annotation package names.
#' @return Character vector of assemblies, one per package (e.g. \code{"hg19"}).
#' @keywords internal
.anno_pkg_genome_build <- function(pkg) {
  sub("^.*\\.", "", pkg)
}

#' Load a named sub-table from an Illumina annotation package
#'
#' Each data object (e.g. "Locations", "Islands.UCSC", "Other") is stored as an
#' independent lazy dataset in the package and must be loaded via \code{data()}.
#' Accessing the top-level S4 wrapper and then reading \code{@data$Locations}
#' only yields a lazy descriptor, not the actual table.
#'
#' @param pkg   Character scalar: annotation package name.
#' @param table Character scalar: name of the dataset to load (e.g. \code{"Locations"}).
#' @return A \code{data.frame} with probe IDs as rownames.
#' @keywords internal
.anno_pkg_load_table <- function(pkg, table) {
  env <- new.env(parent = emptyenv())
  utils::data(list = table, package = pkg, envir = env)
  as.data.frame(get(table, envir = env), stringsAsFactors = FALSE)
}

#' Get probe IDs from an Illumina annotation package
#'
#' Extracts the complete vector of probe identifiers (e.g. \code{cg00000029})
#' from an annotation package.
#'
#' @param pkg Character scalar: annotation package name.
#' @return Character vector of probe IDs (rownames of the Locations table).
#' @keywords internal
.anno_pkg_probe_ids <- function(pkg) {
  locs <- .anno_pkg_load_table(pkg, "Locations")
  rownames(locs)
}

#' Build a data.frame from an Illumina annotation package
#'
#' Loads the Locations, Islands.UCSC, and Other sub-tables from the annotation
#' package and combines them into a single data.frame with one row per probe.
#' Does not require minfi.
#'
#' @param pkg Character scalar: annotation package name.
#' @return A \code{data.frame} with probe IDs as rownames and columns:
#'   \code{chr}, \code{pos}, \code{strand}, \code{Islands_Name},
#'   \code{Relation_to_Island}, \code{UCSC_RefGene_Name},
#'   \code{UCSC_RefGene_Group}, and further columns from the Other table.
#' @keywords internal
.anno_pkg_to_df <- function(pkg) {

  # Core genomic positions - always present
  locs <- .anno_pkg_load_table(pkg, "Locations")

  # CpG island context - present in all three arrays
  islands <- tryCatch(
    .anno_pkg_load_table(pkg, "Islands.UCSC"),
    error = function(e) {
      data.frame(
        Islands_Name       = NA_character_,
        Relation_to_Island = NA_character_,
        row.names          = rownames(locs),
        stringsAsFactors   = FALSE
      )
    }
  )

  # Gene body and other annotations
  other <- tryCatch(
    .anno_pkg_load_table(pkg, "Other"),
    error = function(e) data.frame(row.names = rownames(locs))
  )

  # Combine - all tables share the same rownames (probe IDs)
  cbind(locs, islands, other)
}

# Base probe ids of each annotation package, read once per process: the EPIC v2
# Locations table has 930,000 rows and the detection reads every package.
.anno_base_ids_cache <- new.env(parent = emptyenv())

#' Distinct base probe ids of an annotation package
#'
#' @param pkg Character scalar: annotation package name.
#' @return Character vector of distinct base ids (see anno_probe_id_base()).
#' @keywords internal
.anno_pkg_base_ids <- function(pkg) {
  if (is.null(.anno_base_ids_cache[[pkg]]))
    assign(pkg, unique(anno_probe_id_base(.anno_pkg_probe_ids(pkg))), envir = .anno_base_ids_cache)
  .anno_base_ids_cache[[pkg]]
}

#' Detect Illumina array technology by probe-ID overlap
#'
#' Counts how many base ids of \code{probe_ids} each installed annotation
#' package holds and returns the technology key that holds the most. The
#' comparison runs on base ids, so a matrix whose EPIC v2 replicates were
#' already collapsed is still recognised.
#'
#' Ids with the replicate suffix come only from arrays whose manifests carry
#' it, never from the 27K, 450K or EPIC v1, so those three are excluded before
#' counting.
#'
#' A tie between manifests of the same assembly goes to the first in
#' \code{.ANNO_PKGS}, as it always did (a 450K subset is also an EPIC subset). A
#' tie between manifests of different assemblies is broken by the declared
#' \code{genome_build}, and refused without it: the ids alone cannot tell an
#' EPIC v1 run (hg19) from an EPIC v2 run (hg38) when every id is on both
#' arrays, and a guess would place every probe on the wrong coordinates. The
#' declared assembly never overrides a count: an EPIC v1 matrix declared hg38
#' is still detected as EPIC v1, and the caller refuses the mismatch.
#'
#' @param probe_ids Character vector of probe identifiers from the signal matrix.
#' @param genome_build the assembly the user declared, or \code{NULL}; used
#'   only to break a tie between manifests of different assemblies.
#' @return The technology key, or \code{""} when no installed package holds any
#'   of the ids.
#' @keywords internal
.anno_detect_tech_from_anno <- function(probe_ids, genome_build = NULL) {

  candidate_techs <- names(.ANNO_PKGS)
  if (any(anno_probe_id_has_suffix(probe_ids)))
    candidate_techs <- setdiff(candidate_techs, c("K27", "K450", "K850"))

  base_ids <- unique(anno_probe_id_base(probe_ids))
  counts <- integer(0)
  for (tech in candidate_techs) {
    pkg <- .ANNO_PKGS[[tech]]
    if (requireNamespace(pkg, quietly = TRUE))
      counts[[tech]] <- sum(base_ids %in% .anno_pkg_base_ids(pkg))
  }

  if (length(counts) == 0L || max(counts) == 0L)
    return("")

  best_techs <- names(counts)[counts == max(counts)]
  best_builds <- unique(.anno_pkg_genome_build(.ANNO_PKGS[best_techs]))
  if (length(best_builds) > 1L && !is.null(genome_build) && genome_build %in% best_builds) {
    best_techs <- best_techs[.anno_pkg_genome_build(.ANNO_PKGS[best_techs]) == genome_build]
    best_builds <- genome_build
  }
  if (length(best_builds) > 1L)
    stop("the probe ids match the manifests of ", paste(best_techs, collapse = ", "), " equally (", max(counts),
         " ids each), and those manifests are on different assemblies (", paste(best_builds, collapse = ", "),
         "). Declare tech, or genome_build, so that one manifest is used.", call. = FALSE)
  best_techs[1L]
}
