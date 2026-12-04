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
# MM285 is the Mouse Methylation BeadChip: no minfi-style annotation package
# exists for it, so its manifest is the ExperimentHub resource MM285.address
# shipped by sesameData (mm10), read by .anno_manifest_locations().
.ANNO_PKGS <- c(
  K850  = "IlluminaHumanMethylationEPICanno.ilm10b4.hg19",
  K450  = "IlluminaHumanMethylation450kanno.ilmn12.hg19",
  K27   = "IlluminaHumanMethylation27kanno.ilmn12.hg19",
  K935  = "IlluminaHumanMethylationEPICv2anno.20a1.hg38",
  MSA   = "IlluminaHumanMethylationMSAanno.ilm10a1.hg38",
  MM285 = "sesameData"
)

# Assembly of the coordinates of each manifest: a run on an array works on it.
.ANNO_BUILD <- c(K850 = "hg19", K450 = "hg19", K27 = "hg19", K935 = "hg38", MSA = "hg38", MM285 = "mm10")

# Arrays whose manifest serves only to turn a probe id into a genomic position.
# Their areas (GENE, ISLAND) are built from the reference sources of the
# assembly, as for sequencing data, never from the manufacturer's labels: the
# EPIC v2 labels no intron (no "Body"), numbers exons ("exon_1" ... "exon_N"),
# has no "ExonBnd" and no side for shores and shelves; the MSA gives several
# island relations per probe. Measured on the 20a1 and ilm10a1 packages on
# 2026-12-03. The 27k, 450k and EPIC v1 keep the manufacturer's labels until the
# whole package moves to areas from the assembly.
# The MM285 manifest carries no region labels at all.
.ANNO_AREAS_FROM_ASSEMBLY <- c("K935", "MSA", "MM285")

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

# Coordinates of every manifest, read once per process.
.anno_locations_cache <- new.env(parent = emptyenv())

#' Probe coordinates of the manifest of a technology
#'
#' One reader for every manifest source: the Locations table of a minfi-style
#' annotation package, or, for the MM285, the ExperimentHub resource of
#' sesameData. The MM285 resource gives each CpG as a two-base interval, 1-based,
#' and its start (the C) is taken as the position, as the annotation packages
#' do; its rs probes are genotyping controls, not CpGs, and are left out.
#'
#' @param tech Technology key of \code{.ANNO_PKGS}.
#' @return A data.frame with probe ids (as the manifest writes them, suffix
#'   included) as row names and columns \code{chr} (with the "chr" prefix) and
#'   \code{pos} (integer).
#' @keywords internal
.anno_manifest_locations <- function(tech) {
  if (!is.null(.anno_locations_cache[[tech]]))
    return(.anno_locations_cache[[tech]])
  pkg <- .ANNO_PKGS[[tech]]
  locations <- if (identical(pkg, "sesameData")) {
    manifest_ranges <- tryCatch(suppressMessages(sesameData::sesameData_getManifestGRanges(tech, genome = .ANNO_BUILD[[tech]])),
                                error = function(cache_error) stop(.anno_manifest_cache_message(tech), call. = FALSE))
    manifest_frame <- data.frame(chr = as.character(GenomicRanges::seqnames(manifest_ranges)),
                                 pos = as.integer(GenomicRanges::start(manifest_ranges)),
                                 row.names = names(manifest_ranges), stringsAsFactors = FALSE)
    manifest_frame[!grepl("^rs", rownames(manifest_frame)), , drop = FALSE]
  } else {
    package_locations <- .anno_pkg_load_table(pkg, "Locations")
    data.frame(chr = as.character(package_locations$chr), pos = as.integer(package_locations$pos),
               row.names = rownames(package_locations), stringsAsFactors = FALSE)
  }
  assign(tech, locations, envir = .anno_locations_cache)
  locations
}

# The sesameData title of the manifest of a technology, as ExperimentHub lists it.
.anno_sesame_manifest_title <- function(tech) sprintf("%s.address", tech)

#' Refusal text for a manifest missing from the sesameData cache
#'
#' sesameData never downloads a resource on use: it reads its local
#' ExperimentHub cache and stops when the resource is not there, so the user
#' has to cache it once. SEMseeker does not download it either, since a
#' download inside an analysis call would be a hidden side effect.
#'
#' @param tech Technology key of \code{.ANNO_PKGS} whose manifest comes from
#'   sesameData.
#' @return A character scalar.
#' @keywords internal
.anno_manifest_cache_message <- function(tech) {
  manifest_title <- .anno_sesame_manifest_title(tech)
  paste0("the ", tech, " manifest (", manifest_title, ") is not in the local sesameData cache; cache it once with ",
         "sesameData::sesameDataCache(\"", manifest_title, "\") and run again.")
}

#' Whether the manifest of a technology can be read on this machine
#'
#' An annotation package is available when it is installed; the MM285 manifest
#' also has to be in the sesameData cache, which installing the package does
#' not fill. The check reads the manifest, so a positive answer leaves it in
#' the cache of the process and costs nothing to the caller that uses it next.
#'
#' @param tech Technology key of \code{.ANNO_PKGS}.
#' @return \code{TRUE} or \code{FALSE}.
#' @keywords internal
.anno_manifest_available <- function(tech) {
  if (!requireNamespace(.ANNO_PKGS[[tech]], quietly = TRUE))
    return(FALSE)
  if (!identical(.ANNO_PKGS[[tech]], "sesameData"))
    return(TRUE)
  tryCatch({ .anno_manifest_locations(tech); TRUE }, error = function(cache_error) FALSE)
}

#' Collapse key of every probe id of a manifest
#'
#' Replicates are averaged per locus, not per id: the MM285 has base ids whose
#' replicates sit on different loci (593 of 283,744, in repeated gene families),
#' and a mean over them would mix CpGs. The key of a probe is its base id when
#' every replicate of that id sits on one coordinate of the manifest, and
#' \code{<base id>@<chr>_<start>} otherwise. Keys are computed on the whole
#' manifest, not on the probes of a dataset, so a locus has the same name in
#' every study. On the EPIC v2 every key is the base id. The method is
#' described in the SEM project (NM-03).
#'
#' @param tech Technology key of \code{.ANNO_PKGS}.
#' @return Named character vector: names are the manifest probe ids, values
#'   their collapse keys.
#' @keywords internal
anno_probe_collapse_keys <- function(tech) {
  cache_name <- paste0("keys_", tech)
  if (!is.null(.anno_locations_cache[[cache_name]]))
    return(.anno_locations_cache[[cache_name]])
  locations <- .anno_manifest_locations(tech)
  base_ids <- anno_probe_id_base(rownames(locations))
  locus_ids <- paste0(sub("^chr", "", locations$chr), "_", locations$pos)
  distinct_pairs <- unique(data.frame(base = base_ids, locus = locus_ids, stringsAsFactors = FALSE))
  multi_locus_ids <- unique(distinct_pairs$base[duplicated(distinct_pairs$base)])
  collapse_keys <- ifelse(base_ids %in% multi_locus_ids, paste0(base_ids, "@", locus_ids), base_ids)
  names(collapse_keys) <- rownames(locations)
  assign(cache_name, collapse_keys, envir = .anno_locations_cache)
  collapse_keys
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
#' @param tech Technology key of \code{.ANNO_PKGS}.
#' @return Character vector of distinct base ids (see anno_probe_id_base()).
#' @keywords internal
.anno_pkg_base_ids <- function(tech) {
  if (is.null(.anno_base_ids_cache[[tech]]))
    assign(tech, unique(anno_probe_id_base(rownames(.anno_manifest_locations(tech)))), envir = .anno_base_ids_cache)
  .anno_base_ids_cache[[tech]]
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
#' counting. The MM285 manifest comes from the sesameData cache and is large,
#' so it is consulted only when the declared assembly is mm10 or when no human
#' manifest holds at least half of the ids. When it is consulted but not
#' cached, the detection goes on with the human manifests, unless the run
#' declares mm10 or its ids carry the replicate suffix of the MM285 and EPIC v2
#' while no human manifest holds half of them: such a matrix may well be
#' mouse, and the shape heuristic of core_get_meth_tech() would call it EPIC
#' v2, so the run stops and names the resource to cache.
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
  count_manifest <- function(tech) {
    if (requireNamespace(.ANNO_PKGS[[tech]], quietly = TRUE))
      counts[[tech]] <<- sum(base_ids %in% .anno_pkg_base_ids(tech))
  }
  for (tech in setdiff(candidate_techs, "MM285")) count_manifest(tech)
  human_best <- if (length(counts) > 0L) max(counts) else 0L
  if ("MM285" %in% candidate_techs && (identical(genome_build, "mm10") || human_best < length(base_ids) / 2)) {
    if (.anno_manifest_available("MM285")) {
      count_manifest("MM285")
    } else if (identical(genome_build, "mm10") || any(anno_probe_id_has_suffix(probe_ids))) {
      stop(.anno_manifest_cache_message("MM285"), call. = FALSE)
    }
  }

  if (length(counts) == 0L || max(counts) == 0L)
    return("")

  best_techs <- names(counts)[counts == max(counts)]
  best_builds <- unique(unname(.ANNO_BUILD[best_techs]))
  if (length(best_builds) > 1L && !is.null(genome_build) && genome_build %in% best_builds) {
    best_techs <- best_techs[.ANNO_BUILD[best_techs] == genome_build]
    best_builds <- genome_build
  }
  if (length(best_builds) > 1L)
    stop("the probe ids match the manifests of ", paste(best_techs, collapse = ", "), " equally (", max(counts),
         " ids each), and those manifests are on different assemblies (", paste(best_builds, collapse = ", "),
         "). Declare tech, or genome_build, so that one manifest is used.", call. = FALSE)
  best_techs[1L]
}
