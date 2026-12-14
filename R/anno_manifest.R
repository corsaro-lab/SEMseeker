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

# The tables of the arrays (.ANNO_PKGS, .ANNO_BUILD, .ANNO_AREAS_FROM_ASSEMBLY)
# are defined in core_env_init.R, with the assemblies the run accepts.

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
.anno_manifest_genome_build_get <- function(pkg) {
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
.anno_manifest_location_list <- function(tech) {
  if (!is.null(.anno_locations_cache[[tech]]))
    return(.anno_locations_cache[[tech]])
  pkg <- .ANNO_PKGS[[tech]]
  locations <- if (identical(pkg, "sesameData")) {
    manifest_ranges <- tryCatch(suppressMessages(sesameData::sesameData_getManifestGRanges(tech, genome = .ANNO_BUILD[[tech]])),
                                error = function(cache_error) stop(.anno_manifest_cache_message_write(tech), call. = FALSE))
    manifest_frame <- data.frame(chr = as.character(GenomicRanges::seqnames(manifest_ranges)),
                                 pos = as.integer(GenomicRanges::start(manifest_ranges)),
                                 row.names = names(manifest_ranges), stringsAsFactors = FALSE)
    manifest_frame[!grepl("^rs", rownames(manifest_frame)), , drop = FALSE]
  } else {
    package_locations <- .anno_manifest_table_load(pkg, "Locations")
    data.frame(chr = as.character(package_locations$chr), pos = as.integer(package_locations$pos),
               row.names = rownames(package_locations), stringsAsFactors = FALSE)
  }
  assign(tech, locations, envir = .anno_locations_cache)
  locations
}

# The sesameData title of the manifest of a technology, as ExperimentHub lists it.
.anno_manifest_sesame_title_get <- function(tech) sprintf("%s.address", tech)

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
.anno_manifest_cache_message_write <- function(tech) {
  manifest_title <- .anno_manifest_sesame_title_get(tech)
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
.anno_manifest_available_check <- function(tech) {
  if (!requireNamespace(.ANNO_PKGS[[tech]], quietly = TRUE))
    return(FALSE)
  if (!identical(.ANNO_PKGS[[tech]], "sesameData"))
    return(TRUE)
  tryCatch({ .anno_manifest_location_list(tech); TRUE }, error = function(cache_error) FALSE)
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
.anno_manifest_table_load <- function(pkg, table) {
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
.anno_manifest_probe_id_list <- function(pkg) {
  locs <- .anno_manifest_table_load(pkg, "Locations")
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
.anno_manifest_df_convert <- function(pkg) {

  # Core genomic positions - always present
  locs <- .anno_manifest_table_load(pkg, "Locations")

  # CpG island context - present in all three arrays
  islands <- tryCatch(
    .anno_manifest_table_load(pkg, "Islands.UCSC"),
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
    .anno_manifest_table_load(pkg, "Other"),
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
#' @return Character vector of distinct base ids (see anno_probe_id_base_get()).
#' @keywords internal
.anno_manifest_base_id_list <- function(tech) {
  if (is.null(.anno_base_ids_cache[[tech]]))
    assign(tech, unique(anno_probe_id_base_get(rownames(.anno_manifest_location_list(tech)))), envir = .anno_base_ids_cache)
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
#' mouse, and the shape heuristic of core_meth_tech_get() would call it EPIC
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
.anno_manifest_tech_detect <- function(probe_ids, genome_build = NULL) {

  candidate_techs <- names(.ANNO_PKGS)
  if (any(anno_probe_id_suffix_has(probe_ids)))
    candidate_techs <- setdiff(candidate_techs, c("K27", "K450", "K850"))

  base_ids <- unique(anno_probe_id_base_get(probe_ids))
  counts <- integer(0)
  count_manifest <- function(tech) {
    if (requireNamespace(.ANNO_PKGS[[tech]], quietly = TRUE))
      counts[[tech]] <<- sum(base_ids %in% .anno_manifest_base_id_list(tech))
  }
  for (tech in setdiff(candidate_techs, "MM285")) count_manifest(tech)
  human_best <- if (length(counts) > 0L) max(counts) else 0L
  if ("MM285" %in% candidate_techs && (identical(genome_build, "mm10") || human_best < length(base_ids) / 2)) {
    if (.anno_manifest_available_check("MM285")) {
      count_manifest("MM285")
    } else if (identical(genome_build, "mm10") || any(anno_probe_id_suffix_has(probe_ids))) {
      stop(.anno_manifest_cache_message_write("MM285"), call. = FALSE)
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
