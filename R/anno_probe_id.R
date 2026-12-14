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
anno_probe_id_flag_column_list <- function() {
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
anno_probe_id_base_get <- function(probe_ids) {
  sub(.ANNO_REPLICATE_SUFFIX, "", probe_ids)
}

#' Whether probe ids carry the EPIC v2 replicate suffix
#'
#' @param probe_ids Character vector of probe identifiers.
#' @return Logical vector of the same length.
#' @keywords internal
anno_probe_id_suffix_has <- function(probe_ids) {
  grepl(.ANNO_REPLICATE_SUFFIX, probe_ids)
}

#' Whether row ids are genomic coordinates rather than probe ids
#'
#' Coordinate input is keyed by synthetic ids "<chr>_<start>" (see
#' io_coord_semseeker_convert()). An underscore alone does not tell them apart from
#' Illumina ids since the EPIC v2 suffix ("cg25324105_BC11") carries one too, so
#' the whole id is matched.
#'
#' @param row_ids Character vector of row identifiers; only the first 1000 are
#'   read.
#' @return \code{TRUE} when every id read has the coordinate shape.
#' @keywords internal
anno_probe_id_coordinate_is <- function(row_ids) {
  if (length(row_ids) == 0L) return(FALSE)
  probe_sample <- row_ids[seq_len(min(1000L, length(row_ids)))]
  all(grepl("^(chr)?([0-9]+|X|Y|M|MT)_[0-9]+$", probe_sample, ignore.case = TRUE))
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
anno_probe_id_collapse_key_get <- function(tech) {
  cache_name <- paste0("keys_", tech)
  if (!is.null(.anno_locations_cache[[cache_name]]))
    return(.anno_locations_cache[[cache_name]])
  locations <- .anno_manifest_location_list(tech)
  base_ids <- anno_probe_id_base_get(rownames(locations))
  locus_ids <- paste0(sub("^chr", "", locations$chr), "_", locations$pos)
  distinct_pairs <- unique(data.frame(base = base_ids, locus = locus_ids, stringsAsFactors = FALSE))
  multi_locus_ids <- unique(distinct_pairs$base[duplicated(distinct_pairs$base)])
  collapse_keys <- ifelse(base_ids %in% multi_locus_ids, paste0(base_ids, "@", locus_ids), base_ids)
  names(collapse_keys) <- rownames(locations)
  assign(cache_name, collapse_keys, envir = .anno_locations_cache)
  collapse_keys
}
