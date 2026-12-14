#' Collapse replicate probes by mean, one value per locus
#'
#' The EPIC v2 manifest measures about 5,000 loci with more than one probe
#' ("cg00002033_TC11", "cg00002033_TC12") and suffixes every id, replicated or
#' not; the MM285 does the same. SEMseeker keeps one value per locus: the mean
#' of the replicates that sit on the same coordinate, missing values left out,
#' and missing when all of them are. The key of a locus comes from
#' anno_probe_id_collapse_key_get(): the base id the 450K and EPIC v1 use, so an EPIC
#' v2 run compares with the older arrays probe by probe, or
#' \code{<base id>@<chr>_<start>} for the MM285 ids whose replicates sit on
#' different loci, which stay distinct positions instead of being averaged
#' across CpGs.
#'
#' A matrix whose ids carry no suffix is returned unchanged, so the function is
#' safe on every input and on an already collapsed matrix.
#'
#' @param signal_data a matrix or data.frame of values with probe ids as row
#'   names and one numeric column per sample.
#' @param collapse_keys named character vector from anno_probe_id_collapse_key_get():
#'   names are manifest probe ids, values their locus keys. \code{NULL} keys
#'   every row by its base id; ids missing from it are keyed by their base id.
#' @return \code{signal_data} with one row per locus key, in the order of first
#'   appearance, as a data.frame when the input was one. The attribute
#'   \code{"replicates_collapsed"} holds the number of rows removed (0 when
#'   nothing was collapsed).
#' @keywords internal
anno_replicate_collapse <- function(signal_data, collapse_keys = NULL) {
  row_ids <- rownames(signal_data)
  if (is.null(row_ids) || !any(anno_probe_id_suffix_has(row_ids))) {
    attr(signal_data, "replicates_collapsed") <- 0L
    return(signal_data)
  }
  was_data_frame <- is.data.frame(signal_data)
  value_matrix <- as.matrix(signal_data)
  if (!is.numeric(value_matrix))
    stop("anno_replicate_collapse: every column must be numeric; found non-numeric sample columns.", call. = FALSE)

  base_ids <- anno_probe_id_base_get(row_ids)
  if (!is.null(collapse_keys)) {
    locus_keys <- unname(collapse_keys[row_ids])
    base_ids <- ifelse(is.na(locus_keys), base_ids, locus_keys)
  }
  base_factor <- factor(base_ids, levels = unique(base_ids))
  value_sums <- rowsum(value_matrix, base_factor, na.rm = TRUE, reorder = FALSE)
  value_counts <- rowsum((!is.na(value_matrix)) * 1, base_factor, reorder = FALSE)
  collapsed_matrix <- value_sums / value_counts
  collapsed_matrix[value_counts == 0] <- NA_real_
  rownames(collapsed_matrix) <- levels(base_factor)
  colnames(collapsed_matrix) <- colnames(value_matrix)

  collapsed <- if (was_data_frame) as.data.frame(collapsed_matrix, stringsAsFactors = FALSE) else collapsed_matrix
  attr(collapsed, "replicates_collapsed") <- length(row_ids) - nrow(collapsed_matrix)
  collapsed
}
