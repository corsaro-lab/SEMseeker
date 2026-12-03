#' Collapse EPIC v2 replicate probes onto their base id by mean
#'
#' The EPIC v2 manifest measures about 5,000 loci with more than one probe
#' ("cg00002033_TC11", "cg00002033_TC12") and suffixes every id, replicated or
#' not. SEMseeker keeps one value per locus, keyed by the base id the 450K and
#' EPIC v1 use, so that an EPIC v2 run compares with the older arrays probe by
#' probe. The value of a locus is the mean of its replicates, missing values
#' left out; a locus whose replicates are all missing stays missing. The
#' replicates of one base id sit on the same coordinate in the manifest
#' (measured on IlluminaHumanMethylationEPICv2anno.20a1.hg38, 2026-12-03), so
#' the mean is a mean of measures of one position.
#'
#' A matrix whose ids carry no suffix is returned unchanged, so the function is
#' safe on every input and on an already collapsed matrix.
#'
#' @param signal_data a matrix or data.frame of values with probe ids as row
#'   names and one numeric column per sample.
#' @return \code{signal_data} with one row per base id, in the order of first
#'   appearance, as a data.frame when the input was one. The attribute
#'   \code{"replicates_collapsed"} holds the number of rows removed (0 when
#'   nothing was collapsed).
#' @keywords internal
anno_replicates_collapse <- function(signal_data) {
  row_ids <- rownames(signal_data)
  if (is.null(row_ids) || !any(anno_probe_id_has_suffix(row_ids))) {
    attr(signal_data, "replicates_collapsed") <- 0L
    return(signal_data)
  }
  was_data_frame <- is.data.frame(signal_data)
  value_matrix <- as.matrix(signal_data)
  if (!is.numeric(value_matrix))
    stop("anno_replicates_collapse: every column must be numeric; found non-numeric sample columns.", call. = FALSE)

  base_ids <- anno_probe_id_base(row_ids)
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
