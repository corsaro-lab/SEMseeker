#' The region classes a run can ask for
#'
#' One table, read both by the keys of a session and by the door of
#' semseeker(), so that what the door accepts and what the keys can build
#' are the same list by construction.
#'
#' PROMOTER is a window of its own here, not a shorthand read back later: the
#' positions of TSS200, TSS1500 and 1STEXON are masked once, so one gene gets one
#' measure. Grouped at read time it would reach three families of results, and a
#' gene with three p-values has none. ISLAND follows the Relation_to_Island
#' context: WHOLE is the whole neighbourhood (core, shores and shelves, like
#' GENE_WHOLE), ISLAND is the core only, OPENSEA the positions outside every
#' neighbourhood (see island_opensea.R).
#'
#' @return A data frame with one row per allowed (AREA, SUBAREA) pair.
#' @keywords internal
util_area_subarea_allowed_get <- function() {
  rbind(
    data.frame(AREA = "GENE", SUBAREA = c("BODY", "TSS1500", "TSS200", "1STEXON", "3UTR", "5UTR", "EXONBND", "PROMOTER", "WHOLE")),
    data.frame(AREA = "ISLAND", SUBAREA = c("ISLAND", "N_SHORE", "S_SHORE", "N_SHELF", "S_SHELF", "OPENSEA", "WHOLE")),
    data.frame(AREA = "CHR", SUBAREA = "WHOLE"),
    data.frame(AREA = "PROBE", SUBAREA = "WHOLE"),
    data.frame(AREA = "POSITION", SUBAREA = "WHOLE")
  )
}
