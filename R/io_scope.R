#' The two legal values of the SCOPE coordinate (internal)
#'
#' `SAMPLE` is the partition with one block - the whole sample reduced to
#' one number - and `INSTANCE` is the partition induced by the region class, one
#' number per gene, island, cytoband or probe. There is no third value: the
#' historical 1/2/3 depth scale tried to order a lattice on a line and lost the
#' pairs that are not comparable (a TSS200 window and an open-sea stretch refine
#' neither each other nor anything in between).
#'
#' @keywords internal
#' @noRd
io_scope_vocabulary_get <- function() c("SAMPLE", "INSTANCE")

#' @rdname io_scope_vocabulary_get
#' @keywords internal
#' @noRd
io_scope_validate <- function(scope) {
  if (is.null(scope) || length(scope) != 1L || !nzchar(as.character(scope)))
    stop("scope is required: \"SAMPLE\" (one number per sample) or ",
         "\"INSTANCE\" (one number per instance of the region class).",
         call. = FALSE)
  scope <- toupper(as.character(scope))
  if (!(scope %in% io_scope_vocabulary_get()))
    stop("scope = '", scope, "' is not a scope. Legal values: ",
         paste(io_scope_vocabulary_get(), collapse = ", "), ".", call. = FALSE)
  scope
}
