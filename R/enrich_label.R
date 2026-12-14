#' Wrap long strings to a fixed width
#'
#' Wraps each string in \code{x} to at most \code{len} characters per line,
#' collapsing the result with newlines.  Useful for plot axis labels.
#'
#' @param x Character vector of strings to wrap.
#' @param len Integer maximum line width in characters.
#'
#' @return Character vector of the same length as \code{x}, with long strings
#'   broken into multiple lines separated by \code{\\n}.
#'
enrich_label_wrap <- function(x, len)
{
  vapply(x, function(y) paste0(strwrap(y, len),
    collapse = "\n"),
    character(1),
    USE.NAMES = FALSE)
}
