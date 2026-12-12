# The space of a meta_ analysis: the region classes its studies have in common.
#
# Split in two on purpose. Reading a study's classes needs a session, so it is
# not testable without result folders; intersecting the tables is arithmetic and
# has to be, because the strictness of the intersection is a decision and a
# decision is worth a test.

#' Read the region classes each study declares
#'
#' No selection is applied here, and that is the point: the space has to be the
#' classes the studies actually share, not the classes the caller asked about.
#' Filtering the sessions first would compute the intersection over the narrowed
#' space, and a class missing from one study would vanish from the space instead
#' of falling outside it, leaving nothing to refuse.
#'
#' @param studies A table from [meta_studies_normalise()].
#' @param ... Passed to the per-study session setup.
#'
#' @return A named list of \code{data.frame}s, one per study, each with the four
#'   region-class columns.
#'
#' @keywords internal
#' @noRd
meta_key_sets_read <- function(studies, ...)
{
  key_sets <- lapply(seq_len(nrow(studies)), function(s) {
    ssEnv <- core_env_init(result_folder = studies$STUDY_FOLDER[s],
                           start_fresh = FALSE, ...)
    keys <- ssEnv$keys_areas_subareas_markers_figures
    if (is.null(keys))
      stop("study '", studies$STUDY[s], "' declares no region classes: ",
           "its session carries no key table.")
    unique(keys[, .REGION_CLASS_COLS, drop = FALSE])
  })
  names(key_sets) <- studies$STUDY
  key_sets
}

#' Intersect the studies' region classes
#'
#' Strict: a class is in the space only when every study has it. This is
#' narrower than the pooling itself requires, which needs two studies rather
#' than all of them, and it is chosen deliberately so that every row of the
#' result rests on the same set of studies.
#'
#' What the strictness costs is reported rather than dropped. A class measured
#' by four studies out of five is excluded, and silently excluding it is the
#' difference between a decision and a disappearance.
#'
#' @param key_sets A named list of region-class tables, from
#'   [meta_key_sets_read()].
#'
#' @return A list with \code{space}, the intersection, and \code{excluded}, the
#'   classes at least one study had and the space does not, each with the
#'   studies that lacked it.
#'
#' @keywords internal
#' @noRd
meta_key_space_build <- function(key_sets)
{
  if (length(key_sets) < 2)
    stop("a meta analysis needs at least two studies; got ", length(key_sets), ".")
  if (is.null(names(key_sets)) || any(!nzchar(names(key_sets))))
    stop("key_sets must be named by study.")

  as_id <- function(df) do.call(paste, c(unname(as.list(df[, .REGION_CLASS_COLS, drop = FALSE])), sep = "\r"))

  ids <- lapply(key_sets, as_id)
  common <- Reduce(intersect, ids)

  first <- key_sets[[1]]
  space <- first[as_id(first) %in% common, .REGION_CLASS_COLS, drop = FALSE]
  space <- space[order(space$MARKER, space$FIGURE, space$AREA, space$SUBAREA), , drop = FALSE]
  rownames(space) <- NULL

  # Every class any study declared, minus the space, each with who lacked it.
  union_ids <- unique(unlist(ids, use.names = FALSE))
  outside <- setdiff(union_ids, common)
  if (length(outside) == 0) {
    excluded <- data.frame(MARKER = character(), FIGURE = character(),
                           AREA = character(), SUBAREA = character(),
                           STUDIES_MISSING = character(), stringsAsFactors = FALSE)
  } else {
    parts <- do.call(rbind, strsplit(outside, "\r", fixed = TRUE))
    excluded <- as.data.frame(parts, stringsAsFactors = FALSE)
    colnames(excluded) <- .REGION_CLASS_COLS
    excluded$STUDIES_MISSING <- vapply(outside, function(id)
      paste(names(ids)[!vapply(ids, function(x) id %in% x, logical(1))], collapse = " "),
      character(1), USE.NAMES = FALSE)
    excluded <- excluded[order(excluded$MARKER, excluded$FIGURE,
                               excluded$AREA, excluded$SUBAREA), , drop = FALSE]
    rownames(excluded) <- NULL
  }

  if (nrow(space) == 0)
    stop("the studies share no region class: there is nothing to meta analyse. ",
         nrow(excluded), " classes were declared by some study but not by all.")

  list(space = space, excluded = excluded)
}

#' Check a selection against the space of a meta analysis and apply it
#'
#' The space says what can be pooled; the selection says what the caller wants
#' pooled. The selection has to fall inside the space, and the interesting part
#' is what "fall inside" means for four coordinates that multiply.
#'
#' The check is \strong{per coordinate}, not on the product. A selection of two
#' markers and two areas names four combinations, and a cross product almost
#' always has an empty cell for reasons of biology rather than of error:
#' refusing the whole request over one of them would make the argument
#' unusable. A value that no study measured is a different thing, a mistake in
#' the request, so it is refused and named.
#'
#' What survives is the product intersected with the space, and the number of
#' combinations that fell outside is returned so the caller can say it.
#'
#' @param space The intersection from [meta_key_space_build()].
#' @param markers,figures,areas,subareas Optional character vectors.
#'   \code{NULL} leaves that coordinate unrestricted.
#'
#' @return A list with \code{keys}, the region classes to analyse;
#'   \code{requested}, how many combinations the selection named; and
#'   \code{dropped}, how many of them the space does not contain.
#'
#' @keywords internal
#' @noRd
meta_keys_select <- function(space, markers = NULL, figures = NULL,
                             areas = NULL, subareas = NULL)
{
  if (!is.data.frame(space) || nrow(space) == 0)
    stop("space must be a non-empty table of region classes.")
  missing_cols <- setdiff(.REGION_CLASS_COLS, colnames(space))
  if (length(missing_cols) > 0)
    stop("space is missing the columns ", paste(missing_cols, collapse = ", "), ".")

  selection <- list(MARKER = markers, FIGURE = figures,
                    AREA = areas, SUBAREA = subareas)

  for (coord in names(selection)) {
    wanted <- selection[[coord]]
    if (is.null(wanted)) next
    if (!is.character(wanted) || length(wanted) == 0)
      stop(tolower(coord), " must be a non-empty character vector, or NULL.")
    available <- unique(space[[coord]])
    unknown <- setdiff(wanted, available)
    if (length(unknown) > 0)
      stop("no study measured ", tolower(coord), " ", paste(unknown, collapse = ", "),
           ". Available in the space of this meta analysis: ",
           paste(sort(available), collapse = ", "), ".")
  }

  keys <- space
  for (coord in names(selection)) {
    wanted <- selection[[coord]]
    if (!is.null(wanted)) keys <- keys[keys[[coord]] %in% wanted, , drop = FALSE]
  }
  rownames(keys) <- NULL

  # What the caller named, counted only over the coordinates they actually
  # named. An unrestricted coordinate is not a request for its product: it is a
  # request for whatever the space holds, so it cannot contribute a combination
  # that the space fails to contain. Counting it as a product reported classes
  # as dropped when nothing had been asked for.
  given <- selection[!vapply(selection, is.null, logical(1))]
  if (length(given) == 0) {
    requested <- nrow(keys)
    dropped <- 0L
  } else {
    named <- expand.grid(given, stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
    requested <- nrow(named)
    present <- vapply(seq_len(nrow(named)), function(i) {
      hit <- rep(TRUE, nrow(space))
      for (coord in names(given)) hit <- hit & space[[coord]] == named[i, coord]
      any(hit)
    }, logical(1))
    dropped <- sum(!present)
  }


  if (nrow(keys) == 0)
    stop("the selection names ", requested, " combinations and the space contains ",
         "none of them. Each value exists on its own, but no combination of them ",
         "was measured by every study.")

  list(keys = keys, requested = requested, dropped = dropped)
}
