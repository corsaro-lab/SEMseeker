#' Compose the identity key of a computed artefact (internal)
#'
#' **The** single compositor of the six-coordinate key. Everything that
#' names an artefact - a pivot file, a row of an inference result, an entry in a
#' resume or overlap comparison - goes through here, so two artefacts are the
#' same thing exactly when their keys are equal.
#'
#' \preformatted{
#' <MARKER>_<FIGURE>_<SCOPE>_<AREA>_<SUBAREA>_<AGGREGATION>_<GENOME_BUILD>
#'
#' MUTATIONS_HYPER_SAMPLE_PROBE_WHOLE_SUM_HG19      burden of the whole sample
#' MUTATIONS_HYPER_SAMPLE_GENE_WHOLE_SUM_HG19       same, over gene probes only
#' DELTAS_HYPO_INSTANCE_GENE_TSS200_MEDIAN_HG19     median per gene, TSS200 window
#' SIGNAL_BETA_INSTANCE_PROBE_WHOLE_VALUE_HG19      the beta value per probe
#' }
#'
#' Before the taxonomy unification identity was the *combination* of columns, checked separately in
#' deduplication, in the resume match and in the cross-study overlaps. Every new
#' coordinate had to be remembered in each of those places - the work making the aggregation explicit did
#' by hand across three files - and forgetting one is exactly how a silent defect
#' is born. One composed string means the seventh coordinate will change one
#' function instead of five call sites.
#'
#' **The key is never parsed by position.** `core_name_clean()` maps every
#' non-alphanumeric character to `_`, so no separator hierarchy is available, and
#' two vocabularies carry an underscore inside their values: `SUBAREA` has
#' `N_SHORE` / `S_SHELF` (aligned to Illumina's `Relation_to_Island`, so not ours
#' to rename). `ISLAND_N_SHORE` is three tokens for two coordinates. Coordinates
#' travel as columns; if one ever has to be recovered from a key, it is matched
#' against the closed vocabularies, longest first - never by index.
#'
#' The genome build is part of the identity, not decoration: the same gene on
#' hg19 and on hg38 is not the same thing.
#'
#' @param marker,figure the quantity and its side (or, for `SIGNAL`, its scale).
#' @param scope `"SAMPLE"` (one number per sample) or `"INSTANCE"` (one number
#'   per instance of the region class).
#' @param area,subarea the region class.
#' @param aggregation how the positions are reduced; `"VALUE"` means the block is
#'   already a single position and nothing is reduced.
#' @param genome_build defaults to the session's build.
#' @return the key, uppercase via [core_name_clean()].
#' @keywords internal
#' @noRd
io_artefact_key_compose <- function(marker, figure, scope, area, subarea, aggregation,
                            genome_build = NULL) {

  scope <- io_scope_validate(scope)

  if (is.null(genome_build) || !nzchar(as.character(genome_build))) {
    # The session is consulted for one optional value that already has a default
    # here, so the absence of a session is the same answer as the absence of the
    # value: hg19. Reading it unguarded made a key impossible to compose outside
    # an open analysis, which is more than this function needs to do its job -
    # every other coordinate arrives as an argument.
    ssEnv <- tryCatch(core_env_get(), error = function(e) NULL)
    genome_build <- if (!is.null(ssEnv$genome_build) && nzchar(ssEnv$genome_build))
      ssEnv$genome_build else "hg19"
  }

  parts <- c(marker, figure, scope, area, subarea, aggregation, genome_build)
  if (any(vapply(parts, function(p) is.null(p) || !nzchar(as.character(p)[1]),
                 logical(1))))
    stop("io_artefact_key_compose(): every coordinate is required - marker, figure, ",
         "scope, area, subarea, aggregation. An artefact whose name omits one ",
         "cannot be told apart from an artefact that omits a different one.",
         call. = FALSE)

  core_name_clean(paste(as.character(parts), collapse = "_"))
}
