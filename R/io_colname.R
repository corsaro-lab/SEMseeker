#' Compose the column name of a computed feature (internal)
#'
#' **The** single compositor of column names for the study summary
#' table, used by the side that builds a column and by the side that looks it
#' up. If the two built the string independently the contract would break at the
#' first divergence, so nothing else in the package is allowed to paste these
#' names together.
#'
#' \preformatted{
#' <SCOPE>_<MARKER>_<FIGURE>_<AGGREGATION>
#'
#' SCOPE        SAMPLE (no restriction) | <AREA> | <AREA>_<SUBAREA>
#' MARKER       SIGNAL | MUTATIONS | LESIONS | DELTA*
#' FIGURE       HYPER / HYPO for the instability markers,
#'              BETA / MVALUE (the scale) for SIGNAL
#' AGGREGATION  SUM | MEAN | MEDIAN | VARIANCE | IQR | MODELOW | MODEHIGH
#' }
#'
#' **This is not the artefact key, and its `SCOPE` is not the `SCOPE`
#' coordinate.** The key of an artefact has six coordinates and lives in
#' [io_file_name_pivot_compose()]: `MARKER`, `FIGURE`, `SCOPE` (`SAMPLE` | `INSTANCE`,
#' the extent one number is valid over), `AREA`, `SUBAREA`, `AGGREGATION`
#'. A *column* of the summary table is a narrower thing: its rows are
#' samples, so the artefact behind it is fixed at `SCOPE = SAMPLE` and there is
#' nothing left to say about the extent. What the reader needs to see in the
#' prefix is the region class the number covers - `GENE_TSS1500` - so `AREA` and
#' `SUBAREA` collapse into the first segment, and `SAMPLE` names the absence of
#' any restriction. One taxonomy, two projections of it; the four segments here
#' are what survives of the six once the row is a sample.
#'
#' The aggregation used to be implicit - one operator per marker, so
#' `MARKER`/`FIGURE` identified the value. With several aggregations over the
#' same scope it no longer does, hence the fourth segment.
#'
#' Axes left `NULL` are dropped, so a quantity that is not the aggregation of a
#' marker can still be named through the same compositor:
#' `io_colname_feature_compose("SAMPLE", aggregation = "N_PROBES")` gives
#' `SAMPLE_N_PROBES`. That mechanism outlived its original occasion - since
#' Since the taxonomy unification **no artefact carries `N_PROBES`** (see [io_signal_stats_get()]): the
#' count is a property of the imputation and travels on `SAMPLE_SHEET_RESULT`.
#'
#' Live callers in `R/`: one, the composer inside [sem_study_summary_get()].
#'
#' @param scope scope name: a region class (`<AREA>` or `<AREA>_<SUBAREA>`), or
#'   `"SAMPLE"`. Required.
#' @param marker,figure,aggregation the remaining axes; `NULL` to omit.
#' @return the column name, uppercase via [core_name_clean()].
#' @keywords internal
#' @noRd
io_colname_feature_compose <- function(scope, marker = NULL, figure = NULL,
                               aggregation = NULL) {
  if (missing(scope) || is.null(scope) || !all(nzchar(scope)))
    stop("io_colname_feature_compose(): 'scope' is required (use io_colname_scope_features_get()).")

  parts <- list(scope, marker, figure, aggregation)
  parts <- parts[!vapply(parts, is.null, logical(1))]
  parts <- lapply(parts, as.character)

  core_name_clean(do.call(paste, c(parts, list(sep = "_"))))
}

#' Compose a per-marker burden column name - superseded, no live caller
#'
#' `<SCOPE>_<MARKER>_<FIGURE>`, e.g. `SAMPLE_MUTATIONS_HYPER`.
#'
#' **Superseded twice over, and kept only until it is removed.**
#' Making the aggregation explicit replaced the two rules of the per-sample
#' table - this one for burdens and
#' [io_colname_stat_compose()] for descriptors - with the single four-segment compositor
#' [io_colname_feature_compose()], which makes the operator explicit instead of implying
#' it from the marker: `SAMPLE_MUTATIONS_HYPER` is `SAMPLE_MUTATIONS_HYPER_SUM`
#' under that rule. The taxonomy unification then removed the artefact these names described,
#' `SAMPLE_STATS_RESULT.csv`. Nothing in `R/` calls this function.
#'
#' The missing segment is the reason it cannot come back as it is: a name
#' without `AGGREGATION` cannot tell the sum of a marker from its mean.
#'
#' @param scope scope name: a region class (`<AREA>` or `<AREA>_<SUBAREA>`), or
#'   `"SAMPLE"`.
#' @param marker marker name.
#' @param figure figure name (`HYPER` / `HYPO`).
#' @keywords internal
#' @noRd
io_colname_burden_compose <- function(scope, marker, figure) {
  if (missing(scope) || is.null(scope) || !nzchar(scope))
    stop("io_colname_burden_compose(): 'scope' is required (use io_colname_scope_features_get()).")
  core_name_clean(paste(scope, marker, figure, sep = "_"))
}

#' Compose a signal-descriptor column name - superseded, no live caller
#'
#' `<SCOPE>_<STAT>`, e.g. `SAMPLE_MEDIAN` or `GENE_BODY_IQR`.
#'
#' **Superseded twice over, and kept only until it is removed.**
#' Making the aggregation explicit replaced the two rules of the per-sample
#' table - this one for descriptors and
#' [io_colname_burden_compose()] for burdens - with the single four-segment compositor
#' [io_colname_feature_compose()], where the statistic became the `AGGREGATION` segment:
#' `SAMPLE_MEDIAN` is `SAMPLE_SIGNAL_BETA_MEDIAN` under that rule. The taxonomy unification then
#' removed the artefact these names described, `SAMPLE_STATS_RESULT.csv`.
#' Nothing in `R/` calls this function.
#'
#' Read it as a record of a superseded contract, not as one in force: a caller
#' that composes a name this way builds a string no reader of this package looks
#' up.
#'
#' @param scope scope name: a region class (`<AREA>` or `<AREA>_<SUBAREA>`), or
#'   `"SAMPLE"`.
#' @param stat one of the statistics declared by [io_signal_stats_get()].
#' @keywords internal
#' @noRd
io_colname_stat_compose <- function(scope, stat) {
  if (missing(scope) || is.null(scope) || !nzchar(scope))
    stop("io_colname_stat_compose(): 'scope' is required (use io_colname_scope_features_get()).")
  core_name_clean(paste(scope, stat, sep = "_"))
}

#' Column names of the per-sample features (internal)
#'
#' These names are the contract between the `SCOPE = SAMPLE` artefacts
#' and the models fitted on them: [sem_study_summary_get()] composes a column per
#' artefact, `association_analysis()` looks its features up by name.
#'
#' The taxonomy unification removed the file they used to live in (`SAMPLE_STATS_RESULT.csv`); the
#' names outlived it because they name a *feature*, not a file.
#'
#' **The rule stated here is no longer the only place the string is built.**
#' The region classes of a run now come from the registry
#' `ssEnv$keys_areas_subareas`, and `.sem_study_summary_region_resolve()` takes the scope
#' string from its `COMBINED` column rather than calling this function, which is
#' left with no caller in `R/` (the tests still exercise it). On a region class
#' the two agree, because `combine_not_empty()` in [util_keys_create()] joins
#' `AREA` and `SUBAREA` by the same rule and cleans the result the same way; the
#' `SAMPLE` case they do *not* share - `COMBINED` gives `""` for an empty pair
#' and `.sem_study_summary_region_resolve()` intercepts `"SAMPLE"` before it reaches the
#' registry. So the agreement holds by construction, not by contract, which is
#' the arrangement this helper was written to prevent. Still to be cleaned up.
#'
#' The name of a scope is the region class it covers - `GENE_TSS1500` - or
#' `SAMPLE` when there is no restriction at all. It used to be derived from
#' `depth`, with `depth <= 1` meaning SAMPLE, `2` meaning the area alone and `3`
#' the area with its subarea. That mapping is gone with depth itself: the class
#' is said by the pair, and a number that ordered pairs on a line could only lie
#' about the ones that are not comparable.
#'
#' @param area,subarea the region class; both `NULL` gives `"SAMPLE"`.
#' @return the scope name, uppercase via [core_name_clean()].
#' @keywords internal
#' @noRd
io_colname_scope_features_get <- function(area = NULL, subarea = NULL) {

  if (is.null(area) || !nzchar(as.character(area)))
    return("SAMPLE")

  parts <- as.character(area)
  if (!is.null(subarea) && nzchar(as.character(subarea)))
    parts <- c(parts, as.character(subarea))

  core_name_clean(paste(parts, collapse = "_"))
}
