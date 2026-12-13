#' Reduce a set of values to one number, by aggregation name (internal)
#'
#' Written when the aggregation became explicit, revised by the taxonomy
#' unification. The other half of the AGGREGATION axis:
#' [util_aggregation_allowed_get()] declares which names are legal for an artefact,
#' this one is the only place that says what each name *computes*. Keeping the
#' two together in one vocabulary is what stops a column called `MEDIAN` from
#' holding a mean.
#'
#' `VALUE` is the identity - the block is already a single position, there is
#' nothing to reduce. It is not a degenerate `SUM`: naming it `SUM` would invite
#' the reader to believe a reduction happened.
#'
#' `MODELOW` / `MODEHIGH` are the only distribution-shape operators: they
#' estimate the highest density peak on each side of 0.5, so they need the whole
#' distribution rather than a streaming reduce, and enough of it - they delegate
#' to [util_signal_descriptors_compute()], which refuses below a minimum numerosity.
#'
#' The taxonomy unification removed the `N_PROBES` branch that used to live here. The number of
#' usable positions is a property of the **imputation** - how many probes of that
#' sample survived the treatment of missing values - not an aggregation of a
#' marker, and it belongs in `SAMPLE_SHEET_RESULT` with the other descriptive
#' properties of the sample. Note that nothing is lost for the density: the
#' `MEAN` of a binary marker *is* the density, denominator included.
#'
#' @param values numeric vector. Non-finite values are dropped.
#' @param aggregation one name from [util_aggregation_vocabulary_get()].
#' @return a single numeric, `NA_real_` when the values do not support it.
#' @keywords internal
#' @noRd
util_aggregation_apply <- function(values, aggregation) {

  aggregation <- toupper(as.character(aggregation))
  values <- as.numeric(values)
  values <- values[is.finite(values)]

  if (length(values) == 0L)
    return(NA_real_)

  if (identical(aggregation, "VALUE")) {
    if (length(values) > 1L)
      stop("util_aggregation_apply(): aggregation 'VALUE' means the block holds ",
           "a single position, but ", length(values), " values were passed. ",
           "Name the reduction that produced the one number.", call. = FALSE)
    return(values)
  }

  switch(
    aggregation,
    SUM       = sum(values),
    MEAN      = mean(values),
    MEDIAN    = stats::median(values),
    VARIANCE  = stats::var(values),
    IQR       = stats::IQR(values),
    MODELOW   = util_signal_descriptors_compute(values, beta = TRUE)$MODELOW,
    MODEHIGH  = util_signal_descriptors_compute(values, beta = TRUE)$MODEHIGH,
    stop("util_aggregation_apply(): unknown aggregation '", aggregation,
         "'. Legal names: ",
         paste(util_aggregation_vocabulary_get(), collapse = ", "), ".")
  )
}

#' Aggregations admissible for an artefact (internal)
#'
#' Written when the aggregation became explicit, extended by the taxonomy
#' unification. Single source of truth of the AGGREGATION axis:
#' which ways of reducing a set of positions to one number are admissible for a
#' given artefact. The producer iterates over this to know what to compute, the
#' consumer validates against it, and [io_artefact_key_compose()] names the result - so
#' the computed keys and the declared vocabulary cannot drift apart.
#'
#' The axis is **permissive by design**: every aggregation applies to every
#' marker. Whether the median of hypermethylated mutations *means* something is a
#' question for the biologist reading the table; making it expressible and
#' nameable in a uniform way is the package's job. This generalises the old
#' binary `DISCRETE` flag, which could only say "sum" or "mean".
#'
#' Three restrictions, none of them arbitrary:
#'
#' 1. **`VALUE` is the only operator on a single position.** At `PROBE` or
#'    `POSITION` granularity with `SCOPE = INSTANCE` the block holds one value:
#'    its sum, mean and median are all that same value, so naming them would
#'    invite the reader to believe a reduction happened.
#' 2. **`MODELOW` / `MODEHIGH` need `SCOPE = SAMPLE`.** They estimate the two
#'    peaks of a bimodal density, which needs the whole distribution *and* enough
#'    of it. Per instance there are ~19 probes in a gene and often 2-5 in a
#'    TSS200 window: the estimate would be dominated by the bandwidth and would
#'    return a plausible-looking number instead of refusing - see
#'    [util_signal_descriptors_compute()], which now also guards on numerosity.
#' 3. **The two modes exist only on the bounded scale**, `SIGNAL` with figure
#'    `BETA`. On M-values the distribution is unimodal and the split around 0.5
#'    carries no meaning.
#'
#' @param marker,figure the pair. `figure` matters only for `SIGNAL`, where it
#'   carries the scale (see [io_signal_figure_get()]).
#' @param discrete the `DISCRETE` flag of the key. It no longer decides the
#'   operator - that is the point of this axis - but it still says which
#'   aggregation is produced **by default** for a marker that is not `SIGNAL`:
#'   a count is summed, a continuous deviation is averaged. Preserving that
#'   distinction is what keeps the migration from silently changing the numbers
#'   of the DELTA family.
#' @param default when `TRUE` (default) return only what is produced without
#'   being asked. When `FALSE` return everything the taxonomy admits.
#' @param scope `"SAMPLE"` or `"INSTANCE"` (see [io_scope_vocabulary_get()]).
#' @param area the region class; only needed to recognise the single-position
#'   case of restriction 1.
#' @return character vector of aggregation names.
#' @keywords internal
#' @noRd
util_aggregation_allowed_get <- function(marker, figure = NULL, discrete = TRUE,
                                      default = TRUE, scope = "SAMPLE",
                                      area = NULL) {

  marker <- toupper(as.character(marker))
  figure <- if (is.null(figure)) "" else toupper(as.character(figure))
  scope  <- io_scope_validate(scope)

  # Restriction 1: one position in the block, one operator that means anything.
  if (identical(scope, "INSTANCE") && !is.null(area) &&
      io_area_is_single_position(area))
    return("VALUE")

  # Two classes, and the class is what decides. SIGNAL, DELTAS and DELTAR are
  # all continuous - a value per position - and take the same operators; the
  # instability markers are counts, 0 or 1 per position.
  # SIGNAL is continuous by definition, whatever the caller passes: the raw
  # signal is never a count.
  if (identical(marker, "SIGNAL"))
    discrete <- FALSE

  # Restrictions 2 and 3 together: bounded scale AND one big group.
  bounded <- identical(marker, "SIGNAL") && identical(figure, "BETA") &&
             identical(scope, "SAMPLE")

  if (isTRUE(discrete)) {
    # SUM is the burden. MEAN of a 0/1 vector is the same burden divided by the
    # positions of the scope, i.e. the DENSITY of epimutations - the only form
    # comparable across regions of different size, which a raw burden is not.
    # MEDIAN, VARIANCE and IQR of a 0/1 vector are degenerate, so they are not
    # admissible: naming them would only add noise to the file.
    admissible <- c("SUM", "MEAN")
    return(if (isTRUE(default)) "SUM" else admissible)
  }

  admissible <- c("SUM", "MEAN", "MEDIAN", "VARIANCE", "IQR")
  if (bounded)
    admissible <- c(admissible, "MODELOW", "MODEHIGH")

  if (!isTRUE(default))
    return(admissible)

  # Every continuous marker is produced with the whole descriptor set: no
  # operator is privileged for a continuous value. This ADDS columns without
  # changing any existing number - the historical mean keeps its value and
  # merely gains the _MEAN suffix.
  setdiff(admissible, "SUM")
}

#' Every aggregation name the taxonomy knows (internal)
#'
#' Written when the aggregation became explicit, extended by the taxonomy
#' unification. The full vocabulary of the AGGREGATION axis,
#' independent of any artefact: every name that is a name at all.
#'
#' This answers a different question from [util_aggregation_allowed_get()], and the
#' two must not be confused. This one is a **spell-check**: is the string the
#' caller wrote the name of an aggregation, or a typo? The other one is the
#' **semantic** check: is this operator meaningful for *this* artefact. A
#' validator needs both, in that order - a helpful error for `"MEDAIN"` ("not a
#' name we know") is not the same as the error for `MODELOW` per instance ("a
#' real name, wrong scope").
#'
#' It exists as its own function because the callers used to obtain the union by
#' asking `util_aggregation_allowed_get("SIGNAL", "BETA", ...)` - the one pair that
#' happens to admit everything. That worked, but it read as an assumption about
#' the scale of the session, which it never was.
#'
#' @return character vector of aggregation names.
#' @keywords internal
#' @noRd
util_aggregation_vocabulary_get <- function() {
  # The union over both classes, plus the identity. SIGNAL/BETA at SAMPLE scope
  # is what widens the set - it is the only combination carrying the two modes -
  # but here it names the axis, not the run: the vocabulary of a language does
  # not depend on the sentence.
  c(unique(unlist(lapply(c(TRUE, FALSE), function(discrete)
      util_aggregation_allowed_get("SIGNAL", "BETA", discrete = discrete,
                                default = FALSE, scope = "SAMPLE")))),
    "VALUE")
}
