#' Validate the requested aggregations against the markers of the run
#'
#' Semantic validation of `inference_details$aggregation`, run **at the
#' door** of `association_analysis()` - before the session does any work, before
#' a single result row is written. Checking it deeper, inside the per-marker
#' loop, would mean discovering the mistake after part of the output already
#' exists.
#'
#' It is the counterpart of `assoc_request_schema_validate()`, which checks
#' the *shape* of the request (which columns are legal). This one checks the
#' *meaning*: that the aggregation exists in the taxonomy, and that at least one
#' marker of this run admits it. Asking for the median of a 0/1 marker is
#' refused here rather than answered with an empty result.
#'
#' The check lives here and not inside [io_colname_feature_compose()] on purpose: the
#' registry ([util_aggregation_allowed_get()]) says what is legal, the compositor
#' says how it is named. Making the compositor validate would couple naming to
#' the domain vocabulary and would break the callers that legitimately compose
#' hypothetical names - the scope probe does exactly that to find out which
#' columns a sibling actually carries.
#'
#' Two failure modes, treated differently on purpose:
#' \itemize{
#'   \item a **malformed** request - no aggregation named, or a name that is not
#'     in the taxonomy - stops the run. It is a mistake in how the request was
#'     written, and no rewriting of it can be trusted to mean what the author
#'     intended;
#'   \item an **impossible** request - a legal aggregation that none of this
#'     run's markers admits, e.g. the median of a 0/1 marker - does not stop
#'     anything: the row is dropped with a loud warning and the remaining rows
#'     run. Losing one row of a batch is better than losing the batch, as long
#'     as the loss is said out loud.
#' }
#' A request that is admissible for *some* markers keeps all its rows; the
#' combinations that cannot be computed are named in a warning and skipped
#' downstream.
#'
#' it runs **after** [assoc_request_scope_validate()], and needs to. Which
#' aggregations a marker admits depends on the scope: the two peaks of a
#' bimodal density need one big group, so they exist at `SCOPE = SAMPLE` and
#' nowhere else, so a request whose scope has not been validated yet cannot be
#' judged here. `inference_details$scope` is therefore a precondition, not an
#' optional column.
#'
#' @param inference_details validated data.frame of requests, with `scope`
#'   already validated by [assoc_request_scope_validate()].
#' @param keys marker/figure keys of the run, defaults to the session's.
#' @return `inference_details`, possibly with impossible rows removed. Callers
#'   must use the returned value.
#' @keywords internal
#' @noRd
assoc_request_aggregation_validate <- function(inference_details, keys = NULL) {

  if (is.null(keys)) {
    ssEnv <- core_env_get()
    keys  <- ssEnv$keys_markers_figures
  }
  if (is.null(keys) || nrow(keys) == 0)
    return(inference_details)

  impossible <- logical(nrow(inference_details))

  # Spell-check only: the semantic check against the keys of the run is below.
  legal <- util_aggregation_vocabulary_get()

  for (z in seq_len(nrow(inference_details))) {
    detail <- inference_details[z, ]

    # every artefact, whatever its scope. A per-area value is an
    # aggregate of the positions of that area exactly as a per-sample value is
    # an aggregate of the positions it masks. If the request does not name the
    # operator, it does not identify what it is asking for.
    requested <- detail$aggregation
    if (is.null(requested) || length(requested) == 0 || all(is.na(requested)) ||
        !any(nzchar(as.character(requested))))
      stop("inference_details row ", z, ": 'aggregation' is required. ",
           "Name which aggregation of the feature to test (",
           paste(legal, collapse = ", "), "). It used to be implicit because ",
           "every marker admitted exactly one; a scope now carries several.",
           call. = FALSE)

    requested <- core_name_clean(as.character(requested)[1])
    if (!(requested %in% legal))
      stop("inference_details row ", z, ": aggregation = '", requested,
           "' is not an aggregation of the taxonomy. Legal names: ",
           paste(legal, collapse = ", "), ".", call. = FALSE)

    # the scope of the request reaches the registry. Which aggregations
    # a marker admits is not a property of the marker alone: MODELOW/MODEHIGH
    # estimate two peaks of a density and need the whole distribution, so they
    # exist at SCOPE = SAMPLE and nowhere else. Without the scope this check
    # could not see that, and a request for them per instance was answered here
    # and refused later, inside io_pivot_build(), with the run already going.
    #
    # The AREA is deliberately NOT passed. Its restriction, a single-position
    # block admits only VALUE, is not a refusal but a renaming: the request is
    # honoured and the artefact takes the name that says nothing was reduced
    # (see .assoc_marker_aggregation_get()). Refusing it here would reject a legal
    # request on the grounds that one of the run's classes needs it spelled
    # differently.
    scope <- io_scope_validate(detail$scope)
    admitted <- vapply(seq_len(nrow(keys)), function(i)
      requested %in% util_aggregation_allowed_get(keys$MARKER[i], keys$FIGURE[i],
                                               discrete = isTRUE(keys$DISCRETE[i]),
                                               default  = FALSE,
                                               scope    = scope),
      logical(1))
    if (!any(admitted)) {
      impossible[z] <- TRUE
      message_text <- paste0(
        "inference_details row ", z, ": aggregation '", requested,
        "' is admissible for none of the markers of this run (",
        paste(unique(keys$MARKER), collapse = ", "),
        "), so the row is dropped. A count marker carries SUM and MEAN - its ",
        "median, variance and IQR are degenerate on a vector of zeros and ",
        "ones; the two modes exist only for SIGNAL on the BETA scale.")
      core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"), " ",
                     message_text)
      warning(message_text, call. = FALSE)
      next
    }

    # Some admit it, some do not: the run goes ahead on the combinations that
    # are possible, and says out loud which ones it is leaving out. Silence here
    # would look exactly like a run that tested everything.
    if (!all(admitted)) {
      excluded <- unique(paste(keys$MARKER[!admitted], keys$FIGURE[!admitted],
                               sep = "/"))
      message_text <- paste0(
        "aggregation '", requested, "' is not admissible for ",
        paste(excluded, collapse = ", "),
        ": those combinations are skipped, the run continues on the others.")
      core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"), " ",
                     message_text)
      warning(message_text, call. = FALSE)
    }
  }

  if (any(impossible)) {
    inference_details <- inference_details[!impossible, , drop = FALSE]
    if (nrow(inference_details) == 0)
      stop("every row of inference_details asks for an aggregation that no ",
           "marker of this run admits: there is nothing left to analyse.",
           call. = FALSE)
  }

  inference_details
}

#' Validate the schema of inference_details (strict, with helpful errors)
#'
#' Two responsibilities:
#'
#' 1. **Fill missing optional columns** with NA, so downstream code can
#'    always reference them without `is.null()` checks.
#' 2. **Reject unknown columns** with a clear diagnostic - including a
#'    fuzzy-match suggestion when the unknown name is close to an
#'    expected one (typical case: typo in setup like `phenolyser` vs
#'    `phenolyzer`, or `areas_sql_condtion` vs `areas_sql_condition`).
#'
#' The vocabulary of legal columns is the source of truth for what the
#' package accepts from the user. Any new user-input column must be
#' registered here.
#'
#' @param inference_details data.frame from the user.
#' @param strict Whether to error on unknown columns (`TRUE`, default,
#'   recommended) or just warn (`FALSE`, lenient mode for back-compat).
#' @return data.frame with all expected columns present (NA where missing).
#' @keywords internal
assoc_request_schema_validate <- function(inference_details, strict = TRUE) {
  inference_details <- as.data.frame(inference_details)

  # Canonical user-input vocabulary for inference_details.
  # Source of truth: this list. New user-input fields go HERE.
  # (Internal runtime-stamped fields like node_name, session_id, start_time,
  # processed_items are NOT in this list - they are added by the engine
  # after the row has been validated.)
  expected_columns <- c(
    "independent_variable",
    "family_test",
    "covariates",
    # One transformation per covariate, "+"-separated and positionally paired
    # with covariates, from the vocabulary of io_transform_apply(). "none" for a
    # covariate used as it is. transformation_x covers the independent variable
    # and no longer reaches here: a single value cannot answer for several
    # covariates that need different treatment.
    "covariates_transformation",
    "covariates_dummy",
    "covariates_pca",
    "collinearity_check",
    "transformation_y",
    "transformation_x",
    # The order of the levels of an ordinal independent variable, "+"-separated
    # and optional. Absent, the levels are sorted with gtools::mixedsort. It is
    # not a presentation detail: the order decides which comparisons are
    # consecutive, the sign of a difference between them, and levels()[1], which
    # is the reference category of every regression fitted on the variable.
    "independent_variable_order",
    # which of the two aggregation branches the request wants. SAMPLE
    # reduces the positions to one number per sample, INSTANCE to one number per
    # instance of the region class. They are alternatives, not addends, so the
    # request has to name one. The region classes are NOT named here: they are
    # the (AREA, SUBAREA) pairs of the run, declared with
    # association_analysis(areas =, subareas =) and built at runtime.
    "scope",
    # which aggregation of the feature is tested (SUM, MEAN, MEDIAN,
    # VARIANCE, IQR, MODELOW, MODEHIGH). Mandatory: with several aggregations
    # over the same scope, a request that does not name one does not identify
    # what it wants tested.
    "aggregation",
    "filter_p_value",
    "samples_sql_condition",
    "areas_sql_condition",
    "association_results_sql_condition"
  )

  # Engine-stamped columns that may appear when validate is called on a
  # already-run inference (e.g. for re-validation in a resume). Allowed
  # without flagging as unknown.
  runtime_stamped <- c("node_name", "session_id", "start_time", "end_time",
                       "processed_items", "processed_time")

  allowed_columns <- c(expected_columns, runtime_stamped)

  # ---- (a) Reject unknown columns with helpful diagnostic ----
  unknown_cols <- setdiff(colnames(inference_details), allowed_columns)

  # a column that was REMOVED is not a typo, and telling the user to
  # register it as legal would send them the wrong way. Name it, say it is gone,
  # and say what replaced it.
  retired <- c(
    depth_analysis = paste0(
      "removed. The granularity of an artefact is said by SCOPE, AREA and ",
      "SUBAREA, which say more: those pairs are only partially ordered, so an ",
      "integer scale projected a lattice onto a line. A request that used ",
      "depth_analysis = 1 now writes scope = \"SAMPLE\"; anything above 1 ",
      "wrote scope = \"INSTANCE\", and the region classes it ranges over are ",
      "the (AREA, SUBAREA) pairs of the run"),
    scopes = paste0(
      "removed. It named the region classes a second time, and they are ",
      "already the (AREA, SUBAREA) pairs of the run: declare them with ",
      "association_analysis(areas =, subareas =) and they are built at ",
      "runtime. What the request names now is `scope`: SAMPLE or INSTANCE, ",
      "which of the two aggregation branches to run. The two are mutually ",
      "exclusive: a request that wants both writes two rows"))
  hit <- intersect(names(retired), unknown_cols)
  if (length(hit) > 0)
    stop("inference_details carries column(s) that no longer exist:\n  ",
         paste(sprintf("'%s' - %s", hit, retired[hit]), collapse = "\n  "),
         call. = FALSE)

  if (length(unknown_cols) > 0) {
    suggestions <- vapply(unknown_cols, function(uk) {
      d <- utils::adist(uk, expected_columns, ignore.case = TRUE)[1, ]
      close_idx <- which(d <= max(2, nchar(uk) %/% 4))
      if (length(close_idx) > 0) {
        best <- expected_columns[close_idx[which.min(d[close_idx])]]
        sprintf("'%s' (did you mean '%s'?)", uk, best)
      } else {
        sprintf("'%s'", uk)
      }
    }, character(1))

    msg <- sprintf(
      paste0(
        "inference_details has unknown column(s):\n  %s\n",
        "Expected columns: %s\n",
        "Add new fields to assoc_request_schema_validate()$expected_columns ",
        "if they should be legal."
      ),
      paste(suggestions, collapse = "\n  "),
      paste(expected_columns, collapse = ", ")
    )
    if (strict) {
      stop(msg, call. = FALSE)
    } else {
      warning(msg, call. = FALSE)
    }
  }

  # ---- (b) Fill missing optional columns with NA ----
  missing_cols <- setdiff(expected_columns, colnames(inference_details))
  for (ev in missing_cols) {
    inference_details[, ev] <- NA
  }

  inference_details
}

#' Validate the scope of each request against the run
#'
#' `SCOPE` is the coordinate that says over what extent one number is
#' valid: `SAMPLE` reduces the positions of a region class to one number per
#' sample, `INSTANCE` to one number per instance of that class: one per gene,
#' island, cytoband or probe. They are **two branches of aggregation**, and
#' [io_pivot_build()] has always kept them apart; what was missing upstream was
#' anyone choosing between them, so every request produced both and the two were
#' silently summed into one result file.
#'
#' This is the door check, run beside [assoc_request_aggregation_validate()] in
#' `association_analysis()` and for the same reason: a request that cannot be
#' honoured must be refused before any result exists, not discovered after part
#' of the output has been written.
#'
#' **Why `scope` is required and has no default.** It is the same argument that
#' made `aggregation` required when the aggregation became explicit. Any default would silently give a
#' request half of what the previous release gave it: an inference CSV that
#' looks complete and simply never tested one of the two branches. A missing
#' coordinate is a request that does not identify what it wants.
#'
#' **Why `SAMPLE` is refused for the batch families.** `limma_`/`voom_` estimate
#' a prior variance across the instances they are handed; at `SCOPE = SAMPLE`
#' the artefact holds one row, the fit degenerates to OLS and contaminates that
#' pool. While the two branches were additive this could be an `INFO` that
#' skipped the collapsed keys and carried on with the per-instance ones; with
#' one branch per request there is nothing left to carry on with, so it is an
#' error rather than an empty file.
#'
#' @param inference_details validated data.frame of requests.
#' @return `inference_details` with `scope` cleaned to its canonical spelling.
#'   Callers must use the returned value.
#' @keywords internal
#' @noRd
assoc_request_scope_validate <- function(inference_details) {

  if (is.null(inference_details) || nrow(inference_details) == 0)
    return(inference_details)

  legal <- io_scope_vocabulary_get()

  for (z in seq_len(nrow(inference_details))) {
    requested <- inference_details$scope[z]

    if (is.null(requested) || length(requested) == 0 || all(is.na(requested)) ||
        !any(nzchar(as.character(requested))))
      stop("inference_details row ", z, ": 'scope' is required. Name which of ",
           "the two aggregations to run: \"SAMPLE\" (one number per sample, ",
           "over the positions of each region class of the run) or ",
           "\"INSTANCE\" (one number per instance of the class: per gene, ",
           "per island, per probe). They are alternatives, not addends: a ",
           "request that wants both writes two rows.", call. = FALSE)

    # io_scope_validate() owns the vocabulary and the message for a value that
    # is not in it; prefixing the row number is all this adds.
    scope <- tryCatch(io_scope_validate(core_name_clean(as.character(requested)[1])),
                      error = function(e)
                        stop("inference_details row ", z, ": ",
                             conditionMessage(e), call. = FALSE))

    family_test <- util_string_split_clean(inference_details$family_test[z])
    if (identical(scope, "SAMPLE") && any(grepl("^(limma|voom)_", family_test)))
      stop("inference_details row ", z, ": family_test = '",
           paste(family_test, collapse = ", "), "' cannot be fitted at ",
           "scope = \"SAMPLE\". Those families estimate a prior variance ",
           "across the instances they are handed, and a collapsed artefact ",
           "holds one row: the fit degenerates to OLS and contaminates the ",
           "eBayes prior. Use scope = \"INSTANCE\" for a batch family, or a ",
           "per-sample family test for the collapsed burden.", call. = FALSE)

    inference_details$scope[z] <- scope
  }

  inference_details
}

#' Validate the transformations of each request against the vocabulary
#'
#' The door check for `transformation_y`, `transformation_x` and
#' `covariates_transformation`, run beside [assoc_request_scope_validate()] and
#' [assoc_request_aggregation_validate()] in `association_analysis()` and for the same
#' reason: a request that cannot be honoured should stop before anything is
#' computed, rather than be half-answered.
#'
#' @section Why the door and not the point of use:
#' Nothing validated the vocabulary anywhere, because until the vocabulary had
#' one place there was nothing to validate against. `switch()` fell through to
#' its default and returned the values untouched, so a request naming `"lgo10"`
#' was computed on untransformed data; what saved it from being invisible was a
#' guard elsewhere that renames the recorded transformation to `NA_<name>` when
#' the values come back unchanged - a weak signal, in a column of a result file,
#' and only after the whole analysis has run.
#'
#' Refusing inside [io_transform_apply()] is not enough on its own either: the
#' calls that transform the dependent and independent variables sit inside
#' `try()`, which swallows the error and leaves exactly the old behaviour. The
#' refusal has to happen before that, which means here.
#'
#' @section What is checked:
#' Every value is a name [io_transform_is_known()] recognises, which includes the
#' parameterised families `pow_<n>` and `quantile_<n>`. `"factor"` is refused for
#' a covariate and the message says what to use instead: `covariates_dummy`
#' encodes a categorical covariate, which relabelling it as a factor does not.
#' The length of `covariates_transformation` against `covariates` is checked
#' where the pairing happens, in [assoc_predictor_prepare()], because that is
#' where both have been split.
#'
#' @param inference_details The request table.
#' @return `inference_details`, unchanged, or the call stops.
#'
#' @keywords internal
#' @noRd
assoc_request_transformation_validate <- function(inference_details) {

  if (is.null(inference_details) || nrow(inference_details) == 0)
    return(inference_details)

  legal <- paste0(paste(io_transform_vocabulary_get(), collapse = ", "),
                  ", pow_<n>, quantile_<n>")

  refuse <- function(z, field, value, extra = "") {
    stop("inference_details row ", z, ": '", field, "' is \"", value,
         "\", which is not a transformation this package knows.\n",
         "  Known: ", legal, "\n", extra,
         "  It used to be accepted and ignored, so the analysis ran on ",
         "untransformed data under the name of a transformation.",
         call. = FALSE)
  }

  for (z in seq_len(nrow(inference_details))) {

    for (field in c("transformation_y", "transformation_x")) {
      value <- inference_details[[field]]
      if (is.null(value)) next
      value <- trimws(as.character(value[z]))
      if (!io_transform_is_known(value)) refuse(z, field, value)
    }

    # transformation_x = "factor" asks for a categorical independent variable.
    # The two-group and k-group families already take it as one; the regression
    # families fit one slope and report one p-value per coefficient, with no
    # overall test for a k-level factor, so they would answer a question the
    # request did not ask. It used to be accepted there and ignored.
    tx <- inference_details[["transformation_x"]]
    family <- inference_details[["family_test"]]
    if (!is.null(tx) && !is.null(family) &&
        identical(trimws(as.character(tx[z])), "factor") &&
        !isTRUE(tryCatch(assoc_family_dichotomous_is(as.character(family[z])),
                         error = function(e) FALSE)))
      stop("inference_details row ", z, ": transformation_x is \"factor\" and ",
           "family_test is \"", family[z], "\", which fits the independent ",
           "variable as a number.\n",
           "  A categorical independent variable is taken as such by the ",
           "two-group and k-group families (t.test, wilcoxon, kruskal.test, ",
           "binomial, ...); for a regression family declare its order with ",
           "independent_variable_order, or use one of those families.\n",
           "  It used to be accepted and ignored, so the model ran on the ",
           "variable as a number under the name of a factor.", call. = FALSE)

    value <- inference_details[["covariates_transformation"]]
    if (is.null(value)) next
    # Positional against covariates, so duplicates are kept: "exp + exp" is two
    # entries and dropping one would shift every entry after it.
    each <- util_string_split_clean(value[z], unique_values = FALSE)
    for (one in each) {
      if (identical(trimws(one), "factor"))
        refuse(z, "covariates_transformation", one,
               paste0("  \"factor\" is not one of them here: a categorical ",
                      "covariate goes in covariates_dummy, which encodes it, ",
                      "rather than being relabelled.\n"))
      if (!io_transform_is_known(one)) refuse(z, "covariates_transformation", one)
    }
  }

  inference_details
}
