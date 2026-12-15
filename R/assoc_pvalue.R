#' Whether a request keeps only its significant results
#'
#' `filter_p_value` is optional in a request, and absent it means TRUE. The
#' schema validator fills an absent optional column with NA, so a test for NULL
#' alone let NA through, and NA stopped the run at the very end, when the
#' results were saved ("missing value where TRUE/FALSE needed"). A request with
#' only the required columns could not complete.
#'
#' @param inference_detail one row of the validated `inference_details`; its
#'   `filter_p_value` field may be missing, NULL, NA, or a logical (or a value
#'   `as.logical()` reads, such as "TRUE").
#' @return `TRUE` when the field is missing, NULL or NA; otherwise the field as
#'   a single logical, `FALSE` for any value that does not read as `TRUE`.
#' @keywords internal
#' @noRd
.assoc_pvalue_filter <- function(inference_detail) {
  requested <- inference_detail$filter_p_value
  if (length(requested) == 0 || is.na(requested[1]))
    return(TRUE)
  isTRUE(as.logical(requested[1]))
}

#' The three nested families a p-value is adjusted over (internal)
#'
#' The family over which an FDR is controlled is a statistical choice,
#' and it has to be readable from the column that carries the result. Until this
#' release two things made it something else:
#'
#' \itemize{
#'   \item `assoc_model_apply()` adjusted whatever `result_temp` it was
#'     handed, and at `SCOPE = INSTANCE` that is one chunk of the pivot - the
#'     family was the memory split;
#'   \item the single `PVALUE_ADJ` said nothing about its family, and at
#'     `SCOPE = SAMPLE` that family holds **one row**, so the column was equal to
#'     `PVALUE` by arithmetic while its name promised an adjustment.
#' }
#'
#' Three columns now, three families, nested, each named after its own:
#'
#' \preformatted{
#' PVALUE_ADJ_KEY_<m>    the identity key - MARKER, FIGURE, SCOPE, AREA,
#'                       SUBAREA, AGGREGATION. Members: the instances.
#' PVALUE_ADJ_SCOPE_<m>  every row of the same SCOPE. Members: the region
#'                       classes, figures and aggregations of that scope.
#' PVALUE_ADJ_ALL_<m>    the whole file. Members: everything tested on this
#'                       marker under this model.
#' }
#'
#' **Why the middle one exists.** At `SCOPE = SAMPLE` the key holds a single row,
#' so `KEY` is the raw p-value, and `ALL` puts that row in a family dominated by
#' the tens of thousands of per-instance rows it shares the file with. Neither
#' answers "how many things did I test on this sample"; `SCOPE` does.
#'
#' **Why each family is defined the same way on every row.** The tempting design
#' is a single column whose family adapts - the instances where there are
#' instances, something else where there are none. That is one name meaning two
#' things depending on the row, which is what `depth` did and what the taxonomy unification removed
#' it for. Each of the three is one rule, applied uniformly; at
#' `SCOPE = INSTANCE` the `SCOPE` level pools genes with cytobands and islands,
#' which is a number to read with that in mind, not a number to hide.
#'
#' **They are not a severity ladder.** Benjamini-Hochberg is adaptive: enlarging
#' a family with strongly significant tests lowers the ratio `n/j` for the
#' others, since `(n+k)/(i+k) <= n/i` for every `i <= n`. A wider family is
#' usually but not necessarily more conservative. The three answer three
#' questions, and the analysis has to say which one it used.
#'
#' @param results the accumulated results of the run.
#' @param method the adjustment method as the run declared it (`ssEnv$multiple_test_adj`).
#' @param method_label the same, cleaned, as it appears in column names.
#' @param alpha the significance level, for the `q` estimator.
#' @return `results` with the `KEY` and `SCOPE` levels recomputed.
#' @keywords internal
#' @noRd
.assoc_pvalue_adjust_levels <- function(results, method, method_label, alpha) {

  if (is.null(results) || nrow(results) == 0 || !("PVALUE" %in% colnames(results)))
    return(results)

  # the two narrow levels are computed on PVALUE only, not on every
  # column matching "PVALUE". A file already carries one adjusted column per
  # p-value column at the ALL level, and these files reach 600-880 MB on a
  # 485k-probe run; tripling that width to adjust the intercept's
  # p-value buys nothing. PVALUE is the model's own p-value - the one the
  # taxonomy is about and the one the enrichment reads.
  levels <- list(
    list(name = "KEY",
         cols = c("MARKER", "FIGURE", "SCOPE", "AREA", "SUBAREA", "AGGREGATION")),
    list(name = "SCOPE", cols = "SCOPE"))

  pvalues <- suppressWarnings(as.numeric(results$PVALUE))

  for (level in levels) {
    family_cols <- intersect(level$cols, colnames(results))
    if (length(family_cols) == 0)
      next

    col_name <- core_name_clean(paste0("PVALUE_ADJ_", level$name, "_",
                                          method_label))
    families <- do.call(paste, c(lapply(family_cols, function(cl)
      as.character(results[[cl]])), list(sep = "\r")))

    adjusted <- rep(NA_real_, length(pvalues))
    pi0_used <- rep(NA_real_, length(pvalues))
    fallback_families <- 0L
    for (fam in unique(families)) {
      idx <- which(families == fam)
      family_adjusted <- .assoc_pvalue_adjust_vector(pvalues[idx], method = method,
                                              alpha = alpha, what = col_name)
      adjusted[idx] <- as.numeric(family_adjusted)
      if (!is.null(attr(family_adjusted, "pi0")))
        pi0_used[idx] <- attr(family_adjusted, "pi0")
      fallback_families <- fallback_families + as.integer(isTRUE(attr(family_adjusted, "pi0_fallback")))
    }
    results[[col_name]] <- adjusted
    if (!all(is.na(pi0_used))) {
      results[[.assoc_pvalue_pi0_colname(col_name)]] <- pi0_used
      .assoc_pvalue_pi0_fallback_warn(col_name, fallback_families, length(unique(families)))
    }
  }

  results
}

#' Adjust a vector of p-values by the estimator the run declared (internal)
#'
#' One estimator for all three levels, so that the numbers in the three
#' columns differ by their family and by nothing else. Before this, the narrow
#' level had `method = "BH"` written into it while the global level honoured
#' `ssEnv$multiple_test_adj`: a run asking for `q` got a column named for BH's
#' sibling and computed as BH, with nothing to show for it.
#'
#' `qvalue()` needs enough p-values to estimate pi0, the proportion of true
#' nulls, and the narrow families are small by construction - a
#' `SCOPE = SAMPLE` key holds one row. When it cannot estimate (or `qvalue` is
#' not installed), the q-value is computed with pi0 = 1, its conservative bound.
#' That is not another estimator under the q name: with pi0 = 1 the q-value is
#' the Benjamini-Hochberg adjustment, as the `qvalue` manual states for its
#' `pi0` argument ("set it equal to 1 for the BH procedure"; Storey 2002, JRSS-B
#' 64:479-498), so it is computed with `stats::p.adjust(method = "BH")`, which
#' does not need the package. The substitution is declared with a warning and
#' recorded: the pi0 used goes into the attribute `pi0`, which the callers write
#' into a `PI0_<LEVEL>_<method>` column next to the adjusted one, and the attribute
#' `pi0_fallback` marks the substitution, so that the caller warns once per
#' column with the number of families concerned instead of once per family. Leaving the column NA,
#' as before, emptied the default run on a small study: the flag built on it
#' could never be TRUE and `filter_p_value` discarded every row.
#'
#' @param pvalues numeric vector.
#' @param method the method as declared (`BH`, `fdr`, `q`, ...).
#' @param alpha significance level, used by the `q` estimator.
#' @param what the column being computed, for the warning and the log line.
#' @return numeric vector of the same length. For `q` it carries the attribute
#'   `pi0`: the estimate, or 1 when the estimate could not be made. For the
#'   other methods the attribute is absent.
#' @keywords internal
#' @noRd
.assoc_pvalue_adjust_vector <- function(pvalues, method, alpha, what = "") {

  pvalues <- suppressWarnings(as.numeric(pvalues))
  if (length(pvalues) == 0)
    return(numeric(0))

  if (identical(core_name_clean(method), "Q")) {
    estimated <- if (requireNamespace("qvalue", quietly = TRUE))
      try(qvalue::qvalue(pvalues, fdr.level = as.numeric(alpha),
                         pi0.method = "bootstrap", na.rm = TRUE), silent = TRUE)
    else
      structure("qvalue is not installed", class = "try-error")
    if (inherits(estimated, "try-error")) {
      core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
                " ", what, ": qvalue could not estimate pi0 on a family of ",
                sum(!is.na(pvalues)), " p-values (", trimws(as.character(estimated)),
                "); computed with pi0 = 1 (Benjamini-Hochberg).")
      return(structure(stats::p.adjust(pvalues, method = "BH"), pi0 = 1, pi0_fallback = TRUE))
    }
    return(structure(as.numeric(estimated$qvalues), pi0 = as.numeric(estimated$pi0)))
  }

  stats::p.adjust(pvalues, method = method)
}

#' Name of the column that records the pi0 of a q-value column (internal)
#'
#' The q-value depends on pi0, estimated or set to 1 when the estimate fails;
#' the number has to travel with the adjusted column so that a reader can tell
#' which of the two produced it. The name carries the level and the method but
#' not `PVALUE` nor the `_ADJ_<LEVEL>_<method>` suffix: the summary and the
#' metric ranking take every column containing `PVALUE` for a p-value, and the
#' significance flag takes every column ending with that suffix, and a pi0 is
#' neither.
#'
#' @param adjusted_column name of the adjusted column, e.g. `PVALUE_ADJ_KEY_Q`.
#' @return the name of its pi0 column, e.g. `PI0_KEY_Q`.
#' @keywords internal
#' @noRd
.assoc_pvalue_pi0_colname <- function(adjusted_column) {
  sub("^.*_ADJ_(KEY|SCOPE|ALL)_", "PI0_\\1_", adjusted_column)
}

#' Declare the q-value families computed with pi0 = 1 (internal)
#'
#' One warning per adjusted column, not one per family: at `SCOPE = SAMPLE`
#' every key is a family of one p-value, and the estimate fails for each.
#'
#' @param adjusted_column name of the adjusted column.
#' @param fallback_families number of families computed with pi0 = 1.
#' @param total_families number of families of the column.
#' @return `NULL`, invisibly; called for the warning.
#' @keywords internal
#' @noRd
.assoc_pvalue_pi0_fallback_warn <- function(adjusted_column, fallback_families, total_families) {
  if (fallback_families > 0)
    warning(adjusted_column, ": the q-value could not estimate pi0 in ", fallback_families,
            " of ", total_families, " families, too small for the estimator; they were computed ",
            "with pi0 = 1, which is the Benjamini-Hochberg adjustment. The pi0 used is in ",
            .assoc_pvalue_pi0_colname(adjusted_column), ".", call. = FALSE)
  invisible(NULL)
}

#' Maximum of a column inside a group, NA when the group holds no value (internal)
#'
#' The duplicate collapse keeps the largest value of every non-key column.
#' `max(na.rm = TRUE)` on a group of NAs returns `-Inf` with a warning, which
#' turned an absent flag into `-Inf` in a logical column.
#'
#' @param values one column of one group: numeric, logical or character.
#' @return the maximum, or `NA` of the same type when every value is NA.
#' @keywords internal
#' @noRd
.assoc_max_or_na <- function(values) {
  if (all(is.na(values)))
    return(values[1])
  max(values, na.rm = TRUE)
}

#' Is every one of these columns below alpha, row by row (internal)
#'
#' Returns `NA` when there is no column to answer with, instead of the
#' `TRUE` that `all(logical(0))` yields - "every one of no columns is
#' significant" is how an empty selection used to pass for a positive result.
#'
#' @param results the results data.frame.
#' @param columns the columns to test.
#' @param alpha significance level.
#' @return logical vector, one entry per row.
#' @keywords internal
#' @noRd
.assoc_pvalue_all_below <- function(results, columns, alpha) {

  if (is.null(results) || nrow(results) == 0)
    return(logical(0))

  columns <- intersect(columns, colnames(results))
  if (length(columns) == 0)
    return(rep(NA, nrow(results)))

  values <- as.data.frame(results[, columns, drop = FALSE])
  apply(values, 1, function(x) {
    x <- suppressWarnings(as.numeric(x))
    if (all(is.na(x))) NA else all(x < as.numeric(alpha), na.rm = TRUE)
  })
}
