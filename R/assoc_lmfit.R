# 2026-06-09: chunked-per-chromosome lmFit path for the
# batch-lazy dispatcher. Activated when the bulk_model memory gate
# decides the monolithic y_mat would exceed the RAM budget.
#
# Chromosome is the natural unit for chunking because:
#   1. it bounds the chunk size to a known fraction (~5%-20% of the
#      genome for human autosomes),
#   2. it composes naturally with the canonical CHR/START sort gate
#      written by io_signal_save() - each chr-block is already contiguous
#      and pre-sorted on disk, so the lazy filter is a single linear
#      scan,
#   3. it's tech-agnostic: Illumina probes have a chromosome
#      annotation via the Bioconductor manifest; long-read positions
#      carry chromosome in the coord-encoded AREA string ("chr1_<pos>").
#
# Filtering strategy (tech-aware, no pivot schema change required):
#   Illumina    : `AREA IN (probes_in_chr)`  (lookup via
#                 probe_features data.frame, ~12 MB R)
#   WGBS/LONGREAD: `starts_with(AREA, 'chr<i>_')` - chromosome
#                 parsed lazily from AREA string prefix, no manifest
#                 lookup needed.
# Both are filters, not joins, so each chunk keeps the order of the rows.
#
# The cross-gene eBayes shrinkage is applied by the dispatcher AFTER
# `assoc_lmfit_concat()` glues the per-chr fits together. Doing eBayes
# globally on the concatenated fit is numerically identical to running
# it on a monolithic lmFit because:
#   - cov.coefficients = (X' X)^{-1} depends only on design (identical
#     across chunks);
#   - eBayes consumes sigma / coefficients / stdev.unscaled / df.residual
#     all of which are concatenated verbatim by `assoc_lmfit_concat()`.

#' Fit limma::lmFit one chromosome at a time on a lazy pivot
#'
#' @param pivot_lazy lazy table of the data engine (`tbl_lazy`) already filtered for
#'   `area_to_remove` and transformed by `io_data_lazy_prepare()`.
#'   First column MUST be `AREA` (probe / position identifier); the
#'   remaining columns are samples.
#' @param sample_cols_kept Character vector - sample column names that
#'   survived the IV / covariates complete-cases filter. Used to subset
#'   the pivot lazily before materialisation, same as the monolithic
#'   path.
#' @param design Numeric matrix - passed to `limma::lmFit()` for every
#'   chunk. Must be the same design across chunks (the helper
#'   `assoc_lmfit_concat()` asserts this).
#' @param engine Character - `"limma"` or `"voom"`. NOTE: voom chunked
#'   requires a global mean-variance trend, not implemented yet.
#'   Routing voom to this function emits a WARNING and falls back to
#'   monolithic (caller must ensure they don't hit this path).
#' @param key List with `MARKER`/`FIGURE`/`AREA`/`SUBAREA` - for log lines.
#' @param family_test Character - log identifier.
#' @param probe_features `data.frame` with columns `PROBE` and `CHR` -
#'   required for Illumina pivots (manifests the probe → chr lookup).
#'   Pass `NULL` for WGBS/LONGREAD where the AREA string is
#'   coord-encoded.
#' @param tech_is_longread Logical - TRUE for WGBS / LONGREAD, FALSE
#'   for Illumina. Decides the filter strategy (`IN` vs
#'   `starts_with`).
#'
#' @return The concatenated pre-eBayes `MArrayLM` fit object across
#'   all chromosomes, or NULL if every chunk failed.
#'
#' @keywords internal
#' @noRd
assoc_lmfit_chr_chunked_run <- function(pivot_lazy,
                                  sample_cols_kept,
                                  design,
                                  engine,
                                  key,
                                  family_test,
                                  probe_features = NULL,
                                  tech_is_longread = FALSE) {

  if (engine == "voom") {
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
              " assoc_lmfit_chr_chunked_run: voom chunking requires a global ",
              "mean-variance trend pass (not implemented yet). ",
              "Falling back to monolithic - caller must ensure the y_mat ",
              "fits within budget.")
    return(assoc_lmfit_monolithic_run(pivot_lazy, sample_cols_kept, design,
                                  engine, key, family_test))
  }

  # ---- enumerate chromosomes -----------------------------------------
  if (tech_is_longread) {
    # AREA is coord-encoded like "chr1_12345_12346". Extract CHR in the
    # engine, so only the distinct chromosomes reach R.
    chrs <- as.character(dplyr::pull(dplyr::collect(dplyr::distinct(
      dplyr::transmute(pivot_lazy, CHR = dbplyr::sql("split_part(AREA, '_', 1)"))
    )), "CHR"))
    # Sort canonical: numeric chrs first, then X/Y/M.
    chr_key <- function(ch) {
      cl <- sub("^chr", "", ch)
      n  <- suppressWarnings(as.integer(cl))
      ifelse(!is.na(n), n,
             ifelse(cl == "X", 23L,
                    ifelse(cl == "Y", 24L,
                           ifelse(cl %in% c("M", "MT"), 25L, 99L))))
    }
    chrs <- chrs[order(chr_key(chrs))]
  } else {
    if (is.null(probe_features) ||
        !all(c("PROBE", "CHR") %in% colnames(probe_features))) {
      stop("assoc_lmfit_chr_chunked_run: Illumina path needs `probe_features` ",
           "with columns PROBE and CHR.",
           call. = FALSE)
    }
    probes_by_chr <- split(as.character(probe_features$PROBE),
                            as.character(probe_features$CHR))
    chrs <- names(probes_by_chr)
  }

  core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
            " assoc_lmfit_chr_chunked_run [", key$MARKER, "/", key$FIGURE, "/",
            key$AREA, "/", key$SUBAREA, "] engine=", engine,
            " chunks=", length(chrs), " (tech_is_longread=",
            tech_is_longread, ").")

  # ---- per-chr loop --------------------------------------------------
  connection <- dbplyr::remote_con(pivot_lazy)
  fit_list <- vector("list", length(chrs))
  for (i in seq_along(chrs)) {
    ch <- chrs[i]
    t0 <- Sys.time()
    pivot_chunk <- if (tech_is_longread) {
      chr_prefix <- DBI::dbQuoteString(connection, paste0(ch, "_"))
      dplyr::filter(pivot_lazy, dbplyr::sql(sprintf("starts_with(AREA, %s)", chr_prefix)))
    } else {
      probes_chr <- probes_by_chr[[ch]]
      if (length(probes_chr) == 0L) next
      dplyr::filter(pivot_lazy, .data$AREA %in% !!probes_chr)
    }
    fit_list[[i]] <- assoc_lmfit_monolithic_run(pivot_chunk, sample_cols_kept,
                                            design, engine, key, family_test)
    elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    n_rows  <- if (!is.null(fit_list[[i]]))
      nrow(fit_list[[i]]$coefficients) else 0L
    core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"),
              " assoc_lmfit_chr_chunked_run chunk ", ch, " (",
              i, "/", length(chrs), ") rows=", n_rows,
              " elapsed=", round(elapsed, 1), "s")
  }

  # ---- concat ---------------------------------------------------------
  fit <- assoc_lmfit_concat(fit_list)
  if (is.null(fit)) {
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
              " assoc_lmfit_chr_chunked_run: every chunk produced an empty fit ",
              "for [", key$MARKER, "/", key$FIGURE, "/", key$AREA, "/",
              key$SUBAREA, "].")
    return(NULL)
  }
  core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
            " assoc_lmfit_chr_chunked_run [", key$MARKER, "/", key$FIGURE, "/",
            key$AREA, "/", key$SUBAREA, "] concat done, total rows=",
            nrow(fit$coefficients))
  fit
}

# 2026-06-09: monolithic lmFit path for the batch-lazy
# dispatcher. Extracted from `apply_stat_model_batch_lazy.R` so the
# dispatcher can pick this path or the chunked-per-chr variant based on
# the memory gate decision.
#
# Memory profile (the reason the gate gates this function):
#   y_mat        ≈ n_probes × n_samples × 8 B   (single biggest alloc)
#   lmFit work   ≈ 1.5 × y_mat                  (per-gene residuals)
#   fit object   ≈ n_probes × n_coef × 8 × 6 B  (after eBayes)
#
# Returns the pre-eBayes MArrayLM. The caller (dispatcher) is
# responsible for running `limma::eBayes()` globally so this function
# composes with the chunked path without behavioural divergence.

#' Run a single monolithic lmFit (optionally with voom) on a lazy pivot
#'
#' @param pivot_lazy lazy table of the data engine (`tbl_lazy`) already filtered for
#'   `area_to_remove` and transformed by `io_data_lazy_prepare()`.
#'   First column MUST be `AREA` (probe / position identifier); the
#'   remaining columns are samples.
#' @param sample_cols_kept Character vector - sample column names that
#'   survived the IV / covariates complete-cases filter. Used to subset
#'   the pivot lazily before materialisation.
#' @param design Numeric matrix - the design passed to `limma::lmFit()`.
#' @param engine Character - `"limma"` or `"voom"`. Selects whether to
#'   run `limma::voom()` first.
#' @param key List with `MARKER`/`FIGURE`/`AREA`/`SUBAREA` - for log lines.
#' @param family_test Character - the inference_detail family identifier
#'   (`"limma_2"`, `"voom_2"`, ...). Passed through to log lines.
#'
#' @return The pre-eBayes `MArrayLM` fit object, or NULL on failure
#'   (NULL is silently propagated by the dispatcher).
#'
#' @keywords internal
#' @noRd
assoc_lmfit_monolithic_run <- function(pivot_lazy,
                                   sample_cols_kept,
                                   design,
                                   engine,
                                   key,
                                   family_test) {

  # Subset the lazy pivot to the kept sample columns (+ AREA) before
  # materialising. With monolithic + lazy + already-filtered rows, this
  # is the canonical place to allocate y_mat.
  pivot_lazy <- dplyr::select(pivot_lazy, dplyr::all_of(c("AREA", sample_cols_kept)))
  pivot_df   <- as.data.frame(dplyr::collect(pivot_lazy))
  n_genes    <- nrow(pivot_df)
  if (n_genes == 0L) {
    core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
              " assoc_lmfit_monolithic_run: empty pivot after filter [",
              key$MARKER, "/", key$FIGURE, "/", key$AREA, "/",
              key$SUBAREA, "].")
    return(NULL)
  }

  gene_names <- as.character(pivot_df$AREA)
  sample_cols <- setdiff(colnames(pivot_df), "AREA")

  # Filled column by column, each column dropped from the frame once
  # copied, so the frame and the matrix are not both whole in memory.
  y_mat <- matrix(NA_real_, nrow = n_genes, ncol = length(sample_cols),
                   dimnames = list(gene_names, sample_cols))
  for (i in seq_along(sample_cols)) {
    y_mat[, i] <- as.numeric(pivot_df[[sample_cols[i]]])
    pivot_df[[sample_cols[i]]] <- NULL
  }
  rm(pivot_df)
  gc(verbose = FALSE)
  y_mat <- assoc_data_empty_cell_fill(y_mat, key$MARKER)

  core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"),
            " assoc_lmfit_monolithic_run [", key$MARKER, "/", key$FIGURE, "/",
            key$AREA, "/", key$SUBAREA, "] y_mat=", n_genes, "x",
            ncol(y_mat), " engine=", engine)

  fit <- if (engine == "voom") {
    voom_obj <- tryCatch(limma::voom(y_mat, design),
                          error = function(e) {
                            core_log_event_write("ERROR: ",
                                      format(Sys.time(), "%a %b %d %X %Y"),
                                      " assoc_lmfit_monolithic_run voom failed: ",
                                      conditionMessage(e))
                            NULL
                          })
    if (is.null(voom_obj)) return(NULL)
    f <- limma::lmFit(voom_obj, design)
    rm(voom_obj); gc(verbose = FALSE)
    f
  } else {
    tryCatch(limma::lmFit(y_mat, design),
              error = function(e) {
                core_log_event_write("ERROR: ",
                          format(Sys.time(), "%a %b %d %X %Y"),
                          " assoc_lmfit_monolithic_run lmFit failed: ",
                          conditionMessage(e))
                NULL
              })
  }
  rm(y_mat); gc(verbose = FALSE)
  fit
}

# 2026-06-09: concatenate a list of `limma::MArrayLM` objects
# produced by chunked-per-chr lmFit calls into a single MArrayLM ready
# for a global `limma::eBayes()` call.
#
# Cross-gene eBayes shrinkage requires ALL sigma / coefficients /
# stdev.unscaled values together. If each chunk runs its own eBayes,
# every chunk uses a different prior variance and the moderation is
# inconsistent across the dataset. The right architectural answer is
# therefore: chunked lmFit + GLOBAL eBayes on the concatenated fit.
#
# This helper makes the concatenation safe by:
#   1. Concatenating per-row fields (coefficients, sigma, Amean,
#      stdev.unscaled, df.residual, weights if present) along the row
#      axis - same column / list semantics as a monolithic lmFit.
#   2. Carrying forward design-side fields (cov.coefficients, design,
#      pivot, qr, rank, method, call) from the first chunk, asserting
#      they are equal across chunks. Same design matrix produces the
#      same QR decomposition every time.
#   3. Setting rownames on the combined object so downstream consumers
#      (eBayes, topTable) see a coherent probe index.

#' Concatenate per-chr limma fits into a single MArrayLM
#'
#' @param fit_list A non-empty list of `limma::MArrayLM` objects, all
#'   produced from the SAME design matrix on disjoint row subsets.
#'
#' @return A `limma::MArrayLM` whose row dimension is the sum of input
#'   row dimensions and whose design-side fields are inherited from the
#'   first chunk. The returned object is safe to feed to
#'   `limma::eBayes()` for global variance moderation.
#'
#' @keywords internal
#' @noRd
assoc_lmfit_concat <- function(fit_list) {
  if (!is.list(fit_list) || length(fit_list) == 0L) {
    stop("assoc_lmfit_concat: fit_list must be a non-empty list.",
         call. = FALSE)
  }
  # Drop NULL entries (chunks that produced no rows after filtering).
  fit_list <- fit_list[!vapply(fit_list, is.null, logical(1))]
  if (length(fit_list) == 0L) return(NULL)
  if (length(fit_list) == 1L) return(fit_list[[1]])

  fit_first <- fit_list[[1]]
  if (!inherits(fit_first, "MArrayLM")) {
    stop("assoc_lmfit_concat: every element must inherit from MArrayLM.",
         call. = FALSE)
  }

  # ---- design-side fields: assert equal, take from first chunk -----
  # These are functions of the design matrix only - must match across
  # chunks. Comparing $design is sufficient because the rest derive
  # from it.
  for (i in seq.int(2L, length(fit_list))) {
    f <- fit_list[[i]]
    if (!isTRUE(all.equal(f$design, fit_first$design,
                            check.attributes = FALSE,
                            tolerance        = 1e-10))) {
      stop("assoc_lmfit_concat: chunk ", i,
           " was fitted with a different design matrix - refusing to ",
           "concatenate (would corrupt cov.coefficients and stdev.unscaled).",
           call. = FALSE)
    }
  }

  # ---- per-gene fields: rbind / c() along the row axis --------------
  out <- fit_first

  # Helper: pick `f[[field]]` across chunks and rbind / c() them.
  .rbind_field <- function(field) {
    pieces <- lapply(fit_list, function(f) f[[field]])
    if (is.null(pieces[[1]])) return(NULL)
    if (is.matrix(pieces[[1]])) do.call(rbind, pieces) else unlist(pieces, use.names = TRUE)
  }

  per_gene_matrix <- c("coefficients", "stdev.unscaled", "t", "p.value",
                       "lods", "weights")
  per_gene_vector <- c("sigma", "Amean", "df.residual", "s2.post", "F",
                       "F.p.value")

  for (f in per_gene_matrix) {
    if (!is.null(fit_first[[f]])) out[[f]] <- .rbind_field(f)
  }
  for (f in per_gene_vector) {
    if (!is.null(fit_first[[f]])) out[[f]] <- .rbind_field(f)
  }

  # Names: rownames of the row-axis fields.
  all_names <- unlist(lapply(fit_list, function(f) rownames(f$coefficients)),
                      use.names = FALSE)
  if (!is.null(all_names)) {
    if (is.matrix(out$coefficients)) rownames(out$coefficients) <- all_names
    if (is.matrix(out$stdev.unscaled)) rownames(out$stdev.unscaled) <- all_names
    if (!is.null(out$sigma))         names(out$sigma) <- all_names
    if (!is.null(out$Amean))         names(out$Amean) <- all_names
  }

  out
}
