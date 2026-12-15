#' sem_mutation_get
#'
#' @param values values of methylation - data.frame with columns CHR, START, END
#'   and a fourth numeric VALUE column.
#' @param figure figure to get Mutations of HYPO or HYPER methylation
#' @param thresholds threshold to use for comparison - data.frame with columns
#'   CHR, START, END, signal_inferior_thresholds, signal_superior_thresholds.
#' @param sampleName name of the sample
#'
#' @return mutations data.frame with columns CHR, START, END, MUTATIONS (0/1).
#'   Only positions present in BOTH values and thresholds are returned
#'   (inner join on CHR, START, END via sem_threshold_value_join).
#'
sem_mutation_get <- function(values, figure, thresholds, sampleName) {

  # Polars inner join on (CHR, START, END).
  # Coverage banner is emitted once per batch by sem_population_analyze() before
  # the per-sample loop - not repeated here to avoid log noise.
  joined <- sem_threshold_value_join(values, thresholds)

  core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"),
    " [sem_mutation_get] sample=", sampleName, " figure=", figure,
    " covered=", nrow(joined), "/", nrow(values))

  # ── Empty-result guard ──────────────────────────────────────────────────────
  if (nrow(joined) == 0L) {
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
      " [sem_mutation_get] No overlapping positions - returning empty result",
      " for sample=", sampleName)
    return(data.frame(CHR = character(), START = integer(),
                      END = integer(),   MUTATIONS = integer(),
                      stringsAsFactors = FALSE))
  }

  # ── Mutation call ────────────────────────────────────────────────────────────
  if (figure == "HYPO") {
    mutation <- as.numeric(joined$VALUE < joined$signal_inferior_thresholds)
  } else {
    mutation <- as.numeric(joined$VALUE > joined$signal_superior_thresholds)
  }

  mutation_annotated_sorted <- anno_chr_start_sort(data.frame(
    CHR       = joined$CHR,
    START     = joined$START,
    END       = joined$END,
    MUTATIONS = mutation,
    stringsAsFactors = FALSE
  ))

  return(mutation_annotated_sorted)
}

# LESIONS clustering by GENOMIC distance (bp) rather than matrix
# distance (probe count). The legacy sliding_window_size parameter is gone;
# the only knob is now LESIONS_BP, registered in core_env_init() and exposed via
# semseeker(LESIONS_BP = ...).
#
# Semantics of LESIONS_BP: maximum bp distance for two probes to be in the
# same enrichment window. For probe i, ENRICHMENT[i] = sum(MUTATIONS[j]) over
# j with |START[j] - START[i]| <= LESIONS_BP. This makes the LESIONS callset
# comparable across array densities (450K / EPIC / EPICv2) and consistent
# with biology defined in bp (CpG islands ~500-2000bp, DMRs, enhancers).

#' @importFrom dplyr %>%
#' @importFrom rlang .data
sem_lesion_get <- function(grouping_column, mutation_annotated_sorted)
{

  ssEnv <- core_env_get()

  if( is.null(mutation_annotated_sorted))
    return (mutation_annotated_sorted)

  if(nrow(mutation_annotated_sorted) == 0)
    return (mutation_annotated_sorted)

  mutationAnnotatedSortedLocal <- mutation_annotated_sorted

  summed <- stats::aggregate(mutationAnnotatedSortedLocal$MUTATIONS, by = list(mutationAnnotatedSortedLocal[,grouping_column]), FUN = sum)
  colnames(summed) <- c(grouping_column,"MUTATIONS_COUNT")
  counted <- stats::aggregate(mutationAnnotatedSortedLocal$MUTATIONS, by = list(mutationAnnotatedSortedLocal[,grouping_column]), FUN = length)
  colnames(counted) <- c(grouping_column,"PROBES_COUNT")
  mutationAnnotatedSortedLocal <- merge(mutationAnnotatedSortedLocal,summed, by = grouping_column)
  mutationAnnotatedSortedLocal <- merge(mutationAnnotatedSortedLocal,counted, by = grouping_column)
  rm(counted)
  rm(summed)

  lesions_bp <- as.integer(ssEnv$LESIONS_BP)
  if (is.na(lesions_bp) || lesions_bp < 0L)
    stop("LESIONS_BP must be a non-negative integer (bp distance), got: ",
         ssEnv$LESIONS_BP)

  # Per-row enrichment / window-size / window-span within a single grouping
  # unit. start, mutations: numeric vectors of equal length (one row per
  # probe). Returns a list with 3 vectors of the same length:
  #   enrichment[i]  = sum(mutations[j]) for j with |start[j]-start[i]|<=lesions_bp
  #   window_size[i] = count of probes within the bp window centered on i
  #   span[i]        = max(start[j]) - min(start[j]) over those j
  # O(N log N) via order + findInterval + cumsum on the SORTED vector.
  .bp_window_stats <- function(start, mutations, lesions_bp) {
    n <- length(start)
    if (n == 0L)
      return(list(enrichment = numeric(0), window_size = integer(0),
                  span = numeric(0)))
    o <- order(start)
    s <- start[o]
    m <- mutations[o]
    # findInterval(x, vec) returns max j s.t. vec[j] <= x (left-continuous).
    # left  = first j with s[j] >= s[i] - lesions_bp
    # right = last  j with s[j] <= s[i] + lesions_bp
    left  <- findInterval(s - lesions_bp - 0.5, s) + 1L
    right <- findInterval(s + lesions_bp,        s)
    cs    <- c(0, cumsum(m))
    enr_s <- cs[right + 1L] - cs[left]
    ws_s  <- right - left + 1L
    span_s <- s[right] - s[left]
    enr  <- numeric(n); ws <- integer(n); sp <- numeric(n)
    enr[o] <- enr_s; ws[o] <- ws_s; sp[o] <- span_s
    list(enrichment = enr, window_size = ws, span = sp)
  }

  # Vectorise per grouping unit. We process each gene/chr group independently;
  # within a group the window calculation is O(N log N).
  idx_by_grp <- split(seq_len(nrow(mutationAnnotatedSortedLocal)),
                      mutationAnnotatedSortedLocal[[grouping_column]])
  enrichment     <- numeric(nrow(mutationAnnotatedSortedLocal))
  window_size    <- integer(nrow(mutationAnnotatedSortedLocal))
  basepair_count <- numeric(nrow(mutationAnnotatedSortedLocal))
  for (idx in idx_by_grp) {
    if (length(idx) == 0L) next
    st  <- mutationAnnotatedSortedLocal$START[idx]
    mu  <- mutationAnnotatedSortedLocal$MUTATIONS[idx]
    stats_grp <- .bp_window_stats(st, mu, lesions_bp)
    enrichment[idx]     <- stats_grp$enrichment
    window_size[idx]    <- stats_grp$window_size
    basepair_count[idx] <- stats_grp$span
  }
  mutationAnnotatedSortedLocal$ENRICHMENT     <- enrichment
  mutationAnnotatedSortedLocal$WINDOW_SIZE    <- window_size
  mutationAnnotatedSortedLocal$BASEPAIR_COUNT <- basepair_count

  mutationAnnotatedSortedLocal$ENRICHMENT[is.na(mutationAnnotatedSortedLocal$ENRICHMENT)] <- 0

  # H0: ENRICHMENT ~ Binomial(WINDOW_SIZE, p0)
  # WINDOW_SIZE is the row-specific count of probes in the bp window (replaces
  # the legacy constant size = sliding_window_size). p0 is the empirical
  # background mutation rate of the grouping unit.
  # p-value = P(X >= ENRICHMENT) = pbinom(ENRICHMENT - 1, size, p0, lower.tail = FALSE)
  p0 <- mutationAnnotatedSortedLocal$MUTATIONS_COUNT / mutationAnnotatedSortedLocal$PROBES_COUNT

  lesionpValue <- stats::pbinom(
    mutationAnnotatedSortedLocal$ENRICHMENT - 1L,
    size       = as.integer(mutationAnnotatedSortedLocal$WINDOW_SIZE),
    prob       = p0,
    lower.tail = FALSE
  )

  lesionpValue[is.nan(lesionpValue)] <- 1
  lesionpValue[is.na(lesionpValue)]  <- 1

  tt <- data.frame(mutationAnnotatedSortedLocal, lesionpValue)

  # Bonferroni weighted by log10(BASEPAIR_COUNT + 9). The "+9" floor keeps
  # log10 >= 1 even when the window-span collapses to 0 (singleton-window
  # rows, e.g. LESIONS_BP=0 or isolated probes with no neighbours within the
  # bp threshold), preserving the spirit of the legacy weighting where the
  # divisor never reached zero on a non-trivial window.
  # The same correction as sem_lesion_bulk_get(): the number of probes times
  # log10 of the nominal window, 2 * LESIONS_BP. It used to be log10 of the span
  # the probes of each window actually cover, which is a lighter correction on a
  # sparse array and made this path call a few lesions the bulk path did not.
  # Which of the two the method should use is an open question; until it is
  # settled the two engines apply the same one.
  lesionWeighted <- (tt$lesionpValue) < (as.numeric(ssEnv$bonferroni_threshold) / (length(tt$PROBES_COUNT) * log10(2 * lesions_bp)))
  rm(tt)

  lesionWeighted <- data.frame(as.data.frame(mutationAnnotatedSortedLocal), "LESIONS" = lesionWeighted)

  lesionWeighted <- anno_chr_start_sort(lesionWeighted)
  lesionWeighted <- subset(lesionWeighted, lesionWeighted$LESIONS == TRUE)[, c("CHR", "START", "END")]

  core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"), " Got lesions for sample !")
  return(lesionWeighted)

}

#' sem_lesion_bulk_get - multi-sample bp-window LESIONS computation
#'
#' Versione **multi-sample (bulk)** di sem_lesion_get, usata dal path
#' `sem_population_bulk_analyze()` per processare N sample in parallelo via
#' data engine + R-side matrix ops. La versione single-sample (per il path legacy
#' `sem_population_analyze()` per-sample loop) e' in `R/lesions_get.R`. Pattern:
#' `<funzione_single_sample>` + `<funzione_single_sample>_bulk` come
#' altri sites del package (io_signal_save, sem_deltax_get).
#'
#' Usa una **physical window in bp** centrata su ogni position p, con radius
#' `LESIONS_BP` letto da ssEnv (default 5000 bp).
#' Per ogni probe i su chr c, considera le sonde j con
#'   |START[j] - START[i]| <= LESIONS_BP   AND   CHR[j] == CHR[i]
#' Per ogni sample s, ENRICHMENT[i,s] = sum_{j in window} MUTATIONS[j,s];
#' size del binomial test = WINDOW_SIZE[i] (variabile per riga).
#'
#' Conseguenza biologica:
#' - Regioni dense (CpG island, ~50bp/sonda): la window contiene molte sonde
#'   (es. 100-200 in 5 kbp) -> binomial test sensibile a cluster locali
#' - Regioni sparse intergeniche: la window contiene poche sonde (es. 2-5 in
#'   5 kbp) -> binomial test richiede ENRICHMENT proporzionalmente piu' alto
#'   per essere significativo
#' - **Il concetto "aggregati mono-direzionali localizzati" diventa rigoroso**:
#'   il radius e' fisico, non logico.
#'
#' @param mut_df data.frame con colonne CHR, START, END + colonne sample
#'   contenenti i flag MUTATIONS (0/1). Devono essere ordinati per (CHR, START).
#' @param sample_cols vector di character: nomi delle colonne sample in mut_df.
#' @param LESIONS_BP integer: radius della finestra in bp. Default NULL -> letto
#'   da ssEnv$LESIONS_BP. Fallback finale 5000L se ssEnv vuoto.
#' @param bonf_threshold numeric: soglia Bonferroni base (default 0.05).
#'
#' @return matrice integer di 0/1, n_rows x length(sample_cols), con LESIONS
#'   per ogni (probe, sample).
#'
#' @keywords internal
#' @noRd
sem_lesion_bulk_get <- function(mut_df, sample_cols,
                             LESIONS_BP = NULL,
                             bonf_threshold = 0.05) {

  if (!all(c("CHR", "START") %in% colnames(mut_df))) {
    stop("[sem_lesion_bulk_get] mut_df must contain CHR + START columns")
  }
  if (length(sample_cols) == 0L) return(matrix(0L, nrow = nrow(mut_df), ncol = 0L))

  if (is.null(LESIONS_BP)) {
    ssEnv <- tryCatch(core_env_get(), error = function(e) NULL)
    LESIONS_BP <- if (!is.null(ssEnv) && !is.null(ssEnv$LESIONS_BP))
      as.integer(ssEnv$LESIONS_BP) else 5000L
  }
  window_bp <- as.numeric(LESIONS_BP)
  if (is.na(window_bp) || window_bp < 0)
    stop("[sem_lesion_bulk_get] LESIONS_BP must be >= 0 (bp), got: ", LESIONS_BP)

  # ----- Step 1: precompute window boundaries (left_idx, right_idx) per row -----
  # Per ogni riga i, trovare il range [j_left, j_right] tale che:
  #   mut_df$CHR[j] == mut_df$CHR[i]
  #   mut_df$START[i] - window_bp <= mut_df$START[j] <= mut_df$START[i] + window_bp
  # Implementazione: two-pointer per chr-block.
  chr <- as.character(mut_df$CHR)
  pos <- as.integer(mut_df$START)
  n   <- nrow(mut_df)

  left_idx  <- integer(n)
  right_idx <- integer(n)

  # Process by chromosome block (run-length)
  rle_chr <- rle(chr)
  ends   <- cumsum(rle_chr$lengths)
  starts <- c(1L, head(ends, -1L) + 1L)

  for (blk in seq_along(rle_chr$values)) {
    bs <- starts[blk]; be <- ends[blk]
    block_pos <- pos[bs:be]
    # Two-pointer sweep within sorted block
    j_left <- 1L; j_right <- 1L
    n_block <- length(block_pos)
    for (i in seq_len(n_block)) {
      lo <- block_pos[i] - window_bp
      hi <- block_pos[i] + window_bp
      while (j_left <= n_block && block_pos[j_left] < lo) j_left <- j_left + 1L
      while (j_right <= n_block && block_pos[j_right] <= hi) j_right <- j_right + 1L
      left_idx[bs + i - 1L]  <- bs + j_left - 1L
      right_idx[bs + i - 1L] <- bs + j_right - 2L  # j_right pointed PAST last in-range
    }
  }

  # window_size_per_row = numero sonde nella finestra (varia per riga)
  window_size <- right_idx - left_idx + 1L

  # Bonferroni-weighted threshold: la finestra fisica ha larghezza definita
  # dal parametro semseeker(LESIONS_BP), quindi il peso log10(2*W) e'
  # **configurabile via parametro ma costante per la run**. Funzione monotona
  # di LESIONS_BP: aumentando il radius -> Bonferroni piu' permissivo (cluster
  # piu' larghi sono ammissibili). Riducendo -> piu' stringente (cluster solo
  # compatti).
  log_bp_window <- log10(2 * window_bp)
  n_probes <- n
  bonf_per_row <- bonf_threshold / (n_probes * log_bp_window)

  # ----- Step 2: ENRICHMENT + binomial test per sample (column-wise) -----
  les_mat <- matrix(0L, nrow = n, ncol = length(sample_cols))
  colnames(les_mat) <- sample_cols

  # Per ogni sample column: rolling sum via cumsum vectorized
  for (s_idx in seq_along(sample_cols)) {
    s <- sample_cols[s_idx]
    mut_s <- as.integer(mut_df[[s]])

    # ENRICHMENT_i = sum(mut_s[left_idx[i] : right_idx[i]])
    # Vettorizzato via cumsum: enrichment_i = cum[right_idx[i]] - cum[left_idx[i] - 1]
    cum <- cumsum(mut_s)
    cum_zero <- c(0L, cum)  # cum_zero[k+1] == cum[k]
    enrichment <- cum_zero[right_idx + 1L] - cum_zero[left_idx]

    # p0 per-CHR: rate di outlier in ciascun cromosoma
    p0_per_chr_block <- numeric(n)
    for (blk in seq_along(rle_chr$values)) {
      bs <- starts[blk]; be <- ends[blk]
      m_block <- sum(mut_s[bs:be])
      n_block <- be - bs + 1L
      p0_block <- if (m_block <= 0 || m_block >= n_block) NA_real_ else m_block / n_block
      p0_per_chr_block[bs:be] <- p0_block
    }

    # Binomial test: P(X >= ENRICHMENT | size = window_size_per_row, prob = p0_per_chr)
    valid <- !is.na(p0_per_chr_block) & p0_per_chr_block > 0 & p0_per_chr_block < 1 &
             window_size > 0L
    pvals <- rep(1, n)
    if (any(valid)) {
      pvals[valid] <- stats::pbinom(enrichment[valid] - 1L,
                                    size = window_size[valid],
                                    prob = p0_per_chr_block[valid],
                                    lower.tail = FALSE)
      pvals[is.na(pvals) | is.nan(pvals)] <- 1
    }
    les_mat[, s_idx] <- as.integer(pvals < bonf_per_row)
  }

  les_mat
}

# ---------------------------------------------------------------------------
# sem_deltax_get() - derived markers computed column by column on the pivots
#
# Written 2026-06-01 to replace an R-loop implementation, which was kept alongside it
# for reference and A/B testing and removed on 2026-10-02 once nothing had called it
# for four months. It is in the git history if the comparison is ever wanted again.
#
# Builds the derived pivot tables (DELTAQ, DELTARQ, DELTAP, DELTARP) from the
# corresponding source pivots (DELTAS or DELTAR) in the data engine, without
# bringing the pivots into R (the quantile breaks excepted, see below).
#
# Invariants (confirmed with user 2026-06-01):
#   - breaks GLOBAL on the union of HYPER+HYPO sample values (not per-figure)
#   - zero == missing (excluded from stats, returned NA in the output)
#   - right=TRUE intervals (a, b] - the polars cut default and the R cut
#     default, kept when the engine moved to DuckDB
#   - skip per-sample bedgraph dumps for derived markers (the removed R-loop
#     implementation wrote 4013 single bedgraphs per derived marker x figure - the
#     ~9 min wall-clock bottleneck on ewas_data_hub)
#
# Implementation notes:
#   - For markers ending in 'P' (DELTAP, DELTARP): the bin edges are
#     equal-width on [global_min, global_max]. Only the per-column min/max
#     are pulled out - O(N_samples) RAM, streaming-friendly. No unpivot.
#   - For markers ending in 'Q' (DELTAQ, DELTARQ): quantile bin edges need
#     the full value distribution; the two source pivots are collected and
#     the quantiles computed by R's `quantile`, as before the move to DuckDB,
#     so the breaks do not depend on the engine.
#   - The cut is one CASE per sample column, inside a single COPY.
# ---------------------------------------------------------------------------

#' Compute derived markers (DELTAQ/DELTARQ/DELTAP/DELTARP) direct from
#' source pivots, one SQL expression per sample column.
#'
#' @param markers Optional character vector to restrict which derived markers
#'   to materialise. Default \code{NULL} = all eligible markers from
#'   \code{ssEnv$keys_markers_figures}.
#'
#' @return Invisible \code{NULL}. Side effect: writes
#'   \code{<MARKER>_HYPER_POSITION_WHOLE_HG19.parquet} and
#'   \code{<MARKER>_HYPO_POSITION_WHOLE_HG19.parquet} for each eligible
#'   marker. Per-sample bedgraph files are NOT written.
#'
#' @keywords internal
#' @noRd
sem_deltax_get <- function(markers = NULL) {

  ssEnv <- core_env_get()
  keys  <- ssEnv$keys_markers_figures
  keys  <- keys[, !(colnames(keys) %in% c("FIGURE", "COMBINED")), drop = FALSE]
  keys  <- unique(keys)
  keys  <- keys[which(!is.na(keys$SOURCE) & !is.na(keys$Q) & keys$Q != 1), , drop = FALSE]
  if (!is.null(markers)) keys <- keys[which(keys$MARKER %in% markers), , drop = FALSE]
  if (nrow(keys) == 0L) return(invisible())

  area    <- "POSITION"
  subarea <- "WHOLE"

  connection <- io_engine_connection_get()
  # Paths and sample ids are free text and enter the SQL quoted. path: a file
  # path; name: a column name.
  quote_text <- function(path) DBI::dbQuoteString(connection, path)
  quote_name <- function(name) as.character(DBI::dbQuoteIdentifier(connection, name))
  # Zero means "no deviation" and is excluded from the breaks and from the
  # output, as `vec[vec == 0] <- NA` did in the R-loop version. column_sql:
  # a quoted column name.
  zero_to_null <- function(column_sql) sprintf("CASE WHEN %1$s = 0 THEN NULL ELSE %1$s END", column_sql)
  # The sample columns of a source pivot. path: the parquet file.
  sample_columns <- function(path)
    setdiff(DBI::dbGetQuery(connection, sprintf("DESCRIBE SELECT * FROM read_parquet(%s)", quote_text(path)))$column_name,
            c("CHR", "START", "END"))

  # Smallest and largest non-zero value over all the sample columns of a
  # pivot, as two scalars: only one row of aggregates enters R.
  # path: the parquet file; cols: its sample columns.
  col_minmax <- function(path, cols) {
    quoted <- vapply(cols, quote_name, character(1))
    aggregates <- c(sprintf("min(%s)", zero_to_null(quoted)), sprintf("max(%s)", zero_to_null(quoted)))
    extremes <- as.numeric(DBI::dbGetQuery(connection, sprintf("SELECT %s FROM read_parquet(%s)",
                                                               paste(aggregates, collapse = ", "), quote_text(path)))[1, ])
    list(
      min = suppressWarnings(min(extremes[seq_along(cols)], na.rm = TRUE)),
      max = suppressWarnings(max(extremes[length(cols) + seq_along(cols)], na.rm = TRUE))
    )
  }

  for (k in seq_len(nrow(keys))) {

    key   <- keys[k, ]
    src   <- as.character(key$SOURCE)
    mar   <- as.character(key$MARKER)
    Q_val <- as.integer(key$Q)

    dest_h <- io_file_name_pivot_parquet_compose(mar, "HYPER", area, subarea)
    dest_o <- io_file_name_pivot_parquet_compose(mar, "HYPO",  area, subarea)
    src_h  <- io_file_name_pivot_parquet_compose(src, "HYPER", area, subarea)
    src_o  <- io_file_name_pivot_parquet_compose(src, "HYPO",  area, subarea)

    if (file.exists(dest_h) && file.exists(dest_o)) {
      core_log_event_write("INFO: ", Sys.time(),
                " [deltaX_get] skip ", mar, " (both pivots already exist)")
      next
    }
    if (!file.exists(src_h) || !file.exists(src_o)) {
      core_log_event_write("WARNING: ", Sys.time(),
                " [deltaX_get] source pivot(s) missing for marker=", mar)
      next
    }

    t_start <- Sys.time()
    core_log_event_write("INFO: ", t_start,
              " [deltaX_get] computing ", mar,
              " (Q=", Q_val, ", suffix=",
              if (endsWith(mar, "P")) "P/equal-width" else "Q/quantile",
              ") direct from ", src, " pivots")

    cols_h <- sample_columns(src_h)
    cols_o <- sample_columns(src_o)

    # ---------------------------------------------------------------------
    # Compute global breaks on HYPER + HYPO (0 → null).
    # ---------------------------------------------------------------------
    if (endsWith(mar, "P")) {
      # Equal-width: O(N_samples) RAM.
      mm_h <- col_minmax(src_h, cols_h)
      mm_o <- col_minmax(src_o, cols_o)
      mn <- min(mm_h$min, mm_o$min, na.rm = TRUE)
      mx <- max(mm_h$max, mm_o$max, na.rm = TRUE)
      if (!is.finite(mn) || !is.finite(mx) || mn == mx) {
        core_log_event_write("WARNING: ", Sys.time(),
                  " [deltaX_get] degenerate range for ", mar,
                  ": min=", mn, " max=", mx, " - skip")
        next
      }
      breaks_full <- seq(mn, mx, length.out = Q_val + 1L)

    } else if (endsWith(mar, "Q")) {
      # Quantile: need the full distribution. Collect both DataFrames and
      # flatten - costly in RAM (~ N_samples × N_probes × 8 bytes per
      # source figure) but exact.
      probs <- seq(0, 1, length.out = Q_val + 1L)
      read_values <- function(path, cols)
        # path: a source pivot; cols: its sample columns, read whole
        DBI::dbGetQuery(connection, sprintf("SELECT %s FROM read_parquet(%s)",
                                            paste(vapply(cols, quote_name, character(1)), collapse = ", "), quote_text(path)))
      df_h  <- read_values(src_h, cols_h)
      df_o  <- read_values(src_o, cols_o)
      vals  <- c(unlist(df_h, use.names = FALSE),
                 unlist(df_o, use.names = FALSE))
      rm(df_h, df_o); gc(verbose = FALSE)
      vals[vals == 0] <- NA_real_
      breaks_full <- unique(stats::quantile(vals, probs = probs, na.rm = TRUE))
      rm(vals); gc(verbose = FALSE)

    } else {
      core_log_event_write("WARNING: ", Sys.time(),
                " [deltaX_get] marker ", mar,
                " doesn't end in P or Q - skipping")
      next
    }

    core_log_event_write("INFO: ", Sys.time(),
              " [deltaX_get] ", mar,
              " breaks=[", paste(signif(breaks_full, 4), collapse = ", "), "]")

    # Inner breakpoints: the cut compares with the points between the bins, not the endpoints.
    inner_breaks <- breaks_full[-c(1L, length(breaks_full))]
    if (length(inner_breaks) == 0L) {
      core_log_event_write("WARNING: ", Sys.time(),
                " [deltaX_get] no inner breakpoints for ", mar,
                " - skip")
      next
    }

    # ---------------------------------------------------------------------
    # Apply the cut: 0 and NULL give NULL; otherwise the label is 1 plus the
    # number of inner breaks the value exceeds, which makes the intervals
    # (a, b] as in polars' cut and R's cut. The breaks enter the SQL as text
    # cast to DOUBLE with 17 significant digits, so each is the same double
    # R computed.
    # ---------------------------------------------------------------------
    break_sql <- sprintf("CAST('%s' AS DOUBLE)", sprintf("%.17g", inner_breaks))
    # col_name: a sample column; returns its label expression, aliased to it.
    make_cut_expr <- function(col_name) {
      quoted <- quote_name(col_name)
      exceeded <- paste(sprintf("CASE WHEN %s > %s THEN 1 ELSE 0 END", quoted, break_sql), collapse = " + ")
      sprintf("CASE WHEN %1$s IS NULL OR %1$s = 0 THEN NULL ELSE CAST(1 + %2$s AS INTEGER) END AS %1$s", quoted, exceeded)
    }

    # Writes the labels of one figure, sorted on CHR and START. source_path:
    # the source pivot; cols: its sample columns; dest_path: the derived pivot.
    write_one <- function(source_path, cols, dest_path) {
      dir.create(dirname(dest_path), recursive = TRUE, showWarnings = FALSE)
      DBI::dbExecute(connection, sprintf('COPY (SELECT CHR, START, "END", %s FROM read_parquet(%s) ORDER BY CHR, START) TO %s (FORMAT parquet, COMPRESSION zstd)',
                                         paste(vapply(cols, make_cut_expr, character(1)), collapse = ", "),
                                         quote_text(source_path), quote_text(dest_path)))
    }

    write_one(src_h, cols_h, dest_h)
    write_one(src_o, cols_o, dest_o)

    dt <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))
    core_log_event_write("INFO: ", Sys.time(),
              " [deltaX_get] wrote ", mar,
              " HYPER+HYPO in ", round(dt, 1), " sec")
  }

  invisible()
}
