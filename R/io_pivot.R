# ---------------------------------------------------------------------------
# io_pivot_read() - unified dispatcher for marker pivot access
#
# The single read path for marker pivots: every reader of a HYPER / HYPO /
# BOTH pivot goes through here. The writers that build pivots
# (anno_position_pivot_create, the population bulk step) scan the files they
# are building directly: they extend a file, they do not consume a pivot.
#
# Producing the file and reading it are separate steps. io_pivot_ensure()
# makes the parquet pivot available on disk and returns its path:
#   1. parquet pivot already materialised on disk -> its path (fast path)
#   2. derived artefact (aggregated area, SAMPLE scope) -> built on demand
#   3. per-sample .bed / .bedgraph files present  -> merged and written
# and returns NULL when none applies, so callers can decide whether to skip
# or error. io_pivot_read() scans the path lazily with the data engine.
#
# The parquet file is the contract between writers and readers, whatever
# engine each uses.
#
# Rationale: the materialised pivot is treated as an OPTIONAL cache, not as
# the primary storage. Deleting it forces a re-merge from the bed files.
# Analyses that touch only a subset of samples or genomic ranges benefit
# from predicate and projection pushdown: they never read the full pivot.

#' Read a marker pivot as a lazy table
#'
#' Unified accessor for marker pivots: the file is made available by
#' \code{io_pivot_ensure()} (cached parquet, built on demand, or merged from
#' the per-sample bedGraph files) and scanned lazily with the data engine.
#' Nothing is read until the caller collects or sinks the query.
#'
#' @param marker  Character. Marker name, e.g. \code{"MUTATIONS"},
#'   \code{"DELTAR"}, \code{"DELTAS"}.
#' @param figure  Character. Figure name, e.g. \code{"HYPER"}, \code{"HYPO"}.
#' @param area    Character. Area label, default \code{"POSITION"}.
#' @param subarea Character. Subarea label, default \code{"WHOLE"}.
#' @param aggregation Character or NULL. Aggregation of a derived artefact;
#'   NULL takes the default of the key.
#' @param scope   Character. \code{"INSTANCE"} (default) or \code{"SAMPLE"}.
#' @param build   Logical. When TRUE (default) a missing derived artefact is
#'   built from the position pivot; when FALSE only an existing file is read.
#'
#' @return A \code{tbl_lazy} on the data engine connection, or \code{NULL}
#'   when the pivot is neither on disk nor buildable.
#'
#' @keywords internal
#' @noRd
io_pivot_read <- function(marker, figure, area = "POSITION", subarea = "WHOLE",
                          aggregation = NULL, scope = "INSTANCE", build = TRUE) {
  pivot_filename <- io_pivot_ensure(marker, figure, area = area, subarea = subarea,
                                    aggregation = aggregation, scope = scope, build = build)
  if (is.null(pivot_filename))
    return(NULL)
  io_engine_parquet_scan(pivot_filename)
}

#' Make a marker pivot available on disk and return its path.
#'
#' Separates producing the pivot file from reading it. The parquet file is the
#' contract between the code that writes pivots and the code that reads them,
#' whatever engine each uses, so producing it once here lets every reader
#' choose how to scan it. Three cases, in order:
#'   1. the parquet pivot is already on disk: its path;
#'   2. a derived artefact (any key but the base position pivot) is built from
#'      the position pivot, with every aggregation the key admits in one pass;
#'   3. the base POSITION pivot is merged from the per-sample bedGraph files
#'      and written to its path.
#' The written file is the cache: the next call takes case 1.
#'
#' @inheritParams io_pivot_read
#' @return the absolute path of the parquet pivot, or \code{NULL} when it is
#'   neither on disk nor buildable.
#' @keywords internal
#' @noRd
io_pivot_ensure <- function(marker, figure, area = "POSITION", subarea = "WHOLE",
                            aggregation = NULL, scope = "INSTANCE", build = TRUE) {

  scope <- io_scope_validate(scope)

  # --- Case 1: cached parquet pivot ------------------------------------------
  pivot_filename <- io_file_name_pivot_parquet_compose(marker, figure, area, subarea,
                                               aggregation = aggregation,
                                               scope = scope)
  if (file.exists(pivot_filename)) {
    core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"),
              " io_pivot_ensure[", marker, "_", figure,
              "] hit cached parquet: ", basename(pivot_filename))
    return(pivot_filename)
  }

  # --- Case 2: derived artefact, built on demand -----------------------------
  # Anything that is not the base position pivot is derived, and it is
  # derived HERE rather than having to be foreseen at SEM time. This is what
  # removes the old "produce it with semseeker(...) and rerun the analysis":
  # changing your mind now costs one scan instead of a whole run.
  is_base <- identical(scope, "INSTANCE") && io_area_is_single_position(area) &&
             identical(toupper(as.character(subarea)), "WHOLE")
  if (isTRUE(build) && !is_base) {
    agg <- .io_file_name_aggregation_resolve(aggregation, scope, area)

    # build EVERY aggregation this key admits, not just the one asked
    # for. The scan of the position pivot is the expensive part and it is shared:
    # one group_by emits SUM, MEAN, MEDIAN, VARIANCE and IQR together. Building
    # them one at a time would turn three requests on the same area into three
    # scans - which is the cost the taxonomy is supposed to avoid, and which the
    # producer this replaced already avoided. The extra artefacts are small and
    # are the cache for the next request.
    aggregations <- tryCatch(
      unique(c(agg, util_aggregation_allowed_get(marker, figure, default = FALSE,
                                              scope = scope, area = area))),
      error = function(e) agg)
    # The two modes need the whole distribution per group and are handled R-side;
    # do not drag them into an opportunistic build.
    aggregations <- setdiff(aggregations, setdiff(c("MODELOW", "MODEHIGH"), agg))

    core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
              " io_pivot_ensure[", marker, "_", figure,
              "] building ", basename(pivot_filename), " on demand, with ",
              length(aggregations), " aggregation(s) in one pass")
    built <- io_pivot_build(marker, figure, scope = scope, area = area,
                            subarea = subarea, aggregations = aggregations)
    if (length(built) > 0 && file.exists(pivot_filename))
      return(pivot_filename)
    return(NULL)
  }

  # --- Case 3: per-sample bed/bedgraph files ---------------------------------
  # NB: this case builds a wide pivot with CHR/START/END as the key columns
  # (a POSITION-shape table). It is only valid when area == "POSITION";
  # PROBE/GENE/ISLAND/... pivots have an AREA key column and are produced by
  # anno_position_pivot_annotate() from the POSITION pivot. Falling back to
  # io_bed_stream_merge for non-POSITION areas would write a POSITION-shape file
  # under a PROBE-shape filename and silently corrupt downstream reads.
  if (!identical(area, "POSITION")) {
    return(NULL)
  }
  bed_files <- io_bed_files_marker_figure_list(marker, figure)
  if (length(bed_files) > 0) {
    core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"),
              " io_pivot_ensure[", marker, "_", figure,
              "] merging ", length(bed_files), " bed/bedgraph files into ",
              basename(pivot_filename))
    dir.create(dirname(pivot_filename), recursive = TRUE, showWarnings = FALSE)
    io_bed_stream_merge(bed_files, marker, figure, pivot_filename)
    # Sidecar JSON is materialised by core_pivot_sidecars_ensure() at pipeline end.
    return(pivot_filename)
  }

  # --- Nothing to read -------------------------------------------------------
  core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"),
            " io_pivot_ensure[", marker, "_", figure,
            "] no pivot parquet and no bed/bedgraph files found; returning NULL")
  return(NULL)
}

#' Build an artefact from the position pivot, on demand (internal)
#'
#' The single derivation path of the taxonomy:
#'
#' \preformatted{
#' POSITION/PROBE  ->  mask (AREA, SUBAREA)  ->  group  ->  aggregate
#'                                                  |
#'                                  SCOPE = INSTANCE -> one group per instance
#'                                  SCOPE = SAMPLE   -> one group
#' }
#'
#' **No aggregate is ever derived from another aggregate.** Not for elegance:
#' the mean of means is weighted wrong when regions hold different numbers of
#' positions, the median of medians does not exist, and - the case that makes the
#' rule general rather than a precaution - not even the sum of sums, because the
#' partition into genes is **not disjoint**. The annotation maps one probe onto
#' several genes, so adding the per-gene rows counts that probe once per gene.
#'
#' That is also why the two scopes part company here, and only here:
#'
#' * `INSTANCE` **explodes** the multi-gene areas, because a probe belonging to
#'   three genes must contribute to all three - they are three different
#'   questions;
#' * `SAMPLE` **de-duplicates positions** instead: the mask says which positions
#'   belong to the region class, each position enters the single group once.
#'
#' Same grammar, same function, one branch - which is exactly the difference
#' between *selecting* and *selecting and grouping*.
#'
#' **The rule forbids composition, not co-computation.** One `group_by` emits
#' `SUM`, `MEAN`, `MEDIAN`, `VARIANCE` and `IQR` in a single pass, so a set of
#' aggregations costs one scan of the position pivot, not one scan each.
#'
#' @param marker,figure the quantity.
#' @param scope `"SAMPLE"` or `"INSTANCE"`.
#' @param area,subarea the region class.
#' @param aggregations character vector; defaults to everything admissible for
#'   the artefact. The algebraic ones are computed by the data engine, which
#'   copies the result to parquet without bringing it into R; the two modes are
#'   handled column by column in R (see [util_signal_descriptors_compute()]), and are
#'   admissible only at `SCOPE = SAMPLE`.
#' @return named character vector of written paths, one per aggregation.
#' @keywords internal
#' @noRd
io_pivot_build <- function(marker, figure, scope, area, subarea,
                           aggregations = NULL) {

  scope <- io_scope_validate(scope)
  ssEnv <- core_env_get()

  if (is.null(aggregations))
    aggregations <- util_aggregation_allowed_get(marker, figure, default = FALSE,
                                              scope = scope, area = area)
  aggregations <- unique(core_name_clean(as.character(aggregations)))

  illegal <- setdiff(aggregations,
                     util_aggregation_allowed_get(marker, figure, default = FALSE,
                                               scope = scope, area = area))
  if (length(illegal) > 0)
    stop("io_pivot_build(): aggregation(s) ", paste(illegal, collapse = ", "),
         " are not admissible for ", marker, "/", figure, " at scope ", scope,
         " on ", area, "_", subarea, ". Admissible: ",
         paste(util_aggregation_allowed_get(marker, figure, default = FALSE,
                                         scope = scope, area = area),
               collapse = ", "), ".", call. = FALSE)

  grouped <- .io_pivot_masked_lazy_build(marker, figure, scope, area, subarea)
  if (is.null(grouped))
    return(character(0))

  key_col     <- grouped$key_col
  sample_cols <- setdiff(colnames(grouped$lazy), key_col)
  if (length(sample_cols) == 0)
    return(character(0))

  connection   <- dbplyr::remote_con(grouped$lazy)
  masked_query <- dbplyr::sql_render(grouped$lazy)
  column_types <- .io_pivot_column_types_get(connection, masked_query)
  written <- character(0)

  algebraic <- setdiff(aggregations, c("MODELOW", "MODEHIGH"))
  for (agg in algebraic) {
    aggregate_list <- paste(vapply(sample_cols, function(cl)
      paste(.io_pivot_aggregation_sql_build(connection, cl, agg, column_types[[cl]]), "AS", DBI::dbQuoteIdentifier(connection, cl)),
      character(1)), collapse = ",\n  ")
    key_identifier <- DBI::dbQuoteIdentifier(connection, key_col)
    # SAMPLE: one row, the key last (the column the polars build appended).
    # INSTANCE: one row per instance, the key first; sorted, so the file is the
    # same at every run.
    query_text <- if (identical(scope, "SAMPLE"))
      sprintf("SELECT %s,\n  %s AS %s\nFROM (%s) AS masked",
              aggregate_list, DBI::dbQuoteString(connection, .io_pivot_key_value_get(agg)), key_identifier, masked_query)
    else
      sprintf("SELECT %s,\n  %s\nFROM (%s) AS masked\nGROUP BY %s\nORDER BY %s",
              key_identifier, aggregate_list, masked_query, key_identifier, key_identifier)

    path <- io_file_name_pivot_parquet_compose(marker, figure, area, subarea,
                                       aggregation = agg, scope = scope)
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    DBI::dbExecute(connection, sprintf("COPY (%s) TO %s (FORMAT parquet, COMPRESSION zstd)",
                                       query_text, DBI::dbQuoteString(connection, path)))
    written[agg] <- path
    core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"),
                   " io_pivot_build wrote ", basename(path))
  }

  modes <- intersect(aggregations, c("MODELOW", "MODEHIGH"))
  if (length(modes) > 0)
    written <- c(written,
                 .io_pivot_modes_build(grouped, marker, figure, scope, area,
                                       subarea, modes, sample_cols))

  written
}

#' The key value of a collapsed artefact (internal)
#'
#' A `SCOPE = SAMPLE` artefact has exactly one row, and the key of that
#' row becomes `AREA_OF_TEST` downstream - the answer to "what was tested".
#'
#' For a collapsed artefact that answer is **which aggregate**, not which region
#' class: the class is already said by the `AREA` and `SUBAREA` columns, and
#' repeating it would leave the mean and the median of the same class carrying
#' the identical `AREA_OF_TEST`, distinguishable only by a column further right.
#'
#' @param aggregation the operator that produced the single row.
#' @keywords internal
#' @noRd
.io_pivot_key_value_get <- function(aggregation) {
  core_name_clean(as.character(aggregation))
}

#' Column types of a query, as the data engine reports them (internal)
#'
#' The SQL of an aggregation depends on the type of the column it reduces: a
#' sum of integers is cast to BIGINT, which is what the polars build wrote,
#' where DuckDB would widen it to a 128-bit integer.
#'
#' @param connection the data engine connection the query runs on
#' @param query_text the SQL of the query
#' @return named character vector, column name to DuckDB type
#' @keywords internal
#' @noRd
.io_pivot_column_types_get <- function(connection, query_text) {
  described <- DBI::dbGetQuery(connection, paste("DESCRIBE", query_text))
  stats::setNames(described$column_type, described$column_name)
}

#' SQL for one aggregation on one column (internal)
#'
#' Each operator reproduces what the polars build computed, so that moving the
#' engine moves no number:
#' * `SUM` of a column with no value is 0, not NULL;
#' * `MEAN` is `favg`, a compensated sum: polars sums with compensation too,
#'   and DuckDB's plain `avg` drifted by up to 6.6e-15 relative on 18 000
#'   values, where `favg` stays at the last bit;
#' * `VARIANCE` is the sample variance (n - 1). It differs from polars by up
#'   to 3.5e-15 relative, a known limit of the engine change: no DuckDB
#'   formula reproduced polars bit for bit;
#' * `MEDIAN` interpolates between the two central values;
#' * `IQR` is the difference of the 0.75 and 0.25 quantiles taken as the
#'   element of rank `floor((n - 1) q + 0.5)` in the sorted non-missing values,
#'   which is polars' "nearest" rule. DuckDB's `quantile_disc` uses another rank
#'   and differed in half of the cases measured;
#' * `VALUE` is the first value of the group: it is admissible only where a
#'   group holds one position.
#'
#' @param connection the data engine connection, for quoting
#' @param column the column to reduce
#' @param aggregation one of SUM, MEAN, MEDIAN, VARIANCE, IQR, VALUE
#' @param column_type the DuckDB type of the column, from
#'   .io_pivot_column_types_get(); decides the cast of a SUM
#' @return the SQL expression, as a character string
#' @keywords internal
#' @noRd
.io_pivot_aggregation_sql_build <- function(connection, column, aggregation, column_type) {
  quoted <- DBI::dbQuoteIdentifier(connection, column)
  is_integer <- toupper(column_type) %in% c("TINYINT", "SMALLINT", "INTEGER", "BIGINT", "UTINYINT", "USMALLINT", "UINTEGER")
  # SQL for polars' "nearest" quantile, which no DuckDB function computes:
  # the element of rank floor((n - 1) q + 0.5) among the sorted non-missing
  # values. quantile_level: q, a number in [0, 1].
  nearest <- function(quantile_level)
    sprintf("list_extract(list_sort(list(%1$s) FILTER (WHERE %1$s IS NOT NULL)), CAST(floor((count(%1$s) - 1) * %2$s + 0.5) AS BIGINT) + 1)",
            quoted, quantile_level)
  switch(
    aggregation,
    SUM      = if (is_integer) sprintf("CAST(COALESCE(sum(%s), 0) AS BIGINT)", quoted)
               else sprintf("COALESCE(sum(%s), 0)", quoted),
    MEAN     = sprintf("favg(%s)", quoted),
    MEDIAN   = sprintf("median(%s)", quoted),
    VARIANCE = sprintf("var_samp(%s)", quoted),
    IQR      = sprintf("CASE WHEN count(%s) = 0 THEN NULL ELSE %s - %s END", quoted, nearest(0.75), nearest(0.25)),
    VALUE    = sprintf("first(%s)", quoted),
    stop(".io_pivot_aggregation_sql_build(): '", aggregation, "' has no SQL form; it must be ",
         "handled column by column in R.", call. = FALSE)
  )
}

#' Mask the position pivot onto a region class (internal)
#'
#' Returns `list(lazy = <tbl_lazy>, key_col = <character>)`, or `NULL` when the
#' position pivot is not available. The lazy table holds the key column and
#' one column per sample; nothing is read until it is collected or aggregated.
#'
#' @param marker,figure the quantity.
#' @param scope `"SAMPLE"` or `"INSTANCE"`.
#' @param area,subarea the region class.
#' @keywords internal
#' @noRd
.io_pivot_masked_lazy_build <- function(marker, figure, scope, area, subarea) {

  base_path <- io_pivot_ensure(marker, figure, area = "POSITION", subarea = "WHOLE",
                               aggregation = "VALUE", scope = "INSTANCE", build = FALSE)
  if (is.null(base_path))
    return(NULL)

  connection <- io_engine_connection_get()
  # Sample ids are free text: every column name enters the SQL quoted.
  # name: a column name; returns it as a quoted SQL identifier.
  quote_name <- function(name) as.character(DBI::dbQuoteIdentifier(connection, name))
  base_columns <- colnames(io_engine_parquet_scan(base_path))
  # Coordinates normalised as the polars build did: 32-bit START and END, CHR
  # as text without a leading "chr". The join with the annotation needs both
  # sides in the same form.
  base_select <- vapply(base_columns, function(cl) switch(cl,
    START = 'CAST(START AS INTEGER) AS START',
    END   = 'CAST("END" AS INTEGER) AS "END"',
    CHR   = "regexp_replace(CAST(CHR AS VARCHAR), '^(?i)chr', '') AS CHR",
    quote_name(cl)), character(1))
  base_query <- sprintf("SELECT %s FROM read_parquet(%s)", paste(base_select, collapse = ", "),
                        DBI::dbQuoteString(connection, normalizePath(base_path, winslash = "/")))
  # Every column but these is kept, in its order: what is left is the key and
  # the samples.
  # columns: the column names, in order; dropped: the names to leave out.
  without <- function(columns, dropped) setdiff(columns, dropped)
  # The callers aggregate with dplyr verbs, so the masked query is handed
  # back as a lazy table. query_text: the SELECT that masks the pivot.
  as_lazy <- function(query_text) dplyr::tbl(connection, dbplyr::sql(query_text))

  # The whole genome, unmasked: no annotation needed, every position takes part.
  if (io_area_is_single_position(area) && identical(toupper(subarea), "WHOLE")) {
    coordinates <- c("CHR", "START", "END", "PROBE")
    if (identical(scope, "SAMPLE"))
      return(list(lazy = as_lazy(sprintf("SELECT %s FROM (%s) AS base",
                                         paste(quote_name(without(base_columns, coordinates)), collapse = ", "), base_query)),
                  key_col = "AREA"))

    # A position pivot is keyed by CHR/START/END - three columns - while every
    # consumer downstream wants ONE identifier per row, because that identifier
    # becomes AREA_OF_TEST. Compose it the way the package already does:
    # `<CHR>_<START>`, the synthetic probe id io_coord_probe_id_parse() splits back
    # on the last underscore (START is always a pure integer suffix).
    #
    # Without this the three coordinates would fall into `sample_cols` and be
    # aggregated as if they were samples.
    kept <- quote_name(without(base_columns, coordinates))
    if (!("AREA" %in% base_columns) && all(c("CHR", "START") %in% base_columns))
      kept <- c(kept, "CHR || '_' || CAST(START AS VARCHAR) AS AREA")
    return(list(lazy = as_lazy(sprintf("SELECT %s FROM (%s) AS base", paste(kept, collapse = ", "), base_query)),
                key_col = "AREA"))
  }

  area_subarea <- paste0(area, "_", ifelse(subarea == "", "WHOLE", subarea))
  probe_features <- anno_probe_features_get(area_subarea)
  probe_features$CHR <- as.character(probe_features$CHR)
  # The class column becomes AREA, last, as the polars build renamed it.
  probe_features$AREA <- probe_features[[area_subarea]]
  probe_features[[area_subarea]] <- NULL
  features_query <- dbplyr::sql_render(io_engine_frame_register(probe_features))
  feature_columns <- colnames(probe_features)
  feature_select <- vapply(feature_columns, function(cl) switch(cl,
    START = 'CAST(START AS INTEGER) AS START',
    END   = 'CAST("END" AS INTEGER) AS "END"',
    CHR   = "regexp_replace(CHR, '^(?i)chr', '') AS CHR",
    quote_name(cl)), character(1))
  features_query <- sprintf("SELECT %s FROM (%s) AS features", paste(feature_select, collapse = ", "), features_query)
  annotation_columns <- c("PROBE", "CHR", "START", "END", anno_probe_id_flag_column_list())

  if (identical(scope, "SAMPLE")) {
    # SELECT ONLY. The positions of the class, each one once: a probe annotated
    # to three genes is one position of the sample, not three.
    #
    # The NULL areas are dropped first, and it is not decoration. On the
    # Illumina path anno_probe_features_get() returns the WHOLE annotation table
    # (every probe of the array) with NA in the column of the class asked for:
    # for K450, GENE_TSS1500 carries 84,808 annotated probes against 401,394 NA.
    # Selecting the coordinates without dropping those rows built the mask on
    # all 485,512 positions whatever the class, so the inner join below excluded
    # nothing and every "restricted" burden came out equal to the burden of the
    # whole sample: identical for GENE_TSS1500, ISLAND_N_SHORE and GENE_WHOLE
    # alike. Silent, because a number was produced for each class.
    #
    # The INSTANCE branch below never had the defect: it drops the same nulls
    # after the join. The two branches part company here, so they have to select
    # the same positions here.
    kept <- quote_name(without(base_columns, annotation_columns))
    masked_query <- sprintf(
      "SELECT %s FROM (%s) AS base\nSEMI JOIN (SELECT DISTINCT CHR, START, \"END\" FROM (%s) AS features WHERE AREA IS NOT NULL) AS keys\nUSING (CHR, START, \"END\")",
      paste(paste0("base.", kept), collapse = ", "), base_query, features_query)
    return(list(lazy = as_lazy(masked_query), key_col = "AREA"))
  }

  # SELECT AND GROUP. Here the explode is required: the probe must contribute to
  # each of its genes, because those are different questions. The columns keep
  # the order of the polars join: the annotation's first, then the pivot's.
  kept <- c(paste0("features.", quote_name(without(feature_columns, annotation_columns))),
            paste0("base.", quote_name(without(base_columns, annotation_columns))))
  joined_query <- sprintf(
    "SELECT %s FROM (%s) AS features\nJOIN (%s) AS base USING (CHR, START, \"END\")\nWHERE features.AREA IS NOT NULL",
    paste(kept, collapse = ", "), features_query, base_query)
  list(lazy = as_lazy(.anno_area_name_explode(connection, joined_query)), key_col = "AREA")
}

#' The two modes, column by column (internal)
#'
#' They have no lazy form: the estimate needs the whole distribution of
#' the group. Admissible only at `SCOPE = SAMPLE` - see
#' [util_aggregation_allowed_get()] - where a group is one sample, so this walks one
#' column at a time and never materialises the matrix.
#'
#' @param grouped the masked pivot, as returned by .io_pivot_masked_lazy_build()
#' @param marker,figure,scope,area,subarea the artefact, for its file name
#' @param modes the modes to compute, a subset of MODELOW and MODEHIGH
#' @param sample_cols the sample columns of the masked pivot
#' @return named character vector of written paths, one per mode
#' @keywords internal
#' @noRd
.io_pivot_modes_build <- function(grouped, marker, figure, scope, area, subarea,
                                  modes, sample_cols) {

  if (!identical(scope, "SAMPLE"))
    stop("MODELOW/MODEHIGH are admissible only at scope SAMPLE: per instance a ",
         "region holds a handful of positions (about nineteen probes in a gene, ",
         "two to five in a TSS200 window) and a two-peak density estimate on ",
         "those is the bandwidth's opinion, not the data's.", call. = FALSE)

  values <- lapply(stats::setNames(modes, modes), function(x) numeric(0))
  for (cl in sample_cols) {
    v <- as.data.frame(dplyr::collect(dplyr::select(grouped$lazy, dplyr::all_of(cl))))[[1]]
    d <- util_signal_descriptors_compute(v[is.finite(v)], beta = TRUE)
    for (m in modes)
      values[[m]] <- c(values[[m]], if (is.null(d[[m]])) NA_real_ else d[[m]])
  }

  written <- character(0)
  for (m in modes) {
    df <- as.data.frame(as.list(stats::setNames(values[[m]], sample_cols)),
                        check.names = FALSE)
    df <- cbind(AREA = .io_pivot_key_value_get(m), df, stringsAsFactors = FALSE)
    path <- io_file_name_pivot_parquet_compose(marker, figure, area, subarea,
                                       aggregation = m, scope = scope)
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    io_engine_parquet_sink(io_engine_frame_register(df), path)
    written[m] <- path
  }
  written
}

#' A pivot in long format: one row per instance and sample
#'
#' Reads the pivot of one class and returns it melted, so that a plotting
#' function gets one row per (instance, sample) pair with the phenotype of that
#' sample already attached. Wide pivots carry one column per sample, which is
#' the shape the pipeline writes and the wrong shape for every grammar-of-graphics
#' layer.
#'
#' @section What this used to do, and why none of it worked:
#' Through 0.99.5 this function could not return anything. It called
#' `io_pivot_read()`, which returns a **lazy frame**, and then used the
#' result as if it were a data.frame: `subset(area_pivot, area_pivot$SAMPLEID ==
#' ...)` on a lazy frame raises `SAMPLEID is not a member of this polars object`,
#' and `area_pivot[-1, ]` raises `Cannot subset rows of a LazyFrame`. The second
#' line of the body was already an error, so no caller of this function had ever
#' drawn anything from a real pivot.
#'
#' Four more defects were behind that one, and they matter because fixing only
#' the first would have produced an empty answer instead of an error:
#'
#' * it filtered on a column called `SAMPLEID`. Pivots have `AREA`. The name
#'   came from the CSV pivots, which carried a first row of sample groups under
#'   that header; the parquet pivots the pipeline writes have no such row.
#' * it dropped the first row unconditionally, for the same historical reason,
#'   so the first instance of every real pivot would have been lost.
#' * `areas_selection = NULL`, the documented way to ask for every area, made
#'   the filter `%in% NULL`, which is `FALSE` everywhere. The default asked for
#'   nothing.
#' * it accumulated with `if (exists("res"))`, and `exists()` searches the
#'   calling frames: a variable named `res` in any caller would have been
#'   `rbind`-ed to the first sample's rows.
#'
#' It also called `sem_study_summary_get()`, which reads a file, and assigned the
#' result to a variable it never used.
#'
#' @section The sixth coordinate:
#' A pivot is identified by six coordinates, and `aggregation` is one of them: a
#' block holding more than one position was reduced somehow, and the name of the
#' file has to say how. This function used to pass four of the six to
#' `io_pivot_read()`, so for any area class whose blocks hold more than one
#' position - `GENE`, `DMR`, every real area - the file name could not even be
#' built and the read ended in `aggregation is required for scope 'INSTANCE'`.
#' It happened to work for the per-position classes only because there the
#' aggregation resolves to `VALUE` on its own.
#'
#' @section The phenotype of a sample:
#' The phenotype is looked up by `Sample_ID` and the **first** matching row wins.
#' A sample sheet may legitimately carry the same `Sample_ID` in more than one
#' row - a reference reused across groups is the normal case - and the type of
#' the column is preserved, so a numeric phenotype stays numeric and the caller
#' can choose a continuous scale for it.
#'
#' A sample column with no row in the sample sheet keeps its values and gets
#' `NA` as its phenotype, with the count logged. Dropping it would remove data
#' from a chart without the chart saying so; an `NA` level is visible.
#'
#' @param marker character. Marker name, e.g. `"MUTATIONS"`, `"DELTAS"`.
#' @param figure character. `"HYPER"`, `"HYPO"` or `"BOTH"`.
#' @param area character. Area class, e.g. `"GENE"`, `"PROBE"`, `"ISLAND"`.
#' @param subarea character. Subarea, e.g. `"WHOLE"`, `"TSS1500"`.
#' @param phenotype_column character. Column of the sample sheet to pair to each
#'   sample. Must exist in `sample_sheet`.
#' @param sample_sheet data.frame. Must carry `Sample_ID`.
#' @param areas_selection character vector. Instances to keep; `NULL`, the
#'   default, keeps all of them.
#' @param aggregation character. How a block holding more than one position was
#'   reduced: `"SUM"`, `"MEAN"`, `"MEDIAN"`, `"VARIANCE"`, `"IQR"`, `"MODELOW"`,
#'   `"MODEHIGH"`, `"VALUE"`. Required for any area whose blocks hold more than
#'   one position, which is every area class except the per-position ones; there
#'   it resolves on its own and may be left `NULL`.
#'
#' @return A data.frame with `AREA`, `VALUE`, `SAMPLE` and `phenotype`, or
#'   `NULL` when no pivot of that class exists or nothing survives the
#'   selection. `NULL` and a zero-row answer mean the same thing to a caller:
#'   there is nothing to draw.
#'
#' @keywords internal
#' @noRd
io_pivot_long_get <- function(marker, figure, area, subarea,
                                    phenotype_column, sample_sheet,
                                    areas_selection = NULL,
                                    aggregation = NULL)
{
  # A request naming a column the sheet does not have is malformed, and the
  # answer is a refusal rather than a column of NA: the chart would be drawn,
  # saved and indistinguishable from one whose phenotype was genuinely missing.
  if (!(phenotype_column %in% colnames(sample_sheet)))
    stop("phenotype_column '", phenotype_column,
         "' is not a column of the sample sheet. Available: ",
         paste(colnames(sample_sheet), collapse = ", "))

  area_pivot_lazy <- io_pivot_read(marker, figure, area, subarea,
                                   aggregation = aggregation)
  if (is.null(area_pivot_lazy))
    return(NULL)

  area_pivot <- as.data.frame(dplyr::collect(area_pivot_lazy))
  if (nrow(area_pivot) == 0L || ncol(area_pivot) < 2L)
    return(NULL)

  # Column 1 holds the instance. It is `AREA` in every pivot the pipeline
  # writes; reading the name rather than asserting it keeps this working for a
  # pivot whose instance column is called something else.
  instance_column <- colnames(area_pivot)[1]
  sample_columns  <- colnames(area_pivot)[-1]

  if (!is.null(areas_selection)) {
    keep <- area_pivot[[instance_column]] %in% areas_selection
    area_pivot <- area_pivot[keep, , drop = FALSE]
    if (nrow(area_pivot) == 0L)
      return(NULL)
  }

  # match() gives the FIRST matching row, which is what the reuse of a reference
  # across groups requires, and indexing the column rather than subsetting the
  # data.frame preserves its type.
  sheet_row <- match(sample_columns, as.character(sample_sheet$Sample_ID))
  phenotype_values <- sample_sheet[[phenotype_column]][sheet_row]

  unknown <- sum(is.na(sheet_row))
  if (unknown > 0L)
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
              " ", unknown, " of ", length(sample_columns),
              " sample columns of the ", marker, "/", figure, " pivot have no",
              " row in the sample sheet: their phenotype is NA.")

  n_instances <- nrow(area_pivot)
  data.frame(
    AREA      = rep(as.character(area_pivot[[instance_column]]),
                    times = length(sample_columns)),
    VALUE     = as.numeric(unlist(area_pivot[, sample_columns, drop = FALSE],
                                   use.names = FALSE)),
    SAMPLE    = rep(sample_columns, each = n_instances),
    phenotype = rep(phenotype_values, each = n_instances),
    stringsAsFactors = FALSE)
}
