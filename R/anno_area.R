#' Split composite area names into one row per area (internal)
#'
#' Extracted from `anno_position_pivot_annotate()` by the taxonomy unification so the on-demand
#' builder ([io_pivot_build()]) and the batch annotation share one implementation
#' - two copies of this logic would drift, and the drift would be silent.
#'
#' Bioconductor annotation packages assign some probes to multiple genes
#' (intergenic overlaps, antisense, ...), producing composite `AREA` strings like
#' `"NUDT6;SPATA5"`. Treating the composite as a single gene was a regression
#' that made `assoc_apply_stat_model()` fail to parse (PVALUE=NA) and inflated
#' false positives downstream, because one p-value got smeared across N
#' enrichment hits. Splitting gives one clean mono-gene row per area.
#'
#' `","` and `"/"` are separators too. Comma-separated tokens are
#' already complete HGNC symbols; `"/"` needs the smart split of
#' [.anno_area_name_split()] so `"HLA-A/B/C"` becomes
#' `("HLA-A","HLA-B","HLA-C")` rather than `("HLA-A","B","C")`.
#'
#' **This is correct, and it is also why an exploded frame must never be summed
#' across rows**: a probe on three genes contributes to three rows because those
#' are three different questions. Adding them counts it three times - see
#' [io_pivot_build()], where the `SAMPLE` scope masks positions instead.
#'
#' @param connection the data engine connection the query runs on.
#' @param query_text SQL of a query with an `AREA` column.
#' @return SQL of the same query with `AREA` exploded and trimmed, the other
#'   columns unchanged and in their order.
#' @keywords internal
#' @noRd
.anno_area_name_explode <- function(connection, query_text) {

  slashed_areas <- DBI::dbGetQuery(connection, sprintf(
    "SELECT DISTINCT AREA FROM (%s) AS areas WHERE contains(AREA, '/')", query_text))$AREA

  if (length(slashed_areas) > 0L) {
    expansions <- vapply(
      slashed_areas,
      function(s) paste(.anno_area_name_split(s), collapse = ";"),
      character(1)
    )
    mapping_query <- dbplyr::sql_render(io_engine_frame_register(data.frame(
      AREA     = slashed_areas,
      AREA_NEW = unname(expansions),
      stringsAsFactors = FALSE
    )))
    query_text <- sprintf(
      "SELECT source.* REPLACE (COALESCE(mapping.AREA_NEW, source.AREA) AS AREA)\nFROM (%s) AS source\nLEFT JOIN (%s) AS mapping ON source.AREA = mapping.AREA",
      query_text, mapping_query)
  }

  # Split on ";" (and "," turned into ";"), one row per token, surrounding
  # whitespace removed. Rows whose AREA became empty after split/strip (e.g.
  # trailing semicolons from malformed annotations) are dropped.
  exploded <- sprintf(
    "SELECT * REPLACE (unnest(string_split(replace(AREA, ',', ';'), ';')) AS AREA) FROM (%s) AS composite", query_text)
  sprintf(
    "SELECT * FROM (SELECT * REPLACE (regexp_replace(AREA, '^\\s+|\\s+$', '', 'g') AS AREA) FROM (%s) AS split) AS trimmed WHERE length(AREA) > 0",
    exploded)
}

#' Smart split of a multi-gene AREA name with prefix recovery
#'
#' Bioconductor and external annotations sometimes
#' encode multiple genes in a compact slash-separated form where ALL
#' suffix tokens inherit a prefix from the first token. The naive
#' `strsplit(s, "/")` loses the prefix and produces unintelligible
#' single-letter or digit-only tokens:
#'
#'   `"HLA-A/B/C"`  →  `c("HLA-A", "B", "C")`        (BAD)
#'   `"KRT8/18"`    →  `c("KRT8", "18")`             (BAD)
#'
#' This function reconstructs the missing prefix using one of two
#' heuristics, applied in order:
#'
#'   - Strategy 1: if the first token contains `-`, take everything up
#'     to and including the LAST `-` as the prefix:
#'        `"HLA-A"` → prefix `"HLA-"`
#'   - Strategy 2: otherwise, take the leading run of alphabetic
#'     characters as the prefix:
#'        `"KRT8"` → prefix `"KRT"`
#'
#' Each non-first token is then prefixed only if it does not already
#' start with the recovered prefix (avoids double-prepending on inputs
#' like `"HLA-A/HLA-B"` or `"HBA1/HBA2"`).
#'
#' @param s A single character string (one AREA name).
#'
#' @return A character vector with the expansion. If `s` does not
#'   contain `"/"`, returns `s` unchanged in a length-1 vector.
#'
#' @examples
#' # Internal helper - not exported. Reach it via ::: so R CMD check --as-cran
#' # can run the examples block under CheckExEnv (which only sees exports).
#' SEMseeker:::.anno_area_name_split("HLA-A/B/C")    # c("HLA-A","HLA-B","HLA-C")
#' SEMseeker:::.anno_area_name_split("HBA1/HBA2")    # c("HBA1","HBA2")
#' SEMseeker:::.anno_area_name_split("KRT8/18")      # c("KRT8","KRT18")
#' SEMseeker:::.anno_area_name_split("TP53")         # "TP53"
#' SEMseeker:::.anno_area_name_split("GENE-A-B/C/D") # c("GENE-A-B","GENE-A-C","GENE-A-D")
#'
#' @keywords internal
.anno_area_name_split <- function(s) {
  if (length(s) != 1L || is.na(s) || !nzchar(s)) return(s)
  if (!grepl("/", s, fixed = TRUE)) return(s)

  parts <- strsplit(s, "/", fixed = TRUE)[[1]]
  first <- parts[1]

  prefix <- if (grepl("-", first, fixed = TRUE)) {
    # Strategy 1: everything up to and including the last "-"
    sub("-[^-]+$", "-", first)
  } else {
    # Strategy 2: leading run of letters
    sub("[^A-Za-z].*$", "", first)
  }

  if (!nzchar(prefix)) return(parts)

  out <- first
  for (suf in parts[-1]) {
    if (!startsWith(suf, prefix)) suf <- paste0(prefix, suf)
    out <- c(out, suf)
  }
  out
}

# The areas missing on an assembly are .AREAS_UNAVAILABLE_BY_BUILD, in core_env_init.R.

#' Areas without a reference source on an assembly
#'
#' @param genome_build the assembly of the run; \code{NULL}, empty or unknown
#'   gives no area.
#' @return Character vector of area names (empty when every area is available).
#' @keywords internal
anno_area_unavailable_list <- function(genome_build) {
  if (length(genome_build) != 1L || is.na(genome_build) || !genome_build %in% names(.AREAS_UNAVAILABLE_BY_BUILD))
    return(character(0))
  .AREAS_UNAVAILABLE_BY_BUILD[[genome_build]]
}

#' Assign positions to the regions of one area class, built on the assembly
#'
#' The regions come from the reference sources of the assembly
#' (\code{anno_area_granges_build()}: TxDb gene models, UCSC islands), never
#' from a manufacturer's labels. A position inside several regions of the class
#' (two overlapping genes) gets one row per region.
#'
#' @param probe_ids identifiers of the positions: synthetic \code{CHR_START} ids
#'   for sequencing data, base probe ids for an array.
#' @param chr chromosomes without the \code{"chr"} prefix, one per id.
#' @param start,end coordinates (1-based, inclusive) on \code{genome_build},
#'   one per id.
#' @param area_subarea the class, e.g. \code{"GENE_BODY"} or \code{"ISLAND_N_SHORE"}.
#' @param genome_build the assembly of the run.
#' @return A data.frame with \code{PROBE}, \code{CHR}, \code{START},
#'   \code{END} and a column named \code{area_subarea} holding the region label;
#'   only positions inside at least one region.
#' @keywords internal
.anno_area_assembly_list <- function(probe_ids, chr, start, end, area_subarea, genome_build) {
  for (pkg in c("GenomicRanges", "IRanges", "S4Vectors")) {
    if (!requireNamespace(pkg, quietly = TRUE))
      stop("Package '", pkg, "' is required to build areas on the assembly.\n",
           "Install: BiocManager::install(c('GenomicRanges','IRanges','S4Vectors'))")
  }

  # seqnames need the "chr" prefix of the TxDb and UCSC sources
  position_ranges <- GenomicRanges::GRanges(seqnames = paste0("chr", chr), ranges = IRanges::IRanges(start, start))
  area_ranges <- anno_area_granges_build(area_subarea, genome_build = genome_build)

  # strand ignored: methylation is read on both strands
  hits <- GenomicRanges::findOverlaps(position_ranges, area_ranges, ignore.strand = TRUE)
  position_hits <- S4Vectors::queryHits(hits)
  region_hits <- S4Vectors::subjectHits(hits)

  probe_features <- data.frame(PROBE = probe_ids[position_hits], CHR = chr[position_hits], START = start[position_hits],
                               END = end[position_hits], stringsAsFactors = FALSE)
  probe_features[[area_subarea]] <- as.character(GenomicRanges::mcols(area_ranges)$label[region_hits])

  if (nrow(probe_features) == 0L)
    core_log_event_write("WARNING: no CpG positions overlap area '", area_subarea, "' for genome_build = '", genome_build, "'.")
  probe_features
}
