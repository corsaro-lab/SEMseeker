# The organism of a run, derived from its assembly.
#
# An assembly belongs to one organism (hg19 and hg38 to Homo sapiens, mm10 to
# Mus musculus), and genome_build is already a parameter of the run, recorded in
# its session. Deriving the organism from it leaves one source of truth: a
# separate organism argument could contradict the assembly and would have to be
# refused. Every organism-specific resource (gene symbol database, organism name
# of WebGestalt, taxonomy id of STRINGdb) is read from this table, so a new
# organism is one row here, never a search through the code.

# One row per supported assembly. "legacy" is the human hg19 layout of results
# written before the assembly was recorded.
.ORGANISM_BY_BUILD <- list(
  hg19   = list(name = "Homo sapiens", symbol_db = "org.Hs.eg.db", webgestalt = "hsapiens", taxonomy_id = 9606L),
  hg38   = list(name = "Homo sapiens", symbol_db = "org.Hs.eg.db", webgestalt = "hsapiens", taxonomy_id = 9606L),
  legacy = list(name = "Homo sapiens", symbol_db = "org.Hs.eg.db", webgestalt = "hsapiens", taxonomy_id = 9606L),
  mm10   = list(name = "Mus musculus", symbol_db = "org.Mm.eg.db", webgestalt = "mmusculus", taxonomy_id = 10090L)
)

#' Organism resources of an assembly
#'
#' Looks up the organism an assembly belongs to and the identifiers each
#' organism-specific resource uses for it.
#'
#' @param genome_build the assembly of the run (\code{"hg19"}, \code{"hg38"},
#'   \code{"mm10"} or \code{"legacy"}); \code{NULL} reads it from the session.
#' @return A list with \code{name} (binomial name), \code{symbol_db} (name of the
#'   Bioconductor gene symbol package), \code{webgestalt} (organism code of
#'   WebGestaltR) and \code{taxonomy_id} (NCBI taxonomy id, used by STRINGdb).
#' @keywords internal
anno_organism_get <- function(genome_build = NULL) {
  if (is.null(genome_build))
    genome_build <- core_get_session_info()$genome_build
  if (!is.character(genome_build) || length(genome_build) != 1L || is.na(genome_build))
    stop("genome_build must be one assembly name, got ", paste(deparse(genome_build), collapse = ""), ". Supported: ",
         paste(names(.ORGANISM_BY_BUILD), collapse = ", "), ".", call. = FALSE)
  organism <- .ORGANISM_BY_BUILD[[genome_build]]
  if (is.null(organism))
    stop("no organism is known for genome_build = '", genome_build, "'. Supported: ",
         paste(names(.ORGANISM_BY_BUILD), collapse = ", "), ".", call. = FALSE)
  organism
}

#' Gene symbol database of an assembly
#'
#' Returns the \code{OrgDb} object that maps gene identifiers to symbols for
#' the organism of the assembly, and stops naming the package to install when
#' it is missing: a gene region without its symbol database would keep the
#' Entrez id as label and no longer join with results labelled by symbol.
#'
#' @param genome_build as in \code{anno_organism_get()}.
#' @return An \code{OrgDb} object.
#' @keywords internal
anno_symbol_db <- function(genome_build = NULL) {
  symbol_package <- anno_organism_get(genome_build)$symbol_db
  if (!requireNamespace(symbol_package, quietly = TRUE) || !requireNamespace("AnnotationDbi", quietly = TRUE))
    stop("gene symbols for this assembly need ", symbol_package, " and AnnotationDbi: ",
         "BiocManager::install(c(\"", symbol_package, "\", \"AnnotationDbi\")).", call. = FALSE)
  get(symbol_package, envir = asNamespace(symbol_package))
}

# Areas SEMseeker cannot build on an assembly because no reference source is
# available for it. CpG islands of mm10: AnnotationHub carries the UCSC track
# for hg19 and mm9 but not for mm10 (queried on 2026-12-03), and no other
# source has been verified yet. An explicit request for such an area is refused
# before any folder exists; "ALL" means every area the assembly supports.
.AREAS_UNAVAILABLE_BY_BUILD <- list(mm10 = "ISLAND")

#' Areas without a reference source on an assembly
#'
#' @param genome_build the assembly of the run; \code{NULL}, empty or unknown
#'   gives no area.
#' @return Character vector of area names (empty when every area is available).
#' @keywords internal
anno_areas_unavailable <- function(genome_build) {
  if (length(genome_build) != 1L || is.na(genome_build) || !genome_build %in% names(.AREAS_UNAVAILABLE_BY_BUILD))
    return(character(0))
  .AREAS_UNAVAILABLE_BY_BUILD[[genome_build]]
}
