#' Run SEMseeker on methylation data from any supported source
#'
#' Public entry point. Accepts a wide range of inputs - bedmethyl files
#' (modkit / nanopolish), coordinate-based data frames (WGBS / long-read),
#' Illumina probe-indexed matrices, or already-loaded data frames - normalises
#' them to the internal format, fixes the assembly of the run (see
#' \code{genome_build}),
#' and delegates to the core pipeline \code{\link{sem_pipeline_run}}. Input
#' values are passed through unchanged: if you need to convert M-values to
#' beta, call \code{\link{sem_mvalue_to_beta}} explicitly before \code{semseeker()}.
#'
#' Supported \code{input} forms:
#' \itemize{
#'   \item Character vector of bedmethyl file paths (\code{.bed}/\code{.tsv}/
#'     \code{.bedmethyl}) - parsed via \code{\link{io_bedmethyl_read}}.
#'   \item Data frame with \code{CHR}/\code{START}[\code{/END}] columns
#'     (WGBS / long-read coordinate format) - normalised via
#'     \code{\link{io_signal_input_normalize}}.
#'   \item Matrix or data frame with probe-ID rownames (Illumina array) -
#'     passed through unchanged.
#'   \item List of any of the above, one element per batch.
#' }
#'
#' @param input Input signal data. See details for supported forms.
#' @param sample_sheet Data frame (or list of data frames) with a
#'   \code{Sample_ID} column identifying samples.
#' @param result_folder Output directory.
#' @param input_type One of \code{"auto"} (default), \code{"bedmethyl"},
#'   \code{"coord_df"}, \code{"matrix"}. When \code{"auto"}, the type is
#'   inferred from the object class / file extension.
#' @param tech Optional technology label (\code{"K850"} EPIC v1,
#'   \code{"K935"} EPIC v2, \code{"MSA"} Methylation Screening Array,
#'   \code{"K450"}, \code{"K27"}, \code{"WGBS"}, \code{"LONGREAD"}). If
#'   \code{NULL} (default) it is auto-detected from the probe ids by
#'   \code{core_meth_tech_get()}. EPIC v2 ids may come with or without the
#'   replicate suffix (\code{"cg25324105_BC11"}): replicate probes of one locus
#'   are collapsed onto the base id by their mean, so an EPIC v2 run reports
#'   the same probe ids as the 450k and EPIC v1.
#' @param genome_build Reference assembly of the coordinates: \code{"hg19"},
#'   \code{"hg38"}, \code{"mm10"} or \code{"legacy"}. A run works on one
#'   assembly, which names every pivot and is recorded in the session. For
#'   coordinate inputs (bedmethyl files, WGBS or long-read data frames) only
#'   whoever aligned the reads knows it, so it has no default and must be given.
#'   For an Illumina matrix it is the assembly of the array manifest (hg19 for
#'   the 27k, 450k and EPIC v1 manifests, hg38 for the EPIC v2 and MSA
#'   manifests) and can be omitted; a different value is
#'   refused, because the probe coordinates would keep the manifest's assembly
#'   while the areas were built on the declared one. A result folder keeps the
#'   assembly of its first run for good: a later run on the same folder that
#'   declares another one is refused, \code{start_fresh = TRUE} included, and
#'   one that declares none uses the recorded one. SEMseeker never converts
#'   coordinates from one assembly to another. Every refusal comes before
#'   anything is written.
#' @param reference_mode How a sample that is both in the Reference and in a
#'   group compared with it (a two-role sample) is judged:
#'   \code{"leave_one_out"} on thresholds computed from the Reference without
#'   it, \code{"all"} on thresholds computed from the whole Reference, itself
#'   included. A sample judged on thresholds it helped build loses calls: with
#'   six reference samples most of them, and with four or fewer it can have
#'   none. The sample sheet says who has two roles (the same \code{Sample_ID}
#'   in the Reference and in another group); when it has any,
#'   \code{reference_mode} is required and has no default, and \code{"all"}
#'   reproduces the results of earlier versions. For each two-role sample the
#'   run reports the calls it has with each set of thresholds. Samples only in
#'   the Reference build the thresholds and are not in the results; samples
#'   only in other groups are judged on the whole Reference in both modes.
#'   The run is refused, before anything is written, when the Reference lists
#'   a sample twice, when a sample is in two groups other than the Reference,
#'   when fewer than two reference values are left to compute the quartiles,
#'   and, for \code{"leave_one_out"}, with \code{bulk_population = FALSE}. A
#'   result folder keeps the mode of its first run.
#' @param ... Additional arguments forwarded to \code{\link{sem_pipeline_run}}
#'   and \code{core_env_init()} (e.g. \code{parallel_strategy}, \code{alpha},
#'   \code{LESIONS_BP}, \code{marker}, \code{areas}). \code{LESIONS_BP}
#'   (default 2000) is the maximum bp distance between two probes for them to
#'   be in the same LESIONS enrichment window - replaces the legacy
#'   \code{sliding_window_size} probe-count parameter (removed in 0.99.2).
#'   \code{coverage_minimum} (default 80) is the minimum percentage of input
#'   positions that must be present in the reference annotation: the coverage
#'   charts are written on every run, and the run stops below this threshold
#'   Lower it explicitly for deliberate cross-technology runs.
#'   The per-sample statistics are no longer selected here: they are
#'   built on demand by \code{sem_study_summary_get(regions = ...)} and by
#'   \code{association_analysis(scope = "SAMPLE")} over the region classes that
#'   call declares, so a region class that was not foreseen at run time costs one
#'   scan instead of a whole rerun. Each position is counted once, even when it is annotated to
#'   several genes.
#'
#' @return Invisibly \code{NULL}; writes output files to \code{result_folder}.
#'
#' @examples
#' # Stub: see vignette('imprinting-disorders', package = 'SEMseeker') for a
#' # runnable Beckwith-Wiedemann workflow on the GSE133774 subset.
#' invisible(NULL)
#' \dontrun{
#' # Bedmethyl (Nanopore / modkit):
#' semseeker(
#'   input = list.files("bedmethyl/", pattern = "\\.bed$", full.names = TRUE),
#'   sample_sheet = ss,
#'   result_folder = tempdir(),
#'   tech = "LONGREAD",
#'   genome_build = "hg38"
#' )
#'
#' # Illumina beta matrix:
#' semseeker(
#'   input = beta_matrix,
#'   sample_sheet = ss,
#'   result_folder = tempdir()
#' )
#'
#' # WGBS coordinate data frame:
#' semseeker(
#'   input = wgbs_df,              # columns: CHR, START, END, sample1, ...
#'   sample_sheet = ss,
#'   result_folder = tempdir(),
#'   tech = "WGBS",
#'   genome_build = "hg38"
#' )
#' }
#'
#' @export
semseeker <- function(input,
                      sample_sheet,
                      result_folder,
                      input_type = c("auto", "bedmethyl", "coord_df", "matrix"),
                      tech = NULL,
                      genome_build = NULL,
                      reference_mode = NULL,
                      ...) {

  input_type <- match.arg(input_type)

  # ---- Step 0: the assembly of the run, refused before any folder exists --
  genome_build <- .sem_genome_build_resolve(input, input_type, tech, genome_build, result_folder)
  .sem_region_check(list(...)[["areas"]], list(...)[["subareas"]], genome_build)
  # The roles of the samples, checked before anything exists as well, so that
  # a refused sheet writes nothing.
  reference_mode <- sem_reference_mode_resolve(sample_sheet, reference_mode, list(...)[["bulk_population"]])

  # ---- Step 1: core_env_init FIRST - cleans folder (start_fresh), sets up
  #      parallel plan, configures session. Must happen before any
  #      data processing or file I/O. -----------------------------------
  core_env_init(
    result_folder = result_folder,
    tech          = if (is.null(tech)) "" else tech,
    genome_build  = genome_build,
    ...
  )

  # Set on every run, never inherited: a session option is kept while it is
  # set, and a mode left by an earlier run in the same process would judge
  # these samples on the other thresholds.
  ssEnv <- core_env_get()
  ssEnv$reference_mode <- reference_mode
  core_env_update(ssEnv)
  sem_reference_mode_record(ssEnv$result_folderData, reference_mode)

  # ---- Step 3: normalise input to SEMseeker signal_data ----------------
  # Values are passed through unchanged. The beta-vs-M-value flag is
  # detected and stored downstream by core_meth_tech_get() (ssEnv$beta).
  signal_data <- .sem_input_dispatch(input, input_type)

  # ---- Step 4: delegate to core pipeline -------------------------------
  sem_pipeline_run(
    sample_sheet  = sample_sheet,
    signal_data   = signal_data,
    result_folder = result_folder
  )
}

# --- Internal helpers --------------------------------------------------------

#' @keywords internal
.sem_input_dispatch <- function(input, input_type) {

  # Auto-detect when requested
  if (identical(input_type, "auto")) {
    input_type <- .sem_input_type_detect(input)
  }

  signal_data <- switch(
    input_type,
    bedmethyl = io_bedmethyl_read(input),
    coord_df  = io_signal_input_normalize(input),
    matrix    = input,
    stop(".sem_input_dispatch(): unknown input_type '", input_type, "'.")
  )

  # coord_df path: io_signal_input_normalize() returns probe-ID-indexed df already
  # bedmethyl path: returns coord df → also run through io_signal_input_normalize
  if (identical(input_type, "bedmethyl")) {
    signal_data <- io_signal_input_normalize(signal_data)
  }

  signal_data
}

#' @keywords internal
.sem_input_type_detect <- function(input) {
  # List of inputs → apply per element; dispatcher delegates one-by-one
  # (sem_pipeline_run itself iterates lists, so we just need each element
  # normalised before being wrapped again.)
  if (is.character(input)) {
    exts <- tolower(tools::file_ext(input))
    if (all(exts %in% c("bed", "tsv", "bedmethyl", "gz")))
      return("bedmethyl")
    stop(".sem_input_type_detect(): character input with unsupported extensions: ",
         paste(unique(exts), collapse = ", "))
  }
  if (is.data.frame(input) && io_coord_is_format(input))
    return("coord_df")
  if (is.matrix(input) || is.data.frame(input))
    return("matrix")
  stop(".sem_input_type_detect(): cannot infer input_type for object of class '",
       class(input)[1L], "'. Pass input_type explicitly.")
}

#' Fix the one assembly a run works on
#'
#' Every position SEMseeker writes is a coordinate, so the assembly is part of
#' its identity. An Illumina manifest carries its own assembly; a coordinate
#' input carries none that SEMseeker could read, and a silent default would
#' label the coordinates of another assembly.
#'
#' @param input the \code{input} of \code{semseeker()}: one source or a list of
#'   sources, one per batch.
#' @param input_type the \code{input_type} of \code{semseeker()}, already matched;
#'   \code{"auto"} is resolved here per source.
#' @param tech the declared technology, or \code{NULL} when it is left to
#'   auto-detection.
#' @param genome_build the assembly the user declared, or \code{NULL}.
#' @param result_folder the result folder of the run; when it already holds a
#'   run, its recorded assembly stands for an undeclared one, and
#'   core_env_init() refuses a different one.
#' @return The assembly of the run, a single string.
#' @keywords internal
.sem_genome_build_resolve <- function(input, input_type, tech, genome_build, result_folder = NULL) {
  if (is.null(genome_build))
    genome_build <- core_result_folder_genome_build_get(result_folder)
  allowed_builds <- .SS_DEFAULTS$genome_build$choices
  if (!is.null(genome_build) && !(length(genome_build) == 1L && genome_build %in% allowed_builds))
    stop("genome_build must be one of ", paste0("'", allowed_builds, "'", collapse = ", "), "; got '",
         paste(genome_build, collapse = "', '"), "'.", call. = FALSE)

  sources <- if (is.list(input) && !is.data.frame(input)) input else list(input)
  source_kinds <- vapply(sources, .sem_input_source_kind_get, character(1), input_type = input_type, tech = tech)

  if (any(source_kinds == "coordinates") && is.null(genome_build))
    stop("genome_build is required for coordinate input (bedmethyl, WGBS, long reads): declare the assembly ",
         "the reads were aligned to, e.g. genome_build = 'hg38'.", call. = FALSE)

  if (any(source_kinds == "illumina")) {
    # the manifest of each Illumina source, from tech when declared, else from
    # its probe ids: the 450K and EPIC v1 manifests are hg19, the EPIC v2 and
    # MSA manifests hg38, the MM285 manifest mm10, and the run works on the
    # assembly of its manifest.
    manifests <- if (!is.null(tech) && tech %in% names(.ANNO_PKGS)) {
      .ANNO_PKGS[[tech]]
    } else {
      source_techs <- vapply(sources[source_kinds == "illumina"], function(one_input) {
        row_ids <- if (is.data.frame(one_input) && "PROBE" %in% colnames(one_input)) one_input$PROBE else rownames(one_input)
        .anno_manifest_tech_detect(row_ids, genome_build)
      }, character(1))
      if (any(source_techs == ""))
        stop("no installed Illumina annotation package holds the probe ids of the input; install the manifest of the ",
             "array (for instance BiocManager::install('", .ANNO_PKGS[["K935"]], "') for EPIC v2), or declare tech.",
             call. = FALSE)
      unname(.ANNO_PKGS[unique(source_techs)])
    }
    manifest_techs <- if (!is.null(tech) && tech %in% names(.ANNO_PKGS)) tech else unique(source_techs)
    # a declared MM285 skips the detection, so its cache is checked here,
    # before any folder exists
    for (manifest_tech in manifest_techs)
      if (identical(.ANNO_PKGS[[manifest_tech]], "sesameData") && !.anno_manifest_available_check(manifest_tech))
        stop(.anno_manifest_cache_message_write(manifest_tech), call. = FALSE)
    manifest_build <- unique(unname(.ANNO_BUILD[manifest_techs]))
    if (length(manifest_build) != 1L)
      stop("the Illumina sources come from arrays on different assemblies (", paste(manifests, collapse = ", "),
           "); run each assembly separately, since probe coordinates do not cross assemblies.", call. = FALSE)
    if (!is.null(genome_build) && !identical(genome_build, manifest_build))
      stop("genome_build = '", genome_build, "' does not match the Illumina manifest (",
           paste(manifests, collapse = ", "), "), whose coordinates are ", manifest_build,
           ". Omit genome_build, or lift the data over to ", genome_build,
           " and pass it as coordinates.", call. = FALSE)
    genome_build <- manifest_build
  }
  genome_build
}

#' Refuse region classes SEMseeker does not build
#'
#' Checked before any folder exists: an unknown area or subarea used to reach
#' the end of core_env_init() as an unrecognised argument, after the folder and
#' its session had been created.
#'
#' @param areas the \code{areas} passed to \code{semseeker()}, or \code{NULL}
#'   for the default set; \code{"ALL"} asks for every area.
#' @param subareas the \code{subareas} passed to \code{semseeker()}, or
#'   \code{NULL}; \code{"ALL"} asks for every subarea.
#' @param genome_build the assembly of the run; areas without a reference
#'   source on it (\code{.AREAS_UNAVAILABLE_BY_BUILD}) are refused. \code{NULL}
#'   checks the names only.
#' @return Invisibly \code{NULL}; stops naming the unknown values and the
#'   values allowed.
#' @keywords internal
.sem_region_check <- function(areas, subareas, genome_build = NULL) {
  unavailable_areas <- intersect(areas, anno_area_unavailable_list(genome_build))
  if (length(unavailable_areas) > 0L)
    stop("areas: ", paste0("'", unavailable_areas, "'", collapse = ", "), " cannot be built on ", genome_build,
         ": no reference source of CpG islands is available for that assembly. Leave it out of areas.", call. = FALSE)
  allowed <- util_area_subarea_allowed_get()
  allowed_areas <- setdiff(unique(allowed$AREA), "POSITION")
  unknown_areas <- setdiff(areas, c(allowed_areas, "POSITION", "ALL"))
  if (length(unknown_areas) > 0L)
    stop("areas: SEMseeker builds no area ", paste0("'", unknown_areas, "'", collapse = ", "), ". Allowed: ",
         paste(allowed_areas, collapse = ", "), ", or 'ALL'.", call. = FALSE)
  allowed_subareas <- unique(allowed$SUBAREA)
  unknown_subareas <- setdiff(subareas, c(allowed_subareas, "ALL"))
  if (length(unknown_subareas) > 0L)
    stop("subareas: SEMseeker builds no subarea ", paste0("'", unknown_subareas, "'", collapse = ", "), ". Allowed: ",
         paste(allowed_subareas, collapse = ", "), ", or 'ALL'.", call. = FALSE)
  invisible(NULL)
}

#' Tell an Illumina source from a coordinate source
#'
#' @param one_input one source of \code{semseeker()}: file paths, a data frame
#'   or a matrix.
#' @param input_type as in \code{.sem_genome_build_resolve()}.
#' @param tech as in \code{.sem_genome_build_resolve()}.
#' @return \code{"illumina"} or \code{"coordinates"}.
#' @keywords internal
.sem_input_source_kind_get <- function(one_input, input_type, tech) {
  if (!is.null(tech) && nzchar(tech))
    return(if (tech %in% names(.ANNO_PKGS)) "illumina" else "coordinates")
  source_type <- if (identical(input_type, "auto")) .sem_input_type_detect(one_input) else input_type
  if (!identical(source_type, "matrix"))
    return("coordinates")
  # a matrix keyed by CHR_START is coordinate data, as core_meth_tech_get() reads it
  # an EPIC v2 id ("cg25324105_BC11") carries an underscore too, so the whole id is matched
  if (anno_probe_id_coordinate_is(rownames(one_input))) "coordinates" else "illumina"
}
