# ---------------------------------------------------------------------------
# Module-private helpers and tables used by core_env_init()
#
# Refactor history:
# - 2026-05-31 phase 1: collapsed 5 repeated patterns (defaults table,
#   folders table, .core_log_info_write, Filter, .core_env_arg_pop). 223 -> 159 LOC.
# - 2026-05-31 phase 2: extracted 7 setup phases as .init_env_*() helpers.
#   159 -> ~40 LOC orchestrator; every helper is under the 50-LOC threshold.
#
# Behaviour is preserved end-to-end; only the shape changes. Existing
# tests in test-core_env.R, test-core_env-variable.R, test-core_log.R
# pass without modification.
# ---------------------------------------------------------------------------

# The assemblies a run accepts, one row each, with the organism-specific
# resources of the assembly (read by anno_organism_get()). The names of this
# table ARE the choices of genome_build below: an assembly is added with one
# row here, and the door cannot accept an assembly that has no organism.
# "legacy" is the human hg19 layout of results written before the assembly was
# recorded. The order of the rows is the order the door prints when it refuses.
.ORGANISM_BY_BUILD <- list(
  hg19   = list(name = "Homo sapiens", symbol_db = "org.Hs.eg.db", webgestalt = "hsapiens", taxonomy_id = 9606L),
  hg38   = list(name = "Homo sapiens", symbol_db = "org.Hs.eg.db", webgestalt = "hsapiens", taxonomy_id = 9606L),
  mm10   = list(name = "Mus musculus", symbol_db = "org.Mm.eg.db", webgestalt = "mmusculus", taxonomy_id = 10090L),
  legacy = list(name = "Homo sapiens", symbol_db = "org.Hs.eg.db", webgestalt = "hsapiens", taxonomy_id = 9606L)
)

# Areas SEMseeker cannot build on an assembly because no reference source is
# available for it. CpG islands of mm10: AnnotationHub carries the UCSC track
# for hg19 and mm9 but not for mm10 (queried on 2026-12-03), and no other
# source has been verified yet. An explicit request for such an area is refused
# before any folder exists; "ALL" means every area the assembly supports.
.AREAS_UNAVAILABLE_BY_BUILD <- list(mm10 = "ISLAND")

# Transcript database of each assembly, source of the GENE areas built from it.
.TXDB_PKGS <- list(
  hg19 = "TxDb.Hsapiens.UCSC.hg19.knownGene",
  hg38 = "TxDb.Hsapiens.UCSC.hg38.knownGene",
  mm10 = "TxDb.Mmusculus.UCSC.mm10.knownGene"
)

# The arrays, one name per manifest: the names of .ANNO_PKGS are the arrays
# SEMseeker reads, and .ANNO_BUILD and .ANNO_AREAS_FROM_ASSEMBLY use the same
# names (checked by a test). .ANNO_PKGS maps each to its annotation package.
# The order is the order of precedence when two manifests of the SAME assembly
# match the same number of probe ids (a 450K subset is also an EPIC subset):
# the older keys come first so that the detection of existing runs does not move.
# K935 is the EPIC v2 (about 930,000 probe ids, 937,000 on the product sheet),
# MSA the Infinium Methylation Screening Array; both manifests are hg38.
# MM285 is the Mouse Methylation BeadChip: no minfi-style annotation package
# exists for it, so its manifest is the ExperimentHub resource MM285.address
# shipped by sesameData (mm10), read by .anno_manifest_locations().
.ANNO_PKGS <- c(
  K850  = "IlluminaHumanMethylationEPICanno.ilm10b4.hg19",
  K450  = "IlluminaHumanMethylation450kanno.ilmn12.hg19",
  K27   = "IlluminaHumanMethylation27kanno.ilmn12.hg19",
  K935  = "IlluminaHumanMethylationEPICv2anno.20a1.hg38",
  MSA   = "IlluminaHumanMethylationMSAanno.ilm10a1.hg38",
  MM285 = "sesameData"
)

# Assembly of the coordinates of each array manifest: a run on an array works
# on it. Every value must be a name of .ORGANISM_BY_BUILD (checked by a test).
.ANNO_BUILD <- c(K850 = "hg19", K450 = "hg19", K27 = "hg19", K935 = "hg38", MSA = "hg38", MM285 = "mm10")

# Arrays whose manifest serves only to turn a probe id into a genomic position.
# Their areas (GENE, ISLAND) are built from the reference sources of the
# assembly, as for sequencing data, never from the manufacturer's labels: the
# EPIC v2 labels no intron (no "Body"), numbers exons ("exon_1" ... "exon_N"),
# has no "ExonBnd" and no side for shores and shelves; the MSA gives several
# island relations per probe. Measured on the 20a1 and ilm10a1 packages on
# 2026-12-03. The 27k, 450k and EPIC v1 keep the manufacturer's labels until the
# whole package moves to areas from the assembly.
# The MM285 manifest carries no region labels at all.
.ANNO_AREAS_FROM_ASSEMBLY <- c("K935", "MSA", "MM285")

# The columns that name a region class of a result: marker, figure, area and
# subarea. Their order is the order of the composed key (COMBINED).
.REGION_CLASS_COLS <- c("MARKER", "FIGURE", "AREA", "SUBAREA")

# Per-option defaults applied by .core_env_defaults_apply().
.SS_DEFAULTS <- list(
  verbosity              = list(value = 1),
  q_b_param              = list(value = data.frame("DELTAP_B"=4,"DELTARP_B"=4,"DELTAQ_Q"=4,"DELTARQ_Q"=4)),
  DELTAP_B               = list(value = 4),
  DELTARP_B              = list(value = 4),
  DELTAQ_Q               = list(value = 4),
  DELTARQ_Q              = list(value = 4),
  inpute                 = list(value = "none"),
  plot_format            = list(value = "png"),
  plot_resolution        = list(value = "print"),
  plot_resolution_ppi    = list(value = 600),
  alpha                  = list(value = 0.05),
  sex_chromosome_remove  = list(value = FALSE),
  opencl                 = list(value = FALSE),
  bonferroni_threshold   = list(value = 0.05),
  iqrTimes               = list(value = 3),
  LESIONS_BP             = list(value = 5000L),  # bp-based window radius. Default 5000 bp = 5 kbp (literature-aligned; review pending - Bock 2012, Jaffe 2012 bumphunter, Aryee 2014 minfi DMR).
  tech                   = list(value = ""),
  genome_build           = list(value = "hg19", choices = names(.ORGANISM_BY_BUILD)),
  showprogress           = list(value = FALSE),
  openai_api_key         = list(value = ""),
  multiple_test_adj      = list(value = "q", choices = c("BY","fdr","BH","bonferroni","q")),
  coverage_minimum       = list(value = 80),      # minimum % of input positions that must be present in the reference annotation; below it sem_coverage_gate() stops the run.
  bulk_population        = list(value = TRUE),   # vectorized population is the default (no per-sample bed dump). Set FALSE only to core_analysis_recover the legacy per-sample loop.
  memory_limit           = list(value = "50%")   # memory limit of the data engine (DuckDB syntax: "50%", "8GB", "500MiB"). A percentage is of the physical memory, detected by DuckDB on every system; half and not DuckDB's 80% because DuckDB exceeds its limit by up to 130%.
)

.SS_FOLDERS <- c(
  result_folderData       = "Data",
  result_folderChart      = "Chart",
  result_folderInference  = "Inference",
  result_folderEnrichment = "Enrichment",
  result_folderPhenotype  = "Phenotype",
  result_folderEuristic   = "Euristic",
  session_folder          = "Log"
)

.SS_FN_EXPORT <- c("sem_analyze_single_sample","sem_deltar_single_sample",
                   "io_dump_sample_as_bed_file", "sem_delta_single_sample",
                   "io_dir_check_and_create", "io_file_path_build",
                   "sem_analyze_single_sample_both", "anno_sort_by_chr_and_start",
                   "util_order_match_check", "sem_lesions_get", "sem_mutations_get")

.core_env_defaults_apply <- function(arguments, defaults) {
  for (key in names(defaults)) {
    d <- defaults[[key]]
    if (is.null(d$choices))
      arguments <- core_env_variable_set(arguments, key, d$value)
    else
      arguments <- core_env_variable_set(arguments, key, d$value, d$choices)
  }
  arguments
}

.core_env_arg_pop <- function(args, name, default) {
  val <- if (!is.null(args[[name]])) args[[name]] else default
  args[[name]] <- NULL
  list(value = val, args = args)
}

.core_env_init_warnings_silence <- function() {
  PKGs <- c("future","doRNG","doParallel","progressr","data.table","ggplot2","dplyr",
            "readr","readxl","stringr","tidyr","tibble","purrr","ggpubr","ggrepel","ggsci",
            "foreach","VennDiagram")
  invisible(lapply(PKGs, suppressWarnings(suppressMessages)))
  invisible(lapply(PKGs, suppressPackageStartupMessages))
}

.core_env_init_args_clean <- function(arguments) {
  if (length(arguments) > 0) {
    arguments <- lapply(arguments, function(x) if (is.character(x)) gsub(" ", "", x) else x)
    arguments <- lapply(arguments, function(x) if (is.character(x)) x[x != ""] else x)
    arguments <- arguments[vapply(arguments, function(x) length(x) > 0, logical(1))]
    arguments <- arguments[vapply(arguments, function(x) !is.null(x), logical(1))]
  }
  arguments[["areas_selection"]] <- NULL
  arguments
}

#' Refuse to change the assembly of a result folder
#'
#' Runs before the session is opened, so before start_fresh deletes anything:
#' a folder begun on one assembly is never reused, wiped or rewritten on
#' another; another assembly takes another folder.
#'
#' @param result_folder the folder the session is opened on.
#' @param declared_build the genome_build passed to core_env_init(), or
#'   \code{NULL} when none was passed (the recorded one is then kept).
#' @return Invisibly \code{NULL}; stops on a mismatch.
#' @keywords internal
.core_env_init_build_check <- function(result_folder, declared_build) {
  recorded_build <- core_result_folder_genome_build_get(result_folder)
  if (!is.null(recorded_build) && !is.null(declared_build) && !identical(as.character(declared_build), recorded_build))
    stop("'", result_folder, "' holds results on ", recorded_build, " and keeps that assembly for good; genome_build = '",
         declared_build, "' is refused, start_fresh included. Use a new result folder for ", declared_build, ".", call. = FALSE)
  invisible(NULL)
}

.core_env_init_session_bootstrap <- function(result_folder, start_fresh) {
  if (start_fresh) {
    core_folder_delete(result_folder)
    ssEnv <- list()
  } else if (dir.exists(result_folder)) {
    ssEnv <- core_env_get(result_folder)
  } else {
    ssEnv <- list()
  }
  ssEnv$session_id <- if (is.null(ssEnv$session_id)) 0 else ssEnv$session_id + 1
  ssEnv$session_folder <- io_dir_check_and_create(result_folder, c("Log"))
  ssEnv$seed <- 7658776
  core_env_update(ssEnv)
  ssEnv
}

.core_env_init_computed_defaults_apply <- function(arguments) {
  original_colors <- c('#b9e192', '#b3c7f7', '#f8b8d0','#f194b8', '#ffefb6', '#cfebb6','#b9ef92')
  original_colors <- rep(original_colors, 2)
  arguments <- core_env_variable_set(arguments, "color_palette", original_colors)
  darker_colors <- grDevices::adjustcolor(original_colors, alpha.f = 0.5)
  darker_colors <- c("blue","red","purple","green","yellow","orange","brown")
  arguments <- core_env_variable_set(arguments, "color_palette_darker", darker_colors)
  arguments <- core_env_variable_set(arguments, "cluster_workers", NULL)
  model_metrics <- toupper(as.vector(SEMseeker::metrics_properties$Metric))
  arguments <- core_env_variable_set(arguments, "model_metrics", model_metrics)
  arguments
}

.core_env_init_paths_setup <- function(ssEnv, result_folder) {
  tmp <- tempdir()
  ssEnv$temp_folder   <- paste(tmp, "/semseeker/",
                               stringi::stri_rand_strings(1, 7, pattern = "[A-Za-z0-9]"),
                               sep = "")
  ssEnv$result_folder <- result_folder
  # The process that opened the session. Multisession workers receive a copy of
  # the session and compare it with their own id: io_engine_connection() gives
  # a worker a share of the memory limit and one thread.
  ssEnv$main_process_id <- Sys.getpid()
  for (key in names(.SS_FOLDERS))
    ssEnv[[key]] <- io_dir_check_and_create(result_folder, .SS_FOLDERS[[key]])
  ssEnv
}

# The session copies the console to its log with a sink of its own. It used
# to drop whatever sink was active, the caller's included, and never closed
# its own: after a run the caller's output kept going to the log of a finished
# analysis, and the log file stayed open (R CMD check stops on a connection an
# example leaves open). The session now stacks its sink on top of any other,
# remembers that it opened it, and core_env_close() removes exactly that one.
.core_env_init_log_sink_setup <- function(session_folder) {
  if (identical(Sys.getenv("SEMSEEKER_CHILD"), "1")) return(invisible())
  # A nested open moves the log to the new session folder: its own sink is
  # replaced, nobody else's.
  .core_log_sink_close()
  file_name <- paste(as.character(Sys.info()["nodename"]), "_session_output.log", sep = "")
  sink(file.path(session_folder, file_name), split = TRUE, append = TRUE)
  assign("log_sink_depth", sink.number(), envir = .pkgglobalenv)
  invisible()
}

.core_env_init_progress_setup <- function(showprogress) {
  if (!showprogress) return(invisible())
  if (exists("cli", mode = "function", inherits = TRUE)) return(invisible())
  if (testthat::is_testing()) return(invisible())
  handler_settings <- progressr::handlers()
  if (!("cli" %in% handler_settings$handler)) {
    progressr::handlers(global = TRUE)
    progressr::handlers("cli")
  }
  invisible()
}

.core_env_init_args_validate <- function(arguments) {
  arguments <- Filter(function(x) !is.null(x) && !identical(x, character(0)), arguments)
  if (length(arguments) == 0) {
    return(invisible())
  }

  # Build "name = value" pairs so the diagnostic shows WHICH argument is
  # unrecognised, not just its value. Previously the error printed only
  # the values (e.g. "ERROR: This options are not recognized: FALSE"),
  # which made typos like `phenolyser = FALSE` undebuggable without
  # diving into the source.
  unknown_names <- names(arguments)
  pairs <- vapply(seq_along(arguments), function(i) {
    n <- if (!is.null(unknown_names) && nzchar(unknown_names[i]))
           unknown_names[i] else "?"
    v <- paste(format(arguments[[i]]), collapse = ", ")
    if (nchar(v) > 60) v <- paste0(substr(v, 1, 57), "...")
    sprintf("%s = %s", n, v)
  }, character(1))

  # Identify the user-facing caller (semseeker / association_analysis /
  # enrichment_analysis / ...) by walking up the call stack until we
  # leave the .init_env_* internals. This makes the error point at the
  # SEMseeker entry point the user actually called.
  caller <- "SEMseeker"
  for (depth in seq_len(20)) {
    parent <- tryCatch(sys.call(-depth), error = function(e) NULL)
    if (is.null(parent)) break
    fn <- tryCatch(deparse(parent[[1]])[1], error = function(e) "")
    if (!grepl("^(\\.init_env|core_env_init|eval|tryCatch|do\\.call|withCallingHandlers|sys\\.call|local|source|withVisible)", fn)) {
      caller <- fn
      break
    }
  }

  msg <- sprintf(
    paste0("Unrecognised argument(s) in call to %s():\n  %s\n",
           "Check spelling and case. Common causes: typo ",
           "(e.g. 'phenolyser' vs 'phenolyzer'), case mismatch ",
           "(e.g. 'stringdb' vs 'STRINGdb'), or a parameter renamed in a ",
           "newer SEMseeker version."),
    caller, paste(pairs, collapse = "\n  ")
  )
  .core_log_info_write(msg)
  stop(msg, call. = FALSE)
}

.core_env_init_dry_run_handle <- function(ssEnv) {
  knitr::kable(as.data.frame(ssEnv$keys_areas_subareas_markers_figures),
               format = "pipe", caption = "Selection:")
  message(ssEnv$keys_areas_subareas_markers_figures)
  stop("INFO: Dry run is requested. Exiting now.")
}

.core_env_init_kwargs_check <- function(args) {
  tryCatch(
    { test_it <- args },
    error = function(cond) {
      core_log_event_write("ERROR: ", format(Sys.time(), "%a %b %d %X %Y"),
                " Function's arguments must be passed explicitily !")
      core_log_event_write(cond)
      stop("Function's arguments must be passed explicitily !")
    }
  )
}

.core_env_init_focus_log <- function(ssEnv) {
  .core_log_info_write(" I will focus on:",
            paste(unique(ssEnv$keys_markers_figures$MARKER), collapse = " ", sep = " "),
            " due to ",
            paste(unique(ssEnv$keys_markers_figures$FIGURE), collapse = " ", sep = " "),
            " of ",
            paste(unique(ssEnv$keys_areas_subareas_markers_figures$AREA),
                  collapse = " ", sep = " "))
}

#' init ssEnvonment
#'
#' @param result_folder where result of semseeker will be stored
#' @param maxResources percentage of how many available cores will be used
#'   (default 90 percent, rounded to lowest integer)
#' @param ... additional session options, including:
#'   \describe{
#'     \item{\code{parallel_strategy}}{parallelisation strategy for \pkg{future}:
#'       \code{"sequential"} (default), \code{"multisession"}, \code{"multicore"},
#'       \code{"cluster"}}
#'     \item{\code{genome_build}}{reference genome assembly: \code{"hg19"},
#'       \code{"hg38"}, \code{"mm10"} or \code{"legacy"}. \code{semseeker()}
#'       fixes it from the manifest or from the user's declaration; called
#'       directly, the default is \code{"hg19"}. A folder that already holds a
#'       session keeps its recorded assembly: a different one is refused,
#'       \code{start_fresh} included. Stored in \code{ssEnv$genome_build} and
#'       written to session provenance metadata.}
#'     \item{\code{tech}}{override technology auto-detection: \code{"K850"},
#'       \code{"K935"} (EPIC v2), \code{"MSA"}, \code{"K450"}, \code{"K27"},
#'       \code{"WGBS"}, \code{"LONGREAD"}.
#'       Required for long-read data because LONGREAD cannot be distinguished from
#'       WGBS by probe-ID pattern alone.  Example:
#'       \code{core_env_init(folder, tech = "LONGREAD", genome_build = "hg38")}}
#'     \item{\code{memory_limit}}{memory limit of the data engine, in DuckDB
#'       syntax: \code{"50\%"} (default, half of the physical memory),
#'       \code{"8GB"}, \code{"500MiB"}. DuckDB can exceed it by up to 130\%,
#'       so it is not a hard ceiling. Each parallel worker takes an equal
#'       share of it.}
#'   }
#'
#' @return the working ssEnvonment
core_env_init <- function(result_folder, maxResources = 90, ...) {

  # First, before anything can attach a package: core_env_close() restores it.
  .core_search_path_record()
  gc()
  .core_env_init_kwargs_check(list(...))
  withr::local_options(list(digits = 22))
  .core_env_init_warnings_silence()

  arguments <- .core_env_init_args_clean(list(...))
  popped       <- .core_env_arg_pop(arguments, "start_fresh", FALSE)
  start_fresh  <- popped$value
  arguments    <- popped$args
  .core_env_init_build_check(result_folder, arguments[["genome_build"]])
  ssEnv        <- .core_env_init_session_bootstrap(result_folder, start_fresh)

  arguments <- .core_env_defaults_apply(arguments, .SS_DEFAULTS)
  if (!is.null(ssEnv$openai_api_key) && nzchar(ssEnv$openai_api_key))
    message("SEMseeker: set OPENAI_API_KEY in your environment to enable OpenAI features.")
  arguments <- .core_env_init_computed_defaults_apply(arguments)

  ssEnv     <- core_env_get()
  popped    <- .core_env_arg_pop(arguments, "dry_run", FALSE)
  dry_run   <- popped$value
  arguments <- popped$args
  if (dry_run) ssEnv$verbosity <- 4

  .core_log_info_write(" data will saved in this folder:", result_folder)
  ssEnv <- .core_env_init_paths_setup(ssEnv, result_folder)
  .core_env_init_log_sink_setup(ssEnv$session_folder)

  arguments <- util_keys_create(ssEnv, arguments)
  ssEnv     <- core_env_get()
  ssEnv$functionToExport <- .SS_FN_EXPORT
  .core_env_init_progress_setup(ssEnv$showprogress)

  arguments <- core_env_variable_set(arguments, "maxResources", maxResources)
  arguments <- core_env_variable_set(arguments, "parallel_strategy", "sequential")

  # Flush BEFORE the workers exist, not after. core_env_variable_set() no longer
  # writes to disk on every option (it used to, and that was most of the cost of
  # this function), so the session file is stale at this point; multisession
  # workers rebuild ssEnv by reading it, and core_parallel_session_open() is where
  # they are spawned. The final flush at the end of this function is too late
  # for them.
  core_env_update(core_env_get())

  core_parallel_session_open()
  ssEnv <- core_env_get()

  .core_env_init_focus_log(ssEnv)
  .core_env_init_args_validate(arguments)
  # one-line WARNING when R is linked against a single-thread BLAS.
  # Hot for the batch families (limma_/voom_) - solve()/crossprod()
  # inside lmFit scale ~linearly with cores on Accelerate/OpenBLAS/MKL.
  .core_blas_single_thread_warn()
  if (dry_run) .core_env_init_dry_run_handle(ssEnv)

  core_env_update(ssEnv)
  return(ssEnv)
}

core_env_close <- function()
{

  ssEnv <- tryCatch(core_env_get(), error = function(e) NULL)

  # Closing what is not open is not an error. Once a close empties the session
  # this becomes reachable, and it is reached often: these tests close in the
  # body and again from on.exit(), and a caller is entitled to close defensively.
  if (is.null(ssEnv) || length(ssEnv) == 0L) {
    .core_search_path_restore()
    .core_log_sink_close()
    return(invisible(NULL))
  }

  if (ssEnv$showprogress)
    progressr::handlers()

  # build all the folder tree in result_folder

  core_folder_empty_remove(ssEnv$result_folder)

  future::plan( future::sequential)
  # The packages the parallel loops attached to the caller's session go, now
  # that no loop can need them, and while the log can still say if one stays.
  .core_search_path_restore()
  # Before the temporary folder goes: the data engine spills inside it.
  io_engine_disconnect()
  unlink(ssEnv$temp_folder,recursive=TRUE)
  core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"), " Job Completed !")
  core_log_event_write("DEBUG: --------------------------------------------------------------")
  # After the last log line: the sink copies the console to the session log,
  # and the caller's console must be theirs again once the run is over.
  .core_log_sink_close()

  # A close that leaves the session in memory closes nothing. The session is what
  # identifies an analysis, so the next read without a folder would be answered
  # with this one, and a caller that forgot to initialise would receive a stale
  # session instead of a failure. Emptied to the same value .onLoad() leaves.
  #
  # Last, and not earlier: the two log events above resolve their file through the
  # session, and core_log_event_write() swallows that lookup error, so emptying before
  # them would not fail. It would silently stop writing the log.
  assign("ssEnv", list(), envir = .pkgglobalenv)

  invisible(NULL)
}

core_env_get <- function(result_folder=NULL)
{

  # try from environment
  ssEnv <- .pkgglobalenv$ssEnv

  # When a folder is named, the folder identifies the session. An in-memory
  # session belonging to a DIFFERENT folder is not a recovery of this one: it is
  # the previous analysis still standing, and its options would be inherited by
  # an analysis that never asked for them. That is silent: no message, and the
  # second analysis runs with the first one's parameters.
  #
  # Resuming still works, because resuming means the same folder and the folders
  # then match. A session whose result_folder is not set yet is left alone: that
  # is the window inside core_env_init() before the paths are assigned.
  if (!is.null(result_folder) && !is.null(ssEnv) && length(ssEnv) > 0 &&
      !is.null(ssEnv$result_folder) &&
      !.core_folder_is_same(ssEnv$result_folder, result_folder))
    ssEnv <- NULL

  session_folder <- file.path(result_folder,"/Log/session_info.rds")
  # try from file
  # `&&` and not `&`: with no folder named, file.path(NULL, ...) is character(0)
  # and so is file.exists() of it, so the non-short-circuiting form evaluated to
  # logical(0) and `if` raised "argument is of length zero" instead of the message
  # below. That branch was unreachable while a session was always left in memory;
  # emptying the session on close makes it the ordinary path.
  if (is.null(ssEnv) | length(ssEnv)==0)
    if(!is.null(result_folder) && file.exists(session_folder))
      ssEnv <- readRDS( file.path(session_folder))

  # try from doFuture
  # if (is.null(ssEnv) | length(ssEnv)==0)
  #   ssEnv <- getOption("ssEnv")

  if (is.null(ssEnv) | length(ssEnv)==0) {
    if (!is.null(result_folder))
      return(list())
    stop("core_env_get called without result folder!")
  }

  return(ssEnv)

}

#' Persist the session environment
#'
#' Stores ssEnv into `.pkgglobalenv` (in-memory cache, always) and optionally
#' onto disk as `session_info.rds` and `<YYYY-MM-DD>_session_info.rds` inside
#' `ssEnv$session_folder`.
#'
#' **Hot-path callers (inside foreach loops) MUST pass `save_to_disk = FALSE`**
#' to avoid hammering the disk with one 15 MB rds write per gene per worker.
#' The on-disk persistence is meant for end-of-job snapshots, not per-iteration
#' state syncs: the split exists because per-iteration writes were a
#' measured performance regression.
#'
#' @param ssEnv list. Session environment.
#' @param save_to_disk logical. If TRUE (default, backward-compatible) writes
#'   the session to disk as well as in-memory. If FALSE, only updates the
#'   in-memory cache - fast path for worker bodies inside `foreach \%dorng\%`.
#'
#' @return ssEnv, invisibly.
#' @keywords internal
core_env_update <- function(ssEnv, save_to_disk = TRUE)
{
  if (is.null(ssEnv) | length(ssEnv)==0)
    stop("DEBUG: I'm STOPPING HERE! You called update session info without ssEnv!")

  # save to environment (always; this is what core_env_get() reads first)
  assign("ssEnv", ssEnv, envir=.pkgglobalenv)

  if (save_to_disk) {
    saveRDS(ssEnv, file.path(ssEnv$session_folder,"session_info.rds"))
    today <- Sys.Date()
    saveRDS(ssEnv, file.path(ssEnv$session_folder,paste0(today, "_session_info.rds", sep="")))
  }

  return(ssEnv)
}

core_env_variable_set <- function(arguments, var_name, var_default_value, check_values=NULL)
{


  ssEnv <- core_env_get()
  if(is.null(ssEnv[[var_name]]))
    ssEnv[[var_name]]  <- var_default_value

  if(!is.null(arguments[[var_name]]))
  {
    if(any(arguments[[var_name]]=="DEFAULT"))
      ssEnv[[var_name]]  <- var_default_value
    else
      ssEnv[[var_name]]  <- arguments[[var_name]]
  }
  # In memory only. This runs once per option, about twenty times per
  # core_env_init(), and core_env_update() writes the WHOLE session
  # twice per call. That was ~40 writes of the entire ssEnv per initialisation,
  # and it is what made core_env_init() take 287 s once the probe annotation had
  # been built, against 0.8 s before it. The annotation no longer lives in ssEnv,
  # so the file is small again, but writing it per option was never the right
  # shape: the caller flushes once, when it is done setting options.
  core_env_update(ssEnv, save_to_disk = FALSE)
  core_log_event_write("INFO:",format(Sys.time(), "%a %b %d %X %Y"), " " , var_name ," ",  ssEnv[[var_name]])

  if(!is.null(check_values))
  {
    values <- arguments[[var_name]]
    unknown_options <- values[!values %in% check_values]
  }
  else
  {
    unknown_options <- NULL
  }

  # remove from arguments var_name
  arguments[[var_name]] <- unknown_options

  return(arguments)
}
