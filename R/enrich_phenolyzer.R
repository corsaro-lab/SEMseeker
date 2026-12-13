enrich_phenolyzer_run <- function(study,
  disease,phenolyzer_folder_bin,minimum_score = 0.5, statistic_parameter = "",
  adjust_per_area = FALSE, adjust_globally = FALSE,adjustment_method = "BH", pvalue_column="PVALUE_ADJ_ALL_BH",
  inference_detail, significance = TRUE)
{

  # what an enrichment can be about is declared once, not written
  # out again here. A pathway is a set of genes, so the input is one row
  # per gene (SCOPE = INSTANCE) of the GENE region class.
  .enrich_in <- enrich_input_invariant_get()

  # start_fresh <- FALSE
  # ssEnv <- core_env_init( result_folder =  result_folder, maxResources =  maxResources, parallel_strategy  =  parallel_strategy, start_fresh = start_fresh, ...)
  ssEnv <- core_env_get()
  pvalue_column <- core_name_clean(pvalue_column)

  # check existence of phenolyzer
  if (!file.exists(phenolyzer_folder_bin))
  {
    core_log_event_write("ERROR: ", format(Sys.time(), "%a %b %d %X %Y"), " Phenolyzer not found in ",phenolyzer_folder_bin)
    return()
  }

  tmp <- tempdir()

  #
  diseases <- enrich_disease_get(disease =  disease,vocabulary =  "HPO")
  disease_label <- gsub(":","_",disease)

  if (is.null(nrow(diseases)))
  {
    core_log_event_write("ERROR: ", format(Sys.time(), "%a %b %d %X %Y"), " No disease found for ",disease_label)
    return()
  }

  keys <- unique(ssEnv$keys_for_pathway)

  if(ssEnv$showprogress)
    progress_bar <- progressr::progressor(along = seq_len(nrow(keys)))
  else
    progress_bar <- ""

  diseases_summary <- data.frame()
  seq <-0
  for(i in seq_len(nrow(keys)))
  {
    random_string <- stringi::stri_rand_strings(1, 7, pattern = "[A-Za-z0-9]")
    tempFolder <- io_folder_create(tmp,c("/semseeker/",random_string))

    if(ssEnv$showprogress)
      progress_bar(sprintf("Searching for disease using phenolyzer: %s",keys[i,]$COMBINED))
    key <- paste(keys[i,]$FIGURE,keys[i,]$MARKER,keys[i,]$AREA,keys[i,]$SUBAREA, sep="_")

    base_path <- io_folder_create(ssEnv$result_folderPhenotype,c("phenolyzer",util_condition_folder_get(inference_detail$areas_sql_condition)))
    path <- io_folder_create(baseFolder = base_path, subFolders = "scores")
    annotated_gene_file <- file.path(tempFolder,"ex8.annotated_gene_scores")
    enrich_analysis_name_compose <- enrich_analysis_name_compose( inference_detail = inference_detail,key = keys[i,], prefix="",suffix=paste("_",disease_label,"_gene_scores",sep=""), pvalue_column=pvalue_column, ssEnv$alpha, significance)
    phenotype_report_path <- io_file_path_build(path,enrich_analysis_name_compose,"csv")
    #
    if(file.exists(phenotype_report_path))
      next

    results_inference <- assoc_results_get(
      inference_detail =  inference_detail,
      marker = keys[i,"MARKER"],
      # neither coordinate was declared here, so this read took the
      # GENE default and every scope - the collapsed rows included. A pathway
      # needs a p-value per gene; a per-sample burden has no genes to list.
      area  = .enrich_in$area,
      scope = .enrich_in$scope,
      pvalue_column=  pvalue_column,
      adjustment_method= adjustment_method,
      significance = TRUE)

    if (nrow(results_inference)==0)
      next

    if(keys[i,]$SUBAREA=="ALL_SUBAREAS")
      gene_set <- results_inference[results_inference$SUBAREA!="WHOLE",]
    else
      gene_set <- results_inference[results_inference$SUBAREA==keys[i,]$SUBAREA,]

    if(keys[i,]$FIGURE=="HYPER_HYPO")
      gene_set <- results_inference[results_inference$FIGURE=="HYPER" | results_inference$FIGURE=="HYPO",]
    else
      gene_set <- results_inference[results_inference$FIGURE==keys[i,]$FIGURE,]

    colnames(gene_set) <- c("AREA_OF_TEST",pvalue_column)
    gene_set <- gene_set[order(gene_set[,pvalue_column]),]

    if (nrow(results_inference)==0)
      next

    enrich_analysis_name_compose <- enrich_analysis_name_compose( inference_detail = inference_detail,key = keys[i,], prefix="",suffix=disease_label, pvalue_column=pvalue_column, ssEnv$alpha, significance)
    phenotype_report_path <- io_file_path_build(base_path,enrich_analysis_name_compose,"csv")

    if(statistic_parameter!="")
      gene_set <- results_inference[,c("AREA_OF_TEST",statistic_parameter,pvalue_column)]
    else
      gene_set <- results_inference[,c("AREA_OF_TEST",pvalue_column)]
    gene_set <- na.omit(gene_set)

    if(nrow(gene_set)<2)
      next

    gene_set <- aggregate(gene_set[,pvalue_column], by = list(gene_set$AREA_OF_TEST), mean)
    colnames(gene_set) <- c("AREA_OF_TEST",pvalue_column)
    # reduce gene set to unique genes and taking the maximum pvalue
    gene_set <- gene_set[order(gene_set[,pvalue_column],decreasing = FALSE),]
    gene_set <- gene_set[!duplicated(gene_set$AREA_OF_TEST),]

    core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"), " Number of genes in the gene set: ",nrow(gene_set), " key: ", keys[i,])

    file_term <- file.path(tempFolder, paste0("term_",random_string,".txt"))
    file_genes <- file.path(tempFolder, paste0("genes_",random_string,".txt"))
    utils::write.table(unique(gene_set[,"AREA_OF_TEST"]), file_genes, quote = FALSE, row.names = FALSE, col.names = FALSE)
    utils::write.table(diseases, file_term, quote = FALSE, row.names = FALSE, col.names = FALSE)

    #
    nCore <-  ssEnv$parallel$nCore
    # perl disease_annotation.pl alzheimer -p -ph -logistic -out ex8 -addon DB_DISGENET_GENE_DISEASE_SCORE,DB_GAD_GENE_DISEASE_SCORE -addon_weight 0.25
    pcommand <-
      paste0(
        "cd ",
        tempFolder ,
        " && perl ", phenolyzer_folder_bin ,"disease_annotation.pl " ,
        " -p " ,file_term,
        " -f --gene " ,file_genes,
        " -wordcloud ",
        " -prediction -phenotype -logistic -out ex8 ",
        " -addon DB_DISGENET_GENE_DISEASE_SCORE,DB_GAD_GENE_DISEASE_SCORE -addon_weight 0.25 ",
        " -nproc ", nCore ,
        sep = ""
      )
    message(pcommand)
    try(
      {
        # sudo cpan App::cpanminus IO::String Bio::OntologyIO Graph::Directed JSON Parallel::ForkManager
        # biotools:phenolyzer
        # cpan Module::Name
        # cd /usr/local/lib/
        # git clone https://github.com/WGLab/phenolyzer.git
        # sudo cpan Bio::OntologyIO
        # sudo cpan Graph::Directed

        # perl /usr/local/lib/phenolyzer/disease_annotation.pl -p ./hypertension.txt  -f --gene ./genes_list.txt  -prediction -phenotype -logistic -out hypertension -addon DB_DISGENET_GENE_DISEASE_SCORE,DB_GAD_GENE_DISEASE_SCORE -addon_weight 0.25 -nproc 15

        null_device <- if (.Platform$OS.type == "windows") "NUL" else "/dev/null"
        message(pcommand)
        sink(null_device)
        # pcommand uses shell features ('cd ... && perl ...'); system2() does not
        # honour these directly, so route through the shell explicitly. Bioconductor
        # discourages bare system() in package code.
        shell_bin <- if (.Platform$OS.type == "windows") "cmd" else "bash"
        shell_arg <- if (.Platform$OS.type == "windows") "/c" else "-c"
        system2(shell_bin, c(shell_arg, pcommand))
        sink()
      }
    )

    annotated_gene_file <- file.path(tempFolder,"ex8.annotated_gene_list")
    if(!file.exists(annotated_gene_file))
    {
      core_log_event_write("INFO:" , format(Sys.time(), "%a %b %d %X %Y"), "No annotated gene file found !")
      next
    }

    annotated_genes <-  utils::read.csv2(annotated_gene_file, sep = "\t")
    annotated_genes_temp <- annotated_genes[annotated_genes$Status=="SeedGene",]

    if(nrow(annotated_genes_temp)==0)
      annotated_genes_temp <- annotated_genes[annotated_genes$Score>=minimum_score,]

    if(nrow(annotated_genes_temp)==0)
      next
    seq <- seq + 1
    if(nrow(annotated_genes)==0)
      next()

    annotated_genes$key <- key
    annotated_genes$seq <- seq
    annotated_genes$gene_count <- nrow(gene_set)
    annotated_genes$order <- seq_len(nrow(annotated_genes))
    annotated_genes$diseases <- paste(diseases$DISEASE, collapse = ";")

    enrich_analysis_name_compose <- enrich_analysis_name_compose( inference_detail = inference_detail,key = keys[i,], prefix="",suffix=paste("_", disease_label,"_report",sep=""), pvalue_column=pvalue_column, ssEnv$alpha, significance)
    path <- io_folder_create(baseFolder = base_path, subFolders = "summary")
    phenotype_report_path <- io_file_path_build(path,enrich_analysis_name_compose,"csv")
    utils::write.csv2(annotated_genes, phenotype_report_path)


    path <- io_folder_create(baseFolder = base_path, subFolders = "scores")
    annotated_gene_file <- file.path(tempFolder,"ex8.annotated_gene_scores")
    enrich_analysis_name_compose <- enrich_analysis_name_compose( inference_detail = inference_detail,key = keys[i,], prefix="",suffix=paste("_", disease_label,"_gene_scores",sep=""), pvalue_column=pvalue_column, ssEnv$alpha, significance)
    phenotype_report_path <- io_file_path_build(path,enrich_analysis_name_compose,"csv")
    file.copy(annotated_gene_file, phenotype_report_path, overwrite = TRUE)


    path <- io_folder_create(baseFolder = base_path, subFolders = "worldcloud")
    # copy all files ending with _wordcloud.png to the worldcloud folder
    wordcloud_files <- list.files(tempFolder, pattern = "_wordcloud.png", full.names = TRUE)
    for (w in seq_along(wordcloud_files))
    {
      wordcloud_file <- wordcloud_files[w]
      enrich_analysis_name_compose <- enrich_analysis_name_compose( inference_detail = inference_detail,key = keys[i,], prefix="",suffix=paste(disease_label,"_wordcloud",sep=""), pvalue_column=pvalue_column, ssEnv$alpha, significance)
      phenotype_report_path <- io_file_path_build(path,enrich_analysis_name_compose,"png")
      file.copy(wordcloud_file, phenotype_report_path, overwrite = TRUE)
    }

    # path <- io_folder_create(baseFolder = base_path, subFolders = "disease")
    # copy all files ending with _diseases.png to the worldcloud folder
    diseases_files <- list.files(tempFolder, pattern = "_diseases", full.names = TRUE)

    for (w in seq_along(diseases_files))
    {

      diseases_file <- diseases_files[w]
      disease_temp <- utils::read.csv2(diseases_file, sep = "\t", header = FALSE)
      colnames(disease_temp) <- c("Description","Score")
      disease_temp$key <- key
      disease_temp$HPO <- disease
      diseases_summary <- plyr::rbind.fill(diseases_summary, disease_temp)

      projectName <- enrich_analysis_name_compose( inference_detail = inference_detail,key = keys[i,], prefix="",suffix= disease_label  , pvalue_column=pvalue_column, as.numeric(ssEnv$alpha), significance)
      filenameResult <- io_file_path_build(base_path,projectName,"csv")
      utils::write.csv2(disease_temp, filenameResult)
    }

    # enrich_analysis_name_compose <- enrich_analysis_name_compose( inference_detail = inference_detail,key = keys[i,], prefix="",suffix=paste(disease,"_gene_cloud",sep=""), pvalue_column=pvalue_column, ssEnv$alpha)
    # cloud_gene_file <- file.path(tempFolder,"out.annotated_gene_scores")
    # file.copy(cloud_gene_file, phenotype_report_path, overwrite = TRUE)

    unlink(tempFolder, recursive = TRUE)
  }

  # family_test <- inference_detail$family_test
  # transformation_y <- inference_detail$transformation_y
  # significance_label <- ifelse(significance, "significant", "non_significant")
  # analysis_name <- paste("summary",pvalue_column, significance_label, ssEnv$alpha, as.character(transformation_y), as.character(family_test), sep="_")
  # phenotype_report_path <- io_file_path_build(base_path,analysis_name,"csv")
  # if(file.exists(phenotype_report_path))
  # {
  #   disease_temp <- utils::read.csv2(phenotype_report_path)
  #   diseases_summary <- plyr::rbind.fill(diseases_summary, disease_temp)
  # }
  # diseases_summary <- unique(diseases_summary)
  # write.csv2(diseases_summary, phenotype_report_path)
}

#' @importFrom doRNG %dorng%
#' @importFrom doFuture %dofuture%
enrich_phenolyzer_STRINGdb_run <- function(study,
  statistic_parameter="",disease,
  adjust_per_area = FALSE, adjust_globally = FALSE,adjustment_method = "BH", pvalue_column="PVALUE_ADJ_ALL_BH",
  inference_detail, significance = TRUE)
{

  #
  tmp <- tempdir()
  tempFolder <- paste(tmp,"/semseeker/",stringi::stri_rand_strings(1, 7, pattern = "[A-Za-z0-9]"),sep="")
  pvalue_column <- core_name_clean(pvalue_column)

  # start_fresh <- FALSE
  # ssEnv <- core_env_init(result_folder =  result_folder, maxResources =  maxResources, parallel_strategy  =  parallel_strategy, start_fresh = start_fresh, ...)
  ssEnv <- core_env_get()
  keys <- unique(ssEnv$keys_for_pathway)

  #check if optional package is installed
  if(!requireNamespace("STRINGdb", quietly = TRUE))
  {
    core_log_event_write("ERROR:", format(Sys.time(), "%a %b %d %X %Y"),"STRINGdb package is not installed. Please install STRINGdb package to use this function.")
    return()
  }

  total_progress <- nrow(keys)*nrow(inference_detail)
  progress <- 0

  if(ssEnv$showprogress)
    progress_bar <- progressr::progressor(along = seq_len(total_progress))
  else
    progress_bar <- ""

  string_db <- STRINGdb::STRINGdb$new(version="11.5", species=anno_organism_get()$taxonomy_id, # NCBI taxonomy id of the organism of the run
    score_threshold=400, input_directory="")

  for(id in seq_len(nrow(inference_detail)))
  {
    inference_detail <- inference_detail[id,]
    # foreach::foreach(i = 1:nrow(keys)) %dorng%
    for(i in seq_len(nrow(keys)))
    {
      seq <- 0
      progress <- progress + 1


      if(ssEnv$showprogress)
        progress_bar(sprintf("Searching for pathway using STRINGdb for %s",keys[i,]$COMBINED))

      key <- paste(keys[i,]$AREA,keys[i,]$SUBAREA,keys[i,]$MARKER,keys[i,]$FIGURE, sep="_")

      suffix <- ""
      if(statistic_parameter=="")
        suffix <- "without_signal_"

      enrich_analysis_name_compose <- enrich_analysis_name_compose(inference_detail, keys[i,],prefix ="", suffix= suffix , pvalue_column, ssEnv$alpha, significance)
      path <- io_folder_enrichment_get(inference_detail, "Phenolyzer_STRINGdb")
      pathway_report_path <- io_file_path_build(path,enrich_analysis_name_compose,"csv")

      if(file.exists(pathway_report_path))
      {
        pp <- utils::read.csv2(pathway_report_path,stringsAsFactors = FALSE)
        if(nrow(pp)==0)
          next
        enrich_result_save(pp, pathway_report_path, "STRINGdb", study = study)
        next
      }
      #### START LOAD PHENOLYZER
      # load prioritized gene by phenolyzer
      base_path <- io_folder_create(ssEnv$result_folderPhenotype,c("phenolyzer",util_condition_folder_get(inference_detail$areas_sql_condition)))
      enrich_analysis_name_compose <- enrich_analysis_name_compose( inference_detail = inference_detail,key = keys[i,], prefix="",suffix=paste("_", disease,"_report",sep=""), pvalue_column=pvalue_column, ssEnv$alpha, significance)
      path_phenolyzer <- io_folder_create(baseFolder = base_path, subFolders = "summary")
      phenotype_report_path <- io_file_path_build(path_phenolyzer,enrich_analysis_name_compose,"csv")

      if(!file.exists(phenotype_report_path))
      {
        core_log_event_write("ERROR: ", format(Sys.time(), "%a %b %d %X %Y"), " Phenotype report not found: ", phenotype_report_path)
        next
      }
      gene_set <- utils::read.csv2(phenotype_report_path,stringsAsFactors = FALSE)
      if(nrow(gene_set)==0)
        next
      core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"), " Number of genes in the gene set: ",nrow(gene_set), " key: ", keys[i,])
      # core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"), " Number of genes in the gene set (ENTREZ): ",nrow(gene_set), " key: ", keys[i,])
      if (length(gene_set$Gene)==0)
        next

      #### END LOAD PHENOLYZER

      gene_set <- unique(gene_set)
      gene_set <- gene_set[order(gene_set[,"Rank"],decreasing = FALSE),]
      key <- paste(keys[i,]$AREA,keys[i,]$SUBAREA,keys[i,]$MARKER,keys[i,]$FIGURE, sep="_")

      core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"), " Number of genes in the gene set: ",nrow(gene_set), " key: ", keys[i,])

      if(nrow(gene_set)<2)
        next

      core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"), " Started STRINGdb analysis")

      gene_set <- gene_set[,c("Gene")]
      gene_set <- data.frame(pvalue=NA,logfc=NA,gene=gene_set,stringsAsFactors = FALSE)

      colnames(gene_set) <- c("pvalue","logfc","gene")
      # Map the gene list to STRING IDs
      mapped_genes <- string_db$map(gene_set, "gene")

      result_pathway <- string_db$get_enrichment(mapped_genes$STRING_id)
      if(nrow(result_pathway)==0)
        next
      result_pathway$key <- key

      # Assume total background number of genes (for Homo sapiens) is available
      # For example, let's assume the total background number of genes is 20000
      total_background_genes <- 20000

      # Calculate fold result_pathway
      result_pathway$expected_count <- (length(mapped_genes$STRING_id) * result_pathway$number_of_genes_in_background) / total_background_genes
      result_pathway$fold_enrichment <- result_pathway$number_of_genes / result_pathway$expected_count


      core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"), " Done STRINGdb analysis")


      if(exists("result_pathway"))
      {
        enrich_result_save(pp, pathway_report_path, "STRINGdb", study = study)
      }
    }

  }
}

enrich_phenolyzer_WebGestalt_run <- function(study,
  types=c("BP","MF"),  enrich_methods = c("ORA"),disease,
  adjust_per_area = FALSE, adjust_globally = FALSE,adjustment_method = "BH", pvalue_column="PVALUE_ADJ_ALL_BH",
  inference_detail,significance)
{

  #
  # start_fresh <- FALSE
  # ssEnv <- core_env_init( result_folder =  result_folder, maxResources =  maxResources, parallel_strategy  =  parallel_strategy, start_fresh = start_fresh, ...)
  ssEnv <- core_env_get()
  pvalue_column <- core_name_clean(pvalue_column)
  keys <- unique(ssEnv$keys_for_pathway)
  path <- io_folder_enrichment_get(inference_detail, "Phenolyzer_WebGestalt")
  tmp <- tempdir()
  tempFolder <- io_folder_create(tmp,c("/semseeker/",stringi::stri_rand_strings(1, 7, pattern = "[A-Za-z0-9]")))


  #check if optional package is installed
  if(!requireNamespace("WebGestaltR", quietly = TRUE))
  {
    core_log_event_write("ERROR: ", format(Sys.time(), "%a %b %d %X %Y"), " WebGestaltR package is not installed. Please install WebGestaltR package to use this function")
    return()
  }

  if(ssEnv$showprogress)
    progress_bar <- progressr::progressor(along = seq_len(nrow(keys)*length(types)*length(enrich_methods)))
  else
    progress_bar <- ""

  for (i in seq_len(nrow(keys)))
  {
    for( t in seq_along(types))
    {
      type <- types[t]
      for ( em in seq_along(enrich_methods))
      {
        projectName <- enrich_analysis_name_compose( inference_detail = inference_detail,key = keys[i,], prefix="",suffix=""  ,
          pvalue_column=pvalue_column, as.numeric(ssEnv$alpha), significance)
        filenameResult <- io_file_path_build(path,projectName,"csv")

        # if(file.exists(filenameResult))
        #   next
        if(file.exists(filenameResult))
        {
          pp <- utils::read.csv2(filenameResult,stringsAsFactors = FALSE)
          if(nrow(pp)==0)
            next
          enrich_result_save(pp, filenameResult, "WebGestalt", study = study)
          next
        }

        enrich_method <- enrich_methods[em]
        if(ssEnv$showprogress)
          progress_bar(sprintf("Searching for disease using WebGestalt: %s with %s and %s",keys[i,]$COMBINED,enrich_method,type))

        key <- paste(keys[i,]$FIGURE,keys[i,]$MARKER,keys[i,]$AREA,keys[i,]$SUBAREA, sep="_")


        #### START LOAD PHENOLYZER
        # load prioritized gene by phenolyzer
        base_path <- io_folder_create(ssEnv$result_folderPhenotype,c("phenolyzer",util_condition_folder_get(inference_detail$areas_sql_condition)))
        enrich_analysis_name_compose <- enrich_analysis_name_compose( inference_detail = inference_detail,key = keys[i,], prefix="",suffix=paste("_", disease,"_report",sep=""), pvalue_column=pvalue_column, ssEnv$alpha, significance)
        path_phenolyzer <- io_folder_create(baseFolder = base_path, subFolders = "summary")
        phenotype_report_path <- io_file_path_build(path_phenolyzer,enrich_analysis_name_compose,"csv")

        if(!file.exists(phenotype_report_path))
        {
          core_log_event_write("ERROR: ", format(Sys.time(), "%a %b %d %X %Y"), " Phenotype report not found: ", phenotype_report_path)
          next
        }
        gene_set <- utils::read.csv2(phenotype_report_path,stringsAsFactors = FALSE)
        if(nrow(gene_set)==0)
          next
        core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"), " Number of genes in the gene set: ",nrow(gene_set), " key: ", keys[i,])
        # core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"), " Number of genes in the gene set (ENTREZ): ",nrow(gene_set), " key: ", keys[i,])
        if (length(gene_set$Gene)==0)
          next

        #### END LOAD PHENOLYZER

        projectName <- enrich_analysis_name_compose( inference_detail = inference_detail,key = keys[i,], prefix="",suffix= paste(type,enrich_method, sep="_") , pvalue_column=pvalue_column, as.numeric(ssEnv$alpha), significance)
        geneFile <- file.path(system.file(package="WebGestaltR"),"extdata/interestingGenes.txt")
        utils::write.table(unique(gene_set$Gene),geneFile,row.names=FALSE,col.names = FALSE,quote =FALSE)

        enrichDataBase <- switch(
          type,
          "BP"="geneontology_Biological_Process",
          "MF"="geneontology_Molecular_Function"
        )

        # if(nrow(gene_set)<5)
        #   next


        enrichResult <- tryCatch({
          WebGestaltR::WebGestaltR(
            enrichMethod=enrich_method,
            organism=anno_organism_get()$webgestalt,
            enrichDatabase= enrichDataBase,
            interestGeneFile=geneFile,
            interestGeneType="genesymbol",
            referenceSet= "genome",
            isOutput=FALSE,
            outputDirectory= tempFolder,
            projectName= projectName,
            sigMethod ="top",
            fdrMethod = "BH",
            fdrThr = 1,
            topThr = 200,
            maxNum = 2000,
            minNum = 1
          )
        },
          catch = function(e) {
            core_log_event_write(paste("Error in WebGestaltR: ",e))
            NULL
          },
          finally = {
            # core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"), " WebGestaltR done for key: ", keys[i,])
          }
        )

        if(is.null(enrichResult))
          next

        if(nrow(enrichResult)==0)
          next
        enrichResult$ALPHA <- as.numeric(ssEnv$alpha)
        enrichResult$pvalue_column <- pvalue_column
        enrichResult$type <- type
        enrichResult$enrich_method <- enrich_method
        enrichResult$key <- key
        enrichResult$MARKER <- keys[i,]$MARKER
        enrichResult$FIGURE <- keys[i,]$FIGURE
        enrichResult$AREA <- keys[i,]$AREA
        enrichResult$SUBAREA <- keys[i,]$SUBAREA

        # format FDR to use scientific notation

        enrichResultToPlot <- utils::head(enrichResult, 15)
        # # browser
        # if(min(enrichResultToPlot$FDR) < as.numeric((ssEnv$alpha)))
        # {
        plotFileName <- io_file_path_build(path,projectName,ssEnv$plot_format)
        # grDevices::png(file= plotFileName, width=2048,height=2048, bg = "transparent")
        enrichResultToPlot <- as.data.frame(enrichResultToPlot)
        enrichResultToPlot <- enrichResultToPlot[order(enrichResultToPlot$expect),]


        # i think plot os too much
        # # Create a new column for bar colors based on the FDR condition
        # enrichResultToPlot <- enrichResultToPlot %>%
        #   plyr::mutate(bar_colors = ifelse(FDR < as.numeric(ssEnv$alpha), ssEnv$color_palette[1], ssEnv$color_palette[2]))
        #
        #
        # # Generate the ggplot
        # gg <- ggplot2::ggplot(enrichResultToPlot, ggplot2::aes(x = expect, y = reorder(description, expect), fill = bar_colors)) +
        #   ggplot2::geom_bar(stat = "identity", color = "black") +
        #   ggplot2::scale_fill_identity() +
        #   ggplot2::labs(
        #     title = paste0(keys[i, "AREA"], " ", keys[i, "SUBAREA"], " ", keys[i, "MARKER"], " ", keys[i, "FIGURE"], " ", pvalue_column),
        #     x = "Expected",
        #     y = ""
        #   ) +
        #   ggplot2::theme_minimal() +
        #   ggplot2::theme(
        #     axis.text.y = ggplot2::element_text(size = 12),
        #     axis.title.x = ggplot2::element_text(size = 12),
        #     plot.title = ggplot2::element_text(size = 16, hjust = 0.5),
        #     legend.position = "none"
        #   )
        #
        #
        # # Save the plot
        # ggplot2::ggsave(plotFileName, gg, width = 4096, height = 2048, units = "px", dpi = as.numeric(ssEnv$plot_resolution_ppi))

        file.remove(geneFile)
        unlink(geneFile)

        if(exists("enrichResult"))
          if(exists("enrichResultFinal"))
            enrichResultFinal <- rbind(enrichResultFinal,enrichResult)
        else
          enrichResultFinal <- enrichResult

      }
    }

    if(exists("enrichResultFinal"))
    {
      projectName <- enrich_analysis_name_compose( inference_detail = inference_detail,key = keys[i,], prefix="",suffix=""  , pvalue_column=pvalue_column, as.numeric(ssEnv$alpha), significance)
      filenameResult <- io_file_path_build(path,projectName,"csv")
      enrich_result_save(enrichResultFinal, filenameResult, "WebGestalt", study = study)
    }
  }
}


