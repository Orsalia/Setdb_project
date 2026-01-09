#!/usr/bin/env Rscript
# main.R - Single-Cell Analysis Pipeline Orchestrator
# Purpose: Execute complete single-cell RNA-seq analysis workflow

# Suppress startup messages
suppressPackageStartupMessages({
  library(logger)
})

# Configure logging
log_threshold(INFO)
log_appender(appender_tee("pipeline.log"))

# Source all modules
source("utils.R")
source("data_loader.R")
source("preprocessing.R")
source("annotation.R")
source("differential_expression.R")
source("trajectory.R")

#' Main Pipeline Execution Function
#'
#' @param config_path Path to configuration file
#' @param skip_doublets Skip doublet detection (for testing)
#' @param skip_trajectory Skip trajectory analysis
main <- function(config_path = "config.yaml",
                skip_doublets = FALSE,
                skip_trajectory = FALSE) {
  
  # Start timer
  start_time <- Sys.time()
  
  log_info("========================================")
  log_info("   SINGLE-CELL RNA-SEQ PIPELINE START   ")
  log_info("========================================")
  
  log_session_info()
  
  # Initialize environment
  env <- initialize_pipeline(config_path)
  config <- env$config
  dirs <- env$dirs
  
  # Load required packages
  load_packages()
  
  # Enable parallelization
  enable_parallelization()
  
  tryCatch({
    
    # =====================================
    # STAGE 1: DATA LOADING
    # =====================================
    log_info("\n===== STAGE 1: DATA LOADING =====")
    
    conditions <- load_all_conditions(config)
    
    # =====================================
    # STAGE 2: DOUBLET DETECTION
    # =====================================
    if (!skip_doublets) {
      log_info("\n===== STAGE 2: DOUBLET DETECTION =====")
      
      conditions$setdb1ko <- process_condition_doublets(
        obj = conditions$setdb1ko,
        config = config,
        condition = "setdb1ko",
        output_dir = dirs$plots
      )
      
      conditions$wildtype <- process_condition_doublets(
        obj = conditions$wildtype,
        config = config,
        condition = "wildtype",
        output_dir = dirs$plots
      )
      
      # Save doublet-filtered objects
      saveRDS(conditions$setdb1ko, 
              file.path(dirs$objects, "setdb1ko_doublet_filtered.rds"))
      saveRDS(conditions$wildtype,
              file.path(dirs$objects, "wildtype_doublet_filtered.rds"))
    }
    
    # =====================================
    # STAGE 3: MERGE CONDITIONS
    # =====================================
    log_info("\n===== STAGE 3: MERGING CONDITIONS =====")
    
    merged_obj <- merge_conditions(conditions, project_name = config$project$name)
    
    # =====================================
    # STAGE 4: PREPROCESSING
    # =====================================
    log_info("\n===== STAGE 4: PREPROCESSING =====")
    
    merged_obj <- preprocess_object(
      obj = merged_obj,
      config = config,
      output_dir = dirs$plots
    )
    
    # Save preprocessed object
    saveRDS(merged_obj, file.path(dirs$objects, "merged_preprocessed.rds"))
    
    # =====================================
    # STAGE 5: ANNOTATION
    # =====================================
    log_info("\n===== STAGE 5: CELL TYPE ANNOTATION =====")
    
    merged_obj <- annotate_cell_types(merged_obj, config)
    
    # Create visualizations
    create_umap_plots(merged_obj, config, dirs$plots)
    
    # Create marker dot plots
    create_marker_dotplots(merged_obj, config$markers, dirs$plots,
                          config$visualization$font_family)
    
    # Save cell counts
    save_cell_count_tables(merged_obj, dirs$tables)
    
    # Save annotated object
    saveRDS(merged_obj, file.path(dirs$objects, "merged_annotated.rds"))
    
    # =====================================
    # STAGE 6: SPLIT CONDITIONS
    # =====================================
    log_info("\n===== STAGE 6: CONDITION-SPECIFIC ANALYSIS =====")
    
    split_objects <- split_by_condition(merged_obj)
    wt_obj <- split_objects[["Lgr5Cre"]]
    ko_obj <- split_objects[["Setdb1KO"]]
    
    # Cell cycle scoring
    wt_obj <- perform_cell_cycle_scoring(wt_obj)
    ko_obj <- perform_cell_cycle_scoring(ko_obj)
    
    create_cell_cycle_plot(wt_obj, "CellType",
                          file.path(dirs$plots, "cell_cycle_wt.pdf"))
    create_cell_cycle_plot(ko_obj, "CellType",
                          file.path(dirs$plots, "cell_cycle_ko.pdf"))
    
    # Save condition objects
    saveRDS(wt_obj, file.path(dirs$objects, "wildtype_annotated.rds"))
    saveRDS(ko_obj, file.path(dirs$objects, "knockout_annotated.rds"))
    
    # =====================================
    # STAGE 7: DIFFERENTIAL EXPRESSION
    # =====================================
    log_info("\n===== STAGE 7: DIFFERENTIAL EXPRESSION =====")
    
    # Within-condition DE (cell type markers)
    wt_obj <- run_de_analysis(wt_obj, config, group_by = "CellType")
    
    # Save results
    de_results <- wt_obj@tools$DEtest_CellType_filtered
    safe_write_table(de_results,
                    file.path(dirs$tables, "cell_type_markers.tsv"))
    
    # Between-condition DE (for specific cell types)
    stem_types <- c("Stem I", "Stem II", "Stem III")
    prog_types <- c("Progenitor I", "Progenitor II")
    
    log_info("Running condition comparisons for stem cells")
    stem_markers <- batch_condition_markers(
      obj = merged_obj,
      cell_types = stem_types,
      output_dir = dirs$tables
    )
    
    log_info("Running condition comparisons for progenitors")
    prog_markers <- batch_condition_markers(
      obj = merged_obj,
      cell_types = prog_types,
      output_dir = dirs$tables
    )
    
    # =====================================
    # STAGE 8: SUBSET ANALYSIS
    # =====================================
    log_info("\n===== STAGE 8: STEM/PROGENITOR ANALYSIS =====")
    
    # Subset Lgr5+ cells (Stem and Progenitor)
    lgr5_clusters <- c("Stem I", "Stem II", "Stem III", 
                      "Progenitor I", "Progenitor II")
    
    lgr5_obj <- subset_cell_types(merged_obj, lgr5_clusters, "Lgr5+ cells")
    
    # Re-cluster
    lgr5_obj <- lgr5_obj %>%
      FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>%
      ScaleData() %>%
      RunPCA(features = VariableFeatures(.), verbose = FALSE) %>%
      FindNeighbors(dims = 1:10, verbose = FALSE) %>%
      FindClusters(resolution = 0.5, verbose = FALSE) %>%
      RunUMAP(dims = 1:9, verbose = FALSE)
    
    # Save Lgr5+ object
    saveRDS(lgr5_obj, file.path(dirs$objects, "lgr5_subset.rds"))
    
    # =====================================
    # STAGE 9: TRAJECTORY ANALYSIS
    # =====================================
    if (!skip_trajectory) {
      log_info("\n===== STAGE 9: TRAJECTORY ANALYSIS =====")
      
      # Run trajectory for WT
      log_info("Processing WT trajectories")
      wt_obj <- run_slingshot_trajectory(
        obj = wt_obj,
        group_by = "CellType",
        reduction = "UMAP",
        start = config$trajectory$start_cluster
      )
      
      # Create trajectory plots
      create_trajectory_plot(
        obj = wt_obj,
        group_by = "CellType",
        output_file = file.path(dirs$plots, "trajectory_wt.pdf")
      )
      
      create_lineage_feature_plots(
        obj = wt_obj,
        output_file = file.path(dirs$plots, "lineages_wt.pdf")
      )
      
      # Run trajectory for KO
      log_info("Processing KO trajectories")
      ko_obj <- run_slingshot_trajectory(
        obj = ko_obj,
        group_by = "CellType",
        reduction = "UMAP",
        start = config$trajectory$start_cluster
      )
      
      create_trajectory_plot(
        obj = ko_obj,
        group_by = "CellType",
        output_file = file.path(dirs$plots, "trajectory_ko.pdf")
      )
      
      create_lineage_feature_plots(
        obj = ko_obj,
        output_file = file.path(dirs$plots, "lineages_ko.pdf")
      )
      
      # Batch process lineages
      wt_obj <- batch_process_lineages(
        obj = wt_obj,
        condition_name = "WT",
        output_dir = dirs$plots,
        n_candidates = config$trajectory$n_candidates
      )
      
      ko_obj <- batch_process_lineages(
        obj = ko_obj,
        condition_name = "KO",
        output_dir = dirs$plots,
        n_candidates = config$trajectory$n_candidates
      )
      
      # Save trajectory objects
      saveRDS(wt_obj, file.path(dirs$objects, "wildtype_trajectory.rds"))
      saveRDS(ko_obj, file.path(dirs$objects, "knockout_trajectory.rds"))
      
      # Compare lineages
      comparison <- compare_condition_lineages(wt_obj, ko_obj, dirs$tables)
    }
    
    # =====================================
    # STAGE 10: ENRICHMENT ANALYSIS
    # =====================================
    log_info("\n===== STAGE 10: ENRICHMENT ANALYSIS =====")
    
    wt_obj <- run_enrichment_analysis(wt_obj, group_by = "CellType")
    
    create_enrichment_plot(
      obj = wt_obj,
      group_by = "CellType",
      groups = c("Stem I", "Stem II", "Stem III", 
                "Progenitor I", "Progenitor II"),
      output_file = file.path(dirs$plots, "enrichment_stems_progenitors.pdf")
    )
    
    # =====================================
    # STAGE 11: EXPORT DATA FOR CV ANALYSIS
    # =====================================
    log_info("\n===== STAGE 11: PREPARING CV ANALYSIS =====")
    
    # Export expression matrices for Python CV analysis
    write.table(wt_obj@assays[["RNA"]]@counts,
                file = file.path(dirs$temp, "WT_expression_matrix.tsv"),
                sep = "\t", quote = FALSE, col.names = TRUE)
    
    write.table(ko_obj@assays[["RNA"]]@counts,
                file = file.path(dirs$temp, "KO_expression_matrix.tsv"),
                sep = "\t", quote = FALSE, col.names = TRUE)
    
    # Run Python CV analysis
    log_info("Running coefficient of variation analysis (Python)")
    system2(
      "python3",
      args = c(
        "coefficient_variation.py",
        "--wt", file.path(dirs$temp, "WT_expression_matrix.tsv"),
        "--ko", file.path(dirs$temp, "KO_expression_matrix.tsv"),
        "--output-dir", file.path(dirs$output, "cv_analysis"),
        "--min-expression", "0.1",
        "--min-cells", "10"
      )
    )
    
    # =====================================
    # FINALIZATION
    # =====================================
    log_info("\n===== FINALIZING PIPELINE =====")
    
    # Save all genes
    save_all_genes(merged_obj, file.path(dirs$tables, "all_genes.tsv"))
    
    # Save final objects
    final_objects <- list(
      merged = merged_obj,
      wildtype = wt_obj,
      knockout = ko_obj,
      lgr5_subset = lgr5_obj
    )
    
    saveRDS(final_objects, file.path(dirs$objects, "all_objects_final.rds"))
    
    # Cleanup temporary files
    cleanup_temp_files(dirs$temp)
    
    # Calculate runtime
    end_time <- Sys.time()
    runtime <- difftime(end_time, start_time, units = "mins")
    
    log_success(sprintf("\n========================================"))
    log_success(sprintf("   PIPELINE COMPLETED SUCCESSFULLY"))
    log_success(sprintf("   Runtime: %.2f minutes", runtime))
    log_success(sprintf("========================================"))
    
    return(final_objects)
    
  }, error = function(e) {
    log_error(sprintf("\n\n========================================"))
    log_error(sprintf("   PIPELINE FAILED"))
    log_error(sprintf("   Error: %s", e$message))
    log_error(sprintf("========================================\n"))
    stop(e)
  })
}

# Execute pipeline if run as script
if (!interactive()) {
  args <- commandArgs(trailingOnly = TRUE)
  
  config_path <- ifelse(length(args) >= 1, args[1], "config.yaml")
  skip_doublets <- "--skip-doublets" %in% args
  skip_trajectory <- "--skip-trajectory" %in% args
  
  main(config_path, skip_doublets, skip_trajectory)
}
