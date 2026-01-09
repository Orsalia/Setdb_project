#!/usr/bin/env Rscript
# trajectory.R - Trajectory Analysis Module
# Purpose: Pseudotime trajectory inference with Slingshot

source("utils.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(scp)
  library(logger)
  library(ggplot2)
})

#' Run Slingshot Trajectory Analysis
#'
#' @param obj Seurat object
#' @param group_by Column containing cell type labels
#' @param reduction Dimensionality reduction to use
#' @param start Starting cell type/cluster
#' @return Seurat object with trajectory information
run_slingshot_trajectory <- function(obj, group_by = "CellType",
                                     reduction = "UMAP",
                                     start = "Stem I") {
  
  log_info(sprintf("Running Slingshot trajectory from '%s'", start))
  log_info(sprintf("Using reduction: %s", reduction))
  
  obj <- RunSlingshot(
    srt = obj,
    group.by = group_by,
    reduction = reduction,
    start = start
  )
  
  # Count lineages
  lineage_cols <- grep("^Lineage\\d+$", colnames(obj@meta.data), value = TRUE)
  n_lineages <- length(lineage_cols)
  
  log_success(sprintf("Identified %d developmental lineages", n_lineages))
  
  # Log lineage information
  for (lin in lineage_cols) {
    n_cells <- sum(!is.na(obj@meta.data[[lin]]))
    log_info(sprintf("  %s: %d cells", lin, n_cells))
  }
  
  return(obj)
}

#' Create Trajectory Visualization
#'
#' @param obj Seurat object with trajectory
#' @param group_by Cell type grouping
#' @param lineages Lineages to plot
#' @param output_file Output file path
#' @param colors Color palette for cell types
create_trajectory_plot <- function(obj, group_by = "CellType",
                                   lineages = NULL, output_file,
                                   colors = NULL) {
  
  log_info("Creating trajectory visualization")
  
  # Auto-detect lineages if not specified
  if (is.null(lineages)) {
    lineage_cols <- grep("^Lineage\\d+$", colnames(obj@meta.data), value = TRUE)
    lineages <- gsub("Lineage", "Lineage", lineage_cols)
  }
  
  # Default colors if not provided
  if (is.null(colors)) {
    colors <- c("darkseagreen4", "coral2", "slateblue3", "violetred3",
                "chartreuse4", "chocolate1", "lightgoldenrod4", "steelblue",
                "orchid3", "firebrick3")
  }
  
  p <- CellDimPlot(
    obj,
    group.by = group_by,
    reduction = "UMAP",
    lineages = lineages,
    lineages_span = 0.1,
    palcolor = colors[1:length(unique(obj@meta.data[[group_by]]))],
    lineages_palcolor = colors[1:length(lineages)]
  ) + pub_theme()
  
  ggsave(output_file, plot = p, width = 8, height = 6)
  log_success("Trajectory plot saved")
}

#' Create Lineage Feature Plots
#'
#' @param obj Seurat object with trajectory
#' @param lineages Lineages to plot
#' @param output_file Output file path
create_lineage_feature_plots <- function(obj, lineages = NULL, output_file) {
  
  log_info("Creating lineage feature plots")
  
  # Auto-detect lineages if not specified
  if (is.null(lineages)) {
    lineage_cols <- grep("^Lineage\\d+$", colnames(obj@meta.data), value = TRUE)
    lineages <- gsub("Lineage", "Lineage", lineage_cols)
  }
  
  p <- FeatureDimPlot(
    obj,
    features = lineages,
    reduction = "UMAP",
    theme_use = "theme_blank"
  )
  
  ggsave(output_file, plot = p, 
         width = 4 * ceiling(length(lineages)/2), 
         height = 8)
  
  log_success("Lineage feature plots saved")
}

#' Run Dynamic Features Analysis
#'
#' @param obj Seurat object with trajectory
#' @param lineage Lineage to analyze
#' @param n_candidates Number of candidate genes
#' @return Seurat object with dynamic features
run_dynamic_features <- function(obj, lineage, n_candidates = 200) {
  
  log_info(sprintf("Running dynamic features for %s", lineage))
  log_info(sprintf("Using %d candidate genes", n_candidates))
  
  obj <- RunDynamicFeatures(
    srt = obj,
    lineages = lineage,
    n_candidates = n_candidates
  )
  
  log_success(sprintf("Dynamic features computed for %s", lineage))
  return(obj)
}

#' Create Dynamic Heatmap
#'
#' @param obj Seurat object with dynamic features
#' @param lineage Lineage to visualize
#' @param output_file Output file path
#' @param n_labels Number of genes to label
create_dynamic_heatmap <- function(obj, lineage, output_file, n_labels = 20) {
  
  log_info(sprintf("Creating dynamic heatmap for %s", lineage))
  
  ht <- DynamicHeatmap(
    srt = obj,
    lineages = lineage,
    heatmap_palcolor = c("deepskyblue4", "black", "orange"),
    pseudotime_palette = "magma",
    nlabel = n_labels,
    cell_annotation = "CellType",
    cell_annotation_palette = "Spectral",
    pseudotime_label_color = "red"
  )
  
  pdf(output_file, width = 6, height = 10)
  print(ht$plot)
  dev.off()
  
  log_success("Dynamic heatmap saved")
}

#' Create Dynamic Gene Expression Plot
#'
#' @param obj Seurat object with trajectory
#' @param lineages Lineages to compare
#' @param features Genes to plot
#' @param group_by Cell type grouping
#' @param output_file Output file path
create_dynamic_gene_plot <- function(obj, lineages, features,
                                     group_by = "CellType", output_file) {
  
  log_info(sprintf("Creating dynamic plot for %d genes", length(features)))
  
  p <- DynamicPlot(
    srt = obj,
    lineages = lineages,
    group.by = group_by,
    features = features,
    point_palette = "Spectral",
    compare_lineages = TRUE,
    compare_features = FALSE
  )
  
  ggsave(output_file, plot = p, 
         width = 12, height = max(8, length(features) * 1.5))
  
  log_success("Dynamic gene plot saved")
}

#' Batch Process Lineages
#'
#' @param obj Seurat object
#' @param condition_name Condition name (e.g., "WT" or "KO")
#' @param output_dir Directory for outputs
#' @param n_candidates Number of candidate genes
#' @return Seurat object with all lineages processed
batch_process_lineages <- function(obj, condition_name, output_dir, 
                                   n_candidates = 200) {
  
  log_info(sprintf("Batch processing lineages for %s", condition_name))
  
  # Detect lineages
  lineage_cols <- grep("^Lineage\\d+$", colnames(obj@meta.data), value = TRUE)
  lineages <- gsub("Lineage", "Lineage", lineage_cols)
  
  log_info(sprintf("Processing %d lineages", length(lineages)))
  
  for (lin in lineages) {
    log_info(sprintf("===== Processing %s =====", lin))
    
    tryCatch({
      # Run dynamic features
      obj <- run_dynamic_features(obj, lin, n_candidates)
      
      # Create heatmap
      heatmap_file <- file.path(output_dir, 
                               sprintf("%s_%s_heatmap.pdf", condition_name, lin))
      create_dynamic_heatmap(obj, lin, heatmap_file)
      
    }, error = function(e) {
      log_error(sprintf("Failed to process %s: %s", lin, e$message))
    })
  }
  
  log_success(sprintf("Completed batch processing for %s", condition_name))
  return(obj)
}

#' Compare Lineages Between Conditions
#'
#' @param obj_wt WT Seurat object with trajectories
#' @param obj_ko KO Seurat object with trajectories
#' @param output_dir Directory for comparison plots
compare_condition_lineages <- function(obj_wt, obj_ko, output_dir) {
  
  log_info("Comparing lineages between WT and KO")
  
  # Get lineages from both objects
  lineages_wt <- grep("^Lineage\\d+$", colnames(obj_wt@meta.data), value = TRUE)
  lineages_ko <- grep("^Lineage\\d+$", colnames(obj_ko@meta.data), value = TRUE)
  
  log_info(sprintf("WT: %d lineages, KO: %d lineages", 
                   length(lineages_wt), length(lineages_ko)))
  
  # Summary statistics
  summary_data <- data.frame(
    Condition = c("WT", "KO"),
    N_Lineages = c(length(lineages_wt), length(lineages_ko)),
    N_Cells = c(ncol(obj_wt), ncol(obj_ko))
  )
  
  safe_write_table(summary_data,
                   file.path(output_dir, "lineage_comparison_summary.tsv"))
  
  log_success("Lineage comparison complete")
  return(summary_data)
}

#' Extract Lineage-Specific Genes
#'
#' @param obj Seurat object with dynamic features
#' @param lineage Lineage name
#' @param output_file Output file path
extract_lineage_genes <- function(obj, lineage, output_file) {
  
  log_info(sprintf("Extracting genes for %s", lineage))
  
  # Get dynamic features from object
  tool_name <- paste0("DynamicFeatures_", lineage)
  
  if (tool_name %in% names(obj@tools)) {
    genes <- obj@tools[[tool_name]]$gene
    
    write.table(genes,
                file = output_file,
                sep = "\t",
                row.names = FALSE,
                col.names = FALSE,
                quote = FALSE)
    
    log_info(sprintf("Extracted %d genes", length(genes)))
  } else {
    log_warn(sprintf("No dynamic features found for %s", lineage))
  }
}
