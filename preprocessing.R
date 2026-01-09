#!/usr/bin/env Rscript
# preprocessing.R - Quality Control and Preprocessing Module
# Purpose: Doublet detection, QC filtering, normalization, and scaling

source("utils.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(DoubletFinder)
  library(logger)
  library(ggplot2)
})

#' Run DoubletFinder Pipeline
#'
#' @param obj Seurat object
#' @param pN Proportion of artificial doublets
#' @param pK PC neighborhood size
#' @param doublet_rate Expected doublet rate
#' @param pcs Number of principal components
#' @return Seurat object with doublet classifications
run_doublet_finder <- function(obj, pN = 0.25, pK = 0.09, 
                               doublet_rate = 0.069, pcs = 1:10) {
  
  log_info(sprintf("Running DoubletFinder (rate=%.3f)", doublet_rate))
  
  # Pre-process for doublet detection
  obj <- obj %>%
    NormalizeData(normalization.method = "LogNormalize", scale.factor = 10000) %>%
    FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>%
    ScaleData(features = rownames(.)) %>%
    RunPCA(features = VariableFeatures(.), verbose = FALSE) %>%
    RunUMAP(dims = pcs, verbose = FALSE)
  
  # Calculate expected doublets
  n_exp <- round(ncol(obj) * doublet_rate)
  log_info(sprintf("Expected doublets: %d (%.1f%%)", n_exp, doublet_rate * 100))
  
  # Run DoubletFinder
  obj <- doubletFinder_v3(obj, pN = pN, pK = pK, nExp = n_exp, PCs = pcs)
  
  # Extract classification column name
  df_col <- colnames(obj@meta.data)[grepl("DF.classification", colnames(obj@meta.data))]
  
  # Count doublets
  n_doublets <- sum(obj@meta.data[[df_col]] == "Doublet")
  n_singlets <- sum(obj@meta.data[[df_col]] == "Singlet")
  
  log_info(sprintf("Detected - Singlets: %d, Doublets: %d (%.1f%%)",
                   n_singlets, n_doublets, (n_doublets/ncol(obj)) * 100))
  
  # Filter doublets
  obj_filtered <- obj[, obj@meta.data[[df_col]] == "Singlet"]
  
  log_success(sprintf("Removed %d doublets, retained %d cells", n_doublets, ncol(obj_filtered)))
  
  return(obj_filtered)
}

#' Process Doublets for Single Condition
#'
#' @param obj Seurat object
#' @param config Configuration list
#' @param condition Condition name
#' @param output_dir Directory for plots
#' @return Filtered Seurat object
process_condition_doublets <- function(obj, config, condition, output_dir = NULL) {
  
  condition_name <- ifelse(condition == "setdb1ko", "Setdb1KO", "Lgr5Cre")
  log_info(sprintf("===== Processing doublets for %s =====", condition_name))
  
  # Get condition-specific doublet rate
  doublet_rate <- if (condition == "setdb1ko") {
    config$doublet_finder$setdb1ko_rate
  } else {
    config$doublet_finder$wildtype_rate
  }
  
  # Run doublet detection
  obj_filtered <- run_doublet_finder(
    obj = obj,
    pN = config$doublet_finder$pn,
    pK = config$doublet_finder$pk,
    doublet_rate = doublet_rate,
    pcs = 1:config$dimensionality$n_pcs
  )
  
  # Optional: Save plots
  if (!is.null(output_dir)) {
    df_col <- colnames(obj_filtered@meta.data)[grepl("DF.classification", 
                                                      colnames(obj_filtered@meta.data))]
    
    # UMAP plot
    p1 <- DimPlot(obj_filtered, group.by = df_col) + 
      NoAxes() +
      ggtitle(sprintf("%s - Doublet Detection", condition_name))
    
    ggsave(file.path(output_dir, sprintf("%s_doublets_umap.pdf", condition)),
           plot = p1, width = 6, height = 5)
  }
  
  return(obj_filtered)
}

#' Calculate Mitochondrial Percentage
#'
#' @param obj Seurat object
#' @param pattern Regex pattern for mitochondrial genes
#' @return Seurat object with percent.mt column
add_mito_percentage <- function(obj, pattern = "^mt-|^MT-") {
  log_info("Calculating mitochondrial gene percentage")
  
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = pattern)
  
  log_info(sprintf("Mean MT%%: %.2f%%, Median MT%%: %.2f%%",
                   mean(obj$percent.mt), median(obj$percent.mt)))
  
  return(obj)
}

#' Apply Quality Control Filters
#'
#' @param obj Seurat object
#' @param config Configuration list
#' @return Filtered Seurat object
apply_qc_filters <- function(obj, config) {
  log_info("Applying quality control filters")
  
  initial_cells <- ncol(obj)
  
  qc <- config$qc
  obj_filtered <- subset(
    obj,
    subset = nFeature_RNA > qc$min_features & 
      nFeature_RNA < qc$max_features &
      percent.mt < qc$max_mt_percent &
      nCount_RNA < qc$max_counts
  )
  
  cells_removed <- initial_cells - ncol(obj_filtered)
  pct_removed <- (cells_removed / initial_cells) * 100
  
  log_info(sprintf("Removed %d cells (%.1f%%), retained %d cells",
                   cells_removed, pct_removed, ncol(obj_filtered)))
  
  # Log QC metrics
  log_info(sprintf("  Features/cell: %.0f (median)", median(obj_filtered$nFeature_RNA)))
  log_info(sprintf("  UMIs/cell: %.0f (median)", median(obj_filtered$nCount_RNA)))
  log_info(sprintf("  MT%%: %.2f%% (mean)", mean(obj_filtered$percent.mt)))
  
  return(obj_filtered)
}

#' Generate QC Plots
#'
#' @param obj Seurat object
#' @param output_dir Directory for plots
#' @param prefix File name prefix
generate_qc_plots <- function(obj, output_dir, prefix = "qc") {
  log_info("Generating QC plots")
  
  # Violin plots
  p1 <- VlnPlot(obj, 
                features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
                pt.size = 0, ncol = 3) +
    pub_theme()
  
  ggsave(file.path(output_dir, sprintf("%s_violin.pdf", prefix)),
         plot = p1, width = 12, height = 4)
  
  # Feature scatter plots
  p2 <- FeatureScatter(obj, feature1 = "nCount_RNA", 
                       feature2 = "percent.mt", pt.size = 0.5) +
    pub_theme()
  
  p3 <- FeatureScatter(obj, feature1 = "nCount_RNA",
                       feature2 = "nFeature_RNA", pt.size = 0.5) +
    pub_theme()
  
  p_combined <- p2 + p3
  ggsave(file.path(output_dir, sprintf("%s_scatter.pdf", prefix)),
         plot = p_combined, width = 12, height = 5)
  
  log_success("QC plots saved")
}

#' Normalize and Scale Data
#'
#' @param obj Seurat object
#' @param config Configuration list
#' @return Normalized and scaled Seurat object
normalize_and_scale <- function(obj, config) {
  log_info("Normalizing data")
  
  obj <- NormalizeData(
    obj,
    normalization.method = config$normalization$method,
    scale.factor = config$normalization$scale_factor
  )
  
  log_info("Finding variable features")
  obj <- FindVariableFeatures(
    obj,
    selection.method = config$feature_selection$method,
    nfeatures = config$feature_selection$n_features
  )
  
  n_var_features <- length(VariableFeatures(obj))
  log_info(sprintf("Identified %d variable features", n_var_features))
  
  log_info("Scaling data")
  all_genes <- rownames(obj)
  obj <- ScaleData(obj, features = all_genes)
  
  log_success("Normalization and scaling complete")
  return(obj)
}

#' Run Dimensional Reduction
#'
#' @param obj Seurat object
#' @param config Configuration list
#' @return Seurat object with PCA and UMAP
run_dimensional_reduction <- function(obj, config) {
  log_info("Running PCA")
  
  obj <- RunPCA(
    obj,
    features = VariableFeatures(obj),
    verbose = FALSE
  )
  
  log_info(sprintf("Using %d principal components", config$dimensionality$n_pcs))
  
  log_info("Running UMAP")
  obj <- RunUMAP(
    obj,
    dims = 1:config$dimensionality$umap_dims,
    verbose = FALSE
  )
  
  log_success("Dimensional reduction complete")
  return(obj)
}

#' Run Clustering
#'
#' @param obj Seurat object
#' @param config Configuration list
#' @return Seurat object with cluster assignments
run_clustering <- function(obj, config) {
  log_info("Finding neighbors and clustering")
  
  obj <- FindNeighbors(
    obj,
    dims = 1:config$dimensionality$n_pcs,
    verbose = FALSE
  )
  
  obj <- FindClusters(
    obj,
    resolution = config$clustering$resolution,
    verbose = FALSE
  )
  
  n_clusters <- length(unique(Idents(obj)))
  log_info(sprintf("Identified %d clusters at resolution %.2f",
                   n_clusters, config$clustering$resolution))
  
  return(obj)
}

#' Complete Preprocessing Pipeline
#'
#' @param obj Seurat object
#' @param config Configuration list
#' @param output_dir Directory for plots
#' @return Fully preprocessed Seurat object
preprocess_object <- function(obj, config, output_dir) {
  log_info("========== STARTING PREPROCESSING ==========")
  
  # Add mitochondrial percentage
  obj <- add_mito_percentage(obj)
  
  # Generate pre-filter QC plots
  generate_qc_plots(obj, output_dir, prefix = "prefilter_qc")
  
  # Apply QC filters
  obj <- apply_qc_filters(obj, config)
  
  # Generate post-filter QC plots
  generate_qc_plots(obj, output_dir, prefix = "postfilter_qc")
  
  # Normalization and scaling
  obj <- normalize_and_scale(obj, config)
  
  # Dimensional reduction
  obj <- run_dimensional_reduction(obj, config)
  
  # Clustering
  obj <- run_clustering(obj, config)
  
  log_success("========== PREPROCESSING COMPLETE ==========")
  return(obj)
}
