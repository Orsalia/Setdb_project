#!/usr/bin/env Rscript
# annotation.R - Cell Type Annotation and Visualization Module
# Purpose: Annotate clusters and create publication-quality plots

source("utils.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(scp)
  library(ggplot2)
  library(cowplot)
  library(logger)
})

#' Annotate Clusters with Cell Types
#'
#' @param obj Seurat object
#' @param config Configuration list
#' @return Seurat object with annotated cell types
annotate_cell_types <- function(obj, config) {
  log_info("Annotating cell types")
  
  annotations <- config$cell_types$annotations
  cell_order <- config$cell_types$order
  
  # Rename identities
  obj <- RenameIdents(obj, !!!annotations)
  
  # Set factor levels for ordering
  levels(obj) <- cell_order
  
  # Add to metadata
  obj$CellType <- Idents(obj)
  
  # Log cluster distribution
  cluster_counts <- table(obj$CellType)
  log_info("Cell type distribution:")
  for (ct in names(cluster_counts)) {
    log_info(sprintf("  %s: %d cells (%.1f%%)", 
                     ct, cluster_counts[ct], 
                     (cluster_counts[ct]/ncol(obj))*100))
  }
  
  log_success(sprintf("Annotated %d cell types", length(unique(obj$CellType))))
  return(obj)
}

#' Create UMAP Plots by Condition and Cell Type
#'
#' @param obj Seurat object
#' @param config Configuration list
#' @param output_dir Directory for plots
create_umap_plots <- function(obj, config, output_dir) {
  log_info("Creating UMAP visualizations")
  
  colors <- config$visualization$color_palettes
  
  # UMAP by condition
  p1 <- CellDimPlot(
    srt = obj,
    group.by = "orig.ident",
    reduction = "UMAP",
    theme_use = "theme_blank",
    show_stat = TRUE,
    palcolor = colors$condition
  ) + pub_theme(config$visualization$font_family)
  
  ggsave(file.path(output_dir, "umap_by_condition.pdf"),
         plot = p1, width = 7, height = 6)
  
  # UMAP by cell type
  p2 <- CellDimPlot(
    srt = obj,
    group.by = "CellType",
    reduction = "UMAP",
    theme_use = "theme_blank",
    show_stat = TRUE,
    palcolor = colors$cell_types,
    label = TRUE
  ) + pub_theme(config$visualization$font_family)
  
  ggsave(file.path(output_dir, "umap_by_celltype.pdf"),
         plot = p2, width = 8, height = 6)
  
  # Split by condition
  p3 <- DimPlot(obj, 
                label = TRUE,
                split.by = "orig.ident",
                pt.size = 0.01) +
    NoLegend() +
    pub_theme(config$visualization$font_family)
  
  ggsave(file.path(output_dir, "umap_split_condition.pdf"),
         plot = p3, width = 12, height = 5)
  
  log_success("UMAP plots saved")
}

#' Create Marker Dot Plots
#'
#' @param obj Seurat object
#' @param markers Named list of marker genes
#' @param output_dir Directory for plots
#' @param font_family Font family for plots
create_marker_dotplots <- function(obj, markers, output_dir, font_family = "FreeSerif") {
  log_info("Creating marker dot plots")
  
  for (cell_type in names(markers)) {
    genes <- markers[[cell_type]]
    
    p <- DotPlot(obj, 
                 features = genes,
                 cols = c("blue", "orange")) +
      xlab('') + ylab('') +
      RotatedAxis() +
      theme(text = element_text(family = font_family)) +
      theme(axis.text.x = element_text(angle = 90, vjust = 0.5, 
                                       hjust = 1, face = "bold")) +
      ggtitle(sprintf("%s Markers", tools::toTitleCase(cell_type)))
    
    ggsave(file.path(output_dir, sprintf("dotplot_%s_markers.pdf", cell_type)),
           plot = p, width = max(8, length(genes) * 0.3), height = 6)
  }
  
  log_success(sprintf("Created %d marker dot plots", length(markers)))
}

#' Save Cell Count Tables
#'
#' @param obj Seurat object
#' @param output_dir Directory for tables
save_cell_count_tables <- function(obj, output_dir) {
  log_info("Saving cell count tables")
  
  # Extract metadata
  md <- obj@meta.data %>% as.data.table()
  
  # Cells per cluster per condition
  cells_per_cluster <- md[, .N, by = c("orig.ident", "CellType")] %>%
    dcast(., orig.ident ~ CellType, value.var = "N", fill = 0)
  
  safe_write_table(cells_per_cluster,
                   file.path(output_dir, "cells_per_cluster_condition.tsv"))
  
  # Total cells per cluster
  total_per_cluster <- md[, .N, by = "CellType"]
  setnames(total_per_cluster, "N", "n_cells")
  
  safe_write_table(total_per_cluster,
                   file.path(output_dir, "total_cells_per_cluster.tsv"))
  
  log_success("Cell count tables saved")
}

#' Split Object by Condition
#'
#' @param obj Seurat object
#' @return Named list of condition-specific objects
split_by_condition <- function(obj) {
  log_info("Splitting object by condition")
  
  split_obj <- SplitObject(obj, split.by = "orig.ident")
  
  for (cond in names(split_obj)) {
    log_info(sprintf("  %s: %d cells", cond, ncol(split_obj[[cond]])))
  }
  
  return(split_obj)
}

#' Subset Object by Cell Types
#'
#' @param obj Seurat object
#' @param cell_types Character vector of cell types to keep
#' @param subset_name Name for subset
#' @return Subsetted Seurat object
subset_cell_types <- function(obj, cell_types, subset_name = NULL) {
  if (!is.null(subset_name)) {
    log_info(sprintf("Subsetting %s", subset_name))
  } else {
    log_info("Subsetting cell types")
  }
  
  log_info(sprintf("Keeping: %s", paste(cell_types, collapse = ", ")))
  
  obj_subset <- subset(obj, idents = cell_types)
  
  log_info(sprintf("Retained %d cells (%.1f%%)",
                   ncol(obj_subset),
                   (ncol(obj_subset)/ncol(obj))*100))
  
  return(obj_subset)
}

#' Perform Cell Cycle Scoring
#'
#' @param obj Seurat object
#' @return Seurat object with cell cycle scores
perform_cell_cycle_scoring <- function(obj) {
  log_info("Performing cell cycle scoring")
  
  # Format cell cycle genes for mouse
  s_genes <- format_mouse_genes(cc.genes$s.genes)
  g2m_genes <- format_mouse_genes(cc.genes$g2m.genes)
  
  obj <- CellCycleScoring(obj, 
                          s.features = s_genes,
                          g2m.features = g2m_genes,
                          set.ident = FALSE)
  
  # Log phase distribution
  phase_counts <- table(obj$Phase)
  log_info("Cell cycle phase distribution:")
  for (phase in names(phase_counts)) {
    log_info(sprintf("  %s: %d cells (%.1f%%)",
                     phase, phase_counts[phase],
                     (phase_counts[phase]/ncol(obj))*100))
  }
  
  return(obj)
}

#' Create Cell Cycle Phase Plot
#'
#' @param obj Seurat object with cell cycle scores
#' @param group_by Grouping variable
#' @param output_file Output file path
create_cell_cycle_plot <- function(obj, group_by = "CellType", output_file) {
  log_info("Creating cell cycle phase plot")
  
  p <- CellStatPlot(obj,
                    stat.by = "Phase",
                    group.by = group_by,
                    stat_type = "count",
                    position = "dodge",
                    label = TRUE,
                    palcolor = c("red3", "green3", "blue3")) +
    pub_theme()
  
  ggsave(output_file, plot = p, width = 10, height = 6)
  log_success("Cell cycle plot saved")
}

#' Create Feature Violin Plots
#'
#' @param obj Seurat object
#' @param features Character vector of features to plot
#' @param group_by Grouping variable
#' @param output_file Output file path
create_feature_violins <- function(obj, features, group_by = "CellType", output_file) {
  log_info(sprintf("Creating violin plots for %d features", length(features)))
  
  p <- FeatureStatPlot(
    srt = obj,
    group.by = group_by,
    stat.by = features,
    add_box = TRUE,
    stack = TRUE,
    box_color = "gray20",
    box_width = 0.03
  ) + pub_theme()
  
  ggsave(output_file, plot = p, 
         width = 8, height = max(6, length(features) * 0.8))
  
  log_success("Violin plots saved")
}
