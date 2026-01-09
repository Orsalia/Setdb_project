#!/usr/bin/env Rscript
# differential_expression.R - Differential Expression Analysis Module
# Purpose: Find markers and perform comparative analysis

source("utils.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(scp)
  library(dplyr)
  library(logger)
})

#' Run Differential Expression Between Cell Types
#'
#' @param obj Seurat object
#' @param config Configuration list
#' @param group_by Column to group by (default: "CellType")
#' @return Seurat object with DE results stored
run_de_analysis <- function(obj, config, group_by = "CellType") {
  log_info(sprintf("Running differential expression analysis by %s", group_by))
  
  de_config <- config$differential_expression
  
  obj <- RunDEtest(
    srt = obj,
    group_by = group_by,
    fc.threshold = 1,
    only.pos = FALSE
  )
  
  # Extract markers
  all_markers <- obj@tools[[paste0("DEtest_", group_by)]]$AllMarkers_wilcox
  
  # Filter by thresholds
  sig_markers <- all_markers %>%
    filter(avg_log2FC > de_config$logfc_threshold & p_val_adj < 0.01)
  
  n_total <- nrow(all_markers)
  n_sig <- nrow(sig_markers)
  
  log_info(sprintf("Total comparisons: %d", n_total))
  log_info(sprintf("Significant markers: %d (%.1f%%)", n_sig, (n_sig/n_total)*100))
  
  # Store filtered results
  obj@tools[[paste0("DEtest_", group_by, "_filtered")]] <- sig_markers
  
  log_success("Differential expression analysis complete")
  return(obj)
}

#' Find Markers Between Conditions for Specific Cell Type
#'
#' @param obj Seurat object
#' @param cell_type Cell type to analyze
#' @param condition1 First condition (e.g., "Lgr5Cre")
#' @param condition2 Second condition (e.g., "Setdb1KO")
#' @param logfc_threshold Log fold-change threshold
#' @return List containing markers enriched in each condition
find_condition_markers <- function(obj, cell_type, 
                                   condition1 = "Lgr5Cre",
                                   condition2 = "Setdb1KO",
                                   logfc_threshold = 0.25) {
  
  log_info(sprintf("Finding markers for %s: %s vs %s", 
                   cell_type, condition1, condition2))
  
  # Subset to cell type
  obj_subset <- subset(obj, idents = cell_type)
  
  # Check cell counts
  cell_counts <- table(obj_subset$orig.ident)
  log_info(sprintf("  %s: %d cells", condition1, cell_counts[condition1]))
  log_info(sprintf("  %s: %d cells", condition2, cell_counts[condition2]))
  
  # Set identities to condition
  Idents(obj_subset) <- obj_subset$orig.ident
  
  # Find markers enriched in condition1
  markers_cond1 <- FindMarkers(
    obj_subset,
    ident.1 = condition1,
    ident.2 = condition2,
    logfc.threshold = logfc_threshold,
    only.pos = TRUE
  ) %>%
    rownames_to_column("gene") %>%
    mutate(enriched_in = condition1)
  
  # Find markers enriched in condition2
  markers_cond2 <- FindMarkers(
    obj_subset,
    ident.1 = condition2,
    ident.2 = condition1,
    logfc.threshold = logfc_threshold,
    only.pos = TRUE
  ) %>%
    rownames_to_column("gene") %>%
    mutate(enriched_in = condition2)
  
  log_info(sprintf("  %s-enriched: %d genes", condition1, nrow(markers_cond1)))
  log_info(sprintf("  %s-enriched: %d genes", condition2, nrow(markers_cond2)))
  
  return(list(
    condition1 = markers_cond1,
    condition2 = markers_cond2,
    combined = bind_rows(markers_cond1, markers_cond2)
  ))
}

#' Batch Process Condition Markers for Multiple Cell Types
#'
#' @param obj Seurat object
#' @param cell_types Character vector of cell types
#' @param output_dir Directory to save results
#' @return List of marker results
batch_condition_markers <- function(obj, cell_types, output_dir) {
  log_info(sprintf("Batch processing condition markers for %d cell types", 
                   length(cell_types)))
  
  results <- list()
  
  for (ct in cell_types) {
    tryCatch({
      markers <- find_condition_markers(obj, cell_type = ct)
      results[[ct]] <- markers
      
      # Save results
      for (cond in c("condition1", "condition2", "combined")) {
        file_name <- sprintf("%s_%s_markers.tsv",
                            gsub(" ", "_", tolower(ct)),
                            cond)
        safe_write_table(markers[[cond]],
                        file.path(output_dir, file_name))
      }
      
    }, error = function(e) {
      log_error(sprintf("Failed to process %s: %s", ct, e$message))
    })
  }
  
  log_success(sprintf("Processed condition markers for %d cell types", 
                     length(results)))
  return(results)
}

#' Create Heatmap of Condition-Specific Markers
#'
#' @param obj Seurat object
#' @param features Character vector of genes to plot
#' @param group_by Grouping variable
#' @param output_file Output file path
#' @param title Plot title
create_condition_heatmap <- function(obj, features, group_by = "Condition",
                                     output_file, title = NULL) {
  
  log_info(sprintf("Creating heatmap with %d features", length(features)))
  
  # Ensure Condition column exists
  if (!("Condition" %in% colnames(obj@meta.data))) {
    obj$Condition <- obj$orig.ident
  }
  
  ht <- FeatureHeatmap(
    srt = obj,
    group.by = group_by,
    features = features,
    show_row_names = length(features) <= 50,
    show_column_names = FALSE,
    heatmap_palcolor = c("deepskyblue4", "black", "orange"),
    group_palcolor = list(c("green3", "red2")),
    nlabel = min(20, length(features))
  )
  
  pdf(output_file, width = 6, height = max(8, length(features) * 0.15))
  print(ht$plot)
  if (!is.null(title)) {
    title(main = title)
  }
  dev.off()
  
  log_success("Heatmap saved")
}

#' Create Dot Plot of Condition-Specific Markers
#'
#' @param obj Seurat object
#' @param features Character vector of genes to plot
#' @param group_by Grouping variable
#' @param output_file Output file path
#' @param title Plot title
create_condition_dotplot <- function(obj, features, group_by = "Condition",
                                     output_file, title = NULL) {
  
  log_info(sprintf("Creating dot plot with %d features", length(features)))
  
  # Ensure Condition column exists
  if (!("Condition" %in% colnames(obj@meta.data))) {
    obj$Condition <- obj$orig.ident
  }
  
  ht <- GroupHeatmap(
    srt = obj,
    features = features,
    group.by = group_by,
    heatmap_palcolor = c("dodgerblue", "goldenrod1"),
    group_palcolor = list(c("green3", "red2")),
    show_row_names = TRUE,
    row_names_side = "left",
    add_dot = TRUE,
    add_reticle = TRUE
  )
  
  pdf(output_file, width = 6, height = max(5, length(features) * 0.2))
  print(ht$plot)
  if (!is.null(title)) {
    title(main = title)
  }
  dev.off()
  
  log_success("Dot plot saved")
}

#' Run Enrichment Analysis
#'
#' @param obj Seurat object with DE results
#' @param group_by Grouping variable
#' @param species Species for enrichment (default: "Mus_musculus")
#' @param db Database for enrichment (default: "GO_BP")
#' @return Seurat object with enrichment results
run_enrichment_analysis <- function(obj, group_by = "CellType",
                                    species = "Mus_musculus",
                                    db = "GO_BP") {
  
  log_info(sprintf("Running enrichment analysis on %s", group_by))
  
  obj <- RunEnrichment(
    srt = obj,
    group_by = group_by,
    db = db,
    species = species,
    DE_threshold = "avg_log2FC > 1 & p_val_adj < 0.05"
  )
  
  log_success("Enrichment analysis complete")
  return(obj)
}

#' Create Enrichment Comparison Plot
#'
#' @param obj Seurat object with enrichment results
#' @param group_by Grouping variable
#' @param groups Groups to compare
#' @param output_file Output file path
create_enrichment_plot <- function(obj, group_by = "CellType",
                                   groups = NULL, output_file) {
  
  log_info("Creating enrichment comparison plot")
  
  p <- EnrichmentPlot(
    srt = obj,
    group_by = group_by,
    group_use = groups,
    plot_type = "comparison"
  )
  
  ggsave(output_file, plot = p, width = 12, height = 10)
  log_success("Enrichment plot saved")
}

#' Save All Gene List
#'
#' @param obj Seurat object
#' @param output_file Output file path
save_all_genes <- function(obj, output_file) {
  log_info("Saving complete gene list")
  
  all_genes <- rownames(obj)
  write.table(all_genes,
              file = output_file,
              sep = "\t",
              row.names = FALSE,
              col.names = FALSE,
              quote = FALSE)
  
  log_info(sprintf("Saved %d genes", length(all_genes)))
}
