#!/usr/bin/env Rscript
# utils.R - Utility Functions for Single-Cell Analysis Pipeline
# Author: Bioinformatics Core
# Purpose: Reusable helper functions for scRNA-seq analysis

suppressPackageStartupMessages({
  library(yaml)
  library(logger)
  library(assertthat)
})

#' Initialize Pipeline Environment
#'
#' @param config_path Path to YAML configuration file
#' @return List containing configuration and directories
initialize_pipeline <- function(config_path = "config.yaml") {
  log_info("Initializing pipeline environment")
  
  # Load configuration
  assert_that(file.exists(config_path), 
              msg = sprintf("Configuration file not found: %s", config_path))
  config <- yaml::read_yaml(config_path)
  
  # Set random seed for reproducibility
  set.seed(config$project$seed)
  
  # Create output directories
  dirs <- list(
    output = config$project$output_dir,
    temp = config$project$temp_dir,
    plots = file.path(config$project$output_dir, "plots"),
    tables = file.path(config$project$output_dir, "tables"),
    objects = file.path(config$project$output_dir, "objects")
  )
  
  lapply(dirs, function(d) {
    if (!dir.exists(d)) {
      dir.create(d, recursive = TRUE)
      log_info(sprintf("Created directory: %s", d))
    }
  })
  
  log_success("Pipeline environment initialized")
  list(config = config, dirs = dirs)
}

#' Load Required Packages
#'
#' @param packages Character vector of package names
load_packages <- function(packages = NULL) {
  if (is.null(packages)) {
    packages <- c(
      "dplyr", "Seurat", "patchwork", "DoubletFinder",
      "data.table", "magrittr", "ggplot2", "cowplot",
      "stringr", "Signac", "SeuratWrappers", "monocle3",
      "Nebulosa", "BiocFileCache", "Matrix", "extrafont",
      "scp", "future", "future.apply"
    )
  }
  
  log_info("Loading required packages")
  
  for (pkg in packages) {
    if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
      log_error(sprintf("Package not available: %s", pkg))
      stop(sprintf("Please install package: %s", pkg))
    }
  }
  
  log_success(sprintf("Loaded %d packages", length(packages)))
  invisible(TRUE)
}

#' Validate Seurat Object
#'
#' @param obj Seurat object
#' @param min_cells Minimum number of cells
#' @param min_features Minimum number of features
validate_seurat_object <- function(obj, min_cells = 10, min_features = 100) {
  assert_that(inherits(obj, "Seurat"), 
              msg = "Object is not a valid Seurat object")
  assert_that(ncol(obj) >= min_cells,
              msg = sprintf("Too few cells: %d (minimum: %d)", ncol(obj), min_cells))
  assert_that(nrow(obj) >= min_features,
              msg = sprintf("Too few features: %d (minimum: %d)", nrow(obj), min_features))
  
  log_info(sprintf("Validated Seurat object: %d cells, %d features", 
                   ncol(obj), nrow(obj)))
  invisible(TRUE)
}

#' Safe File Write
#'
#' @param data Data to write
#' @param file_path Output file path
#' @param ... Additional arguments passed to write.table
safe_write_table <- function(data, file_path, ...) {
  tryCatch({
    write.table(data, file = file_path, sep = "\t", 
                row.names = TRUE, quote = FALSE, ...)
    log_info(sprintf("Saved file: %s", file_path))
  }, error = function(e) {
    log_error(sprintf("Failed to write file %s: %s", file_path, e$message))
    stop(e)
  })
}

#' Calculate QC Metrics
#'
#' @param obj Seurat object
#' @return Data frame with QC metrics
calculate_qc_metrics <- function(obj) {
  metrics <- data.frame(
    n_cells = ncol(obj),
    n_features = nrow(obj),
    median_genes = median(obj$nFeature_RNA),
    median_umis = median(obj$nCount_RNA),
    mean_mt_percent = mean(obj$percent.mt, na.rm = TRUE)
  )
  
  log_info(sprintf("QC metrics - Cells: %d, Features: %d, Median genes/cell: %.0f",
                   metrics$n_cells, metrics$n_features, metrics$median_genes))
  
  return(metrics)
}

#' Enable Parallel Processing
#'
#' @param n_workers Number of parallel workers (default: auto-detect)
enable_parallelization <- function(n_workers = NULL) {
  if (is.null(n_workers)) {
    n_workers <- max(1, parallel::detectCores() - 1)
  }
  
  future::plan("multicore", workers = n_workers)
  log_info(sprintf("Enabled parallel processing with %d workers", n_workers))
  
  invisible(TRUE)
}

#' Create Publication-Ready Plot Theme
#'
#' @param font_family Font family for plots
#' @return ggplot2 theme object
pub_theme <- function(font_family = "FreeSerif") {
  theme_minimal() +
    theme(
      text = element_text(family = font_family, size = 12),
      axis.text = element_text(size = 10),
      axis.title = element_text(size = 12, face = "bold"),
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      legend.text = element_text(size = 10),
      legend.title = element_text(size = 11, face = "bold"),
      panel.grid.minor = element_blank()
    )
}

#' Extract and Save Cell Counts per Cluster
#'
#' @param obj Seurat object
#' @param group_by Column name to group by
#' @param output_file Output file path
save_cell_counts <- function(obj, group_by = "seurat_clusters", output_file) {
  md <- obj@meta.data %>%
    as.data.table() %>%
    .[, .N, by = c("orig.ident", group_by)] %>%
    dcast(., orig.ident ~ get(group_by), value.var = "N", fill = 0)
  
  safe_write_table(md, output_file)
  return(md)
}

#' Convert Gene Names to Title Case (Mouse)
#'
#' @param genes Character vector of gene names
#' @return Character vector with proper case
format_mouse_genes <- function(genes) {
  genes %>%
    tolower() %>%
    str_to_title()
}

#' Log Session Information
log_session_info <- function() {
  log_info("===== Session Information =====")
  log_info(sprintf("R version: %s", R.version.string))
  log_info(sprintf("Platform: %s", R.version$platform))
  log_info(sprintf("Running on: %s", Sys.info()["nodename"]))
  log_info(sprintf("User: %s", Sys.info()["user"]))
  log_info("===============================")
}

#' Cleanup Temporary Files
#'
#' @param temp_dir Temporary directory to clean
cleanup_temp_files <- function(temp_dir) {
  if (dir.exists(temp_dir)) {
    files <- list.files(temp_dir, full.names = TRUE)
    if (length(files) > 0) {
      file.remove(files)
      log_info(sprintf("Removed %d temporary files", length(files)))
    }
  }
}
