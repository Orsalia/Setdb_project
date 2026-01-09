#!/usr/bin/env Rscript
# data_loader.R - Data Loading Module
# Purpose: Load and merge 10X Genomics scRNA-seq data

source("utils.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(logger)
  library(purrr)
})

#' Load 10X Data from Single Directory
#'
#' @param data_dir Path to 10X filtered feature matrix directory
#' @param project_name Project name for Seurat object
#' @param min_cells Minimum cells per feature
#' @param min_features Minimum features per cell
#' @return Seurat object
load_10x_data <- function(data_dir, project_name, min_cells = 3, min_features = 200) {
  log_info(sprintf("Loading 10X data from: %s", data_dir))
  
  assert_that(dir.exists(data_dir), 
              msg = sprintf("Directory does not exist: %s", data_dir))
  
  tryCatch({
    counts <- Read10X(data.dir = data_dir)
    
    obj <- CreateSeuratObject(
      counts = counts,
      project = project_name,
      min.cells = min_cells,
      min.features = min_features
    )
    
    validate_seurat_object(obj)
    log_success(sprintf("Loaded %s: %d cells, %d features", 
                       project_name, ncol(obj), nrow(obj)))
    
    return(obj)
    
  }, error = function(e) {
    log_error(sprintf("Failed to load data from %s: %s", data_dir, e$message))
    stop(e)
  })
}

#' Load Biological Replicates
#'
#' @param replicate_paths Named list of paths to replicate directories
#' @param condition_name Name of condition (e.g., "Setdb1KO" or "WT")
#' @param config Configuration list
#' @return List of Seurat objects
load_replicates <- function(replicate_paths, condition_name, config) {
  log_info(sprintf("Loading replicates for condition: %s", condition_name))
  
  replicate_names <- names(replicate_paths)
  
  objects <- map2(
    replicate_paths,
    replicate_names,
    ~ load_10x_data(
      data_dir = .x,
      project_name = sprintf("%s %s", condition_name, toupper(gsub("replicate_", "", .y))),
      min_cells = config$qc$min_cells,
      min_features = config$qc$min_features
    )
  )
  
  names(objects) <- replicate_names
  log_success(sprintf("Loaded %d replicates for %s", length(objects), condition_name))
  
  return(objects)
}

#' Merge Biological Replicates
#'
#' @param replicate_objects List of Seurat objects (replicates)
#' @param project_name Project name for merged object
#' @param cell_ids Prefixes for cell IDs
#' @return Merged Seurat object
merge_replicates <- function(replicate_objects, project_name, cell_ids = NULL) {
  log_info(sprintf("Merging %d replicates for %s", length(replicate_objects), project_name))
  
  if (is.null(cell_ids)) {
    cell_ids <- paste0("Rep_", LETTERS[seq_along(replicate_objects)])
  }
  
  assert_that(length(cell_ids) == length(replicate_objects),
              msg = "Number of cell_ids must match number of replicates")
  
  merged_obj <- merge(
    x = replicate_objects[[1]],
    y = replicate_objects[-1],
    add.cell.ids = cell_ids,
    project = project_name
  )
  
  validate_seurat_object(merged_obj)
  log_success(sprintf("Merged object: %d cells, %d features", 
                     ncol(merged_obj), nrow(merged_obj)))
  
  return(merged_obj)
}

#' Load and Merge Condition Data
#'
#' @param config Configuration list
#' @param condition Condition name ("setdb1ko" or "wildtype")
#' @return Merged Seurat object for condition
load_condition_data <- function(config, condition) {
  condition_config <- config$data[[condition]]
  condition_name <- ifelse(condition == "setdb1ko", "Setdb1KO", "Lgr5Cre")
  
  log_info(sprintf("===== Loading %s Condition =====", condition_name))
  
  # Load replicates
  replicate_objects <- load_replicates(
    replicate_paths = condition_config,
    condition_name = condition_name,
    config = config
  )
  
  # Merge replicates
  merged_obj <- merge_replicates(
    replicate_objects = replicate_objects,
    project_name = condition_name,
    cell_ids = c("Rep_A", "Rep_B")
  )
  
  log_info("===== Condition Loading Complete =====")
  return(merged_obj)
}

#' Load All Experimental Conditions
#'
#' @param config Configuration list
#' @return List containing both condition objects
load_all_conditions <- function(config) {
  log_info("========== LOADING ALL DATA ==========")
  
  conditions <- list(
    setdb1ko = load_condition_data(config, "setdb1ko"),
    wildtype = load_condition_data(config, "wildtype")
  )
  
  # Log summary
  log_info("Data loading summary:")
  log_info(sprintf("  Setdb1KO: %d cells, %d features", 
                   ncol(conditions$setdb1ko), nrow(conditions$setdb1ko)))
  log_info(sprintf("  Wildtype: %d cells, %d features", 
                   ncol(conditions$wildtype), nrow(conditions$wildtype)))
  
  log_success("========== DATA LOADING COMPLETE ==========")
  return(conditions)
}

#' Merge Experimental Conditions
#'
#' @param condition_objects List of condition objects
#' @param project_name Project name for final merged object
#' @return Merged Seurat object
merge_conditions <- function(condition_objects, project_name = "Lgr5Cre_MERGED") {
  log_info("Merging experimental conditions")
  
  merged_obj <- merge(
    x = condition_objects$setdb1ko,
    y = condition_objects$wildtype,
    add.cell.ids = c("Setdb1KO", "Lgr5Cre"),
    project = project_name
  )
  
  # Standardize condition names in metadata
  merged_obj$orig.ident <- plyr::mapvalues(
    x = merged_obj$orig.ident,
    from = c("Setdb1KO A", "Setdb1KO B", "Lgr5Cre A", "Lgr5Cre B"),
    to = c("Setdb1KO", "Setdb1KO", "Lgr5Cre", "Lgr5Cre")
  )
  
  validate_seurat_object(merged_obj, min_cells = 100)
  log_success(sprintf("Final merged object: %d cells, %d features", 
                     ncol(merged_obj), nrow(merged_obj)))
  
  return(merged_obj)
}
