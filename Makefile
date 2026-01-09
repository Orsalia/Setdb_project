# Makefile for Single-Cell RNA-seq Analysis Pipeline
# Project: Lgr5Cre SETDB1 
.PHONY: all clean test install check help run-full run-quick

# Default target
all: run-full

# Help target
help:
	@echo "Single-Cell RNA-seq Analysis Pipeline"
	@echo "======================================"
	@echo ""
	@echo "Available targets:"
	@echo "  make all          - Run full pipeline (default)"
	@echo "  make run-full     - Run complete analysis"
	@echo "  make run-quick    - Run analysis without trajectory"
	@echo "  make install      - Install required R packages"
	@echo "  make check        - Validate configuration"
	@echo "  make test         - Run pipeline on test data"
	@echo "  make clean        - Remove output files"
	@echo "  make clean-all    - Remove all generated files including objects"
	@echo ""

# Install required R packages
install:
	@echo "Installing required R packages..."
	Rscript -e 'install.packages(c("yaml", "logger", "assertthat", "dplyr", "data.table", "magrittr", "ggplot2", "cowplot", "patchwork", "stringr", "BiocManager"), repos="http://cran.rstudio.com/")'
	Rscript -e 'BiocManager::install(c("Seurat", "DoubletFinder", "Signac", "SeuratWrappers", "monocle3", "Nebulosa", "BiocFileCache"))'
	Rscript -e 'if (!requireNamespace("SCP", quietly = TRUE)) remotes::install_github("zhanghao-njmu/SCP")'
	@echo "Installing Python packages..."
	pip3 install numpy pandas scipy matplotlib seaborn

# Check configuration and dependencies
check:
	@echo "Checking configuration..."
	@test -f config.yaml || (echo "ERROR: config.yaml not found" && exit 1)
	@echo "Checking R packages..."
	@Rscript -e 'required <- c("yaml", "logger", "Seurat", "DoubletFinder", "SCP"); missing <- required[!sapply(required, requireNamespace, quietly=TRUE)]; if(length(missing) > 0) { cat("Missing packages:", missing, "\n"); quit(status=1) }'
	@echo "Checking Python packages..."
	@python3 -c "import numpy, pandas, scipy, matplotlib, seaborn" || (echo "ERROR: Missing Python packages" && exit 1)
	@echo "All checks passed!"

# Run full pipeline
run-full: check
	@echo "Starting full pipeline execution..."
	@mkdir -p results/{plots,tables,objects} temp
	Rscript main.R config.yaml

# Run quick pipeline (skip trajectory analysis)
run-quick: check
	@echo "Starting quick pipeline execution (no trajectory)..."
	@mkdir -p results/{plots,tables,objects} temp
	Rscript main.R config.yaml --skip-trajectory

# Run with pre-computed doublets (for testing)
test: check
	@echo "Running test pipeline..."
	@mkdir -p results/{plots,tables,objects} temp
	Rscript main.R config.yaml --skip-doublets --skip-trajectory

# Clean output files (keep objects)
clean:
	@echo "Cleaning output files..."
	rm -rf results/plots/* results/tables/* temp/*
	rm -f pipeline.log
	@echo "Clean complete (objects preserved)"

# Clean all generated files
clean-all:
	@echo "Removing all generated files..."
	rm -rf results temp
	rm -f pipeline.log
	@echo "Clean complete"

# Create directory structure
setup:
	@echo "Creating directory structure..."
	@mkdir -p results/{plots,tables,objects} temp
	@mkdir -p results/cv_analysis
	@echo "Setup complete"

# Validate R syntax
lint:
	@echo "Checking R code syntax..."
	@Rscript -e 'source("utils.R"); source("data_loader.R"); source("preprocessing.R"); source("annotation.R"); source("differential_expression.R"); source("trajectory.R")'
	@echo "Syntax check passed"

# Run individual modules (for debugging)
run-load-data:
	@Rscript -e 'source("utils.R"); source("data_loader.R"); env <- initialize_pipeline(); conditions <- load_all_conditions(env$$config)'

run-preprocessing:
	@Rscript -e 'source("utils.R"); source("preprocessing.R"); obj <- readRDS("results/objects/merged_preprocessed.rds")'

# Generate test data summary
summary:
	@echo "Pipeline Summary"
	@echo "==============="
	@echo "Objects:"
	@ls -lh results/objects/ 2>/dev/null || echo "  No objects found"
	@echo ""
	@echo "Tables:"
	@ls -lh results/tables/ 2>/dev/null || echo "  No tables found"
	@echo ""
	@echo "Plots:"
	@ls -lh results/plots/ 2>/dev/null || echo "  No plots found"
	@echo ""
	@du -sh results/ temp/ 2>/dev/null || echo "  No data found"
