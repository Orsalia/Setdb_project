# Single-Cell RNA-seq Analysis Pipeline
## Lgr5Cre SETDB1 Knockout Study


### Modular Design

```
scRNA-Pipeline/
├── config.yaml                    # Central configuration
├── main.R                         # Pipeline orchestrator
├── Makefile                       # Build automation
│
├── Core Modules (R)
│   ├── utils.R                    # Utility functions
│   ├── data_loader.R              # 10X data loading & merging
│   ├── preprocessing.R            # QC, normalization, clustering
│   ├── annotation.R               # Cell type annotation & visualization
│   ├── differential_expression.R  # Marker finding & DE analysis
│   └── trajectory.R               # Pseudotime analysis (Slingshot)
│
├── Analysis Modules (Python)
│   └── coefficient_variation.py  # CV analysis for cell heterogeneity
│
└── Output Structure
    ├── results/
    │   ├── plots/                 # All visualizations
    │   ├── tables/                # DE results, cell counts
    │   ├── objects/               # Saved Seurat objects
    │   └── cv_analysis/           # CV analysis results
    └── temp/                      # Temporary files
```

### Key Design Principles

1. **Modularity**: Each analysis step is isolated in its own module
2. **Configuration-driven**: All parameters centralized in YAML
3. **Robust error handling**: Comprehensive validation and logging
4. **Reproducibility**: Fixed random seeds, versioned objects
5. **Clinical-grade**: Validation at every step, no room for error
6. **Parallelization**: Multi-core support for compute-intensive steps

---


### Prerequisites

```bash
# R packages (will be installed by make install)
- Seurat, DoubletFinder, SCP
- dplyr, ggplot2, patchwork
- yaml, logger, assertthat

# Python packages
- numpy, pandas, scipy
- matplotlib, seaborn
```

### Installation

```bash
# Install all dependencies
make install

# Verify installation
make check
```

### Basic Usage

```bash
# Run complete pipeline
make all

# Run without trajectory (faster)
make run-quick

# Test with pre-computed doublets
make test
```

### Advanced Usage

```bash
# Run with custom config
Rscript main.R path/to/custom_config.yaml

# Skip specific stages
Rscript main.R config.yaml --skip-doublets --skip-trajectory

# Run in R session
source("main.R")
results <- main("config.yaml")
```

---

### Stage 1: Data Loading
- Load 10X Genomics data from multiple replicates
- Validate data integrity
- Merge biological replicates

**Output**: Raw Seurat objects per condition

### Stage 2: Doublet Detection
- DoubletFinder with condition-specific rates
- Quality control validation
- Visualization of doublet distribution

**Output**: Singlet-filtered objects

### Stage 3: Merge Conditions
- Combine WT and KO conditions
- Standardize metadata
- Generate merged object

**Output**: `merged_preprocessed.rds`

### Stage 4: Preprocessing
- Mitochondrial percentage calculation
- QC filtering (features, UMIs, MT%)
- Normalization (LogNormalize)
- Feature selection (VST)
- Scaling and PCA
- UMAP dimensionality reduction
- Graph-based clustering

**Output**: Preprocessed, clustered object

### Stage 5: Annotation
- Cell type annotation based on markers
- UMAP visualizations by condition and cell type
- Marker gene dot plots
- Cell count tables

**Output**: Annotated object with cell type labels

### Stage 6: Condition-Specific Analysis
- Split by condition (WT vs KO)
- Cell cycle scoring
- Condition-specific visualizations

**Output**: Separate WT and KO objects

### Stage 7: Differential Expression
- Within-condition cell type markers
- Between-condition comparisons
- Filtered results by significance thresholds

**Output**: DE tables for all comparisons

### Stage 8: Subset Analysis
- Lgr5+ cell isolation (Stem + Progenitor)
- Re-clustering of subsets
- Focused analysis

**Output**: Subset-specific objects

### Stage 9: Trajectory Analysis
- Slingshot pseudotime inference
- Multiple lineage identification
- Dynamic gene expression patterns
- Lineage-specific heatmaps

**Output**: Trajectory objects with lineage information

### Stage 10: Enrichment Analysis
- GO/pathway enrichment
- Cell type-specific enrichment
- Comparative plots

**Output**: Enrichment results and visualizations

### Stage 11: Cell Heterogeneity
- Coefficient of variation calculation (Python)
- Statistical comparison between conditions
- Distribution plots

**Output**: CV analysis results

---

## ⚙️ Configuration

Edit `config.yaml` to customize:

```yaml
# Example: Adjust QC thresholds
qc:
  min_features: 200      # Minimum genes per cell
  max_features: 4000     # Maximum genes per cell
  max_mt_percent: 5      # Maximum mitochondrial %
  max_counts: 18000      # Maximum UMI counts

# Example: Change clustering resolution
clustering:
  resolution: 0.5        # Higher = more clusters

# Example: Modify visualization colors
visualization:
  color_palettes:
    condition: ["green3", "red2"]
    cell_types: ["darkslategray3", "deepskyblue3", ...]
```

---


### Objects (`results/objects/`)
- `merged_preprocessed.rds`: Preprocessed merged data
- `merged_annotated.rds`: Annotated with cell types
- `wildtype_annotated.rds`: WT-specific object
- `knockout_annotated.rds`: KO-specific object
- `wildtype_trajectory.rds`: WT with trajectory info
- `knockout_trajectory.rds`: KO with trajectory info
- `lgr5_subset.rds`: Lgr5+ cells only
- `all_objects_final.rds`: All final objects

### Tables (`results/tables/`)
- `cells_per_cluster_condition.tsv`: Cell counts per cluster and condition
- `cell_type_markers.tsv`: Differential expression results
- `stem_i_condition1_markers.tsv`: WT-enriched genes in Stem I
- `stem_i_condition2_markers.tsv`: KO-enriched genes in Stem I
- (Similar files for each cell type comparison)
- `all_genes.tsv`: Complete gene list

### Plots (`results/plots/`)
- QC plots (pre/post filtering)
- UMAP visualizations
- Marker dot plots
- Cell cycle plots
- Trajectory visualizations
- Lineage heatmaps
- Enrichment plots

### CV Analysis (`results/cv_analysis/`)
- `cv_wildtype.tsv`: CV values per gene (WT)
- `cv_knockout.tsv`: CV values per gene (KO)
- `cv_comparison_statistics.tsv`: Statistical test results
- `cv_comparison_per_gene.tsv`: Gene-level comparisons
- `cv_boxplot.pdf`: Distribution comparison
- `cv_distribution.pdf`: Density plots

---



### Common Issues

**Memory errors during processing:**
```bash
# Increase R memory limit
R_MAX_MEM_SIZE=16G Rscript main.R
```

**Missing packages:**
```bash
# Reinstall dependencies
make install
```

**Configuration errors:**
```bash
# Validate config
make check
```

**Slow trajectory analysis:**
```bash
# Skip trajectory for faster testing
make run-quick
```

### Logs

Pipeline logs are saved to `pipeline.log`:
```bash
# Monitor progress
tail -f pipeline.log

# Search for errors
grep ERROR pipeline.log
```

---


```bash
# Quick validation run
make test

# Check specific module
make run-load-data

# View summary
make summary
```



