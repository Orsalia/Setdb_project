library(dplyr)
library(Seurat)
#library(monocle3)
library("stringr")
library("factoextra")
library("Rtsne")
library(tidyverse)
library(SingleCellExperiment); library(scDblFinder)

my_object <- readRDS("/home/orsalia/Desktop/scRNA/Setbp1/Lgr5Cre_MERGED_Renamed.rds")

p1 <- DimPlot(my_object, reduction = "umap", split.by = "orig.ident",label = TRUE)

library(Seurat)
library(SingleCellExperiment)
library(slingshot)
# Convert
sce <- as.SingleCellExperiment(my_object)

# Make sure cluster labels exist in colData
# (as.SingleCellExperiment should keep seurat_clusters, but ensure it)
colData(sce)$CellType <- my_object$CellType
colData(sce)$condition       <- my_object$orig.ident

reducedDims(sce)

# Extract UMAP from Seurat
umap <- Embeddings(my_object, "umap")   # matrix: cells × 2

# Add it to SCE
reducedDims(sce)$UMAP <- umap

# Confirm it worked
reducedDimNames(sce)

sce <- slingshot(
  sce,
  clusterLabels = 'CellType',
  reducedDim    = 'UMAP',
  start.clus    = 'Stem I',                       # root cell type
  end.clus      = c('Stem II','Stem III','Progenitor I','Goblet I', 'Goblet II','Goblet III','Tuft',   # all distinct terminal types
                    'Progenitor II','Ent.Immature','Enteroendocrine I','Enteroendocrine II','Ent.Mature')
)

names(slingCurves(sce))   # now see how many lineages you get

library(dplyr)
library(ggplot2)

# UMAP coordinates
umap_df <- as.data.frame(Embeddings(my_object, "umap"))
colnames(umap_df)[1:2] <- c("UMAP_1", "UMAP_2")

# Add metadata
umap_df$condition <-my_object$orig.ident              # Lgr5Cre / Setdb1KO
umap_df$cluster   <- Idents(my_object)                # cluster identities

crv <- slingCurves(sce)
conditions <- unique(umap_df$condition)

# build lineage curve coordinates
base_curve_df <- lapply(names(crv), function(ln) {
  data.frame(
    UMAP_1 = crv[[ln]]$s[,1],
    UMAP_2 = crv[[ln]]$s[,2],
    lineage = ln
  )
}) %>% bind_rows()

# repeat curves for each condition so they appear in both facets
curve_df <- lapply(conditions, function(cd) {
  df <- base_curve_df
  df$condition <- cd
  df
}) %>% bind_rows()

library(grid)  # for arrow()

ggplot() +
  # cells colored by cluster identity
  geom_point(
    data = umap_df,
    aes(x = UMAP_1, y = UMAP_2, color = cluster),
    size = 0.5,
    alpha = 0.9
  ) +
  # Slingshot lineages drawn as black curves with arrows
  geom_path(
    data = curve_df,
    aes(x = UMAP_1, y = UMAP_2, group = lineage),
    color = "black",
    linewidth = 1.3,
    arrow = arrow(type = "closed", length = unit(0.15, "cm"))
  ) +
  facet_wrap(~ condition) +
  theme_classic(base_size = 14) +
  labs(
    color = "Cluster",
    x = "UMAP 1",
    y = "UMAP 2",
    title = "Split UMAP by condition with Slingshot lineages"
  )




library(dplyr)
library(ggplot2)

# UMAP coords from Seurat
umap_df <- as.data.frame(Embeddings(my_object, "umap"))
colnames(umap_df)[1:2] <- c("UMAP_1", "UMAP_2")

# condition metadata
umap_df$condition <- my_object$orig.ident   # "Lgr5Cre" / "Setdb1KO"

crv <- slingCurves(sce)
conditions <- unique(umap_df$condition)

base_curve_df <- lapply(names(crv), function(ln) {
  data.frame(
    UMAP_1 = crv[[ln]]$s[, 1],
    UMAP_2 = crv[[ln]]$s[, 2],
    lineage = ln
  )
}) %>% bind_rows()

curve_df <- lapply(conditions, function(cd) {
  df <- base_curve_df
  df$condition <- cd
  df
}) %>% bind_rows()

library(grid)  # for arrow()

ggplot() +
  # cells: colored by pseudotime
  geom_point(
    data = umap_df,
    aes(x = UMAP_1, y = UMAP_2, color = pseudotime),
    size = 0.5,
    alpha = 0.9
  ) +
  # lineages: black curves with arrows
  geom_path(
    data = curve_df,
    aes(x = UMAP_1, y = UMAP_2, group = lineage),
    color = "black",
    linewidth = 1.3,
    arrow = arrow(type = "closed", length = unit(0.15, "cm"))
  ) +
  facet_wrap(~ condition) +
  scale_color_viridis_c(option = "plasma", na.value = "grey90") +
  theme_classic(base_size = 14) +
  labs(
    color = "Pseudotime",
    x = "UMAP_1",
    y = "UMAP_2",
    title = "UMAP with Slingshot lineages and pseudotime per condition"
  )













