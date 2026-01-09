library(dplyr)
library(Seurat)
#library(monocle3)
library("stringr")
library("factoextra")
library("Rtsne")
library(tidyverse)
library(SingleCellExperiment); library(scDblFinder)

my_object <- readRDS("/home/orsalia/Desktop/scRNA/Setbp1/Lgr5Cre_MERGED_Renamed.rds")

p1 <- DimPlot(my_object, reduction = "umap", group.by = "CellType")

clusters_to_show <- c("Stem I", "Stem II", "Stem III", "Progenitor I", "Progenitor II", "Ent.Immature")

Idents(my_object) <- "CellType"
my_object <- subset(my_object, idents = clusters_to_show)

p2 <- DimPlot(my_object, reduction = "umap", label = TRUE)

p3 <- DimPlot(my_object, reduction = "umap", 
        cells.highlight = WhichCells(my_object, idents = clusters_to_show),
        cols.highlight = "red",
        cols = "grey80",
        label = TRUE)


Idents(my_object) <- "CellType"          # make sure identities are clusters

clusters_to_keep <- clusters_to_show
obj_sub <- subset(my_object, idents = clusters_to_keep)
dims_use <- 1:20

obj_sub <- ScaleData(obj_sub)
obj_sub <- RunPCA(obj_sub)
obj_sub <- NormalizeData(obj_sub)
obj_sub<- FindVariableFeatures(obj_sub, 
                                  selection.method = "vst",
                                  nfeatures = 2000)
obj_sub <- FindNeighbors(obj_sub, dims = 1:20)
obj_sub <- RunUMAP(obj_sub, dims = 1:20)


p4<-DimPlot(obj_sub, reduction = "umap", label = TRUE)

p5 <- DimPlot(obj_sub, reduction = "umap", split.by = "orig.ident",label = TRUE)

library(Seurat)
library(SingleCellExperiment)
library(slingshot)
# Convert
sce <- as.SingleCellExperiment(obj_sub)

# Make sure cluster labels exist in colData
# (as.SingleCellExperiment should keep seurat_clusters, but ensure it)
colData(sce)$CellType <- obj_sub$CellType
colData(sce)$condition       <- obj_sub$orig.ident

reducedDims(sce)

# Extract UMAP from Seurat
umap <- Embeddings(obj_sub, "umap")   # matrix: cells × 2

# Add it to SCE
reducedDims(sce)$UMAP <- umap

# Confirm it worked
reducedDimNames(sce)

sce <- slingshot(
  sce,
  clusterLabels = 'CellType',
  reducedDim    = 'UMAP',
  start.clus    = 'Stem I',                       # root cell type
  end.clus      = c('Stem II','Stem III','Progenitor I',   # all distinct terminal types
                    'Progenitor II','Ent.Immature')
)

names(slingCurves(sce))   # now see how many lineages you get

library(dplyr)
library(ggplot2)

# UMAP coordinates
umap_df <- as.data.frame(Embeddings(obj_sub, "umap"))
colnames(umap_df)[1:2] <- c("UMAP_1", "UMAP_2")

# Add metadata
umap_df$condition <- obj_sub$orig.ident              # Lgr5Cre / Setdb1KO
umap_df$cluster   <- Idents(obj_sub)                # cluster identities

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
umap_df <- as.data.frame(Embeddings(obj_sub, "umap"))
colnames(umap_df)[1:2] <- c("UMAP_1", "UMAP_2")

# condition metadata
umap_df$condition <- obj_sub$orig.ident   # "Lgr5Cre" / "Setdb1KO"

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


library(ggplot2)
library(dplyr)

### --- UMAP coordinates for each cell ---
umap_df <- as.data.frame(Embeddings(obj_sub, "umap"))
colnames(umap_df)[1:2] <- c("UMAP_1", "UMAP_2")

umap_df$celltype  <- obj_sub$CellType   # match your column name
umap_df$condition <- obj_sub$orig.ident


crv <- slingCurves(sce)

curve_list <- lapply(seq_along(crv), function(i){
  data.frame(
    UMAP_1  = crv[[i]]$s[,1],
    UMAP_2  = crv[[i]]$s[,2],
    lineage = names(crv)[i]
  )
})

curve_df <- bind_rows(curve_list)


conds <- unique(umap_df$condition)

curve_df_cond <- lapply(conds, function(cd) {
  cbind(curve_df, condition = cd)
}) %% bind_rows()

ggplot() 
geom_point(
  data = umap_df,
  aes(x = UMAP_1, y = UMAP_2, color = celltype),
  size = 0.5, alpha = 0.8
) 
geom_path(
  data = curve_df_cond,
  aes(x = UMAP_1, y = UMAP_2,
      color = lineage,
      group = interaction(lineage, condition)),
  size = 1.5
) 
facet_wrap(~ condition) +
  theme_classic(base_size = 14) +
  labs(color = "Cell Type / Lineage",
       title = "UMAP with Slingshot Lineages per Condition")



library(RColorBrewer)

# Colors for clusters
clusters  <- sce$seurat_clusters
n_clust   <- length(unique(clusters))
clust_cols <- brewer.pal(max(n_clust, 3), "Set3")[1:n_clust]
names(clust_cols) <- sort(unique(clusters))

# UMAP coordinates
umap <- reducedDim(sce, "UMAP")

# Plot
plot(
  umap,
  col = clust_cols[clusters],
  pch = 16, cex = 0.6,
  xlab = "UMAP 1", ylab = "UMAP 2",
  main = "Slingshot trajectories on merged UMAP"
)
lines(SlingshotDataSet(sce), lwd = 2, col = 'black')

library(ggplot2)

umap_df <- as.data.frame(Embeddings(obj_sub, "umap"))
umap_df$cluster <- Idents(obj_sub)

# Slingshot curves
crv <- slingCurves(sce)

####################################################################
################################################################################################
#################################################
# Get pseudotime matrix (one column per lineage)
pt <- slingPseudotime(sce)

# For example, first lineage:
obj_sub$sling_pt_lineage1 <- pt[, 1]

# Now you can plot in Seurat:
FeaturePlot(obj_sub, features = "sling_pt_lineage1", reduction = "umap")
#VlnPlot(obj_sub, features = "sling_pt_lineage1", group.by = "seurat_clusters")
#VlnPlot(obj_sub, features = "sling_pt_lineage1", group.by = "condition")

library(slingshot)

umap <- reducedDim(sce, "UMAP")          # your UMAP coords in SCE
clusters <- sce$seurat_clusters

# simple cluster colors
cols <- rainbow(length(levels(clusters)))[as.numeric(clusters)]

plot(
  umap,
  col = cols,
  pch = 16, cex = 0.5,
  xlab = "UMAP 1", ylab = "UMAP 2",
  main = "Slingshot trajectories with arrows"
)

# draw slingshot curves
lines(SlingshotDataSet(sce), lwd = 2, col = "black")

# add arrows
crvs <- slingCurves(sce)
for (crv in crvs) {
  coords <- crv$s               # matrix with 2 columns (UMAP dims)
  x <- coords[, 1]
  y <- coords[, 2]
  n <- length(x)
  
  # arrow from second-last to last point
  arrows(
    x0 = x[n-1], y0 = y[n-1],
    x1 = x[n],   y1 = y[n],
    length = 0.15, lwd = 2, col = "black"
  )
}


library(ggplot2)
library(dplyr)

# 1) UMAP + metadata
umap_df <- as.data.frame(reducedDim(sce, "UMAP"))
colnames(umap_df)[1:2] <- c("UMAP_1", "UMAP_2")
umap_df$cluster   <- sce$seurat_clusters
umap_df$condition <- sce$condition

# 2) Extract curves without assuming column names
crvs <- slingCurves(sce)

curve_list <- lapply(seq_along(crvs), function(i) {
  coords <- as.data.frame(crvs[[i]]$s)
  # enforce consistent colnames for plotting
  colnames(coords)[1:2] <- c("UMAP_1", "UMAP_2")
  coords$curve <- paste0("lineage_", i)
  coords$idx   <- seq_len(nrow(coords))
  coords
})
curve_df <- do.call(rbind, curve_list)

# 3) One arrow per lineage (from second-last to last point)
arrow_df <- curve_df %>%
  group_by(curve) %>%
  summarise(
    x0 = UMAP_1[n() - 1],
    y0 = UMAP_2[n() - 1],
    x1 = UMAP_1[n()],
    y1 = UMAP_2[n()]
  )

# 4) Plot
ggplot(umap_df, aes(UMAP_1, UMAP_2)) +
  geom_point(aes(color = cluster), size = 0.5, alpha = 0.8) +
  geom_path(
    data = curve_df,
    aes(x = UMAP_1, y = UMAP_2, group = curve),
    color = "black", linewidth = 1
  ) +
  geom_segment(
    data = arrow_df,
    aes(x = x0, y = y0, xend = x1, yend = y1),
    arrow = arrow(length = unit(0.25, "cm")),
    linewidth = 1.2,
    color = "black"
  ) +
  theme_classic() +
  labs(title = "Slingshot trajectories with arrows on UMAP")

# Get pseudotime matrix (one column per lineage)
pt <- slingPseudotime(sce)

# For example, first lineage:
obj_sub$sling_pt_lineage1 <- pt[, 1]

# Now you can plot in Seurat:
FeaturePlot(obj_sub, features = "sling_pt_lineage1", reduction = "umap")



sce <- slingshot(sce, clusterLabels = "seurat_clusters", reducedDim = "UMAP")


library(slingshot)
# pseudotime matrix: cells × lineages
pt <- slingPseudotime(sce)
# Option A: use first lineage
pt1 <- pt[, 1]
# Option B: mean pseudotime across all lineages (ignoring NAs)
pt_mean <- apply(pt, 1, function(x) mean(x, na.rm = TRUE))


library(ggplot2)
library(dplyr)

umap_df <- as.data.frame(reducedDim(sce, "UMAP"))
colnames(umap_df)[1:2] <- c("UMAP_1", "UMAP_2")

umap_df$pseudotime <- pt_mean
umap_df$cluster    <- sce$seurat_clusters
umap_df$condition  <- sce$condition

crvs <- slingCurves(sce)

# all curve points
curve_list <- lapply(seq_along(crvs), function(i) {
  coords <- as.data.frame(crvs[[i]]$s)
  colnames(coords)[1:2] <- c("UMAP_1", "UMAP_2")
  coords$curve <- paste0("lineage_", i)
  coords$idx   <- seq_len(nrow(coords))
  coords
})
curve_df <- do.call(rbind, curve_list)

# one arrow per lineage: from second-last to last point
arrow_df <- curve_df %>%
  group_by(curve) %>%
  summarise(
    x0 = UMAP_1[n() - 1],
    y0 = UMAP_2[n() - 1],
    x1 = UMAP_1[n()],
    y1 = UMAP_2[n()]
  )


ggplot(umap_df, aes(UMAP_1, UMAP_2)) +
  # cells colored by pseudotime
  geom_point(aes(color = pseudotime), size = 0.6) +
  scale_color_viridis_c(option = "magma", na.value = "grey90") +
  
  # trajectories as black paths
  geom_path(
    data = curve_df,
    aes(x = UMAP_1, y = UMAP_2, group = curve),
    color = "black",
    linewidth = 0.9
  ) +
  
  # arrow at end of each trajectory
  geom_segment(
    data = arrow_df,
    aes(x = x0, y = y0, xend = x1, yend = y1),
    arrow = arrow(length = unit(0.25, "cm")),
    linewidth = 1.2,
    color = "black"
  ) +
  
  theme_classic() +
  labs(
    title = "Trajectory pseudotime on UMAP with arrows",
    color = "Pseudotime"
  )



library(ggplot2)
library(dplyr)
library(slingshot)
library(grid)   # for arrow()
library(SingleCellExperiment)

# 1. Take pseudotime from slingshot
pt_cols <- grep("^slingPseudotime_", colnames(colData(sce)), value = TRUE)

pt_mat <- as.matrix(colData(sce)[, pt_cols, drop = FALSE])
pseudotime <- apply(pt_mat, 1, function(x) min(x, na.rm = TRUE))
pseudotime[!is.finite(pseudotime)] <- NA

# 2. Get UMAP from Seurat and standardize names
umap <- Embeddings(obj_sub, "umap")    # cells x 2
umap_df <- as.data.frame(umap)
colnames(umap_df)[1:2] <- c("x", "y")

# 3. Add metadata
umap_df$CellType   <- obj_sub$CellType
umap_df$pseudotime <- pseudotime

sds    <- SlingshotDataSet(sce)
curves <- slingCurves(sds)

curve_df <- do.call(rbind, lapply(seq_along(curves), function(i) {
  crv <- curves[[i]]
  df  <- as.data.frame(crv$s)   # curve coordinates
  colnames(df)[1:2] <- c("x", "y")
  df$curve <- paste0("Lineage", i)
  df$ord   <- seq_len(nrow(df))
  df
}))

p <- ggplot() +
  # cells colored by pseudotime
  geom_point(
    data = umap_df,
    aes(x = x, y = y, color = pseudotime),
    size  = 0.6,
    alpha = 0.9
  ) +
  # lineage curves with arrows
  geom_path(
    data = curve_df,
    aes(x = x, y = y, group = curve),
    linewidth = 1.1,
    arrow = arrow(type = "closed", length = unit(0.15, "cm"))
  ) +
  coord_equal() +
  scale_color_viridis_c(
    name   = "Pseudotime",
    option = "plasma",
    na.value = "grey85"
  ) +
  theme_classic() +
  theme(
    axis.title = element_text(size = 12),
    axis.text  = element_text(size = 10),
    legend.title = element_text(size = 11),
    legend.text  = element_text(size = 9)
  )

p_facets <- ggplot() +
  geom_point(
    data = umap_df,
    aes(x = x, y = y, color = pseudotime),
    size  = 0.6,
    alpha = 0.9
  ) +
  geom_path(
    data = curve_df,
    aes(x = x, y = y, group = curve),
    linewidth = 1.1,
    arrow = arrow(type = "closed", length = unit(0.15, "cm"))
  ) +
  coord_equal() +
  scale_color_viridis_c(
    name   = "Pseudotime",
    option = "plasma",
    na.value = "grey85"
  ) +
  facet_wrap(~ CellType) +
  theme_classic()

p_facets

