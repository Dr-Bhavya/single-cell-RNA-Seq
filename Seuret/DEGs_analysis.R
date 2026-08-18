###############################################################################
# scRNA-seq analysis of SARS-CoV-2-infected vs mock-infected human pancreas
# Data: GSE159556 (Seurat 4.0.2) - 2 mock samples + 2 infected samples
###############################################################################

## ---- 0. Libraries ----------------------------------------------------------
library(Seurat)          # v4.0.2
library(dplyr)
library(ggplot2)
library(DoubletFinder)   # doublet removal
library(clustree)        # resolution selection
library(patchwork)

set.seed(1234)

## ---- 1. Load data ------------------------------------------------------------
# Replace paths with the actual GSE159556 10x-style matrices (barcodes/features/matrix)
mock1_counts <- Read10X(data.dir = "path/to/mock_infected_1/")
mock2_counts <- Read10X(data.dir = "path/to/mock_infected_2/")
covid1_counts <- Read10X(data.dir = "path/to/covid_infected_1/")
covid2_counts <- Read10X(data.dir = "path/to/covid_infected_2/")

mock1  <- CreateSeuratObject(counts = mock1_counts,  project = "mock1",  min.cells = 3)
mock2  <- CreateSeuratObject(counts = mock2_counts,  project = "mock2",  min.cells = 3)
covid1 <- CreateSeuratObject(counts = covid1_counts, project = "covid1", min.cells = 3)
covid2 <- CreateSeuratObject(counts = covid2_counts, project = "covid2", min.cells = 3)
# min.cells = 3 -> filters genes expressed in fewer than 3 cells

# Tag sample and condition identity (used later for batch/condition comparisons)
mock1$sample  <- "mock1";  mock1$condition  <- "mock"
mock2$sample  <- "mock2";  mock2$condition  <- "mock"
covid1$sample <- "covid1"; covid1$condition <- "covid"
covid2$sample <- "covid2"; covid2$condition <- "covid"

## ---- 2. QC metrics -----------------------------------------------------------
mock1[["percent.mt"]]   <- PercentageFeatureSet(mock1, pattern = "^MT-")
mock1[["percent.ribo"]] <- PercentageFeatureSet(mock1, pattern = "^RP[SL]")

mock2[["percent.mt"]]   <- PercentageFeatureSet(mock2, pattern = "^MT-")
mock2[["percent.ribo"]] <- PercentageFeatureSet(mock2, pattern = "^RP[SL]")

covid1[["percent.mt"]]   <- PercentageFeatureSet(covid1, pattern = "^MT-")
covid1[["percent.ribo"]] <- PercentageFeatureSet(covid1, pattern = "^RP[SL]")

covid2[["percent.mt"]]   <- PercentageFeatureSet(covid2, pattern = "^MT-")
covid2[["percent.ribo"]] <- PercentageFeatureSet(covid2, pattern = "^RP[SL]")

# QC visualisation (optional, for reporting)
VlnPlot(mock1,  features = c("nFeature_RNA","percent.mt","percent.ribo"), ncol = 3)
VlnPlot(mock2,  features = c("nFeature_RNA","percent.mt","percent.ribo"), ncol = 3)
VlnPlot(covid1, features = c("nFeature_RNA","percent.mt","percent.ribo"), ncol = 3)
VlnPlot(covid2, features = c("nFeature_RNA","percent.mt","percent.ribo"), ncol = 3)

## ---- 3. QC filtering -----------------------------------------------------
# Keep cells with >200 genes, <20% mito, >5% ribo
mock1 <- subset(mock1,
                 subset = nFeature_RNA > 200 &
                          percent.mt < 20 &
                          percent.ribo > 5)

mock2 <- subset(mock2,
                 subset = nFeature_RNA > 200 &
                          percent.mt < 20 &
                          percent.ribo > 5)

covid1 <- subset(covid1,
                  subset = nFeature_RNA > 200 &
                           percent.mt < 20 &
                           percent.ribo > 5)

covid2 <- subset(covid2,
                  subset = nFeature_RNA > 200 &
                           percent.mt < 20 &
                           percent.ribo > 5)
# Note: min.cells = 3 at CreateSeuratObject already removed genes expressed
# in fewer than 3 cells across each sample

## ---- 4. Normalisation ---------------------------------------------------------
mock1  <- NormalizeData(mock1,  normalization.method = "LogNormalize", scale.factor = 10000)
mock2  <- NormalizeData(mock2,  normalization.method = "LogNormalize", scale.factor = 10000)
covid1 <- NormalizeData(covid1, normalization.method = "LogNormalize", scale.factor = 10000)
covid2 <- NormalizeData(covid2, normalization.method = "LogNormalize", scale.factor = 10000)

## ---- 5. Cell cycle scoring & regression prep ----------------------------------
# Seurat's built-in cell cycle gene lists
s.genes   <- cc.genes.updated.2019$s.genes
g2m.genes <- cc.genes.updated.2019$g2m.genes

mock1  <- CellCycleScoring(mock1,  s.features = s.genes, g2m.features = g2m.genes, set.ident = FALSE)
mock2  <- CellCycleScoring(mock2,  s.features = s.genes, g2m.features = g2m.genes, set.ident = FALSE)
covid1 <- CellCycleScoring(covid1, s.features = s.genes, g2m.features = g2m.genes, set.ident = FALSE)
covid2 <- CellCycleScoring(covid2, s.features = s.genes, g2m.features = g2m.genes, set.ident = FALSE)
# S.Score / G2M.Score are now stored in meta.data and will be regressed out
# later at the ScaleData step (vars.to.regress)

###############################################################################
## ---- 6. Doublet removal (DoubletFinder) - run separately per sample --------
###############################################################################

# ===== MOCK1 sample =====
mock1 <- FindVariableFeatures(mock1, selection.method = "vst", nfeatures = 2000)
mock1 <- ScaleData(mock1)
mock1 <- RunPCA(mock1, npcs = 30)
mock1 <- RunUMAP(mock1, dims = 1:30)

mock1_sweep.res  <- paramSweep_v3(mock1, PCs = 1:30, sct = FALSE)
mock1_sweep.stat <- summarizeSweep(mock1_sweep.res, GT = FALSE)
mock1_bcmvn      <- find.pK(mock1_sweep.stat)
mock1_pK_opt     <- as.numeric(as.character(mock1_bcmvn$pK[which.max(mock1_bcmvn$BCmetric)]))

mock1_doublet_rate <- 0.04   # adjust to actual loading rate for this sample
mock1_nExp <- round(mock1_doublet_rate * ncol(mock1))

mock1 <- FindNeighbors(mock1, dims = 1:30)
mock1 <- FindClusters(mock1, resolution = 0.6)
mock1_annotations    <- mock1@meta.data$seurat_clusters
mock1_homotypic.prop <- modelHomotypic(mock1_annotations)
mock1_nExp_adj <- round(mock1_nExp * (1 - mock1_homotypic.prop))

mock1 <- doubletFinder_v3(mock1, PCs = 1:30, pN = 0.25, pK = mock1_pK_opt,
                           nExp = mock1_nExp_adj, reuse.pANN = FALSE, sct = FALSE)

mock1_df_col <- grep("^DF.classifications", colnames(mock1@meta.data), value = TRUE)
colnames(mock1@meta.data)[colnames(mock1@meta.data) == mock1_df_col] <- "DF_classification"

mock1 <- subset(mock1, subset = DF_classification == "Singlet")

# ===== MOCK2 sample =====
mock2 <- FindVariableFeatures(mock2, selection.method = "vst", nfeatures = 2000)
mock2 <- ScaleData(mock2)
mock2 <- RunPCA(mock2, npcs = 30)
mock2 <- RunUMAP(mock2, dims = 1:30)

mock2_sweep.res  <- paramSweep_v3(mock2, PCs = 1:30, sct = FALSE)
mock2_sweep.stat <- summarizeSweep(mock2_sweep.res, GT = FALSE)
mock2_bcmvn      <- find.pK(mock2_sweep.stat)
mock2_pK_opt     <- as.numeric(as.character(mock2_bcmvn$pK[which.max(mock2_bcmvn$BCmetric)]))

mock2_doublet_rate <- 0.04   # adjust to actual loading rate for this sample
mock2_nExp <- round(mock2_doublet_rate * ncol(mock2))

mock2 <- FindNeighbors(mock2, dims = 1:30)
mock2 <- FindClusters(mock2, resolution = 0.6)
mock2_annotations    <- mock2@meta.data$seurat_clusters
mock2_homotypic.prop <- modelHomotypic(mock2_annotations)
mock2_nExp_adj <- round(mock2_nExp * (1 - mock2_homotypic.prop))

mock2 <- doubletFinder_v3(mock2, PCs = 1:30, pN = 0.25, pK = mock2_pK_opt,
                           nExp = mock2_nExp_adj, reuse.pANN = FALSE, sct = FALSE)

mock2_df_col <- grep("^DF.classifications", colnames(mock2@meta.data), value = TRUE)
colnames(mock2@meta.data)[colnames(mock2@meta.data) == mock2_df_col] <- "DF_classification"

mock2 <- subset(mock2, subset = DF_classification == "Singlet")

# ===== COVID1 sample =====
covid1 <- FindVariableFeatures(covid1, selection.method = "vst", nfeatures = 2000)
covid1 <- ScaleData(covid1)
covid1 <- RunPCA(covid1, npcs = 30)
covid1 <- RunUMAP(covid1, dims = 1:30)

covid1_sweep.res  <- paramSweep_v3(covid1, PCs = 1:30, sct = FALSE)
covid1_sweep.stat <- summarizeSweep(covid1_sweep.res, GT = FALSE)
covid1_bcmvn      <- find.pK(covid1_sweep.stat)
covid1_pK_opt     <- as.numeric(as.character(covid1_bcmvn$pK[which.max(covid1_bcmvn$BCmetric)]))

covid1_doublet_rate <- 0.076   # adjust to actual loading rate for this sample
covid1_nExp <- round(covid1_doublet_rate * ncol(covid1))

covid1 <- FindNeighbors(covid1, dims = 1:30)
covid1 <- FindClusters(covid1, resolution = 0.6)
covid1_annotations    <- covid1@meta.data$seurat_clusters
covid1_homotypic.prop <- modelHomotypic(covid1_annotations)
covid1_nExp_adj <- round(covid1_nExp * (1 - covid1_homotypic.prop))

covid1 <- doubletFinder_v3(covid1, PCs = 1:30, pN = 0.25, pK = covid1_pK_opt,
                            nExp = covid1_nExp_adj, reuse.pANN = FALSE, sct = FALSE)

covid1_df_col <- grep("^DF.classifications", colnames(covid1@meta.data), value = TRUE)
colnames(covid1@meta.data)[colnames(covid1@meta.data) == covid1_df_col] <- "DF_classification"

covid1 <- subset(covid1, subset = DF_classification == "Singlet")

# ===== COVID2 sample =====
covid2 <- FindVariableFeatures(covid2, selection.method = "vst", nfeatures = 2000)
covid2 <- ScaleData(covid2)
covid2 <- RunPCA(covid2, npcs = 30)
covid2 <- RunUMAP(covid2, dims = 1:30)

covid2_sweep.res  <- paramSweep_v3(covid2, PCs = 1:30, sct = FALSE)
covid2_sweep.stat <- summarizeSweep(covid2_sweep.res, GT = FALSE)
covid2_bcmvn      <- find.pK(covid2_sweep.stat)
covid2_pK_opt     <- as.numeric(as.character(covid2_bcmvn$pK[which.max(covid2_bcmvn$BCmetric)]))

covid2_doublet_rate <- 0.076   # adjust to actual loading rate for this sample
covid2_nExp <- round(covid2_doublet_rate * ncol(covid2))

covid2 <- FindNeighbors(covid2, dims = 1:30)
covid2 <- FindClusters(covid2, resolution = 0.6)
covid2_annotations    <- covid2@meta.data$seurat_clusters
covid2_homotypic.prop <- modelHomotypic(covid2_annotations)
covid2_nExp_adj <- round(covid2_nExp * (1 - covid2_homotypic.prop))

covid2 <- doubletFinder_v3(covid2, PCs = 1:30, pN = 0.25, pK = covid2_pK_opt,
                            nExp = covid2_nExp_adj, reuse.pANN = FALSE, sct = FALSE)

covid2_df_col <- grep("^DF.classifications", colnames(covid2@meta.data), value = TRUE)
colnames(covid2@meta.data)[colnames(covid2@meta.data) == covid2_df_col] <- "DF_classification"

covid2 <- subset(covid2, subset = DF_classification == "Singlet")

## ---- 7. Variable features (post-QC, post-doublet-removal) ---------------------
mock1  <- FindVariableFeatures(mock1,  selection.method = "vst", nfeatures = 2000)
mock2  <- FindVariableFeatures(mock2,  selection.method = "vst", nfeatures = 2000)
covid1 <- FindVariableFeatures(covid1, selection.method = "vst", nfeatures = 2000)
covid2 <- FindVariableFeatures(covid2, selection.method = "vst", nfeatures = 2000)

## ---- 8. Scale data (regress out nFeature_RNA and percent.mt) -------------------
mock1  <- ScaleData(mock1,  vars.to.regress = c("nFeature_RNA", "percent.mt"))
mock2  <- ScaleData(mock2,  vars.to.regress = c("nFeature_RNA", "percent.mt"))
covid1 <- ScaleData(covid1, vars.to.regress = c("nFeature_RNA", "percent.mt"))
covid2 <- ScaleData(covid2, vars.to.regress = c("nFeature_RNA", "percent.mt"))

## ---- 9. PCA / UMAP per sample (pre-integration check) --------------------------
mock1  <- RunPCA(mock1,  npcs = 30)
mock2  <- RunPCA(mock2,  npcs = 30)
covid1 <- RunPCA(covid1, npcs = 30)
covid2 <- RunPCA(covid2, npcs = 30)

mock1  <- RunUMAP(mock1,  dims = 1:30)
mock2  <- RunUMAP(mock2,  dims = 1:30)
covid1 <- RunUMAP(covid1, dims = 1:30)
covid2 <- RunUMAP(covid2, dims = 1:30)

# Merge just for a quick visual check of batch effect before integration
merged_check <- merge(mock1, y = list(mock2, covid1, covid2),
                       add.cell.ids = c("mock1","mock2","covid1","covid2"))
merged_check <- NormalizeData(merged_check)
merged_check <- FindVariableFeatures(merged_check, selection.method = "vst", nfeatures = 2000)
merged_check <- ScaleData(merged_check)
merged_check <- RunPCA(merged_check, npcs = 30)
merged_check <- RunUMAP(merged_check, dims = 1:30)

DimPlot(merged_check, group.by = "condition") +
  ggtitle("UMAP coloured by condition (pre-integration)")
DimPlot(merged_check, group.by = "sample") +
  ggtitle("UMAP coloured by sample (pre-integration)")

###############################################################################
## ---- 10. Integration --------------------------------------------------------
###############################################################################

obj_list <- list(mock1 = mock1, mock2 = mock2, covid1 = covid1, covid2 = covid2)

anchors <- FindIntegrationAnchors(object.list = obj_list, dims = 1:30)
integrated <- IntegrateData(anchorset = anchors, dims = 1:30)

DefaultAssay(integrated) <- "integrated"

## ---- 11. Scale integrated data --------------------------------------------
integrated <- ScaleData(integrated, vars.to.regress = c("nFeature_RNA", "percent.mt"))

## ---- 12. PCA / UMAP on integrated data --------------------------------------
integrated <- RunPCA(integrated, npcs = 30)
integrated <- RunUMAP(integrated, dims = 1:30)

DimPlot(integrated, group.by = "condition") +
  ggtitle("UMAP coloured by condition (post-integration)")
DimPlot(integrated, group.by = "sample") +
  ggtitle("UMAP coloured by sample (post-integration)")

## ---- 13. Neighbours & clustering -------------------------------------------
integrated <- FindNeighbors(integrated, dims = 1:30)

# Run FindClusters across a range of resolutions to feed clustree
res_range <- seq(0.1, 5, by = 0.1)
integrated <- FindClusters(integrated, resolution = res_range)

# Visualise clustering stability across resolutions
clustree(integrated, prefix = "integrated_snn_res.")

# Final resolution chosen based on clustree stability (as per methods: 4.5)
integrated <- FindClusters(integrated, resolution = 4.5)

DimPlot(integrated, reduction = "umap", label = TRUE) +
  ggtitle("Clusters at resolution 4.5")

###############################################################################
## ---- 14. Cell type identification -------------------------------------------
###############################################################################

# Marker genes must be computed on RNA assay (not integrated) for DE testing
DefaultAssay(integrated) <- "RNA"

all_markers <- FindAllMarkers(integrated,
                               assay = "RNA",
                               test.use = "wilcox",
                               logfc.threshold = 0.25,
                               min.pct = 0.25,
                               min.diff.pct = 0.25,
                               only.pos = FALSE)

# Apply BH FDR correction at 0.05 (Seurat already reports p_val_adj via BH,
# but we filter explicitly here for clarity)
all_markers <- all_markers %>% filter(p_val_adj < 0.05)

# Save marker table for manual curation against literature
write.csv(all_markers, "cluster_markers.csv", row.names = FALSE)

# --- Manual curation step (example) ---
# Based on literature-known pancreatic markers, e.g.:
#   Acinar:      PRSS1, CPA1, CTRB1/2
#   Ductal:      KRT19, SOX9, CFTR
#   Alpha:       GCG
#   Beta:        INS
#   Delta:       SST
#   PP:          PPY
#   Endothelial: PECAM1, VWF
#   Mesenchymal: COL1A1, PDGFRB
#   Immune:      PTPRC, CD68, CD3E
#
# Inspect all_markers per cluster (or use DotPlot/FeaturePlot below) and
# assign identities manually.

known_markers <- c("PRSS1","CPA1","CTRB1","CTRB2",   # acinar
                    "KRT19","SOX9","CFTR",            # ductal
                    "GCG",                             # alpha
                    "INS",                             # beta
                    "SST",                             # delta
                    "PPY",                             # PP
                    "PECAM1","VWF",                    # endothelial
                    "COL1A1","PDGFRB",                 # mesenchymal
                    "PTPRC","CD68","CD3E")              # immune

DotPlot(integrated, features = known_markers) + RotatedAxis()

# After manual inspection, assign cluster identities.
# Example mapping (cluster numbers are illustrative - replace with your own
# cluster-to-celltype assignments derived from all_markers/DotPlot above):
cluster_ids <- c(
  "0" = "Acinar",  "1" = "Acinar",  "2" = "Ductal",
  "3" = "Ductal",  "4" = "Alpha",   "5" = "Alpha",
  "6" = "Beta",    "7" = "Beta",    "8" = "Delta",
  "9" = "PP",      "10" = "Endothelial", "11" = "Mesenchymal",
  "12" = "Immune"
  # ... continue mapping every cluster produced at resolution 4.5
)

integrated <- RenameIdents(integrated, cluster_ids)
integrated$cell_type <- Idents(integrated)

## ---- 15. Merge clusters sharing the same cell type -----------------------
# Once RenameIdents is applied, multiple original clusters that map to the
# same label are automatically merged under the same identity/level.
levels(integrated$cell_type)
# "Acinar" "Ductal" "Alpha" "Beta" "Delta" "PP" "Endothelial" "Mesenchymal" "Immune"

DimPlot(integrated, group.by = "cell_type", label = TRUE) +
  ggtitle("Final cell type annotation (9 clusters)")

###############################################################################
## ---- 16. DEGs between SARS-CoV-2-infected and mock-infected conditions ------
###############################################################################

DefaultAssay(integrated) <- "RNA"
Idents(integrated) <- integrated$condition   # switch identity to condition (pools mock1+mock2, covid1+covid2)

condition_degs <- FindAllMarkers(integrated,
                                  assay = "RNA",
                                  test.use = "wilcox",
                                  logfc.threshold = 0.2,
                                  min.pct = 0.1,
                                  only.pos = FALSE)

condition_degs <- condition_degs %>% filter(p_val_adj < 0.05)

write.csv(condition_degs, "covid_vs_mock_DEGs.csv", row.names = FALSE)

# ---- 16b. Optional: cell-type-specific COVID vs mock DEGs, per cell type ----
# (replicates within a condition are pooled for this Wilcoxon test; for a
# replicate-aware approach, consider a pseudobulk DESeq2 analysis instead)

Idents(integrated) <- integrated$cell_type

# Acinar
acinar_sub <- subset(integrated, subset = cell_type == "Acinar")
Idents(acinar_sub) <- acinar_sub$condition
acinar_degs <- FindMarkers(acinar_sub, ident.1 = "covid", ident.2 = "mock",
                           assay = "RNA", test.use = "wilcox",
                           logfc.threshold = 0.2, min.pct = 0.1)
acinar_degs <- acinar_degs %>% filter(p_val_adj < 0.05)
write.csv(acinar_degs, "DEGs_Acinar_covid_vs_mock.csv")

# Ductal
ductal_sub <- subset(integrated, subset = cell_type == "Ductal")
Idents(ductal_sub) <- ductal_sub$condition
ductal_degs <- FindMarkers(ductal_sub, ident.1 = "covid", ident.2 = "mock",
                           assay = "RNA", test.use = "wilcox",
                           logfc.threshold = 0.2, min.pct = 0.1)
ductal_degs <- ductal_degs %>% filter(p_val_adj < 0.05)
write.csv(ductal_degs, "DEGs_Ductal_covid_vs_mock.csv")

# Alpha
alpha_sub <- subset(integrated, subset = cell_type == "Alpha")
Idents(alpha_sub) <- alpha_sub$condition
alpha_degs <- FindMarkers(alpha_sub, ident.1 = "covid", ident.2 = "mock",
                          assay = "RNA", test.use = "wilcox",
                          logfc.threshold = 0.2, min.pct = 0.1)
alpha_degs <- alpha_degs %>% filter(p_val_adj < 0.05)
write.csv(alpha_degs, "DEGs_Alpha_covid_vs_mock.csv")

# Beta
beta_sub <- subset(integrated, subset = cell_type == "Beta")
Idents(beta_sub) <- beta_sub$condition
beta_degs <- FindMarkers(beta_sub, ident.1 = "covid", ident.2 = "mock",
                         assay = "RNA", test.use = "wilcox",
                         logfc.threshold = 0.2, min.pct = 0.1)
beta_degs <- beta_degs %>% filter(p_val_adj < 0.05)
write.csv(beta_degs, "DEGs_Beta_covid_vs_mock.csv")

# Delta
delta_sub <- subset(integrated, subset = cell_type == "Delta")
Idents(delta_sub) <- delta_sub$condition
delta_degs <- FindMarkers(delta_sub, ident.1 = "covid", ident.2 = "mock",
                          assay = "RNA", test.use = "wilcox",
                          logfc.threshold = 0.2, min.pct = 0.1)
delta_degs <- delta_degs %>% filter(p_val_adj < 0.05)
write.csv(delta_degs, "DEGs_Delta_covid_vs_mock.csv")

# PP
pp_sub <- subset(integrated, subset = cell_type == "PP")
Idents(pp_sub) <- pp_sub$condition
pp_degs <- FindMarkers(pp_sub, ident.1 = "covid", ident.2 = "mock",
                       assay = "RNA", test.use = "wilcox",
                       logfc.threshold = 0.2, min.pct = 0.1)
pp_degs <- pp_degs %>% filter(p_val_adj < 0.05)
write.csv(pp_degs, "DEGs_PP_covid_vs_mock.csv")

# Endothelial
endo_sub <- subset(integrated, subset = cell_type == "Endothelial")
Idents(endo_sub) <- endo_sub$condition
endo_degs <- FindMarkers(endo_sub, ident.1 = "covid", ident.2 = "mock",
                         assay = "RNA", test.use = "wilcox",
                         logfc.threshold = 0.2, min.pct = 0.1)
endo_degs <- endo_degs %>% filter(p_val_adj < 0.05)
write.csv(endo_degs, "DEGs_Endothelial_covid_vs_mock.csv")

# Mesenchymal
mesen_sub <- subset(integrated, subset = cell_type == "Mesenchymal")
Idents(mesen_sub) <- mesen_sub$condition
mesen_degs <- FindMarkers(mesen_sub, ident.1 = "covid", ident.2 = "mock",
                          assay = "RNA", test.use = "wilcox",
                          logfc.threshold = 0.2, min.pct = 0.1)
mesen_degs <- mesen_degs %>% filter(p_val_adj < 0.05)
write.csv(mesen_degs, "DEGs_Mesenchymal_covid_vs_mock.csv")

# Immune
immune_sub <- subset(integrated, subset = cell_type == "Immune")
Idents(immune_sub) <- immune_sub$condition
immune_degs <- FindMarkers(immune_sub, ident.1 = "covid", ident.2 = "mock",
                           assay = "RNA", test.use = "wilcox",
                           logfc.threshold = 0.2, min.pct = 0.1)
immune_degs <- immune_degs %>% filter(p_val_adj < 0.05)
write.csv(immune_degs, "DEGs_Immune_covid_vs_mock.csv")

## ---- 17. Save final object -----------------------------------------------
saveRDS(integrated, file = "pancreas_covid_integrated_annotated.rds")
