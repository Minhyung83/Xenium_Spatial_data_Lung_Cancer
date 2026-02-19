# Package loading
library(Seurat)
library(Matrix)
library(dplyr)
library(tibble)
library(readr)
library(writexl)
library(future)
library(ggplot2)
library(glmGamPoi)
library(tidyr)
library(ggrepel)
library(CellChat)
library(patchwork)


# Data pathway setting
data_dir_1 <- "C:/Xenium/rawDATA/output-XETG00120__0054065__wt-4w-1__20250128__173548/cell_feature_matrix"
data_dir_2 <- "C:/Xenium/rawDATA/output-XETG00120__0054065__wt-4w-2__20250128__173548/cell_feature_matrix"
data_dir_3 <- "C:/Xenium/rawDATA/output-XETG00120__0054065__wt-4w-3__20250128__173548/cell_feature_matrix"

# 10x data loading
sample1_list <- Read10X(data.dir = data_dir_1)
sample2_list <- Read10X(data.dir = data_dir_2)
sample3_list <- Read10X(data.dir = data_dir_3)
sample1 <- sample1_list[["Gene Expression"]]
sample2 <- sample2_list[["Gene Expression"]]
sample3 <- sample3_list[["Gene Expression"]]

# Seurat object
seurat1 <- CreateSeuratObject(counts = sample1, project = "wt4w1")
seurat2 <- CreateSeuratObject(counts = sample2, project = "wt4w2")
seurat3 <- CreateSeuratObject(counts = sample3, project = "wt4w3")

combined <- merge(seurat1, y = list(seurat2, seurat3),
                  add.cell.ids = c("wt4w1", "wt4w2", "wt4w3"),
                  project = "XeniumMerge")

# Counts layer recovery
counts1 <- GetAssay(combined, assay = "RNA")@layers$`counts.wt4w1`
counts2 <- GetAssay(combined, assay = "RNA")@layers$`counts.wt4w2`
counts3 <- GetAssay(combined, assay = "RNA")@layers$`counts.wt4w3`

# Conversion gene name
rownames(counts1) <- rownames(sample1)
rownames(counts2) <- rownames(sample1)
rownames(counts3) <- rownames(sample1)
colnames(counts1) <- paste0("wt4w1_", seq_len(ncol(counts1)))
colnames(counts2) <- paste0("wt4w2_", seq_len(ncol(counts2)))
colnames(counts3) <- paste0("wt4w3_", seq_len(ncol(counts3)))

combined_counts <- cbind(counts1, counts2, counts3)

# UMI 0 cell remove
umi_counts <- Matrix::colSums(combined_counts)
valid_cells <- names(umi_counts[umi_counts > 0])
combined_counts <- combined_counts[, valid_cells]

# Seurat Object
new_rna_assay <- CreateAssayObject(counts = combined_counts)
combined <- CreateSeuratObject(counts = new_rna_assay, project = "XeniumMerge_clean")

# SCTransform
plan("multicore", workers = parallel::detectCores())  # Multicore
options(future.globals.maxSize = 200 * 1024^3)

combined <- SCTransform(combined, verbose = TRUE, ncells = Inf,
                        return.only.var.genes = TRUE, seed.use = 1234)

# PCA, Clustering, Umap (R1.6)
combined <- RunPCA(combined, npcs = 50)
combined <- FindNeighbors(combined, dims = 1:20)
combined <- FindClusters(combined, resolution = c(1.6))
combined <- RunUMAP(combined, dims = 1:20)
combined <- RunTSNE(combined, dims = 1:20, cells = colnames(combined)[!dup_cells])

# Loading Barcode
barcodes_1 <- read_tsv(file.path(data_dir_1, "barcodes.tsv.gz"), col_names = FALSE)
barcodes_2 <- read_tsv(file.path(data_dir_2, "barcodes.tsv.gz"), col_names = FALSE)
barcodes_3 <- read_tsv(file.path(data_dir_3, "barcodes.tsv.gz"), col_names = FALSE)

# UMAP visualization (1)
DimPlot(combined, reduction = "umap", label = TRUE, label.size = 4) +
  ggtitle("UMAP - All Clusters")
ggsave("C:/Xenium/New_Merge_4w_1_2_3/UMAP_all_clusters.png", width = 7, height = 6, dpi = 300)

# UMAP visualization (2)
DimPlot(combined, reduction = "umap", split.by = "orig.ident", label = TRUE, label.size = 4) +
  ggtitle("UMAP - Split by Sample")
ggsave("C:/Xenium/New_Merge_4w_1_2_3/UMAP_split_by_sample.png", width = 12, height = 6, dpi = 300)

# Save
saveRDS(combined, file = "C:/Xenium/New_Merge_4w_1_2_3/Xenium_Merge_true_Inf.rds")

#### DEG
head(Idents(combined))
levels(Idents(combined))
Idents(combined) <- combined$seurat_clusters

Idents(combined) <- combined$seurat_clusters
deg_all_r16_pos <- FindAllMarkers(combined, only.pos = FALSE,
  min.pct = 0.1, logfc.threshold = 0.25)


#### Export clustering results for Explorer (CSV)
# ==== Export clustering results for Explorer (W1/W2/W3 samples) ====
export_clusters_for_explorer <- function(seurat_obj, barcodes_1, barcodes_2, barcodes_3, resolution_tag) {
  meta <- seurat_obj@meta.data %>%
    rownames_to_column("cell_name") %>%
    mutate(cluster_num = as.integer(as.character(seurat_clusters)))
  
  outdir <- "C:/Xenium/New_Merge_4w_1_2_3"
  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)
  
  # Helper function for saving
  save_sorted <- function(df, filename) {
    # Sort by cluster number and cell_id before saving
    df_sorted <- df %>% arrange(group, cell_id)
    write.csv(df_sorted, file.path(outdir, filename),
              row.names = FALSE, quote = FALSE)
    return(df_sorted)
  }
  
  # W1
  df_wt4w1 <- meta %>%
    filter(grepl("^wt4w1_", cell_name)) %>%
    mutate(cell_id = barcodes_1$X1[as.integer(gsub("wt4w1_", "", cell_name))],
           group   = cluster_num) %>%
    select(cell_id, group)
  df_wt4w1 <- save_sorted(df_wt4w1, paste0("wt4w1_cluster_groups_r", resolution_tag, "_sorted.csv"))
  
  # W2
  df_wt4w2 <- meta %>%
    filter(grepl("^wt4w2_", cell_name)) %>%
    mutate(cell_id = barcodes_2$X1[as.integer(gsub("wt4w2_", "", cell_name))],
           group   = cluster_num) %>%
    select(cell_id, group)
  df_wt4w2 <- save_sorted(df_wt4w2, paste0("wt4w2_cluster_groups_r", resolution_tag, "_sorted.csv"))
  
  # W3
  df_wt4w3 <- meta %>%
    filter(grepl("^wt4w3_", cell_name)) %>%
    mutate(cell_id = barcodes_3$X1[as.integer(gsub("wt4w3_", "", cell_name))],
           group   = cluster_num) %>%
    select(cell_id, group)
  df_wt4w3 <- save_sorted(df_wt4w3, paste0("wt4w3_cluster_groups_r", resolution_tag, "_sorted.csv"))
  
  message("✅ Export complete (rows sorted by cluster number): ", outdir)
  return(list(wt4w1 = df_wt4w1, wt4w2 = df_wt4w2, wt4w3 = df_wt4w3))
}

# ==== Run ====
res_list <- export_clusters_for_explorer(
  seurat_obj = combined,
  barcodes_1 = barcodes_1,
  barcodes_2 = barcodes_2,
  barcodes_3 = barcodes_3,
  resolution_tag = "1.6"
)

# Check cluster distribution for wt4w2
table(res_list$wt4w2$group)[1:20]

#### UMAP highlight by cluster (Resolution 1.6)
library(Seurat)
library(ggplot2)

# Set identities to resolution 1.6 clusters
Idents(combined) <- combined$SCT_snn_res.1.6

# Get list of cluster IDs
clusters <- sort(unique(Idents(combined)))

# Save directory
save_dir <- "C:/Xenium/New_Merge_4w_1_2_3/UMAP_Highlight_r1.6"
dir.create(save_dir, showWarnings = FALSE, recursive = TRUE)

# Loop through clusters and save highlight UMAPs
for (clust in clusters) {
  p <- DimPlot(
    combined,
    reduction = "umap",
    group.by = "SCT_snn_res.1.6",
    cells.highlight = WhichCells(combined, idents = clust),
    cols.highlight = "#E64B35",   # highlight color
    cols = "lightgray"
  ) +
    ggtitle(paste("UMAP - Highlight Cluster", clust, "(Resolution 1.6)")) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  
  # Save PNG
  ggsave(
    filename = file.path(save_dir, paste0("UMAP_r1.6_cluster_", clust, ".png")),
    plot = p, width = 6, height = 5, dpi = 300
  )
}

message("✅ All cluster highlight UMAPs saved to: ", save_dir)


#### Group/Cluster cell number Excel
library(dplyr)
library(tidyr)
library(writexl)

# Idents already set: Idents(combined) <- combined$SCT_snn_res.1.6

# Extract meta data
meta <- combined@meta.data %>%
  mutate(cluster = as.integer(as.character(seurat_clusters)),  # force numeric
         sample  = orig.ident)

# Pivot table: rows = cluster, cols = sample
group_cluster_counts <- meta %>%
  count(cluster, sample, name = "n_cells") %>%
  pivot_wider(names_from = sample, values_from = n_cells, values_fill = 0) %>%
  arrange(cluster)   # sort clusters numerically

# Save only this table
out_file <- "C:/Xenium/New_Merge_4w_1_2_3/Cell_counts_byCluster.xlsx"
writexl::write_xlsx(group_cluster_counts, path = out_file)

message("✅ Saved sorted cluster × sample table to: ", out_file)


#### gene Expression plot on Umap
library(Seurat)
library(ggplot2)

# Subset for wt4w2 only
combined_w2 <- subset(combined, subset = orig.ident == "wt4w2")

# Plot Pdgfra and Pdgfrb side by side
p <- FeaturePlot(
  combined_w2,
  features = c("Pdgfra", "Pdgfrb"),
  reduction = "umap",
  cols = c("lightgray", "red"),
  combine = TRUE
) &
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# Save
ggsave(
  filename = "C:/Xenium/New_Merge_4w_1_2_3/UMAP_wt4w2_Pdgfra_Pdgfrb.png",
  plot = p, width = 12, height = 5, dpi = 300
)

message("✅ Saved side-by-side UMAP for Pdgfra and Pdgfrb")

#### Pdgfrb,Pdgfra cell/cluster counts
library(dplyr)
library(tidyr)
library(writexl)

# Make sure cluster identities are set
Idents(combined) <- combined$SCT_snn_res.1.6

# Extract normalized expression matrix
expr <- GetAssayData(combined, assay = "SCT", slot = "data")

# Helper function: filter positive cells for a gene and count
count_positive_cells <- function(gene, seurat_obj, expr_matrix, out_file) {
  meta <- seurat_obj@meta.data %>%
    mutate(cluster = as.integer(as.character(seurat_clusters)),
           sample  = orig.ident)
  
  # Which cells are positive?
  positive_cells <- colnames(expr_matrix)[expr_matrix[gene, ] > 0]
  meta_pos <- meta[positive_cells, ]
  
  # Sample × cluster count table
  counts_table <- meta_pos %>%
    count(cluster, sample, name = "n_cells") %>%
    pivot_wider(names_from = sample, values_from = n_cells, values_fill = 0) %>%
    arrange(cluster)
  
  # Save to Excel
  writexl::write_xlsx(counts_table, path = out_file)
  message("✅ Saved: ", out_file)
  return(counts_table)
}

# Run for Pdgfrb+
pdgfrb_counts <- count_positive_cells(
  gene = "Pdgfrb",
  seurat_obj = combined,
  expr_matrix = expr,
  out_file = "C:/Xenium/New_Merge_4w_1_2_3/Cell_counts_Pdgfrb_pos.xlsx"
)

# Run for Pdgfra+
pdgfra_counts <- count_positive_cells(
  gene = "Pdgfra",
  seurat_obj = combined,
  expr_matrix = expr,
  out_file = "C:/Xenium/New_Merge_4w_1_2_3/Cell_counts_Pdgfra_pos.xlsx"
)


#### 1< Pdgfra, Pdgfrb cell number/ cluster
library(dplyr)
library(tidyr)
library(writexl)

# Make sure cluster identities are set
Idents(combined) <- combined$SCT_snn_res.1.6

# Extract normalized expression matrix
expr <- GetAssayData(combined, assay = "SCT", slot = "data")

# Helper function: filter positive cells for a gene (with cutoff) and count
count_positive_cells <- function(gene, cutoff, seurat_obj, expr_matrix, out_file) {
  meta <- seurat_obj@meta.data %>%
    mutate(cluster = as.integer(as.character(seurat_clusters)),
           sample  = orig.ident)
  
  # Which cells are positive?
  positive_cells <- colnames(expr_matrix)[expr_matrix[gene, ] >= cutoff]
  meta_pos <- meta[positive_cells, ]
  
  # Sample × cluster count table
  counts_table <- meta_pos %>%
    count(cluster, sample, name = "n_cells") %>%
    pivot_wider(names_from = sample, values_from = n_cells, values_fill = 0) %>%
    arrange(cluster)
  
  # Save to Excel
  writexl::write_xlsx(counts_table, path = out_file)
  message("✅ Saved: ", out_file)
  return(counts_table)
}

# Run for Pdgfrb ≥1
pdgfrb_counts <- count_positive_cells(
  gene = "Pdgfrb",
  cutoff = 1,
  seurat_obj = combined,
  expr_matrix = expr,
  out_file = "C:/Xenium/New_Merge_4w_1_2_3/Cell_counts_Pdgfrb_ge1.xlsx"
)

# Run for Pdgfra ≥1
pdgfra_counts <- count_positive_cells(
  gene = "Pdgfra",
  cutoff = 1,
  seurat_obj = combined,
  expr_matrix = expr,
  out_file = "C:/Xenium/New_Merge_4w_1_2_3/Cell_counts_Pdgfra_ge1.xlsx"
)

# Run for double positive (Pdgfra ≥1 & Pdgfrb ≥1)
meta <- combined@meta.data %>%
  mutate(cluster = as.integer(as.character(seurat_clusters)),
         sample  = orig.ident)

double_positive_cells <- colnames(expr)[expr["Pdgfra", ] >= 1 & expr["Pdgfrb", ] >= 1]
meta_double <- meta[double_positive_cells, ]

double_counts <- meta_double %>%
  count(cluster, sample, name = "n_cells") %>%
  pivot_wider(names_from = sample, values_from = n_cells, values_fill = 0) %>%
  arrange(cluster)

writexl::write_xlsx(double_counts,
                    path = "C:/Xenium/New_Merge_4w_1_2_3/Cell_counts_Pdgfra_Pdgfrb_double_ge1.xlsx"
)
message("✅ Saved: double positive cells (Pdgfra ≥1 & Pdgfrb ≥1)")

#### Cluster Cell Annotation

cluster_to_type <- list(
  "Endothelial"       = c(1,5,7,10,20,23,48,49,53,58),
  "Epithelial"        = c(8,11,14,15,17,29,33,40,41,43,50,54,56,62),
  "Fibroblast"        = c(6,9,18,19,22,36),
  "Others_non-Immune" = c(28,31,44,51,59),
  "T_cells"           = c(0,37,39,60),
  "B_cells"           = c(2,24,27,34,42,46,52),
  "Macrophage"        = c(3,13,16,30,35,45,61,63,65),
  "DCs"               = c(25,64),
  "Neutrophils"       = c(32,38,47,55,57),
  "Cancer"            = c(4,12,21,26)
)

combined$celltype_group <- NA
for (ct in names(cluster_to_type)) {
  combined$celltype_group[combined$seurat_clusters %in% cluster_to_type[[ct]]] <- ct
}

celltype_colors_soft <- c(
  "#4daf4a", # Endothelial
  "#ffb74d", # Epithelial
  "#4fc3f7", # Fibroblast
  "#8d6e63", # Others_non-Immune (브라운톤)
  "#e57373", # T cells
  "#9575cd", # B cells
  "#64b5cd", # Macrophage
  "#ffd54f", # DCs
  "#7986cb", # Neutrophils
  "#d95f02"  # Cancer
)

p_umap <- DimPlot(
  combined,
  reduction = "umap",
  group.by = "celltype_group",
  cols = celltype_colors_soft,
  label = TRUE, repel = TRUE, label.size = 5
) + ggtitle("UMAP - Cell type groups (Soft colors)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

combined_small$celltype_group <- combined$celltype_group[colnames(combined_small)]

p_tsne <- DimPlot(
  combined_small,
  reduction = "tsne",
  group.by = "celltype_group",
  cols = celltype_colors_soft,
  label = TRUE, repel = TRUE, label.size = 5
) + ggtitle("t-SNE - Cell type groups (Soft colors, 80k subset)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("C:/Xenium/New_Merge_4w_1_2_3/UMAP_celltypes_soft.png",
       plot = p_umap, width = 9, height = 7, dpi = 300)

ggsave("C:/Xenium/New_Merge_4w_1_2_3/tSNE_celltypes_soft_80k.png",
       plot = p_tsne, width = 9, height = 7, dpi = 300)


####t-SNE
set.seed(1234)
cells80k <- sample(colnames(combined), 80000)
combined_small <- subset(combined, cells = cells80k)

# PCA Confirm/t-SNE
pca.emb <- Embeddings(combined_small, "pca")[, 1:20]
dup_cells <- duplicated(pca.emb)
combined_small <- RunTSNE(combined_small, dims = 1:20,
                          cells = colnames(combined_small)[!dup_cells])

DimPlot(
  combined_small,
  reduction = "tsne",
  group.by = "celltype_group",
  label = TRUE, repel = TRUE, label.size = 4
) + ggtitle("t-SNE - Cell type groups (50k subset)")











##### Rebooting Process
# Package load
library(Seurat)
library(Matrix)
library(dplyr)
library(tidyr)
library(readr)
library(writexl)
library(ggplot2)
library(future)
library(glmGamPoi) 

# CPU Core/Memory setup
plan("multicore", workers = parallel::detectCores())
options(future.globals.maxSize = 200 * 1024^3)

# Load Seurat object
combined <- readRDS("C:/Xenium/New_Merge_4w_1_2_3/all_objects_refined.rds")

# Confirm
class(combined)
str(combined, max.level = 1)
names(combined)
class(combined$combined)
colnames(combined$combined@meta.data)


# Cluster umap confirm
DimPlot(combined, reduction = "umap", label = TRUE, label.size = 4) +
  ggtitle("UMAP - All Clusters (reloaded)")

# Use barcode
data_dir_1 <- "C:/Xenium/rawDATA/output-XETG00120__0054065__wt-4w-1__20250128__173548/cell_feature_matrix"
data_dir_2 <- "C:/Xenium/rawDATA/output-XETG00120__0054065__wt-4w-2__20250128__173548/cell_feature_matrix"
data_dir_3 <- "C:/Xenium/rawDATA/output-XETG00120__0054065__wt-4w-3__20250128__173548/cell_feature_matrix"

barcodes_1 <- read_tsv(file.path(data_dir_1, "barcodes.tsv.gz"), col_names = FALSE, show_col_types = FALSE)
barcodes_2 <- read_tsv(file.path(data_dir_2, "barcodes.tsv.gz"), col_names = FALSE, show_col_types = FALSE)
barcodes_3 <- read_tsv(file.path(data_dir_3, "barcodes.tsv.gz"), col_names = FALSE, show_col_types = FALSE)



#### Re_Clustering
# ================================
# DCs annotation (0~7)
# ================================
dc_names <- c(
  "0" = "DC_0_Mgl2_high",
  "1" = "DC_1_CCR7_migratory_cDC2",
  "2" = "DC_2_cDC1",
  "3" = "DC_3_CD4_T_helper",
  "4" = "DC_4_Endothelial",
  "5" = "DC_5_Prolif_mesenchymal_w_minorDCs",
  "6" = "DC_6_AT2_epithelial",
  "7" = "DC_7_Mixed_pDC_CD8_CD4T"
)
dcs$sub_dcs <- dc_names[as.character(dcs$seurat_clusters)]


# ================================
# Macrophage annotation (0~12)
# ================================
macro_names <- c(
  "0"  = "Mac_0_Fibroblast",
  "1"  = "Mac_1_Interstitial",
  "2"  = "Mac_2_Vascular_endothelial",
  "3"  = "Mac_3_Alveolar",
  "4"  = "Mac_4_Fibroblast",
  "5"  = "Mac_5_Gpnmb+_M2_activated",
  "6"  = "Mac_6_Monocyte_derived_activated",
  "7"  = "Mac_7_Reparative_M2",
  "8"  = "Mac_8_Epithelial_AT2_AT1",
  "9"  = "Mac_9_Fibro_or_myofibro_WoundHealing",
  "10" = "Mac_10_Epithelial_AT1_AT2_club_basal",
  "11" = "Mac_11_Naive_B_cells",
  "12" = "Mac_12_Activated_neutrophils"
)
macro$sub_macro <- macro_names[as.character(macro$seurat_clusters)]


# ================================
# T cell annotation (0~15)
# ================================
tcell_names <- c(
  "0"  = "T_0_Interstitial_fibroblast",
  "1"  = "T_1_APOE_macrophage",
  "2"  = "T_2_CD8+_naive",
  "3"  = "T_3_Plasma_cells",
  "4"  = "T_4_CD4_Treg",
  "5"  = "T_5_NK_cells",
  "6"  = "T_6_Activated_CD8",
  "7"  = "T_7_Endothelial",
  "8"  = "T_8_CD8+_cytotoxic",
  "9"  = "T_9_AT1",
  "10" = "T_10_Prolif_CD8",
  "11" = "T_11_Exhausted_CD8",
  "12" = "T_12_Plasma_cells",
  "13" = "T_13_Neutrophil_Bcell_mixed",
  "14" = "T_14_pDC",
  "15" = "T_15_Bcell_major_CD8_minor"
)
tcell$sub_tcell <- tcell_names[as.character(tcell$seurat_clusters)]






#### ROI_1 


library(ggplot2)
library(dplyr)

# -------------------
# 1. ROI 좌표 입력 + 닫기
# -------------------
roi_list <- list(
  Roi1_1 = data.frame(
    x = c(305.3, 710.2, 1324.5, 1303.9, 885.2, 305.3),
    y = c(1266.7, 1263.3, 1778, 3298.3, 3288, 1905)
  ),
  Roi1_2 = data.frame(
    x = c(929.8, 1595.6, 1705.4, 1039.7),
    y = c(1373.1, 1822.7, 1657.9, 1205)
  ),
  Roi1_3 = data.frame(
    x = c(1376, 2007.4, 2007.4, 1376),
    y = c(1843.2, 1839.8, 2557, 2560)
  ),
  Roi1_4 = data.frame(
    x = c(216.1, 216.1, 837.2),
    y = c(1802, 3284.5, 3298)
  ),
  Roi1_5 = data.frame(
    x = c(1382.7, 2028, 2028, 1386),
    y = c(2601, 2601, 3940, 3946)
  ),
  Roi1_6 = data.frame(
    x = c(282.8, 487.2, 597, 1345, 1345),
    y = c(3332, 3586, 3902, 3909, 3325)
  )
)

# 각 ROI 좌표를 닫기 (마지막 점 = 첫 점 복사)
roi_closed <- lapply(names(roi_list), function(nm) {
  df <- roi_list[[nm]]
  df <- rbind(df, df[1, ])
  df$roi <- nm
  df
})
roi_df <- bind_rows(roi_closed)

# -------------------
# 2. 시각화 (폴리곤 닫기)
# -------------------
ggplot() +
  # 모든 세포
  geom_point(data = merged_df, aes(x = x_centroid, y = y_centroid),
             color = "gray70", size = 0.3) +
  # ROI 영역 (투명 채우기 + 테두리)
  geom_polygon(data = roi_df, aes(x = x, y = y, group = roi, fill = roi),
               alpha = 0.2, color = "black", linewidth = 0.8) +
  # 꼭짓점 표시
  geom_point(data = roi_df, aes(x = x, y = y, color = roi),
             size = 2) +
  coord_fixed() +
  theme_minimal() +
  ggtitle("W2 Sample - Closed ROI Polygons with Cells")


###Roi RDS save
# ROI subset 함수
make_roi_subset <- function(seurat_obj, roi_coords, merged_df) {
  inside <- sp::point.in.polygon(
    point.x = merged_df$x_centroid,
    point.y = merged_df$y_centroid,
    pol.x   = roi_coords$x,
    pol.y   = roi_coords$y
  )
  roi_cellnames <- merged_df$cell_name[inside > 0]
  roi_obj <- subset(seurat_obj, cells = roi_cellnames)
  Idents(roi_obj) <- roi_obj$celltype_group_refined
  return(roi_obj)
}

# 저장 경로
out_dir <- "C:/Xenium/New_Merge_4w_1_2_3/ROI1_subsets"
if (!dir.exists(out_dir)) dir.create(out_dir)

# ROI1_1 ~ ROI1_6 반복
for (roi_name in names(roi_list)) {
  message("Processing ", roi_name, " ...")
  
  roi_obj <- make_roi_subset(combined$combined, roi_list[[roi_name]], combined$merged_df)
  
  saveRDS(roi_obj, file.path(out_dir, paste0(roi_name, ".rds")))
}


#### Cellchat / Niche Analysis

# ROI1_6 불러오기
roi1_6_seurat <- readRDS("C:/Xenium/New_Merge_4w_1_2_3/ROI1_subsets/Roi1_6.rds")

# 분포 확인
table(Idents(roi1_6_seurat))[1:10]

### Cellchat
cellchat_roi1_6 <- createCellChat(object = roi1_6_seurat, group.by = "celltype_group_refined")
cellchat_roi1_6@DB <- CellChatDB.mouse   # 🐭 마우스 DB

cellchat_roi1_6 <- subsetData(cellchat_roi1_6)
cellchat_roi1_6 <- identifyOverExpressedGenes(cellchat_roi1_6)
cellchat_roi1_6 <- identifyOverExpressedInteractions(cellchat_roi1_6)

cellchat_roi1_6 <- computeCommunProb(cellchat_roi1_6)
cellchat_roi1_6 <- filterCommunication(cellchat_roi1_6, min.cells = 10)

cellchat_roi1_6 <- computeCommunProbPathway(cellchat_roi1_6)
cellchat_roi1_6 <- aggregateNet(cellchat_roi1_6)

# 저장
saveRDS(cellchat_roi1_6, "C:/Xenium/New_Merge_4w_1_2_3/ROI1_results/roi1_6_cellchat.rds")

### Niche Analysis
roi1_6_cells <- colnames(roi1_6_seurat)
roi1_6_meta <- combined$merged_df[combined$merged_df$cell_name %in% roi1_6_cells,
                                  c("cell_name", "x_centroid", "y_centroid")]
roi1_6_meta$subcluster <- roi1_6_seurat$celltype_group_refined[roi1_6_meta$cell_name]

# 거리 행렬
dist_mat <- as.matrix(dist(roi1_6_meta[, c("x_centroid", "y_centroid")]))
rownames(dist_mat) <- roi1_6_meta$cell_name
colnames(dist_mat) <- roi1_6_meta$cell_name

adj_mat <- dist_mat < 50
diag(adj_mat) <- 0

g <- graph_from_adjacency_matrix(adj_mat, mode = "undirected")
edges <- ends(g, E(g))

edge_clusters <- data.frame(
  from = roi1_6_meta$subcluster[match(edges[,1], roi1_6_meta$cell_name)],
  to   = roi1_6_meta$subcluster[match(edges[,2], roi1_6_meta$cell_name)]
)

niche_counts_roi1_6 <- table(edge_clusters$from, edge_clusters$to)
niche_counts_roi1_6 <- as.matrix(niche_counts_roi1_6)

# 500 이상 필터링
row_totals <- rowSums(niche_counts_roi1_6, na.rm = TRUE)
col_totals <- colSums(niche_counts_roi1_6, na.rm = TRUE)

keep_rows <- names(row_totals[row_totals >= 500])
keep_cols <- names(col_totals[col_totals >= 500])

niche_counts_roi1_6 <- niche_counts_roi1_6[keep_rows, keep_cols, drop = FALSE]

# 자기 자신 NA 처리
diag(niche_counts_roi1_6) <- NA

# 저장
saveRDS(niche_counts_roi1_6,
        "C:/Xenium/New_Merge_4w_1_2_3/ROI1_results/roi1_6_niche_counts_over500.rds")

pheatmap(niche_counts_roi1_6,
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         main = "ROI1_6 Neighbor Frequency (50 µm, >500 interactions, self-interactions removed)",
         na_col = "white")


