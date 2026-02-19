# ===== Pdgfra+ vs Pdgfra???  (query → Gpnmb(strong≥2), ROI wt4w2) =====
library(dplyr); library(tibble); library(FNN); library(ggplot2); library(sf)

stopifnot(exists("cells_in_roi"))
expr <- Seurat::GetAssayData(combined, assay = "SCT", slot = "data")
roi_cells <- intersect(cells_in_roi$cell_name, colnames(expr))

# 유전자 자동 인식
g_gene    <- c("Gpnmb","GPNMB")[c("Gpnmb","GPNMB") %in% rownames(expr)][1]
pdgfra_g  <- c("Pdgfra","PDGFRA")[c("Pdgfra","PDGFRA") %in% rownames(expr)][1]
stopifnot(!is.na(g_gene), !is.na(pdgfra_g))

# ROI 메타+발현
roi_df <- cells_in_roi %>% st_drop_geometry() %>%
  select(cell_name, x_centroid, y_centroid) %>%
  mutate(
    gpnmb_expr = as.numeric(expr[g_gene,   roi_cells])[match(cell_name, roi_cells)],
    pdgfra_expr= as.numeric(expr[pdgfra_g, roi_cells])[match(cell_name, roi_cells)]
  )

# 기준: Gpnmb(strong) ≥ 2
gpnmb_cutoff <- 2
roi_gpnmb_xy     <- roi_df %>% filter(gpnmb_expr >= gpnmb_cutoff) %>% select(cell_name, x_centroid, y_centroid)

# 그룹: Pdgfra±
thr_pos <- 0; thr_neg <- 0
roi_pdgfra_pos_xy <- roi_df %>% filter(pdgfra_expr >  thr_pos) %>% select(cell_name, x_centroid, y_centroid)
roi_pdgfra_neg_xy <- roi_df %>% filter(pdgfra_expr <= thr_neg) %>% select(cell_name, x_centroid, y_centroid)

# 
drop_na_xy <- function(df) df %>% filter(!is.na(x_centroid), !is.na(y_centroid))
roi_gpnmb_xy      <- drop_na_xy(roi_gpnmb_xy)
roi_pdgfra_pos_xy <- drop_na_xy(roi_pdgfra_pos_xy)
roi_pdgfra_neg_xy <- drop_na_xy(roi_pdgfra_neg_xy)

cat("Gpnmb(strong≥2):", nrow(roi_gpnmb_xy),
    "| Pdgfra+:", nrow(roi_pdgfra_pos_xy),
    "| Pdgfra???:", nrow(roi_pdgfra_neg_xy), "\n")

# 최근접 거리 (query: Pdgfra±, ref: Gpnmb strong)
get_nn_dist <- function(query_df, ref_df){
  if (nrow(query_df)==0 || nrow(ref_df)==0) return(numeric(0))
  FNN::get.knnx(ref_df[,c("x_centroid","y_centroid")],
                query_df[,c("x_centroid","y_centroid")], k=1)$nn.dist
}
dist_pdgfra_pos <- get_nn_dist(roi_pdgfra_pos_xy, roi_gpnmb_xy)
dist_pdgfra_neg <- get_nn_dist(roi_pdgfra_neg_xy, roi_gpnmb_xy)

# ECDF
ecdf_df <- bind_rows(
  tibble(distance = dist_pdgfra_pos, grp = "Pdgfra+ → Gpnmb(strong)"),
  tibble(distance = dist_pdgfra_neg, grp = "Pdgfra??? → Gpnmb(strong)")
)
p_ecdf_pdgfra <- ggplot(ecdf_df, aes(x = distance, color = grp)) +
  stat_ecdf(size = 1) +
  scale_color_manual(values = c("Pdgfra+ → Gpnmb(strong)" = "darkorange2",
                                "Pdgfra??? → Gpnmb(strong)" = "steelblue4")) +
  theme_minimal(base_size = 14) +
  labs(title = "ECDF: nearest distance to Gpnmb(strong≥2)  (Pdgfra±, ROI wt4w2)",
       x = "r (μm)", y = "P(distance ≤ r)", color = "") +
  coord_cartesian(xlim = c(0, 100)) +
  scale_x_continuous(breaks = seq(0, 100, 20))
print(p_ecdf_pdgfra)

# Contact probability vs radius
r_vec <- seq(0, 100, by = 5)
curve_df <- bind_rows(
  tibble(r = r_vec, frac = sapply(r_vec, function(r) mean(dist_pdgfra_pos <= r)), grp = "Pdgfra+"),
  tibble(r = r_vec, frac = sapply(r_vec, function(r) mean(dist_pdgfra_neg <= r)), grp = "Pdgfra???")
)
p_frac_pdgfra <- ggplot(curve_df, aes(r, frac, color = grp)) +
  geom_line(size = 1) +
  scale_color_manual(values = c("Pdgfra+" = "darkorange2", "Pdgfra???" = "steelblue4")) +
  theme_minimal(base_size = 14) +
  labs(title = "Contact probability vs radius  (Pdgfra± → Gpnmb(strong≥2))",
       x = "r (μm)", y = "P(nearest ≤ r)", color = "") +
  coord_cartesian(xlim = c(0, 100)) +
  scale_x_continuous(breaks = seq(0, 100, 20))
print(p_frac_pdgfra)
