.libPaths(unique(c("C:/Users/17904/Documents/R/win-library/4.5", .libPaths())))

library(Seurat)
library(dplyr)

seurat_obj <- readRDS("output/seurat_final.rds")
myeloid_cells <- subset(seurat_obj, subset = cell_subtype == "Myeloid.cell")

m1_markers <- c("CD80", "CD86", "CCR7", "NOS2", "TNF", "IL1B", "IL6")
m2_markers <- c("CD163", "CD206", "MRC1", "IL10", "TGFB1", "ARG1")

myeloid_cells <- AddModuleScore(myeloid_cells, features = list(m1_markers), name = "M1_score")
myeloid_cells <- AddModuleScore(myeloid_cells, features = list(m2_markers), name = "M2_score")

m1_score <- myeloid_cells$M1_score1
m2_score <- myeloid_cells$M2_score1

median_m1 <- median(m1_score)
median_m2 <- median(m2_score)

myeloid_cells$m1_m2_type <- ifelse(m1_score > median_m1 & m2_score <= median_m2, "M1",
                                   ifelse(m2_score > median_m2 & m1_score <= median_m1, "M2", "Other"))

dock5_expr <- GetAssayData(myeloid_cells, layer = "data")["DOCK5", ]
myeloid_cells$dock5_group <- ifelse(dock5_expr > median(dock5_expr), "High", "Low")

cat("=== M1 细胞统计 ===\n")
m1_cells <- subset(myeloid_cells, subset = m1_m2_type == "M1")
cat("M1 细胞数:", ncol(m1_cells), "\n")
cat("DOCK5 High:", sum(m1_cells$dock5_group == "High"), "\n")
cat("DOCK5 Low:", sum(m1_cells$dock5_group == "Low"), "\n\n")

target_genes <- c("ARHGDIA", "CDC42", "PAK2", "WASF2")

cat("=== M1 细胞显著性检验 ===\n")
for(gene in target_genes) {
  if(gene %in% rownames(m1_cells)) {
    high_expr <- GetAssayData(m1_cells, layer = "data")[gene, m1_cells$dock5_group == "High"]
    low_expr <- GetAssayData(m1_cells, layer = "data")[gene, m1_cells$dock5_group == "Low"]
    p_val <- wilcox.test(high_expr, low_expr)$p.value
    sig <- ifelse(p_val < 0.001, "***", ifelse(p_val < 0.01, "**", ifelse(p_val < 0.05, "*", "ns")))
    cat(sprintf("%-10s p = %.4f  %s\n", gene, p_val, sig))
  } else {
    cat(gene, "not found\n")
  }
}

cat("\n=== M2 细胞显著性检验 ===\n")
m2_cells <- subset(myeloid_cells, subset = m1_m2_type == "M2")
cat("M2 细胞数:", ncol(m2_cells), "\n\n")

for(gene in target_genes) {
  if(gene %in% rownames(m2_cells)) {
    high_expr <- GetAssayData(m2_cells, layer = "data")[gene, m2_cells$dock5_group == "High"]
    low_expr <- GetAssayData(m2_cells, layer = "data")[gene, m2_cells$dock5_group == "Low"]
    p_val <- wilcox.test(high_expr, low_expr)$p.value
    sig <- ifelse(p_val < 0.001, "***", ifelse(p_val < 0.01, "**", ifelse(p_val < 0.05, "*", "ns")))
    cat(sprintf("%-10s p = %.4f  %s\n", gene, p_val, sig))
  } else {
    cat(gene, "not found\n")
  }
}
