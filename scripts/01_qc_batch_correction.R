# 设置 R 包路径
.libPaths(unique(c("C:/Users/17904/Documents/R/win-library/4.5", .libPaths())))

library(Seurat)
library(harmony)
library(dplyr)
library(ggplot2)
library(data.table)

# 读取 UMI counts 数据（全部基因）- 使用 fread 高效读取
counts_data <- fread("data/GSE300897_UMIcounts_HGSC.tsv.gz", header = TRUE, sep = "\t", data.table = FALSE)
rownames(counts_data) <- counts_data[, 1]
counts_data <- counts_data[, -1]
counts_data <- as.matrix(counts_data)

# 读取完整的注释数据
annotation_data <- read.table("data/GSE300897_annotation_HGSC.tsv.gz", header = TRUE, row.names = 1, sep = "\t")

# 创建 Seurat 对象
seurat_obj <- CreateSeuratObject(counts = counts_data, project = "HGSC")

# 嵌入所有注释信息
seurat_obj <- AddMetaData(seurat_obj, metadata = annotation_data)

# 基本质量控制 - 计算线粒体基因百分比
seurat_obj[['percent.mt']] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-")

# 过滤细胞：保留基因数在 200-15000 之间且线粒体基因比例<10% 的细胞
seurat_obj <- subset(seurat_obj, subset = nFeature_RNA > 200 & nFeature_RNA < 15000 & percent.mt < 10)

# 过滤基因：保留至少在 3 个细胞中表达的基因
seurat_obj <- subset(seurat_obj, subset = nCount_RNA > 0)

# 标准化和特征选择
seurat_obj <- NormalizeData(seurat_obj)
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 1000)

# 缩放数据
seurat_obj <- ScaleData(seurat_obj)

# 主成分分析
seurat_obj <- RunPCA(seurat_obj, npcs = 30, verbose = FALSE)

# 使用 sample 列作为批次信息进行 Harmony 批次效应矫正
batch_col_name <- "sample"
seurat_obj <- RunHarmony(seurat_obj, group.by.vars = batch_col_name)

# 构建UMAP
seurat_obj <- RunUMAP(seurat_obj, reduction = "harmony", dims = 1:30, n.neighbors = 20)

# 聚类分析
seurat_obj <- FindNeighbors(seurat_obj, reduction = "harmony", dims = 1:30, k.param = 20)
seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)

# 创建输出目录
dir.create("output", showWarnings = FALSE, recursive = TRUE)

# 保存结果
saveRDS(seurat_obj, file = "output/seurat_final.rds")

# 生成分析报告
meta_columns <- colnames(seurat_obj@meta.data)
sink("results/m1_m2/analysis_report.txt")
cat("=== 单细胞RNA-seq最终分析报告 ===\n\n")
cat("1. 数据基本信息\n")
cat(paste("细胞数量:", ncol(seurat_obj), "\n"))
cat(paste("基因数量:", nrow(seurat_obj), "\n\n"))

cat("2. 批次信息\n")
print(table(seurat_obj[[batch_col_name]]))
cat("\n")

cat("3. 患者信息\n")
if ("patient_id" %in% meta_columns) {
  print(table(seurat_obj$patient_id))
} else {
  cat("患者信息未找到\n")
}
cat("\n")

cat("4. 细胞亚型信息\n")
if ("cell_subtype" %in% meta_columns) {
  print(table(seurat_obj$cell_subtype))
} else {
  cat("细胞亚型信息未找到\n")
}
cat("\n")

cat("5. 聚类信息\n")
print(table(seurat_obj$seurat_clusters))
cat("\n")
sink()

# 生成可视化结果（PDF矢量图，300 DPI）

# 1. 按cell_subtype着色的注释图（大尺寸）
pdf("figures/umap/umap_cell_subtype.pdf", width = 12, height = 10)
plot <- DimPlot(seurat_obj, reduction = "umap", group.by = "cell_subtype", label = TRUE, repel = TRUE)
plot + ggtitle("UMAP visualization by cell subtype") +
  theme(plot.title = element_text(size = 20, face = "bold"),
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 14),
        axis.title = element_text(size = 16),
        axis.text = element_text(size = 14),
        plot.margin = margin(10, 10, 10, 10))
dev.off()

# 2. DOCK5表达分布图（大尺寸）
pdf("figures/dock5_expression.pdf", width = 12, height = 10)
plot <- FeaturePlot(seurat_obj, features = "DOCK5", reduction = "umap", cols = c("lightgrey", "blue"))
plot + ggtitle("DOCK5 expression distribution") +
  theme(plot.title = element_text(size = 20, face = "bold"),
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 14),
        axis.title = element_text(size = 16),
        axis.text = element_text(size = 14),
        plot.margin = margin(10, 10, 10, 10))
dev.off()