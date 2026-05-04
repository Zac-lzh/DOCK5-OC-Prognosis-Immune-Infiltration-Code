# 加载必要的库
library(Seurat)
library(dplyr)
library(ggplot2)

# 读取UMI counts数据（使用更内存高效的方式）
cat("读取UMI counts数据...\n")
counts_data <- read.table("data/GSE300897_UMIcounts_HGSC.tsv.gz", header = TRUE, row.names = 1, sep = "\t", nrows = 2000)  # 读取前2000个基因

# 读取完整的注释数据
cat("读取注释数据...\n")
annotation_data <- read.table("data/GSE300897_annotation_HGSC.tsv.gz", header = TRUE, row.names = 1, sep = "\t")

# 检查注释数据的列名
cat("注释数据列名:\n")
print(colnames(annotation_data))

# 创建Seurat对象
cat("创建Seurat对象...\n")
seurat_obj <- CreateSeuratObject(counts = counts_data, project = "HGSC")

# 添加所有注释信息
cat("添加注释信息...\n")
seurat_obj <- AddMetaData(seurat_obj, metadata = annotation_data)

# 基本质量控制
cat("进行基本质量控制...\n")
seurat_obj[['percent.mt']] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-")

# 过滤细胞
cat("过滤细胞...\n")
seurat_obj <- subset(seurat_obj, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 10)

# 标准化和特征选择
cat("标准化和特征选择...\n")
seurat_obj <- NormalizeData(seurat_obj)
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 1000)  # 选择1000个变量特征

# 缩放数据
cat("缩放数据...\n")
seurat_obj <- ScaleData(seurat_obj)

# 主成分分析
cat("进行主成分分析...\n")
seurat_obj <- RunPCA(seurat_obj, npcs = 20, verbose = FALSE)

# 构建UMAP
cat("构建UMAP...\n")
seurat_obj <- RunUMAP(seurat_obj, reduction = "pca", dims = 1:20, n.neighbors = 20)

# 聚类分析
cat("进行聚类分析...\n")
seurat_obj <- FindNeighbors(seurat_obj, reduction = "pca", dims = 1:20, k.param = 20)
seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)

# 保存结果
cat("保存结果...\n")
dir.create("output", showWarnings = FALSE, recursive = TRUE)
saveRDS(seurat_obj, file = "output/seurat_with_annotation.rds")

# 生成以cell_subtype着色的大尺寸UMAP图
cat("生成cell_subtype着色图...\n")

# 大尺寸图片设置
png("figures/umap/umap_cell_subtype.png", width = 1200, height = 1000, res = 300)
plot <- DimPlot(seurat_obj, reduction = "umap", group.by = "cell_subtype", label = TRUE, repel = TRUE)
plot + ggtitle("UMAP visualization by cell subtype") +
  theme(plot.title = element_text(size = 20, face = "bold"),
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 14),
        axis.title = element_text(size = 16),
        axis.text = element_text(size = 14))
dev.off()

# 生成其他相关的着色图
# 按状态着色
png("figures/umap/umap_status.png", width = 1200, height = 1000, res = 300)
plot <- DimPlot(seurat_obj, reduction = "umap", group.by = "status", label = TRUE, repel = TRUE)
plot + ggtitle("UMAP visualization by status") +
  theme(plot.title = element_text(size = 20, face = "bold"),
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 14),
        axis.title = element_text(size = 16),
        axis.text = element_text(size = 14))
dev.off()

# 按解剖位置着色
png("figures/umap/umap_anatomical_location.png", width = 1200, height = 1000, res = 300)
plot <- DimPlot(seurat_obj, reduction = "umap", group.by = "anatomical_location", label = TRUE, repel = TRUE)
plot + ggtitle("UMAP visualization by anatomical location") +
  theme(plot.title = element_text(size = 20, face = "bold"),
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 14),
        axis.title = element_text(size = 16),
        axis.text = element_text(size = 14))
dev.off()

cat("分析完成！\n")
cat("结果已保存为: output/seurat_with_annotation.rds\n")
cat("可视化结果已生成:\n")
cat("- figures/umap/umap_cell_subtype.png (按cell_subtype着色)\n")
cat("- figures/umap/umap_status.png (按status着色)\n")
cat("- figures/umap/umap_anatomical_location.png (按解剖位置着色)\n")