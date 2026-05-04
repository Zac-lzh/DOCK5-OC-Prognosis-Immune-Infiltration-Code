# 设置 R 包路径
.libPaths(unique(c("C:/Users/17904/Documents/R/win-library/4.5", .libPaths())))

library(Seurat)
library(ggplot2)
library(data.table)
library(patchwork)

# 加载已保存的 Seurat 对象
seurat_obj <- readRDS("output/seurat_final.rds")

# 提取表达矩阵
expression_matrix <- GetAssayData(seurat_obj, layer = "data")

# 目标基因列表
target_genes <- c("CXCL8", "ICAM1", "CD48", "CCL3", "CCL4")
dock5_gene <- "DOCK5"

# 检查基因是否存在
all_genes <- c(dock5_gene, target_genes)
missing_genes <- all_genes[!all_genes %in% rownames(expression_matrix)]
if (length(missing_genes) > 0) {
  stop(paste("以下基因未在表达矩阵中找到:", paste(missing_genes, collapse = ", ")))
}

# 提取目标基因的表达数据
dock5_expr <- as.numeric(expression_matrix[dock5_gene, ])
gene_expr_list <- lapply(target_genes, function(gene) {
  as.numeric(expression_matrix[gene, ])
})
names(gene_expr_list) <- target_genes

# 创建数据框
plot_data <- data.frame(
  DOCK5 = dock5_expr,
  CXCL8 = gene_expr_list[["CXCL8"]],
  ICAM1 = gene_expr_list[["ICAM1"]],
  CD48 = gene_expr_list[["CD48"]],
  CCL3 = gene_expr_list[["CCL3"]],
  CCL4 = gene_expr_list[["CCL4"]]
)

# 计算每个基因与 DOCK5 的相关性
cor_results <- data.frame(
  Gene = target_genes,
  Correlation = numeric(length(target_genes)),
  PValue = numeric(length(target_genes))
)

for (i in seq_along(target_genes)) {
  gene <- target_genes[i]
  cor_test <- cor.test(plot_data$DOCK5, plot_data[[gene]], method = "spearman")
  cor_results$Correlation[i] <- as.numeric(cor_test$estimate)
  cor_results$PValue[i] <- as.numeric(cor_test$p.value)
}

# 保存相关性结果
write.table(cor_results, "results/correlation/correlation_results.txt", sep = "\t", row.names = FALSE, quote = FALSE)

# 设置全局绘图参数
theme_set(theme_classic(base_size = 14))
options(scipen = 999)

# 创建单个散点图函数
create_scatter_plot <- function(gene_name, x_data, y_data, cor_val, p_val) {
  df <- data.frame(DOCK5 = x_data, Gene = y_data)
  
  ggplot(df, aes(x = DOCK5, y = Gene)) +
    geom_point(color = "gray50", alpha = 0.4, size = 1.5) +
    geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.8) +
    labs(x = "DOCK5", y = gene_name) +
    annotate("text", x = min(x_data) + 0.05 * (max(x_data) - min(x_data)), 
             y = max(y_data) - 0.1 * (max(y_data) - min(y_data)),
             label = paste0("r=", format(cor_val, digits = 3), "\n",
                           "p=", format(p_val, scientific = TRUE, digits = 2)),
             hjust = 0, vjust = 1, size = 5, fontface = "bold") +
    theme(
      plot.margin = margin(5, 5, 5, 5, "pt"),
      axis.title = element_text(size = 14, face = "bold"),
      axis.text = element_text(size = 12),
      panel.grid.major = element_line(color = "gray90"),
      panel.grid.minor = element_blank()
    )
}

# 生成单个散点图（每个子图独立）
for (gene in target_genes) {
  cor_val <- cor_results$Correlation[cor_results$Gene == gene]
  p_val <- cor_results$PValue[cor_results$Gene == gene]
  
  pdf(paste0("figures/correlation/individual/dock5_", gene, "_scatter.pdf"), width = 5, height = 4.5)
  plot <- create_scatter_plot(gene, plot_data$DOCK5, plot_data[[gene]], cor_val, p_val)
  print(plot)
  dev.off()
}

# 创建 5 个散点图的组图（2 行 3 列布局，最后一个位置留空）
p_list <- list()
for (i in 1:5) {
  gene <- target_genes[i]
  cor_val <- cor_results$Correlation[cor_results$Gene == gene]
  p_val <- cor_results$PValue[cor_results$Gene == gene]
  p_list[[i]] <- create_scatter_plot(gene, plot_data$DOCK5, plot_data[[gene]], cor_val, p_val)
}

# 组合图形
pdf("figures/correlation/dock5_all_scatter_combined.pdf", width = 14, height = 9)
combined_plot <- (p_list[[1]] + p_list[[2]] + p_list[[3]]) / 
                 (p_list[[4]] + p_list[[5]] + plot_spacer()) +
  plot_layout(guides = 'collect') & theme(legend.position = 'none')
print(combined_plot)
dev.off()

# 生成 PNG 版本（高分辨率）
png("figures/correlation/dock5_all_scatter_combined.png", width = 4200, height = 2700, res = 300)
print(combined_plot)
dev.off()

# 生成分析报告
sink("results/correlation/scatter_plot_report.txt")
cat("=== DOCK5 与目标基因相关性分析报告 ===\n\n")
cat("分析细胞数量:", ncol(seurat_obj), "\n\n")
cat("相关性分析结果:\n")
print(cor_results)
cat("\n\n")
cat("输出文件:\n")
cat("1. figures/correlation/dock5_all_scatter_combined.pdf - 5 个散点图组合图（矢量图）\n")
cat("2. figures/correlation/dock5_all_scatter_combined.png - 5 个散点图组合图（PNG, 300 DPI）\n")
cat("3. figures/correlation/individual/dock5_[GENE]_scatter.pdf - 单个基因散点图（矢量图）\n")
cat("4. results/correlation/correlation_results.txt - 相关性统计结果\n")
sink()

cat("分析完成！结果已保存。\n")
