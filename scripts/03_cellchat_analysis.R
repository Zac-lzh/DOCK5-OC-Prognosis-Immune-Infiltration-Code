# 设置 R 包路径
.libPaths(unique(c("C:/Users/17904/Documents/R/win-library/4.5", .libPaths())))

library(CellChat)

# 加载 CellChat 对象（需提前通过 CellChat 构建并保存）
load("output/cellchat/cellchat_object_full.RData")

groupSize <- as.numeric(table(cellchat@idents))
cell_types <- levels(cellchat@idents)
analyzed_pathways <- cellchat@netP$pathways

# Global cell-cell communication plot
pdf("figures/cellchat/global_cellchat_circle.pdf", width = 12, height = 12)
par(mar = c(1, 1, 1, 1), cex = 1.5)
netVisual_circle(
  cellchat@net$weight,
  vertex.weight = groupSize,
  weight.scale = TRUE,
  label.edge = FALSE,
  edge.width = 0.5,
  title.name = "Global Cell-Cell Communication"
)
dev.off()

# CXCL pathway
if ("CXCL" %in% analyzed_pathways) {
  pdf("figures/cellchat/CXCL_signaling.pdf", width = 10, height = 10)
  par(mar = c(1, 1, 1, 1), cex = 1.3)
  tryCatch({
    netVisual_aggregate(cellchat, signaling = "CXCL", layout = "circle")
  }, error = function(e) {
    message("CXCL pathway visualization failed: ", e$message)
  })
  dev.off()
}

# CCL pathway
if ("CCL" %in% analyzed_pathways) {
  pdf("figures/cellchat/CCL_signaling.pdf", width = 10, height = 10)
  par(mar = c(1, 1, 1, 1), cex = 1.3)
  tryCatch({
    netVisual_aggregate(cellchat, signaling = "CCL", layout = "circle")
  }, error = function(e) {
    message("CCL pathway visualization failed: ", e$message)
  })
  dev.off()
}
