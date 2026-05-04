.libPaths(unique(c("C:/Users/17904/Documents/R/win-library/4.5", .libPaths())))

library(Seurat)
library(CellChat)
library(dplyr)
library(ggplot2)
library(RColorBrewer)
library(corrplot)
library(igraph)

CytflySimple <- function(seurat_obj, target_gene, species, 
                   annotation_col = "seurat_clusters", 
                   output_dir = "./Cytfly_output") {
  
  suppressPackageStartupMessages({
    library(Seurat)
    library(CellChat)
    library(dplyr)
    library(ggplot2)
    library(RColorBrewer)
  })
  
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  
  if (as.numeric(substr(as.character(seurat_obj@version), 1, 1)) >= 5) {
    message(">>> 检测到 Seurat v5，正在合并图层...")
    seurat_obj <- tryCatch({ SeuratObject::JoinLayers(seurat_obj) }, error = function(e) seurat_obj)
  }
  
  expr_matrix <- Seurat::GetAssayData(seurat_obj, assay = "RNA", layer = "data")
  if (!(target_gene %in% rownames(expr_matrix))) {
    target_gene_fix <- gsub("_", "-", target_gene)
    if (!(target_gene_fix %in% rownames(expr_matrix))) stop("找不到基因：", target_gene)
    target_gene <- target_gene_fix
  }
  gene_vec <- as.numeric(expr_matrix[target_gene, ])
  pos_vals <- gene_vec[gene_vec > 0]
  if (length(pos_vals) < 5) stop("表达细胞不足以分组。")
  seurat_obj$gene_group <- ifelse(gene_vec > median(pos_vals), "high", "low")
  
  labels_vec <- seurat_obj[[annotation_col]]
  if (is.data.frame(labels_vec)) labels_vec <- labels_vec[, 1]
  
  clean_vec <- as.character(labels_vec)
  clean_vec <- gsub("[^[:alnum:]]", "_", clean_vec)
  seurat_obj$cleaned_labels <- paste0("C_", clean_vec)
  
  cc_list <- list()
  for (grp in c("high", "low")) {
    message("\n>>> 正在处理 [", grp, "] 组通讯概率...")
    sub_obj <- subset(seurat_obj, subset = gene_group == grp)
    if (ncol(sub_obj) < 15) next
    
    tryCatch({
      cc <- createCellChat(object = Seurat::GetAssayData(sub_obj, assay = "RNA", layer = "data"), 
                           meta = data.frame(labels = sub_obj$cleaned_labels, row.names = colnames(sub_obj)), 
                           group.by = "labels")
      cc@DB <- if (tolower(species) == "human") CellChatDB.human else CellChatDB.mouse
      cc_list[[grp]] <- cc %>% subsetData() %>% identifyOverExpressedGenes() %>% 
        identifyOverExpressedInteractions() %>% computeCommunProb() %>% 
        filterCommunication(min.cells = 5) %>% computeCommunProbPathway() %>% aggregateNet()
    }, error = function(e) message("!!! ", grp, " 组失败：", e$message))
  }
  
  get_w <- function(cc) { if (is.null(cc) || is.null(cc@net$weight)) return(NULL); as.matrix(cc@net$weight) }
  w_h <- get_w(cc_list$high); w_l <- get_w(cc_list$low)
  all_nodes <- sort(unique(seurat_obj$cleaned_labels))
  
  align_m <- function(m, nodes) {
    out <- matrix(0, nrow=length(nodes), ncol=length(nodes), dimnames=list(nodes, nodes))
    if (!is.null(m)) {
      r <- intersect(rownames(m), nodes); c <- intersect(colnames(m), nodes)
      out[r, c] <- m[r, c]
    }
    return(out)
  }
  final_h <- align_m(w_h, all_nodes); final_l <- align_m(w_l, all_nodes)
  
  saveRDS(final_h, file = file.path(output_dir, "high_prob_matrix.rds"))
  saveRDS(final_l, file = file.path(output_dir, "low_prob_matrix.rds"))
  saveRDS(cc_list, file = file.path(output_dir, "cc_list.rds"))
  
  message("=== 分析完成，结果存入：", output_dir)
  return(list(prob_h = final_h, prob_l = final_l, cc_list = cc_list))
}

plotComparison <- function(high_mat, low_mat, target_gene, output_dir) {
  all_cells <- sort(unique(c(rownames(high_mat), colnames(high_mat))))
  
  prepare_matrix <- function(mat, cells) {
    out <- matrix(0, nrow = length(cells), ncol = length(cells), 
                  dimnames = list(cells, cells))
    r <- intersect(rownames(mat), cells)
    c <- intersect(colnames(mat), cells)
    out[r, c] <- mat[r, c]
    return(out)
  }
  
  high_final <- prepare_matrix(high_mat, all_cells)
  low_final <- prepare_matrix(low_mat, all_cells)
  
  high_df <- as.data.frame(as.table(high_final))
  colnames(high_df) <- c("Cell1", "Cell2", "Probability")
  high_df$Group <- "High Expression"
  
  low_df <- as.data.frame(as.table(low_final))
  colnames(low_df) <- c("Cell1", "Cell2", "Probability")
  low_df$Group <- "Low Expression"
  
  combined_df <- rbind(high_df, low_df)
  combined_df$Cell1 <- factor(combined_df$Cell1, levels = all_cells)
  combined_df$Cell2 <- factor(combined_df$Cell2, levels = all_cells)
  
  p <- ggplot(combined_df, aes(x = Cell1, y = Cell2, fill = Probability)) +
    geom_tile(color = "white", linewidth = 0.1) +
    facet_wrap(~Group, ncol = 2) +
    scale_fill_gradientn(
      colours = colorRampPalette(c("#2166AC", "#92C5DE", "#F7F7F7", "#F4A582", "#B2182B"))(100),
      na.value = "grey90",
      limits = c(0, max(combined_df$Probability, na.rm = TRUE))
    ) +
    theme_minimal(base_size = 14) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10, vjust = 1),
      axis.text.y = element_text(size = 10),
      axis.title.x = element_blank(),
      axis.title.y = element_blank(),
      panel.grid = element_blank(),
      strip.background = element_rect(fill = "white", color = "black", linewidth = 1),
      strip.text = element_text(size = 14, face = "bold", color = "black"),
      legend.position = "right",
      legend.title = element_text(size = 12, face = "bold"),
      legend.text = element_text(size = 10),
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
      plot.margin = margin(20, 20, 20, 20)
    ) +
    labs(
      title = paste0("Target Gene: ", target_gene),
      fill = "Communication\nProbability"
    )
  
  ggsave(file.path(output_dir, "comparison_heatmap.pdf"), p, width = 14, height = 7, dpi = 300)
  message(">>> 已保存：comparison_heatmap.pdf")
  
  diff_mat <- high_final - low_final
  diff_df <- as.data.frame(as.table(diff_mat))
  colnames(diff_df) <- c("Cell1", "Cell2", "Difference")
  diff_df$Cell1 <- factor(diff_df$Cell1, levels = all_cells)
  diff_df$Cell2 <- factor(diff_df$Cell2, levels = all_cells)
  
  p_diff <- ggplot(diff_df, aes(x = Cell1, y = Cell2, fill = Difference)) +
    geom_tile(color = "white", linewidth = 0.1) +
    scale_fill_gradientn(
      colours = colorRampPalette(c("#2166AC", "#92C5DE", "#F7F7F7", "#F4A582", "#B2182B"))(100),
      na.value = "grey90",
      limits = c(-max(abs(diff_mat), na.rm = TRUE), max(abs(diff_mat), na.rm = TRUE))
    ) +
    theme_minimal(base_size = 14) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10, vjust = 1),
      axis.text.y = element_text(size = 10),
      axis.title.x = element_blank(),
      axis.title.y = element_blank(),
      panel.grid = element_blank(),
      legend.position = "right",
      legend.title = element_text(size = 12, face = "bold"),
      legend.text = element_text(size = 10),
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
      plot.margin = margin(20, 20, 20, 20)
    ) +
    labs(
      title = paste0("Communication Difference (High - Low): ", target_gene),
      fill = "Difference"
    )
  
  ggsave(file.path(output_dir, "difference_heatmap.pdf"), p_diff, width = 10, height = 8, dpi = 300)
  message(">>> 已保存：difference_heatmap.pdf")
}
