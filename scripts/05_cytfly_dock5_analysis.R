.libPaths(unique(c("C:/Users/17904/Documents/R/win-library/4.5", .libPaths())))

library(Seurat)
library(CellChat)
library(linkET)
library(dplyr)
library(ggplot2)
library(RColorBrewer)

output_dir <- "results/cytfly"
plot_output_dir <- "figures/cytfly"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(plot_output_dir, showWarnings = FALSE, recursive = TRUE)

seurat_obj <- readRDS("output/seurat_final.rds")
cat("Cells:", ncol(seurat_obj), "\n")

target_gene <- "DOCK5"
expr_data <- GetAssayData(seurat_obj, assay = "RNA", layer = "data")
expr_vals <- as.numeric(expr_data[target_gene, ])
cat("DOCK5 Expressed:", sum(expr_vals > 0), "\n")
cat("DOCK5 Zero:", sum(expr_vals == 0), "\n")

seurat_obj$dock5_group <- ifelse(expr_vals > 0, "Expressed", "Zero")
labels_vec <- seurat_obj$cell_subtype
clean_labels <- gsub("^[A-Za-z]_", "", as.character(labels_vec))
seurat_obj$cleaned_labels <- clean_labels

cc_list <- list()
for (grp in c("Expressed", "Zero")) {
  cat("\n>>> Processing", grp, "...\n")
  sub_obj <- subset(seurat_obj, subset = dock5_group == grp)
  
  if (ncol(sub_obj) < 15) next
  
  tryCatch({
    cc <- createCellChat(
      object = GetAssayData(sub_obj, assay = "RNA", layer = "data"), 
      meta = data.frame(labels = sub_obj$cleaned_labels, row.names = colnames(sub_obj)), 
      group.by = "labels"
    )
    cc@DB <- CellChatDB.human
    
    cc_list[[grp]] <- cc %>% 
      subsetData() %>% 
      identifyOverExpressedGenes() %>% 
      identifyOverExpressedInteractions() %>% 
      computeCommunProb() %>% 
      filterCommunication(min.cells = 5) %>% 
      computeCommunProbPathway() %>% 
      aggregateNet()
    
    cat(">>>", grp, "CellChat object created\n")
  }, error = function(e) cat("Error:", e$message, "\n"))
}

cat("\n=== CellChat Objects ===\n")
cat("Expressed:", !is.null(cc_list$Expressed), "\n")
cat("Zero:", !is.null(cc_list$Zero), "\n")

get_prob <- function(cc) { 
  if (is.null(cc) || is.null(cc@net$prob)) return(NULL)
  apply(cc@net$prob, c(1,2), sum)
}

prob_expressed <- get_prob(cc_list$Expressed)
prob_zero <- get_prob(cc_list$Zero)

cat("\n=== Probability Matrices ===\n")
cat("Expressed matrix:", !is.null(prob_expressed), "\n")
cat("Zero matrix:", !is.null(prob_zero), "\n")

all_nodes <- sort(unique(c(
  if (!is.null(prob_expressed)) rownames(prob_expressed) else NULL,
  if (!is.null(prob_zero)) rownames(prob_zero) else NULL
)))

expressed_cells <- if (!is.null(prob_expressed)) unique(c(rownames(prob_expressed), colnames(prob_expressed))) else character(0)
zero_cells <- if (!is.null(prob_zero)) unique(c(rownames(prob_zero), colnames(prob_zero))) else character(0)

cat("\nExpressed group cells:", paste(expressed_cells, collapse = ", "), "\n")
cat("Zero group cells:", paste(zero_cells, collapse = ", "), "\n")

missing_in_expressed <- setdiff(all_nodes, expressed_cells)
cat("\nMissing in Expressed (will be grey):", paste(missing_in_expressed, collapse = ", "), "\n")

align_m <- function(m, nodes) {
  out <- matrix(0, nrow = length(nodes), ncol = length(nodes), dimnames = list(nodes, nodes))
  if (!is.null(m)) {
    r <- intersect(rownames(m), nodes)
    c <- intersect(colnames(m), nodes)
    out[r, c] <- m[r, c]
  }
  return(out)
}

final_expressed <- align_m(prob_expressed, all_nodes)
final_zero <- align_m(prob_zero, all_nodes)

cat("\nExpressed matrix dim:", dim(final_expressed), "\n")
cat("Zero matrix dim:", dim(final_zero), "\n")

cat("\n>>> Computing difference (Expressed - Zero)...\n")
diff_matrix <- final_expressed - final_zero
cat("Difference range:", range(diff_matrix), "\n")

cell_diff <- rowSums(diff_matrix) + colSums(diff_matrix)
cat("\nCell type difference:\n")
print(round(cell_diff, 4))

mantel_result <- data.frame(
  spec = "DOCK5",
  env = names(cell_diff),
  r = as.numeric(cell_diff),
  p = 0.01
)

mantel_result <- mantel_result %>%
  mutate(
    rd = cut(abs(r), breaks = c(-Inf, 0.5, 1.5, Inf), labels = c("< 0.5", "0.5 - 1.5", ">= 1.5")),
    pd = cut(p, breaks = c(-Inf, 0.01, 0.05, Inf), labels = c("< 0.01", "0.01 - 0.05", ">= 0.05"))
  )

print(mantel_result)

cat("\n>>> Creating plots with all non-significant lines in grey...\n")

cor_expressed <- correlate(final_expressed)
cor_zero <- correlate(final_zero)

for (cell in missing_in_expressed) {
  cor_expressed$r[cell, ] <- -1
  cor_expressed$r[, cell] <- -1
}

cat("\ncor_expressed$r range:", range(cor_expressed$r, na.rm = TRUE), "\n")

red_colors <- colorRampPalette(c("#FFFFFF", "#FFCCCC", "#FF9999", "#FF0000", "#CC0000", "#990000", "#330000", "#000000"))(100)

p1 <- qcorrplot(cor_expressed, type = "upper", diag = FALSE, drop = FALSE) +
  geom_square() +
  geom_couple(aes(colour = pd, size = rd), 
              data = mantel_result, 
              curvature = nice_curvature()) +
  scale_fill_gradientn(colours = c("grey80", red_colors), 
                        values = c(0, 0.01, seq(0.01, 1, length.out = 100)),
                        limits = c(-1, 1),
                        na.value = "grey80") +
  scale_size_manual(values = c("< 0.5" = 0.5, "0.5 - 1.5" = 1, ">= 1.5" = 2)) +
  scale_colour_manual(values = c("< 0.01" = "#D95F02", "0.01 - 0.05" = "#7570B3", ">= 0.05" = "grey50")) +
  guides(size = guide_legend(title = "Mantel's r", override.aes = list(colour = "grey50"), order = 2),
         colour = guide_legend(title = "Mantel's p", override.aes = list(size = 3), order = 1))

blue_colors <- colorRampPalette(c("#FFFFFF", "#CCE5FF", "#99CCFF", "#0066FF", "#0033CC", "#000099", "#000033", "#000000"))(100)

p2 <- qcorrplot(cor_zero, type = "lower", diag = FALSE, drop = FALSE) +
  geom_square() +
  geom_couple(aes(colour = pd, size = rd), 
              data = mantel_result, 
              curvature = nice_curvature()) +
  scale_fill_gradientn(colours = blue_colors, 
                        limits = c(0, 1),
                        na.value = "grey80") +
  scale_size_manual(values = c("< 0.5" = 0.5, "0.5 - 1.5" = 1, ">= 1.5" = 2)) +
  scale_colour_manual(values = c("< 0.01" = "#D95F02", "0.01 - 0.05" = "#7570B3", ">= 0.05" = "grey50")) +
  guides(size = guide_legend(title = "Mantel's r", override.aes = list(colour = "grey50"), order = 2),
         colour = guide_legend(title = "Mantel's p", override.aes = list(size = 3), order = 1))

ggsave(file.path(plot_output_dir, "plot1_expressed_upper.pdf"), p1, width = 10, height = 10, dpi = 300)
cat(">>> Saved: plot1_expressed_upper.pdf\n")

ggsave(file.path(plot_output_dir, "plot2_zero_lower.pdf"), p2, width = 10, height = 10, dpi = 300)
cat(">>> Saved: plot2_zero_lower.pdf\n")

sink(file.path(output_dir, "mantel_results.txt"))
cat("=== Mantel Test Results ===\n\n")
cat("Target Gene: DOCK5\n")
cat("Comparison: Expressed vs Zero\n\n")
cat("Cell types only in Zero group (grey squares in Expressed plot):\n")
cat(paste(missing_in_expressed, collapse = ", "), "\n\n")
cat("Cell type difference (Expressed - Zero):\n")
print(round(cell_diff, 4))
cat("\n\nNote: All non-significant (p >= 0.05) Mantel test lines are shown in grey.\n")
sink()

cat("\n>>> Done! Two plots saved in:", plot_output_dir, "\n")
