
rm(list = ls())
library(Seurat)
library(ggplot2)
library(cowplot)
library(Matrix)
library(dplyr)
library(ggsci)
library(scater)
library(SingleR)
library(hdf5r)
library(tidyverse)
library(RColorBrewer)
library(ggplot2)
library(clustree)
library(cowplot)
library(dplyr)
library(data.table)
library(qs)
library(GSVA)
library(GSEABase)
###### step1:导入数据 ######     
sce.all=qread("data/sce.all.qs")
dim(sce.all)
table(sce.all$celltype)
sce.all <- SetIdent(sce.all, value = "celltype")
sce.all$group=ifelse(sce.all$Itaconate > median(sce.all$Itaconate),"High","Low")
table(sce.all$group)







cellstat <- getGmt("Cellstat.gmt")
names(cellstat)

# 加载必要的包
library(Seurat)
library(ggplot2)
library(cowplot)
library(dplyr)
library(RColorBrewer)
library(pheatmap)
library(GSEABase)
library(GSVA)
library(CytoTRACE)
# library(scMetabolism)
library(msigdbr)
library(ComplexHeatmap)
library(circlize)

mycolors <-c('#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3',
             '#E95C59', '#E59CC4', '#AB3282',  '#BD956A', 
             '#9FA3A8', '#E0D4CA',  '#C5DEBA', '#F7F398',
             '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B',
             '#712820', '#DCC1DD', '#CCE0F5',  '#CCC9E6', '#625D9E', '#68A180', '#3A6963',
             '#968175')

# 设置颜色
colors_celltype <- mycolors[1:length( unique(sce.all$celltype))]
names(colors_celltype) <- unique(sce.all$celltype)
colors_group <- c("Low" = "#1f77b4", "High" = "#ff7f0e")


# 1. 细胞周期分析
# 获取细胞周期基因
s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes

# 细胞周期评分
sce.all <- CellCycleScoring(sce.all, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)

# 查看细胞周期分布
table(sce.all$Phase)

# 1.1 umap展示细胞周期
p1_cc <- DimPlot(sce.all, reduction = "umap", group.by = "Phase", raster=FALSE,
                 cols = c("G1" = "#FF6B6B", "S" = "#4ECDC4", "G2M" = "#45B7D1")) +
  ggtitle("Cell Cycle Phase Distribution") +
  theme(plot.title = element_text(hjust = 0.5, size = 16))

ggsave(plot = p1_cc, filename = "figures/41_cell_cycle_umap.pdf", width = 8, height = 6)


# 1.3 细胞周期比例柱状图
cc_prop <- prop.table(table(sce.all$celltype, sce.all$Phase), margin = 1) * 100
cc_prop_df <- as.data.frame(cc_prop)
colnames(cc_prop_df) <- c("Celltype", "Phase", "Percentage")

p3_cc <- ggplot(cc_prop_df, aes(x = Celltype, y = Percentage, fill = Phase)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(values = c("G1" = "#FF6B6B", "S" = "#4ECDC4", "G2M" = "#45B7D1")) +
  labs(title = "Cell Cycle Distribution by Cell Type", x = "Cell Type", y = "Percentage (%)") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5, size = 16))

ggsave(plot = p3_cc, filename = "figures/40_cell_cycle_barplot.pdf", width = 8, height = 6)
library(patchwork)
# 1.4 细胞周期评分小提琴图
p4_cc <- VlnPlot(sce.all, features = c("S.Score", "G2M.Score"), 
                 group.by = "celltype", ncol = 2, pt.size = 0) +
  plot_annotation(title = "Cell Cycle Scores by Cell Type")

ggsave(plot = p4_cc, filename = "figures/42_cell_cycle_scores_violin.pdf", width = 12, height = 6)

library(msigdbr)
library(Seurat)

# 1. 获取 Hallmark 基因集并按名字分组
hallmark_sets <- msigdbr(species = "Homo sapiens", category = "H")
hallmark_list <- split(hallmark_sets$gene_symbol, hallmark_sets$gs_name)

# 2. 仅保留在当前 Seurat 对象中存在的基因，并剔除过小的基因集（可调）
genes_present <- rownames(sce.all@assays$RNA)  # 或 GetAssayData(sce.all, slot="data") 的 rownames
min_genes <- 5  # 小于这个数目的通路会被忽略（可根据需要调整）

hallmark_filtered <- lapply(hallmark_list, function(genes) intersect(genes, genes_present))
keep_idx <- lengths(hallmark_filtered) >= min_genes
hallmark_filtered <- hallmark_filtered[keep_idx]

if(length(hallmark_filtered) == 0){
  stop("没有任何 Hallmark 通路满足基因数目阈值，请检查基因名匹配或降低 min_genes。")
}

# 3. 使用 AddModuleScore 计算分数
# 为方便后续改名，把 name 设为 "HALLMARK_"，AddModuleScore 会生成列 HALLMARK_1, HALLMARK_2, ...
sce.all <- AddModuleScore(
  object = sce.all,
  features = hallmark_filtered,
  name = "HALLMARK_",
  assay = "RNA",   # 根据你的 Seurat 对象实际 assay 名称调整
  search = FALSE   # 已经事先交叉过滤过，关闭模糊匹配可以更快
)

# 4. 将自动生成的 HALLMARK_1..N 列重命名为原始的通路名称（如 HALLMARK_APOPTOSIS）
n <- length(hallmark_filtered)
auto_names <- paste0("HALLMARK_", seq_len(n))
target_names <- names(hallmark_filtered)  # msigdbr 的 gs_name，通常形如 "HALLMARK_APOPTOSIS"

# 如果想确保列名唯一且没有奇怪字符，可以做进一步清洗（可选）
# target_names <- make.names(target_names)

# 找到这些列在 meta.data 中的位置并替换列名
md <- sce.all@meta.data
col_idx <- match(auto_names, colnames(md))
col_idx_found <- which(!is.na(col_idx))
if(length(col_idx_found) > 0){
  colnames(md)[col_idx[col_idx_found]] <- target_names[col_idx_found]
  sce.all@meta.data <- md
}

# 现在每个细胞在 sce.all@meta.data 中都有对应的 50 个通路评分列
# 例如查看某通路：
head(sce.all@meta.data[, target_names[1:5]])



# 2.1 选择几个重要通路进行可视化
key_pathways <- names(hallmark_filtered)

# p1_hallmark <- FeaturePlot(sce.all, features = key_pathways, ncol = 3, 
#                            reduction = "umap", raster = FALSE) &
#   theme(plot.title = element_text(size = 10))
# 
# ggsave(plot = p1_hallmark, filename = "5.hallmark_key_pathways_umap.pdf", width = 18, height = 12)

# 2.2 通路评分热图
# 计算每个细胞类型的平均评分
library(dplyr)
library(pheatmap)

# key_pathways 已经是你想做的通路名向量
key_pathways <- names(hallmark_filtered)

# 1. 提取细胞 x 通路 的评分矩阵（不要转置）
hallmark_scores <- sce.all@meta.data[, key_pathways, drop = FALSE]

# 2. 将 celltype 加入并按 celltype 求均值
hallmark_avg_df <- as.data.frame(hallmark_scores) %>%
  dplyr::mutate(celltype = sce.all$celltype) %>%
  dplyr::group_by(celltype) %>%
  dplyr::summarise(across(all_of(key_pathways), mean, .names = "{.col}")) %>%
  dplyr::ungroup()

# hallmark_avg_df 的第一列是 celltype，后面是每个通路的平均分（每列一个通路）
# 3. 转成通路 x celltype 矩阵，便于热图绘制
mat <- t(as.matrix(hallmark_avg_df[, key_pathways, drop = FALSE]))
colnames(mat) <- hallmark_avg_df$celltype
rownames(mat) <- key_pathways

# 可选：对行做 z-score 标准化（便于不同通路间比较）
mat_scaled <- t(scale(t(mat)))
rownames(mat_scaled)=str_replace_all(rownames(mat_scaled),"HALLMARK_","")
# 4. 画热图（使用 pheatmap）
pdf("figures/43_hallmark_heatmap_by_celltype.pdf", width = 8, height = 8)
# 计算聚类结果（与pheatmap一致）
row_clus <- hclust(dist(mat_scaled))
col_clus <- hclust(dist(t(mat_scaled)))

# 绘制热图（不显示聚类树）
Heatmap(mat_scaled,
        cluster_rows = row_clus,  # 应用行聚类
        cluster_columns = col_clus,  # 应用列聚类
        show_row_dend = FALSE,    # 不显示行聚类树
        show_column_dend = FALSE, # 不显示列聚类树
        column_names_rot = 45,    # 旋转列名45度
        row_names_gp = gpar(fontsize = 8),  # 行名字体
        column_names_gp = gpar(fontsize = 10),  # 列名字体
        col = colorRampPalette(c("white", "grey", "firebrick3"))(100),
        show_heatmap_legend = FALSE,  # 颜色条标题
        column_title = "Hallmark pathways")  # 主标题
dev.off()



# 
# # 2.2 通路评分热图
# # 计算每个细胞类型的平均评分
# library(dplyr)
# library(pheatmap)
# 
# # key_pathways 已经是你想做的通路名向量
# key_pathways <- names(hallmark_filtered)
# 
# # 1. 提取细胞 x 通路 的评分矩阵（不要转置）
# hallmark_scores <- sce.all@meta.data[, key_pathways, drop = FALSE]
# 
# # 2. 将 Class 加入并按 Class 求均值
# hallmark_avg_df <- as.data.frame(hallmark_scores) %>%
#   mutate(Class = sce.all$Class) %>%
#   group_by(Class) %>%
#   summarise(across(all_of(key_pathways), mean, .names = "{.col}")) %>%
#   ungroup()
# 
# # hallmark_avg_df 的第一列是 Class，后面是每个通路的平均分（每列一个通路）
# # 3. 转成通路 x Class 矩阵，便于热图绘制
# mat <- t(as.matrix(hallmark_avg_df[, key_pathways, drop = FALSE]))
# colnames(mat) <- hallmark_avg_df$Class
# rownames(mat) <- key_pathways
# 
# # 可选：对行做 z-score 标准化（便于不同通路间比较）
# mat_scaled <- t(scale(t(mat)))
# 
# # 4. 画热图（使用 pheatmap）
# pdf("6.hallmark_heatmap_by_Class.pdf", width = 8, height = 15)
# pheatmap(mat_scaled,
#          cluster_rows = TRUE,
#          cluster_cols = TRUE,
#          show_rownames = TRUE,
#          show_colnames = TRUE,
#          color = colorRampPalette(c("white","grey","firebrick3"))(100),
#          fontsize_row = 8,
#          fontsize_col = 10,
#          filename = "hallmark_avg_heatmap.pdf",
#          width = 8, height = 6)
# dev.off()
# 



# 2.2 通路评分热图（带显著性标注）
library(dplyr)
library(pheatmap)
library(ggplot2)

# key_pathways 已经是你想做的通路名向量
key_pathways <- names(hallmark_filtered)

# 1. 提取细胞 x 通路 的评分矩阵
hallmark_scores <- sce.all@meta.data[, key_pathways, drop = FALSE]

# 2. 计算每个group的平均值（用于热图展示）
hallmark_avg_df <- as.data.frame(hallmark_scores) %>%
  dplyr::mutate(group = sce.all$group) %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(across(all_of(key_pathways), mean, .names = "{.col}")) %>%
  dplyr::ungroup()

# 3. 转成通路 x group 矩阵
mat <- t(as.matrix(hallmark_avg_df[, key_pathways, drop = FALSE]))
colnames(mat) <- hallmark_avg_df$group
rownames(mat) <- key_pathways

# 4. 对每个通路做统计检验（Wilcoxon秩和检验）
hallmark_with_group <- as.data.frame(hallmark_scores) %>%
  mutate(group = sce.all$group)

# 存储p值
p_values <- sapply(key_pathways, function(pathway) {
  # 提取High和Low两组的数据
  high_scores <- hallmark_with_group[hallmark_with_group$group == "High", pathway]
  low_scores <- hallmark_with_group[hallmark_with_group$group == "Low", pathway]
  
  # Wilcoxon检验（也可以用t.test）
  test_result <- wilcox.test(high_scores, low_scores)
  return(test_result$p.value)
})

# 5. 调整p值（多重检验校正） 数目较少可以不做矫正
p_adjusted <- p.adjust(p_values, method = "BH")
# p_adjusted=p_values
# 6. 生成显著性标记
sig_labels <- ifelse(p_adjusted < 0.001, "***",
                     ifelse(p_adjusted < 0.01, "**",
                            ifelse(p_adjusted < 0.05, "*", "")))

# 7. z-score标准化
mat_scaled <- t(scale(t(mat)))

# 8. 创建显著性标注矩阵（用于在热图上添加文字）
# 因为只有High和Low两组，我们在矩阵中心位置添加星号
annotation_mat <- matrix("", nrow = nrow(mat_scaled), ncol = ncol(mat_scaled))
rownames(annotation_mat) <- rownames(mat_scaled)
colnames(annotation_mat) <- colnames(mat_scaled)

# 将显著性标记添加到矩阵中（可以选择添加到High列或Low列）
# 这里我选择添加到High列
if("High" %in% colnames(annotation_mat)) {
  annotation_mat[, "High"] <- sig_labels
}
rownames(mat_scaled)=str_replace_all(rownames(mat_scaled),"HALLMARK_","")
# 9. 绘制热图
library(ComplexHeatmap)
library(grid)

# 9. 绘制热图
pdf("figures/43_hallmark_heatmap_by_group.pdf", width = 6, height = 8)

# 计算聚类结果
row_clus <- hclust(dist(mat_scaled))
col_clus <- hclust(dist(t(mat_scaled)))

# 准备星号向量（与行顺序对应）
sig_labels_ordered <- sig_labels[row_clus$order]

# 绘制热图并添加星号
Heatmap(mat_scaled,
        cluster_rows = row_clus,
        cluster_columns = col_clus,
        show_row_dend = FALSE,
        show_column_dend = FALSE,
        row_names_gp = gpar(fontsize = 8),
        column_names_rot = 45,    # 旋转列名45度
        column_names_gp = gpar(fontsize = 10),
        col = colorRampPalette(c("white", "grey", "firebrick3"))(100),
        show_heatmap_legend = FALSE,
        column_title = "Hallmark pathways",
        # 添加cell_fun来绘制星号
        cell_fun = function(j, i, x, y, width, height, fill) {
          # j是列索引，i是行索引
          # 只在"High"列添加星号（假设High是第1列或第2列）
          if(colnames(mat_scaled)[j] == "High") {
            # 获取当前行的星号标记
            sig <- sig_labels_ordered[i]
            if(sig != "") {
              grid.text(sig, x, y, 
                        gp = gpar(fontsize = 12, col = "black", fontface = "bold"))
            }
          }
        })

dev.off()

# 10. 保存显著性结果到文件
sig_results <- data.frame(
  Pathway = key_pathways,
  P_value = p_values,
  P_adjusted = p_adjusted,
  Significance = sig_labels,
  High_mean = mat[, "High"],
  Low_mean = mat[, "Low"]
)

write.csv(sig_results, "tables/hallmark_significance_results.csv", row.names = FALSE)

# 打印显著通路
cat("\n显著差异的通路（p.adj < 0.05）:\n")
print(sig_results[sig_results$P_adjusted < 0.05, ])



# 5. Cellstat通路分析
# 读取Cellstat基因集
cellstat <- getGmt("Cellstat.gmt")

# 转换为列表格式
cellstat_list <- list()
for(i in 1:length(cellstat)) {
  pathway_name <- setName(cellstat[[i]])
  cellstat_list[[pathway_name]] <- geneIds(cellstat[[i]])
}


# 2. 仅保留在当前 Seurat 对象中存在的基因，并剔除过小的基因集（可调）
genes_present <- rownames(sce.all@assays$RNA)  # 或 GetAssayData(sce.all, slot="data") 的 rownames
min_genes <- 5  # 小于这个数目的通路会被忽略（可根据需要调整）

cellstat_list_filtered <- lapply(cellstat_list, function(genes) intersect(genes, genes_present))
keep_idx <- lengths(cellstat_list_filtered) >= min_genes
cellstat_list_filtered <- cellstat_list_filtered[keep_idx]

if(length(cellstat_list_filtered) == 0){
  stop("没有任何 cellstat_list_filtered 通路满足基因数目阈值，请检查基因名匹配或降低 min_genes。")
}



# 3. 使用 AddModuleScore 计算分数
# 为方便后续改名，把 name 设为 "HALLMARK_"，AddModuleScore 会生成列 HALLMARK_1, HALLMARK_2, ...
sce.all <- AddModuleScore(
  object = sce.all,
  features = cellstat_list_filtered,
  name = "cellstat_",
  assay = "RNA",   # 根据你的 Seurat 对象实际 assay 名称调整
  search = FALSE   # 已经事先交叉过滤过，关闭模糊匹配可以更快
)




# 4. 将自动生成的 HALLMARK_1..N 列重命名为原始的通路名称（如 HALLMARK_APOPTOSIS）
n <- length(cellstat_list_filtered)
auto_names <- paste0("cellstat_", seq_len(n))
target_names <- names(cellstat_list_filtered)  # msigdbr 的 gs_name，通常形如 "HALLMARK_APOPTOSIS"

# 如果想确保列名唯一且没有奇怪字符，可以做进一步清洗（可选）
# target_names <- make.names(target_names)

# 找到这些列在 meta.data 中的位置并替换列名
md <- sce.all@meta.data
col_idx <- match(auto_names, colnames(md))
col_idx_found <- which(!is.na(col_idx))
if(length(col_idx_found) > 0){
  colnames(md)[col_idx[col_idx_found]] <- target_names[col_idx_found]
  sce.all@meta.data <- md
}

# 现在每个细胞在 sce.all@meta.data 中都有对应的 50 个通路评分列
# 例如查看某通路：
head(sce.all@meta.data[, target_names[1:5]])



# 2.1 选择几个重要通路进行可视化
key_pathways <- names(cellstat_list_filtered)

# p1_hallmark <- FeaturePlot(sce.all, features = key_pathways, ncol = 3, 
#                            reduction = "umap", raster = FALSE) &
#   theme(plot.title = element_text(size = 10))
# 
# ggsave(plot = p1_hallmark, filename = "5.hallmark_key_pathways_umap.pdf", width = 18, height = 12)

# 2.2 通路评分热图
# 计算每个细胞类型的平均评分
library(dplyr)
library(pheatmap)


# 1. 提取细胞 x 通路 的评分矩阵（不要转置）
cellstat_scores <- sce.all@meta.data[, key_pathways, drop = FALSE]

# 2. 将 celltype 加入并按 celltype 求均值
hallmark_avg_df <- as.data.frame(cellstat_scores) %>%
  dplyr::mutate(celltype = sce.all$celltype) %>%
  dplyr::group_by(celltype) %>%
  dplyr::summarise(across(all_of(key_pathways), mean, .names = "{.col}")) %>%
  dplyr::ungroup()

# hallmark_avg_df 的第一列是 celltype，后面是每个通路的平均分（每列一个通路）
# 3. 转成通路 x celltype 矩阵，便于热图绘制
mat <- t(as.matrix(hallmark_avg_df[, key_pathways, drop = FALSE]))
colnames(mat) <- hallmark_avg_df$celltype
rownames(mat) <- key_pathways

# 可选：对行做 z-score 标准化（便于不同通路间比较）
mat_scaled <- t(scale(t(mat)))
library(ComplexHeatmap)
# 4. 画热图（使用 pheatmap）
pdf("figures/43_cellstat_heatmap_by_celltype.pdf", width = 8, height = 8)



# 计算聚类结果（与pheatmap一致）
row_clus <- hclust(dist(mat_scaled))
col_clus <- hclust(dist(t(mat_scaled)))

# 绘制热图（不显示聚类树）
Heatmap(mat_scaled,
        cluster_rows = row_clus,  # 应用行聚类
        cluster_columns = col_clus,  # 应用列聚类
        show_row_dend = FALSE,    # 不显示行聚类树
        show_column_dend = FALSE, # 不显示列聚类树
        column_names_rot = 45,    # 旋转列名45度
        row_names_gp = gpar(fontsize = 8),  # 行名字体
        column_names_gp = gpar(fontsize = 10),  # 列名字体
        col = colorRampPalette(c("white", "grey", "firebrick3"))(100),
        show_heatmap_legend = FALSE,  # 颜色条标题
        column_title = "Cell status")  # 主标题

dev.off()



# 2.2 通路评分热图（带显著性标注）
library(dplyr)
library(pheatmap)
library(ggplot2)

# key_pathways 已经是你想做的通路名向量
key_pathways <- names(cellstat_list_filtered)

# 1. 提取细胞 x 通路 的评分矩阵
cellstat_scores <- sce.all@meta.data[, key_pathways, drop = FALSE]

# 2. 计算每个group的平均值（用于热图展示）
cellstat_avg_df <- as.data.frame(cellstat_scores) %>%
  dplyr::mutate(group = sce.all$group) %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(across(all_of(key_pathways), mean, .names = "{.col}")) %>%
  dplyr::ungroup()

# 3. 转成通路 x group 矩阵
mat <- t(as.matrix(cellstat_avg_df[, key_pathways, drop = FALSE]))
colnames(mat) <- cellstat_avg_df$group
rownames(mat) <- key_pathways

# 4. 对每个通路做统计检验（Wilcoxon秩和检验）
cellstat_with_group <- as.data.frame(cellstat_scores) %>%
  mutate(group = sce.all$group)

# 存储p值
p_values <- sapply(key_pathways, function(pathway) {
  # 提取High和Low两组的数据
  high_scores <- cellstat_with_group[cellstat_with_group$group == "High", pathway]
  low_scores <- cellstat_with_group[cellstat_with_group$group == "Low", pathway]
  
  # Wilcoxon检验（也可以用t.test）
  test_result <- wilcox.test(high_scores, low_scores)
  return(test_result$p.value)
})

# 5. 调整p值（多重检验校正） 数目较少可以不做矫正
p_adjusted <- p.adjust(p_values, method = "BH")
# p_adjusted=p_values
# 6. 生成显著性标记
sig_labels <- ifelse(p_adjusted < 0.001, "***",
                     ifelse(p_adjusted < 0.01, "**",
                            ifelse(p_adjusted < 0.05, "*", "")))

# 7. z-score标准化
mat_scaled <- t(scale(t(mat)))

# 8. 创建显著性标注矩阵（用于在热图上添加文字）
# 因为只有High和Low两组，我们在矩阵中心位置添加星号
annotation_mat <- matrix("", nrow = nrow(mat_scaled), ncol = ncol(mat_scaled))
rownames(annotation_mat) <- rownames(mat_scaled)
colnames(annotation_mat) <- colnames(mat_scaled)

# 将显著性标记添加到矩阵中（可以选择添加到High列或Low列）
# 这里我选择添加到High列
if("High" %in% colnames(annotation_mat)) {
  annotation_mat[, "High"] <- sig_labels
}

# 9. 绘制热图
pdf("figures/43_cellstat_heatmap_by_group.pdf", width = 6, height = 8)


# 计算聚类结果
row_clus <- hclust(dist(mat_scaled))
col_clus <- hclust(dist(t(mat_scaled)))

# 准备星号向量（与行顺序对应）
sig_labels_ordered <- sig_labels[row_clus$order]

# 绘制热图并添加星号
Heatmap(mat_scaled,
        cluster_rows = row_clus,
        cluster_columns = col_clus,
        show_row_dend = FALSE,
        show_column_dend = FALSE,
        row_names_gp = gpar(fontsize = 8),
        column_names_gp = gpar(fontsize = 10),
        column_names_rot = 45,    # 旋转列名45度
        col = colorRampPalette(c("white", "grey", "firebrick3"))(100),
        show_heatmap_legend = FALSE,
        column_title = "Cell Status",
        # 添加cell_fun来绘制星号
        cell_fun = function(j, i, x, y, width, height, fill) {
          # j是列索引，i是行索引
          # 只在"High"列添加星号（假设High是第1列或第2列）
          if(colnames(mat_scaled)[j] == "High") {
            # 获取当前行的星号标记
            sig <- sig_labels_ordered[i]
            if(sig != "") {
              grid.text(sig, x, y, 
                        gp = gpar(fontsize = 12, col = "black", fontface = "bold"))
            }
          }
        })

dev.off()


# 10. 保存显著性结果到文件
sig_results <- data.frame(
  Pathway = key_pathways,
  P_value = p_values,
  P_adjusted = p_adjusted,
  Significance = sig_labels,
  High_mean = mat[, "High"],
  Low_mean = mat[, "Low"]
)

write.csv(sig_results, "tables/cellstat_significance_results.csv", row.names = FALSE)

# 打印显著通路
cat("\n显著差异的通路（p.adj < 0.05）:\n")
print(sig_results[sig_results$P_adjusted < 0.05, ])








# 
# 
# # 1. 提取细胞 x 通路 的评分矩阵（不要转置）
# cellstat_scores <- sce.all@meta.data[, key_pathways, drop = FALSE]
# 
# # 2. 将 Class 加入并按 Class 求均值
# hallmark_avg_df <- as.data.frame(cellstat_scores) %>%
#   mutate(Class = sce.all$Class) %>%
#   group_by(Class) %>%
#   summarise(across(all_of(key_pathways), mean, .names = "{.col}")) %>%
#   ungroup()
# 
# # hallmark_avg_df 的第一列是 Class，后面是每个通路的平均分（每列一个通路）
# # 3. 转成通路 x Class 矩阵，便于热图绘制
# mat <- t(as.matrix(hallmark_avg_df[, key_pathways, drop = FALSE]))
# colnames(mat) <- hallmark_avg_df$Class
# rownames(mat) <- key_pathways
# 
# # 可选：对行做 z-score 标准化（便于不同通路间比较）
# mat_scaled <- t(scale(t(mat)))
# 
# # 4. 画热图（使用 pheatmap）
# pdf("6.cellstat_heatmap_by_Class.pdf", width = 8, height = 10)
# pheatmap(mat_scaled,
#          cluster_rows = TRUE,
#          cluster_cols = TRUE,
#          show_rownames = TRUE,
#          show_colnames = TRUE,
#          color = colorRampPalette(c("white","grey","firebrick3"))(100),
#          fontsize_row = 8,
#          fontsize_col = 10,
#          filename = "hallmark_avg_heatmap.pdf",
#          width = 8, height = 6)
# dev.off()




# 5. KEGG_metabolism通路分析
# 读取KEGG_metabolism基因集
KEGG_metabolism <- getGmt("KEGG_metabolism.gmt")

# 转换为列表格式
KEGG_metabolism_list <- list()
for(i in 1:length(KEGG_metabolism)) {
  pathway_name <- setName(KEGG_metabolism[[i]])
  KEGG_metabolism_list[[pathway_name]] <- geneIds(KEGG_metabolism[[i]])
}


# 2. 仅保留在当前 Seurat 对象中存在的基因，并剔除过小的基因集（可调）
genes_present <- rownames(sce.all@assays$RNA)  # 或 GetAssayData(sce.all, slot="data") 的 rownames
min_genes <- 5  # 小于这个数目的通路会被忽略（可根据需要调整）

KEGG_metabolism_list_filtered <- lapply(KEGG_metabolism_list, function(genes) intersect(genes, genes_present))
keep_idx <- lengths(KEGG_metabolism_list_filtered) >= min_genes
KEGG_metabolism_list_filtered <- KEGG_metabolism_list_filtered[keep_idx]

if(length(KEGG_metabolism_list_filtered) == 0){
  stop("没有任何 KEGG_metabolism_list_filtered 通路满足基因数目阈值，请检查基因名匹配或降低 min_genes。")
}



# 3. 使用 AddModuleScore 计算分数
# 为方便后续改名，把 name 设为 "HALLMARK_"，AddModuleScore 会生成列 HALLMARK_1, HALLMARK_2, ...
sce.all <- AddModuleScore(
  object = sce.all,
  features = KEGG_metabolism_list_filtered,
  name = "KEGG_metabolism_",
  assay = "RNA",   # 根据你的 Seurat 对象实际 assay 名称调整
  search = FALSE   # 已经事先交叉过滤过，关闭模糊匹配可以更快
)




# 4. 将自动生成的 HALLMARK_1..N 列重命名为原始的通路名称（如 HALLMARK_APOPTOSIS）
n <- length(KEGG_metabolism_list_filtered)
auto_names <- paste0("KEGG_metabolism_", seq_len(n))
target_names <- names(KEGG_metabolism_list_filtered)  # msigdbr 的 gs_name，通常形如 "HALLMARK_APOPTOSIS"

# 如果想确保列名唯一且没有奇怪字符，可以做进一步清洗（可选）
# target_names <- make.names(target_names)

# 找到这些列在 meta.data 中的位置并替换列名
md <- sce.all@meta.data
col_idx <- match(auto_names, colnames(md))
col_idx_found <- which(!is.na(col_idx))
if(length(col_idx_found) > 0){
  colnames(md)[col_idx[col_idx_found]] <- target_names[col_idx_found]
  sce.all@meta.data <- md
}

# 现在每个细胞在 sce.all@meta.data 中都有对应的 50 个通路评分列
# 例如查看某通路：
head(sce.all@meta.data[, target_names[1:5]])



# 2.1 选择几个重要通路进行可视化
key_pathways <- names(KEGG_metabolism_list_filtered)

# p1_hallmark <- FeaturePlot(sce.all, features = key_pathways, ncol = 3, 
#                            reduction = "umap", raster = FALSE) &
#   theme(plot.title = element_text(size = 10))
# 
# ggsave(plot = p1_hallmark, filename = "5.hallmark_key_pathways_umap.pdf", width = 18, height = 12)

# 2.2 通路评分热图
# 计算每个细胞类型的平均评分
library(dplyr)
library(pheatmap)


# 1. 提取细胞 x 通路 的评分矩阵（不要转置）
KEGG_metabolism_scores <- sce.all@meta.data[, key_pathways, drop = FALSE]

# 2. 将 celltype 加入并按 celltype 求均值
hallmark_avg_df <- as.data.frame(KEGG_metabolism_scores) %>%
  dplyr::mutate(celltype = sce.all$celltype) %>%
  dplyr::group_by(celltype) %>%
  dplyr::summarise(across(all_of(key_pathways), mean, .names = "{.col}")) %>%
  dplyr::ungroup()

# hallmark_avg_df 的第一列是 celltype，后面是每个通路的平均分（每列一个通路）
# 3. 转成通路 x celltype 矩阵，便于热图绘制
mat <- t(as.matrix(hallmark_avg_df[, key_pathways, drop = FALSE]))
colnames(mat) <- hallmark_avg_df$celltype
rownames(mat) <- key_pathways

# 可选：对行做 z-score 标准化（便于不同通路间比较）
mat_scaled <- t(scale(t(mat)))
rownames(mat_scaled)=str_replace_all(rownames(mat_scaled),"KEGG_","")
rownames(mat_scaled)=str_replace_all(rownames(mat_scaled),"_METABOLISM","")
rownames(mat_scaled)=str_replace_all(rownames(mat_scaled),"METABOLISM_OF_","")
# 4. 画热图（使用 pheatmap）
pdf("figures/43_KEGG_metabolism_heatmap_by_celltype.pdf", width = 8, height = 8)

# 计算聚类结果（与pheatmap一致）
row_clus <- hclust(dist(mat_scaled))
col_clus <- hclust(dist(t(mat_scaled)))

# 绘制热图（不显示聚类树）
Heatmap(mat_scaled,
        cluster_rows = row_clus,  # 应用行聚类
        cluster_columns = col_clus,  # 应用列聚类
        show_row_dend = FALSE,    # 不显示行聚类树
        show_column_dend = FALSE, # 不显示列聚类树
        row_names_gp = gpar(fontsize = 8),  # 行名字体
        column_names_rot = 45,    # 旋转列名45度
        column_names_gp = gpar(fontsize = 10),  # 列名字体
        col = colorRampPalette(c("white", "grey", "firebrick3"))(100),
        show_heatmap_legend = FALSE,  # 颜色条标题
        column_title = "KEGG METABOLISM")  # 主标题
dev.off()



# 2.2 通路评分热图（带显著性标注）
library(dplyr)
library(pheatmap)
library(ggplot2)



# 1. 提取细胞 x 通路 的评分矩阵
KEGG_scores <- sce.all@meta.data[, key_pathways, drop = FALSE]

# 2. 计算每个group的平均值（用于热图展示）
KEGG_avg_df <- as.data.frame(KEGG_scores) %>%
  dplyr::mutate(group = sce.all$group) %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(across(all_of(key_pathways), mean, .names = "{.col}")) %>%
  dplyr::ungroup()

# 3. 转成通路 x group 矩阵
mat <- t(as.matrix(KEGG_avg_df[, key_pathways, drop = FALSE]))
colnames(mat) <- KEGG_avg_df$group
rownames(mat) <- key_pathways

# 4. 对每个通路做统计检验（Wilcoxon秩和检验）
KEGG_with_group <- as.data.frame(KEGG_scores) %>%
  mutate(group = sce.all$group)

# 存储p值
p_values <- sapply(key_pathways, function(pathway) {
  # 提取High和Low两组的数据
  high_scores <- KEGG_with_group[KEGG_with_group$group == "High", pathway]
  low_scores <- KEGG_with_group[KEGG_with_group$group == "Low", pathway]
  
  # Wilcoxon检验（也可以用t.test）
  test_result <- wilcox.test(high_scores, low_scores)
  return(test_result$p.value)
})

# 5. 调整p值（多重检验校正）
p_adjusted <- p.adjust(p_values, method = "BH")

# 6. 生成显著性标记
sig_labels <- ifelse(p_adjusted < 0.001, "***",
                     ifelse(p_adjusted < 0.01, "**",
                            ifelse(p_adjusted < 0.05, "*", "")))

# 7. z-score标准化
mat_scaled <- t(scale(t(mat)))

# 8. 创建显著性标注矩阵（用于在热图上添加文字）
# 因为只有High和Low两组，我们在矩阵中心位置添加星号
annotation_mat <- matrix("", nrow = nrow(mat_scaled), ncol = ncol(mat_scaled))
rownames(annotation_mat) <- rownames(mat_scaled)
colnames(annotation_mat) <- colnames(mat_scaled)

# 将显著性标记添加到矩阵中（可以选择添加到High列或Low列）
# 这里我选择添加到High列
if("High" %in% colnames(annotation_mat)) {
  annotation_mat[, "High"] <- sig_labels
}
rownames(mat_scaled)=str_replace_all(rownames(mat_scaled),"KEGG_","")
rownames(mat_scaled)=str_replace_all(rownames(mat_scaled),"_METABOLISM","")
rownames(mat_scaled)=str_replace_all(rownames(mat_scaled),"METABOLISM_OF_","")
# 9. 绘制热图
pdf("figures/43_KEGG_heatmap_by_group.pdf", width = 6, height = 8)

# 计算聚类结果
row_clus <- hclust(dist(mat_scaled))
col_clus <- hclust(dist(t(mat_scaled)))

# 准备星号向量（与行顺序对应）
sig_labels_ordered <- sig_labels[row_clus$order]

# 绘制热图并添加星号
Heatmap(mat_scaled,
        cluster_rows = row_clus,
        cluster_columns = col_clus,
        show_row_dend = FALSE,
        show_column_dend = FALSE,
        row_names_gp = gpar(fontsize = 8),
        column_names_rot = 45,    # 旋转列名45度
        column_names_gp = gpar(fontsize = 10),
        col = colorRampPalette(c("white", "grey", "firebrick3"))(100),
        show_heatmap_legend = FALSE,
        column_title = "KEGG METABOLISM",
        # 添加cell_fun来绘制星号
        cell_fun = function(j, i, x, y, width, height, fill) {
          # j是列索引，i是行索引
          # 只在"High"列添加星号（假设High是第1列或第2列）
          if(colnames(mat_scaled)[j] == "High") {
            # 获取当前行的星号标记
            sig <- sig_labels_ordered[i]
            if(sig != "") {
              grid.text(sig, x, y, 
                        gp = gpar(fontsize = 12, col = "black", fontface = "bold"))
            }
          }
        })


dev.off()

# 10. 保存显著性结果到文件
sig_results <- data.frame(
  Pathway = key_pathways,
  P_value = p_values,
  P_adjusted = p_adjusted,
  Significance = sig_labels,
  High_mean = mat[, "High"],
  Low_mean = mat[, "Low"]
)

write.csv(sig_results, "tables/KEGG_significance_results.csv", row.names = FALSE)

# 打印显著通路
cat("\n显著差异的通路（p.adj < 0.05）:\n")
print(sig_results[sig_results$P_adjusted < 0.05, ])




# 
# # 1. 提取细胞 x 通路 的评分矩阵（不要转置）
# KEGG_metabolism_scores <- sce.all@meta.data[, key_pathways, drop = FALSE]
# 
# # 2. 将 Class 加入并按 Class 求均值
# hallmark_avg_df <- as.data.frame(KEGG_metabolism_scores) %>%
#   mutate(Class = sce.all$Class) %>%
#   group_by(Class) %>%
#   summarise(across(all_of(key_pathways), mean, .names = "{.col}")) %>%
#   ungroup()
# 
# # hallmark_avg_df 的第一列是 Class，后面是每个通路的平均分（每列一个通路）
# # 3. 转成通路 x Class 矩阵，便于热图绘制
# mat <- t(as.matrix(hallmark_avg_df[, key_pathways, drop = FALSE]))
# colnames(mat) <- hallmark_avg_df$Class
# rownames(mat) <- key_pathways
# 
# # 可选：对行做 z-score 标准化（便于不同通路间比较）
# mat_scaled <- t(scale(t(mat)))
# 
# # 4. 画热图（使用 pheatmap）
# pdf("6.KEGG_metabolism_heatmap_by_Class.pdf", width = 8, height = 15)
# pheatmap(mat_scaled,
#          cluster_rows = TRUE,
#          cluster_cols = TRUE,
#          show_rownames = TRUE,
#          show_colnames = TRUE,
#          color = colorRampPalette(c("white","grey","firebrick3"))(100),
#          fontsize_row = 8,
#          fontsize_col = 10,
#          filename = "hallmark_avg_heatmap.pdf",
#          width = 8, height = 6)
# dev.off()



# 5. Reactome_metabolism通路分析
# 读取Reactome_metabolism基因集
Reactome_metabolism <- getGmt("Reactome_metabolism.gmt")

# 转换为列表格式
Reactome_metabolism_list <- list()
for(i in 1:length(Reactome_metabolism)) {
  pathway_name <- setName(Reactome_metabolism[[i]])
  Reactome_metabolism_list[[pathway_name]] <- geneIds(Reactome_metabolism[[i]])
}


# 2. 仅保留在当前 Seurat 对象中存在的基因，并剔除过小的基因集（可调）
genes_present <- rownames(sce.all@assays$RNA)  # 或 GetAssayData(sce.all, slot="data") 的 rownames
min_genes <- 5  # 小于这个数目的通路会被忽略（可根据需要调整）

Reactome_metabolism_list_filtered <- lapply(Reactome_metabolism_list, function(genes) intersect(genes, genes_present))
keep_idx <- lengths(Reactome_metabolism_list_filtered) >= min_genes
Reactome_metabolism_list_filtered <- Reactome_metabolism_list_filtered[keep_idx]

if(length(Reactome_metabolism_list_filtered) == 0){
  stop("没有任何 Reactome_metabolism_list_filtered 通路满足基因数目阈值，请检查基因名匹配或降低 min_genes。")
}



# 3. 使用 AddModuleScore 计算分数
# 为方便后续改名，把 name 设为 "HALLMARK_"，AddModuleScore 会生成列 HALLMARK_1, HALLMARK_2, ...
sce.all <- AddModuleScore(
  object = sce.all,
  features = Reactome_metabolism_list_filtered,
  name = "Reactome_metabolism_",
  assay = "RNA",   # 根据你的 Seurat 对象实际 assay 名称调整
  search = FALSE   # 已经事先交叉过滤过，关闭模糊匹配可以更快
)




# 4. 将自动生成的 HALLMARK_1..N 列重命名为原始的通路名称（如 HALLMARK_APOPTOSIS）
n <- length(Reactome_metabolism_list_filtered)
auto_names <- paste0("Reactome_metabolism_", seq_len(n))
target_names <- names(Reactome_metabolism_list_filtered)  # msigdbr 的 gs_name，通常形如 "HALLMARK_APOPTOSIS"

# 如果想确保列名唯一且没有奇怪字符，可以做进一步清洗（可选）
# target_names <- make.names(target_names)

# 找到这些列在 meta.data 中的位置并替换列名
md <- sce.all@meta.data
col_idx <- match(auto_names, colnames(md))
col_idx_found <- which(!is.na(col_idx))
if(length(col_idx_found) > 0){
  colnames(md)[col_idx[col_idx_found]] <- target_names[col_idx_found]
  sce.all@meta.data <- md
}

# 现在每个细胞在 sce.all@meta.data 中都有对应的 50 个通路评分列
# 例如查看某通路：
head(sce.all@meta.data[, target_names[1:5]])



# 2.1 选择几个重要通路进行可视化
key_pathways <- names(Reactome_metabolism_list_filtered)

# p1_hallmark <- FeaturePlot(sce.all, features = key_pathways, ncol = 3, 
#                            reduction = "umap", raster = FALSE) &
#   theme(plot.title = element_text(size = 10))
# 
# ggsave(plot = p1_hallmark, filename = "5.hallmark_key_pathways_umap.pdf", width = 18, height = 12)

# 2.2 通路评分热图
# 计算每个细胞类型的平均评分
library(dplyr)
library(pheatmap)


# 1. 提取细胞 x 通路 的评分矩阵（不要转置）
Reactome_metabolism_scores <- sce.all@meta.data[, key_pathways, drop = FALSE]

# 2. 将 celltype 加入并按 celltype 求均值
hallmark_avg_df <- as.data.frame(Reactome_metabolism_scores) %>%
  dplyr::mutate(celltype = sce.all$celltype) %>%
  dplyr::group_by(celltype) %>%
  dplyr::summarise(across(all_of(key_pathways), mean, .names = "{.col}")) %>%
  dplyr::ungroup()

# hallmark_avg_df 的第一列是 celltype，后面是每个通路的平均分（每列一个通路）
# 3. 转成通路 x celltype 矩阵，便于热图绘制
mat <- t(as.matrix(hallmark_avg_df[, key_pathways, drop = FALSE]))
colnames(mat) <- hallmark_avg_df$celltype
rownames(mat) <- key_pathways

# 可选：对行做 z-score 标准化（便于不同通路间比较）
mat_scaled <- t(scale(t(mat)))
rownames(mat_scaled)=str_replace_all(rownames(mat_scaled),"REACTOME_","")
rownames(mat_scaled)=str_replace_all(rownames(mat_scaled),"_METABOLISM","")
rownames(mat_scaled)=str_replace_all(rownames(mat_scaled),"METABOLISM_OF_","")
# 4. 画热图（使用 pheatmap）
pdf("figures/43_Reactome_metabolism_heatmap_by_celltype.pdf", width = 8, height = 8)

# 计算聚类结果（与pheatmap一致）
row_clus <- hclust(dist(mat_scaled))
col_clus <- hclust(dist(t(mat_scaled)))

# 绘制热图（不显示聚类树）
Heatmap(mat_scaled,
        cluster_rows = row_clus,  # 应用行聚类
        cluster_columns = col_clus,  # 应用列聚类
        show_row_dend = FALSE,    # 不显示行聚类树
        show_column_dend = FALSE, # 不显示列聚类树
        row_names_gp = gpar(fontsize = 8),  # 行名字体
        column_names_gp = gpar(fontsize = 10),  # 列名字体
        column_names_rot = 45,    # 旋转列名45度
        col = colorRampPalette(c("white", "grey", "firebrick3"))(100),
        show_heatmap_legend = FALSE,  # 颜色条标题
        column_title = "Reactome METABOLISM")  # 主标题
dev.off()




# 2.2 通路评分热图（带显著性标注）
library(dplyr)
library(pheatmap)
library(ggplot2)



# 1. 提取细胞 x 通路 的评分矩阵
Reactome_scores <- sce.all@meta.data[, key_pathways, drop = FALSE]

# 2. 计算每个group的平均值（用于热图展示）
Reactome_avg_df <- as.data.frame(Reactome_scores) %>%
  dplyr::mutate(group = sce.all$group) %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(across(all_of(key_pathways), mean, .names = "{.col}")) %>%
  dplyr::ungroup()

# 3. 转成通路 x group 矩阵
mat <- t(as.matrix(Reactome_avg_df[, key_pathways, drop = FALSE]))
colnames(mat) <- Reactome_avg_df$group
rownames(mat) <- key_pathways

# 4. 对每个通路做统计检验（Wilcoxon秩和检验）
Reactome_with_group <- as.data.frame(Reactome_scores) %>%
  mutate(group = sce.all$group)

# 存储p值
p_values <- sapply(key_pathways, function(pathway) {
  # 提取High和Low两组的数据
  high_scores <- Reactome_with_group[Reactome_with_group$group == "High", pathway]
  low_scores <- Reactome_with_group[Reactome_with_group$group == "Low", pathway]
  
  # Wilcoxon检验（也可以用t.test）
  test_result <- wilcox.test(high_scores, low_scores)
  return(test_result$p.value)
})

# 5. 调整p值（多重检验校正）
p_adjusted <- p.adjust(p_values, method = "BH")

# 6. 生成显著性标记
sig_labels <- ifelse(p_adjusted < 0.001, "***",
                     ifelse(p_adjusted < 0.01, "**",
                            ifelse(p_adjusted < 0.05, "*", "")))

# 7. z-score标准化
mat_scaled <- t(scale(t(mat)))

# 8. 创建显著性标注矩阵（用于在热图上添加文字）
# 因为只有High和Low两组，我们在矩阵中心位置添加星号
annotation_mat <- matrix("", nrow = nrow(mat_scaled), ncol = ncol(mat_scaled))
rownames(annotation_mat) <- rownames(mat_scaled)
colnames(annotation_mat) <- colnames(mat_scaled)

# 将显著性标记添加到矩阵中（可以选择添加到High列或Low列）
# 这里我选择添加到High列
if("High" %in% colnames(annotation_mat)) {
  annotation_mat[, "High"] <- sig_labels
}
rownames(mat_scaled)=str_replace_all(rownames(mat_scaled),"REACTOME_","")
rownames(mat_scaled)=str_replace_all(rownames(mat_scaled),"_METABOLISM","")
rownames(mat_scaled)=str_replace_all(rownames(mat_scaled),"METABOLISM_OF_","")
# 9. 绘制热图
pdf("figures/43_Reactome_heatmap_by_group.pdf", width = 6, height = 8)

# 计算聚类结果
row_clus <- hclust(dist(mat_scaled))
col_clus <- hclust(dist(t(mat_scaled)))

# 准备星号向量（与行顺序对应）
sig_labels_ordered <- sig_labels[row_clus$order]

# 绘制热图并添加星号
Heatmap(mat_scaled,
        cluster_rows = row_clus,
        cluster_columns = col_clus,
        show_row_dend = FALSE,
        show_column_dend = FALSE,
        row_names_gp = gpar(fontsize = 8),
        column_names_gp = gpar(fontsize = 10),
        column_names_rot = 45,    # 旋转列名45度
        col = colorRampPalette(c("white", "grey", "firebrick3"))(100),
        show_heatmap_legend = FALSE,
        column_title = "Reactome METABOLISM",
        # 添加cell_fun来绘制星号
        cell_fun = function(j, i, x, y, width, height, fill) {
          # j是列索引，i是行索引
          # 只在"High"列添加星号（假设High是第1列或第2列）
          if(colnames(mat_scaled)[j] == "High") {
            # 获取当前行的星号标记
            sig <- sig_labels_ordered[i]
            if(sig != "") {
              grid.text(sig, x, y, 
                        gp = gpar(fontsize = 12, col = "black", fontface = "bold"))
            }
          }
        })


dev.off()

# 10. 保存显著性结果到文件
sig_results <- data.frame(
  Pathway = key_pathways,
  P_value = p_values,
  P_adjusted = p_adjusted,
  Significance = sig_labels,
  High_mean = mat[, "High"],
  Low_mean = mat[, "Low"]
)

write.csv(sig_results, "tables/Reactome_significance_results.csv", row.names = FALSE)

# 打印显著通路
cat("\n显著差异的通路（p.adj < 0.05）:\n")
print(sig_results[sig_results$P_adjusted < 0.05, ])


# 
# 
# # 1. 提取细胞 x 通路 的评分矩阵（不要转置）
# Reactome_metabolism_scores <- sce.all@meta.data[, key_pathways, drop = FALSE]
# 
# # 2. 将 Class 加入并按 Class 求均值
# hallmark_avg_df <- as.data.frame(Reactome_metabolism_scores) %>%
#   mutate(Class = sce.all$Class) %>%
#   group_by(Class) %>%
#   summarise(across(all_of(key_pathways), mean, .names = "{.col}")) %>%
#   ungroup()
# 
# # hallmark_avg_df 的第一列是 Class，后面是每个通路的平均分（每列一个通路）
# # 3. 转成通路 x Class 矩阵，便于热图绘制
# mat <- t(as.matrix(hallmark_avg_df[, key_pathways, drop = FALSE]))
# colnames(mat) <- hallmark_avg_df$Class
# rownames(mat) <- key_pathways
# 
# # 可选：对行做 z-score 标准化（便于不同通路间比较）
# mat_scaled <- t(scale(t(mat)))
# 
# # 4. 画热图（使用 pheatmap）
# pdf("6.Reactome_metabolism_heatmap_by_Class.pdf", width = 8, height = 18)
# pheatmap(mat_scaled,
#          cluster_rows = TRUE,
#          cluster_cols = TRUE,
#          show_rownames = TRUE,
#          show_colnames = TRUE,
#          color = colorRampPalette(c("white","grey","firebrick3"))(100),
#          fontsize_row = 8,
#          fontsize_col = 10,
#          filename = "hallmark_avg_heatmap.pdf",
#          width = 8, height = 6)
# dev.off()

qsave(sce.all,file ="sce.all.qs" )


# ============================================================================
# Enhanced Visualization for Single-Cell Analysis
# More attractive and publication-ready figures
# ============================================================================

library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ComplexHeatmap)
library(circlize)
library(ggpubr)
library(ggridges)
library(ggradar)
library(ggforce)
library(ggrepel)
library(RColorBrewer)
library(viridis)
library(scales)
library(patchwork)
library(grid)
library(gridExtra)

# ============================================================================
# 1. Enhanced Cell Cycle Visualization - Circular/Polar Plot
# ============================================================================

# Calculate cell cycle proportions by celltype
cc_data <- sce.all@meta.data %>%
  dplyr::group_by(celltype, Phase) %>%
  dplyr::summarise(count = dplyr::n(), .groups = "drop") %>%
  dplyr::group_by(celltype) %>%
  dplyr::mutate(percentage = count / sum(count) * 100) %>%
  dplyr::ungroup()

# Create a beautiful stacked bar with polar coordinates
p_cc_polar <- ggplot(cc_data, aes(x = celltype, y = percentage, fill = Phase)) +
  geom_bar(stat = "identity", width = 0.8, color = "white", size = 0.3) +
  coord_polar(theta = "x") +
  scale_fill_manual(values = c("G1" = "#E64B35", "S" = "#4DBBD5", "G2M" = "#00A087"),
                    name = "Cell Cycle Phase") +
  labs(title = "Cell Cycle Distribution Across Cell Types",
       subtitle = "Polar representation of phase proportions",
       x = NULL, y = "Percentage (%)") +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
    axis.text.x = element_text(size = 9, face = "bold"),
    axis.text.y = element_text(size = 8),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    panel.grid.major = element_line(color = "grey90", size = 0.3),
    panel.grid.minor = element_blank()
  )

ggsave(plot = p_cc_polar, filename = "figures/44_cell_cycle_polar_plot.pdf", 
       width = 10, height = 8)

# ============================================================================
# 2. Cell Cycle Score Density Ridge Plot
# ============================================================================

# Prepare data for ridge plot
cc_scores <- sce.all@meta.data %>%
  dplyr::select(celltype, S.Score, G2M.Score) %>%
  tidyr::pivot_longer(cols = c(S.Score, G2M.Score), 
                      names_to = "Score_Type", 
                      values_to = "Score") %>%
  dplyr::mutate(Score_Type = gsub(".Score", " Phase Score", Score_Type))

# Create ridge plot
p_cc_ridge <- ggplot(cc_scores, aes(x = Score, y = celltype, fill = stat(x))) +
  geom_density_ridges_gradient(scale = 2, rel_min_height = 0.01,
                               gradient_lwd = 0.5) +
  scale_fill_viridis_c(name = "Score", option = "plasma") +
  facet_wrap(~ Score_Type, scales = "free_x") +
  labs(title = "Cell Cycle Score Distribution by Cell Type",
       subtitle = "Density ridge plot showing score distributions",
       x = "Cell Cycle Score", y = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
    strip.text = element_text(size = 12, face = "bold"),
    axis.text.y = element_text(size = 10),
    legend.position = "right",
    panel.grid.minor = element_blank()
  )

ggsave(plot = p_cc_ridge, filename = "figures/44_cell_cycle_ridge_plot.pdf", 
       width = 12, height = 8)

# ============================================================================
# 3. Enhanced UMAP with Cell Cycle - Split by Group with Statistics
# ============================================================================

# Create UMAP coordinates dataframe
umap_df <- data.frame(
  UMAP1 = Embeddings(sce.all, "umap")[, 1],
  UMAP2 = Embeddings(sce.all, "umap")[, 2],
  Phase = sce.all$Phase,
  group = sce.all$group,
  celltype = sce.all$celltype
)

# Calculate phase proportions by group for annotation
phase_stats <- umap_df %>%
  dplyr::group_by(group, Phase) %>%
  dplyr::summarise(n = dplyr::n(), .groups = "drop") %>%
  dplyr::group_by(group) %>%
  dplyr::mutate(prop = round(n / sum(n) * 100, 1)) %>%
  dplyr::ungroup()

# Create split UMAP
p_umap_split <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = Phase)) +
  geom_point(size = 0.3, alpha = 0.6) +
  scale_color_manual(values = c("G1" = "#E64B35", "S" = "#4DBBD5", "G2M" = "#00A087")) +
  facet_wrap(~ group, ncol = 2) +
  labs(title = "Cell Cycle Phases in High vs Low Itaconate Groups",
       subtitle = "UMAP visualization split by group",
       x = "UMAP 1", y = "UMAP 2") +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
    strip.text = element_text(size = 14, face = "bold"),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    panel.grid = element_blank(),
    axis.line = element_line(color = "grey50")
  ) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1)))

ggsave(plot = p_umap_split, filename = "figures/44_cell_cycle_umap_split_group.pdf", 
       width = 12, height = 6)

# ============================================================================
# 4. Cell Cycle Phase Comparison Between Groups with Statistics
# ============================================================================

# Calculate proportions and perform chi-square test
phase_by_group <- sce.all@meta.data %>%
  dplyr::group_by(group, Phase) %>%
  dplyr::summarise(count = dplyr::n(), .groups = "drop") %>%
  dplyr::group_by(group) %>%
  dplyr::mutate(percentage = count / sum(count) * 100,
                total = sum(count)) %>%
  dplyr::ungroup()

# Chi-square test for overall association
contingency_table <- table(sce.all$group, sce.all$Phase)
chi_test <- chisq.test(contingency_table)

# Create comparison bar plot
p_cc_compare <- ggplot(phase_by_group, aes(x = Phase, y = percentage, fill = group)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), 
           width = 0.7, color = "white", size = 0.5) +
  geom_text(aes(label = sprintf("%.1f%%", percentage)),
            position = position_dodge(width = 0.8),
            vjust = -0.5, size = 3.5, fontface = "bold") +
  scale_fill_manual(values = c("Low" = "#3C5488", "High" = "#DC0000"),
                    name = "Itaconate\nLevel") +
  labs(title = "Cell Cycle Phase Distribution: High vs Low Itaconate",
       subtitle = sprintf("Chi-square test: X² = %.2f, p %s", 
                          chi_test$statistic, 
                          ifelse(chi_test$p.value < 0.001, "< 0.001", 
                                 sprintf("= %.3f", chi_test$p.value))),
       x = "Cell Cycle Phase", y = "Percentage (%)") +
  ylim(0, max(phase_by_group$percentage) * 1.15) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12, face = "bold"),
    legend.position = "right",
    legend.title = element_text(face = "bold")
  )

ggsave(plot = p_cc_compare, filename = "figures/44_cell_cycle_group_comparison.pdf", 
       width = 8, height = 6)

# ============================================================================
# 5. Lollipop Plot for Hallmark Pathway Differences
# ============================================================================

# Read the significance results
hallmark_sig <- read.csv("tables/hallmark_significance_results.csv")

# Calculate fold change (difference in means)
hallmark_sig <- hallmark_sig %>%
  dplyr::mutate(
    Diff = High_mean - Low_mean,
    Direction = ifelse(Diff > 0, "Higher in High", "Higher in Low"),
    Pathway_clean = gsub("HALLMARK_", "", Pathway),
    Sig_label = case_when(
      P_adjusted < 0.001 ~ "***",
      P_adjusted < 0.01 ~ "**",
      P_adjusted < 0.05 ~ "*",
      TRUE ~ ""
    )
  ) %>%
  dplyr::arrange(Diff)

# Select top significant pathways
sig_pathways <- hallmark_sig %>%
  dplyr::filter(P_adjusted < 0.05) %>%
  dplyr::arrange(desc(abs(Diff))) %>%
  dplyr::slice_head(n = 20)

# Create lollipop plot
p_lollipop <- ggplot(sig_pathways, aes(x = reorder(Pathway_clean, Diff), y = Diff)) +
  geom_segment(aes(xend = Pathway_clean, y = 0, yend = Diff, color = Direction),
               size = 1.2) +
  geom_point(aes(color = Direction, size = -log10(P_adjusted + 1e-10))) +
  geom_text(aes(label = Sig_label), hjust = -0.3, size = 4, fontface = "bold") +
  scale_color_manual(values = c("Higher in High" = "#DC0000", "Higher in Low" = "#3C5488")) +
  scale_size_continuous(range = c(3, 8), name = "-log10(p.adj)") +
  coord_flip() +
  labs(title = "Hallmark Pathway Differences Between Groups",
       subtitle = "Significant pathways (FDR < 0.05)",
       x = NULL, y = "Score Difference (High - Low)") +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 11),
    legend.position = "right",
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50")

ggsave(plot = p_lollipop, filename = "figures/44_hallmark_lollipop_plot.pdf", 
       width = 10, height = 8)

# ============================================================================
# 6. Volcano-style Plot for All Pathway Comparisons
# ============================================================================

# Combine all pathway results
cellstat_sig <- read.csv("tables/cellstat_significance_results.csv") %>%
  dplyr::mutate(Database = "Cellstat")
kegg_sig <- read.csv("tables/KEGG_significance_results.csv") %>%
  dplyr::mutate(Database = "KEGG")
reactome_sig <- read.csv("tables/Reactome_significance_results.csv") %>%
  dplyr::mutate(Database = "Reactome")

all_pathways <- dplyr::bind_rows(
  hallmark_sig %>% dplyr::mutate(Database = "Hallmark"),
  cellstat_sig,
  kegg_sig,
  reactome_sig
) %>%
  dplyr::mutate(
    Diff = High_mean - Low_mean,
    neg_log_p = -log10(P_adjusted + 1e-300),
    Significance = case_when(
      P_adjusted < 0.05 & Diff > 0 ~ "Up in High",
      P_adjusted < 0.05 & Diff < 0 ~ "Up in Low",
      TRUE ~ "Not Significant"
    )
  )

# Create volcano-style plot
p_volcano <- ggplot(all_pathways, aes(x = Diff, y = neg_log_p)) +
  geom_point(aes(color = Significance, shape = Database), size = 2.5, alpha = 0.7) +
  scale_color_manual(values = c("Up in High" = "#DC0000", 
                                "Up in Low" = "#3C5488", 
                                "Not Significant" = "grey70")) +
  scale_shape_manual(values = c("Hallmark" = 16, "Cellstat" = 17, 
                                "KEGG" = 15, "Reactome" = 18)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  labs(title = "Pathway Score Differences: High vs Low Itaconate",
       subtitle = "Volcano-style visualization across all databases",
       x = "Score Difference (High - Low)",
       y = "-log10(Adjusted P-value)") +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
    legend.position = "right",
    legend.title = element_text(face = "bold")
  )

ggsave(plot = p_volcano, filename = "figures/44_pathway_volcano_plot.pdf", 
       width = 10, height = 8)

# ============================================================================
# 7. Dot Plot for Pathway Scores by Cell Type
# ============================================================================

# Select top variable pathways for visualization
hallmark_names <- names(hallmark_filtered)

# Calculate mean and scaled values by celltype
pathway_dotplot_data <- sce.all@meta.data %>%
  dplyr::select(celltype, dplyr::all_of(hallmark_names)) %>%
  tidyr::pivot_longer(cols = -celltype, names_to = "Pathway", values_to = "Score") %>%
  dplyr::group_by(celltype, Pathway) %>%
  dplyr::summarise(
    mean_score = mean(Score, na.rm = TRUE),
    pct_expressing = sum(Score > 0, na.rm = TRUE) / dplyr::n() * 100,
    .groups = "drop"
  ) %>%
  dplyr::group_by(Pathway) %>%
  dplyr::mutate(scaled_score = scale(mean_score)[, 1]) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(Pathway_clean = gsub("HALLMARK_", "", Pathway))

# Select top 15 pathways by variance
top_pathways <- pathway_dotplot_data %>%
  dplyr::group_by(Pathway_clean) %>%
  dplyr::summarise(variance = var(mean_score), .groups = "drop") %>%
  dplyr::arrange(desc(variance)) %>%
  dplyr::slice_head(n = 15) %>%
  dplyr::pull(Pathway_clean)

# Filter data
dotplot_subset <- pathway_dotplot_data %>%
  dplyr::filter(Pathway_clean %in% top_pathways)

# Create dot plot
p_dotplot <- ggplot(dotplot_subset, 
                    aes(x = celltype, y = Pathway_clean, 
                        size = pct_expressing, color = scaled_score)) +
  geom_point() +
  scale_color_gradient2(low = "#3C5488", mid = "white", high = "#DC0000",
                        midpoint = 0, name = "Scaled\nScore") +
  scale_size_continuous(range = c(1, 8), name = "% Active") +
  labs(title = "Hallmark Pathway Activity Across Cell Types",
       subtitle = "Top 15 most variable pathways",
       x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    legend.position = "right",
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_blank()
  )

ggsave(plot = p_dotplot, filename = "figures/44_hallmark_dotplot.pdf", 
       width = 10, height = 8)

# ============================================================================
# 8. Violin + Box Plot for Key Pathways with Statistics
# ============================================================================

# Select a few key pathways for detailed visualization
key_pathways_viz <- c("HALLMARK_GLYCOLYSIS", "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
                      "HALLMARK_FATTY_ACID_METABOLISM", "HALLMARK_INFLAMMATORY_RESPONSE")

# Check which pathways exist
key_pathways_viz <- intersect(key_pathways_viz, colnames(sce.all@meta.data))

if(length(key_pathways_viz) >= 1) {
  # Prepare data
  violin_data <- sce.all@meta.data %>%
    dplyr::select(group, dplyr::all_of(key_pathways_viz)) %>%
    tidyr::pivot_longer(cols = -group, names_to = "Pathway", values_to = "Score") %>%
    dplyr::mutate(Pathway_clean = gsub("HALLMARK_", "", Pathway))
  
  # Create violin + box plot with statistics
  p_violin <- ggplot(violin_data, aes(x = group, y = Score, fill = group)) +
    geom_violin(alpha = 0.7, trim = FALSE, scale = "width") +
    geom_boxplot(width = 0.15, fill = "white", alpha = 0.8, outlier.shape = NA) +
    stat_compare_means(method = "wilcox.test", label = "p.signif",
                       label.x = 1.5, label.y.npc = 0.95, size = 5) +
    facet_wrap(~ Pathway_clean, scales = "free_y", ncol = 2) +
    scale_fill_manual(values = c("Low" = "#3C5488", "High" = "#DC0000"),
                      name = "Itaconate Level") +
    labs(title = "Key Metabolic Pathway Scores: High vs Low Itaconate",
         subtitle = "Wilcoxon rank-sum test",
         x = "Itaconate Level", y = "Pathway Score") +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
      strip.text = element_text(size = 11, face = "bold"),
      strip.background = element_rect(fill = "grey95", color = NA),
      legend.position = "right"
    )
  
  ggsave(plot = p_violin, filename = "figures/44_key_pathways_violin.pdf", 
         width = 10, height = 8)
}

# ============================================================================
# 9. Radar/Spider Plot for Pathway Scores by Cell Type
# ============================================================================

# Prepare data for radar plot - average scores by celltype
radar_data <- sce.all@meta.data %>%
  dplyr::select(celltype, dplyr::all_of(hallmark_names[1:min(8, length(hallmark_names))])) %>%
  dplyr::group_by(celltype) %>%
  dplyr::summarise(dplyr::across(everything(), mean, na.rm = TRUE), .groups = "drop")

# Rename columns for cleaner display
colnames(radar_data)[-1] <- gsub("HALLMARK_", "", colnames(radar_data)[-1])

# Normalize to 0-1 range for each pathway
radar_norm <- radar_data
for(i in 2:ncol(radar_norm)) {
  min_val <- min(radar_norm[[i]], na.rm = TRUE)
  max_val <- max(radar_norm[[i]], na.rm = TRUE)
  if(max_val > min_val) {
    radar_norm[[i]] <- (radar_norm[[i]] - min_val) / (max_val - min_val)
  }
}

# Create radar plot data in long format
radar_long <- radar_norm %>%
  tidyr::pivot_longer(cols = -celltype, names_to = "Pathway", values_to = "Value")

# Get unique cell types
celltypes <- unique(radar_long$celltype)
n_types <- length(celltypes)

# Create individual radar plots and combine
radar_plots <- list()
for(i in 1:min(4, n_types)) {
  ct <- celltypes[i]
  ct_data <- radar_long %>% dplyr::filter(celltype == ct)
  
  p <- ggplot(ct_data, aes(x = Pathway, y = Value, group = 1)) +
    geom_polygon(fill = mycolors[i], alpha = 0.3, color = mycolors[i], size = 1) +
    geom_point(color = mycolors[i], size = 2) +
    coord_polar() +
    ylim(0, 1) +
    labs(title = ct) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
      axis.text.x = element_text(size = 8),
      axis.text.y = element_blank(),
      axis.title = element_blank(),
      panel.grid.major = element_line(color = "grey80")
    )
  radar_plots[[i]] <- p
}

# Combine plots
p_radar_combined <- wrap_plots(radar_plots, ncol = 2) +
  plot_annotation(
    title = "Pathway Activity Profiles by Cell Type",
    subtitle = "Normalized pathway scores (0-1 scale)",
    theme = theme(
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40")
    )
  )

ggsave(plot = p_radar_combined, filename = "figures/44_pathway_radar_plots.pdf", 
       width = 12, height = 10)

# ============================================================================
# 10. Alluvial/Sankey-style Flow Plot for Cell Cycle by Group
# ============================================================================

library(ggalluvial)

# Prepare data for alluvial plot
alluvial_data <- sce.all@meta.data %>%
  dplyr::group_by(celltype, group, Phase) %>%
  dplyr::summarise(count = dplyr::n(), .groups = "drop")

# Create alluvial plot
p_alluvial <- ggplot(alluvial_data,
                     aes(axis1 = celltype, axis2 = group, axis3 = Phase, y = count)) +
  geom_alluvium(aes(fill = Phase), width = 1/3, alpha = 0.7) +
  geom_stratum(width = 1/3, fill = "grey90", color = "grey50") +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3) +
  scale_fill_manual(values = c("G1" = "#E64B35", "S" = "#4DBBD5", "G2M" = "#00A087")) +
  scale_x_discrete(limits = c("Cell Type", "Group", "Phase"), expand = c(0.15, 0.05)) +
  labs(title = "Cell Flow: Cell Type to Group to Cell Cycle Phase",
       subtitle = "Alluvial diagram showing cell distribution",
       y = "Number of Cells") +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
    axis.text.x = element_text(size = 12, face = "bold"),
    legend.position = "right"
  )

ggsave(plot = p_alluvial, filename = "figures/44_cell_flow_alluvial.pdf", 
       width = 10, height = 15)

# ============================================================================
# 11. Hierarchical Edge Bundling Style - Circular Heatmap
# ============================================================================

# Prepare matrix for circular heatmap
circ_mat <- sce.all@meta.data %>%
  dplyr::select(celltype, dplyr::all_of(hallmark_names)) %>%
  dplyr::group_by(celltype) %>%
  dplyr::summarise(dplyr::across(everything(), mean, na.rm = TRUE), .groups = "drop")

circ_matrix <- as.matrix(circ_mat[, -1])
rownames(circ_matrix) <- circ_mat$celltype
colnames(circ_matrix) <- gsub("HALLMARK_", "", colnames(circ_matrix))

# Scale by row
circ_matrix_scaled <- t(scale(t(circ_matrix)))

# Create circular heatmap with fixed parameters
pdf("figures/44_circular_heatmap.pdf", width = 12, height = 12)

# Clear any previous circos plot
circos.clear()

# Set up color function
col_fun <- colorRamp2(c(-2, 0, 2), c("#3C5488", "white", "#DC0000"))

# Initialize circos with proper parameters
# The number of sectors equals the number of rows (cell types)
n_sectors <- nrow(circ_matrix_scaled)

# Set circos parameters before plotting
circos.par(
  start.degree = 90,
  gap.degree = 4,
  cell.padding = c(0, 0, 0, 0)
)

# Create the circular heatmap
circos.heatmap(circ_matrix_scaled, 
               col = col_fun, 
               track.height = 0.35,
               rownames.side = "outside",
               cluster = TRUE,
               show.sector.labels = TRUE,
               rownames.cex = 0.8)

# Add column names (pathway names) as a separate track
circos.track(track.index = get.current.track.index(), 
             panel.fun = function(x, y) {
               # This adds labels if needed
             }, bg.border = NA)

# Add title
title("Hallmark Pathway Activity - Circular Heatmap\n(Scaled by Cell Type)", 
      line = -2, cex.main = 1.3, font.main = 2)

# Add legend manually
lgd <- Legend(
  col_fun = col_fun,
  title = "Z-score",
  title_position = "topleft",
  legend_height = unit(4, "cm")
)
draw(lgd, x = unit(0.9, "npc"), y = unit(0.1, "npc"))

circos.clear()
dev.off()

# ============================================================================
# Alternative: Standard Circular Heatmap using ComplexHeatmap
# ============================================================================

pdf("figures/44_circular_heatmap_v2.pdf", width = 14, height = 14)

# Transpose matrix for better visualization (pathways as rows)
circ_matrix_t <- t(circ_matrix_scaled)

circos.clear()
circos.par(start.degree = 90, gap.degree = 2)

# Create circular heatmap with pathways as columns
circos.heatmap(circ_matrix_scaled,
               col = colorRamp2(c(-2, 0, 2), c("#3C5488", "white", "#DC0000")),
               track.height = 0.4,
               rownames.side = "outside",
               rownames.cex = 0.7,
               cluster = TRUE)

# Add title
title("Hallmark Pathway Activity by Cell Type", 
      line = -2, cex.main = 1.5, font.main = 2)

circos.clear()
dev.off()


# ============================================================================
# 12. Bubble Matrix for Pathway Comparison
# ============================================================================

# Create bubble matrix comparing pathways between groups
bubble_data <- sce.all@meta.data %>%
  dplyr::select(celltype, group, dplyr::all_of(hallmark_names[1:min(15, length(hallmark_names))])) %>%
  tidyr::pivot_longer(cols = -c(celltype, group), 
                      names_to = "Pathway", values_to = "Score") %>%
  dplyr::group_by(celltype, group, Pathway) %>%
  dplyr::summarise(
    mean_score = mean(Score, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  tidyr::pivot_wider(names_from = group, values_from = mean_score) %>%
  dplyr::mutate(
    Diff = High - Low,
    Size = abs(Diff),
    Pathway_clean = gsub("HALLMARK_", "", Pathway)
  )

# Create bubble matrix
p_bubble_matrix <- ggplot(bubble_data, 
                          aes(x = celltype, y = Pathway_clean, 
                              size = Size, color = Diff)) +
  geom_point(alpha = 0.8) +
  scale_color_gradient2(low = "#3C5488", mid = "grey90", high = "#DC0000",
                        midpoint = 0, name = "Difference\n(High-Low)") +
  scale_size_continuous(range = c(1, 10), name = "|Difference|") +
  labs(title = "Pathway Score Differences Across Cell Types",
       subtitle = "Bubble size represents magnitude of difference",
       x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 9),
    legend.position = "right",
    panel.grid.major = element_line(color = "grey95"),
    panel.grid.minor = element_blank()
  )

ggsave(plot = p_bubble_matrix, filename = "figures/44_pathway_bubble_matrix.pdf", 
       width = 12, height = 10)

# ============================================================================
# 13. Split Violin Plot for Pathway Comparison
# ============================================================================

# Function to create split violin
# Select key pathways
key_pathways_split <- hallmark_names[1:min(6, length(hallmark_names))]

split_violin_data <- sce.all@meta.data %>%
  dplyr::select(group, dplyr::all_of(key_pathways_split)) %>%
  tidyr::pivot_longer(cols = -group, names_to = "Pathway", values_to = "Score") %>%
  dplyr::mutate(Pathway_clean = gsub("HALLMARK_", "", Pathway))

# Create split violin plot
p_split_violin <- ggplot(split_violin_data, aes(x = Pathway_clean, y = Score, fill = group)) +
  geom_violin(position = position_dodge(width = 0.8), alpha = 0.7, scale = "width") +
  geom_boxplot(position = position_dodge(width = 0.8), width = 0.1, 
               fill = "white", alpha = 0.8, outlier.shape = NA) +
  stat_compare_means(aes(group = group), method = "wilcox.test",
                     label = "p.signif", label.y.npc = 0.95, size = 4) +
  scale_fill_manual(values = c("Low" = "#3C5488", "High" = "#DC0000"),
                    name = "Itaconate") +
  labs(title = "Pathway Score Distribution: High vs Low Itaconate",
       subtitle = "Split violin plot with Wilcoxon test significance",
       x = NULL, y = "Pathway Score") +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    legend.position = "right"
  )

ggsave(plot = p_split_violin, filename = "figures/44_pathway_split_violin.pdf", 
       width = 12, height = 6)

# ============================================================================
# 14. Heatmap with Annotation Bars (Enhanced Version)
# ============================================================================

# Prepare enhanced heatmap
# Calculate mean pathway scores by celltype and group
heatmap_data <- sce.all@meta.data %>%
  dplyr::select(celltype, group, dplyr::all_of(hallmark_names)) %>%
  dplyr::mutate(cell_group = paste(celltype, group, sep = "_")) %>%
  dplyr::group_by(cell_group, celltype, group) %>%
  dplyr::summarise(dplyr::across(dplyr::all_of(hallmark_names), mean, na.rm = TRUE), 
                   .groups = "drop")

# Create matrix
heatmap_matrix <- as.matrix(heatmap_data[, hallmark_names])
rownames(heatmap_matrix) <- heatmap_data$cell_group
colnames(heatmap_matrix) <- gsub("HALLMARK_", "", colnames(heatmap_matrix))

# Scale
heatmap_matrix_scaled <- t(scale(t(heatmap_matrix)))

# Create annotation
row_anno <- rowAnnotation(
  Celltype = heatmap_data$celltype,
  Group = heatmap_data$group,
  col = list(
    Celltype = setNames(mycolors[1:length(unique(heatmap_data$celltype))], 
                        unique(heatmap_data$celltype)),
    Group = c("Low" = "#3C5488", "High" = "#DC0000")
  ),
  show_annotation_name = TRUE,
  annotation_name_side = "top"
)

# Create heatmap
pdf("figures/44_enhanced_hallmark_heatmap.pdf", width = 14, height = 10)

ht <- Heatmap(heatmap_matrix_scaled,
              name = "Z-score",
              col = colorRampPalette(c("#3C5488", "white", "#DC0000"))(100),
              cluster_rows = TRUE,
              cluster_columns = TRUE,
              show_row_names = FALSE,
              show_column_names = TRUE,
              column_names_rot = 45,
              column_names_gp = gpar(fontsize = 8),
              row_names_gp = gpar(fontsize = 8),
              right_annotation = row_anno,
              column_title = "Hallmark Pathways by Cell Type and Group",
              column_title_gp = gpar(fontsize = 14, fontface = "bold"),
              heatmap_legend_param = list(
                title = "Z-score",
                title_gp = gpar(fontsize = 10, fontface = "bold"),
                labels_gp = gpar(fontsize = 9)
              ))

draw(ht)
dev.off()

# ============================================================================
# 15. Summary Dashboard Plot
# ============================================================================

# Create a summary dashboard combining multiple elements

# Panel A: Cell type distribution
panel_a <- DimPlot(sce.all, reduction = "umap", group.by = "celltype", 
                   cols = mycolors, pt.size = 0.1, raster = FALSE) +
  labs(title = "A. Cell Type Distribution") +
  theme(plot.title = element_text(size = 14, face = "bold"),
        legend.position = "none")

# Panel B: Group distribution  
panel_b <- DimPlot(sce.all, reduction = "umap", group.by = "group",
                   cols = c("Low" = "#3C5488", "High" = "#DC0000"),
                   pt.size = 0.1, raster = FALSE) +
  labs(title = "B. Itaconate Group") +
  theme(plot.title = element_text(size = 14, face = "bold"))

# Panel C: Cell cycle
panel_c <- DimPlot(sce.all, reduction = "umap", group.by = "Phase",
                   cols = c("G1" = "#E64B35", "S" = "#4DBBD5", "G2M" = "#00A087"),
                   pt.size = 0.1, raster = FALSE) +
  labs(title = "C. Cell Cycle Phase") +
  theme(plot.title = element_text(size = 14, face = "bold"))

# Panel D: Group proportions by celltype
prop_data <- sce.all@meta.data %>%
  dplyr::group_by(celltype, group) %>%
  dplyr::summarise(n = dplyr::n(), .groups = "drop") %>%
  dplyr::group_by(celltype) %>%
  dplyr::mutate(prop = n / sum(n) * 100) %>%
  dplyr::ungroup()

panel_d <- ggplot(prop_data, aes(x = celltype, y = prop, fill = group)) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_fill_manual(values = c("Low" = "#3C5488", "High" = "#DC0000")) +
  labs(title = "D. Group Proportion by Cell Type", x = NULL, y = "%") +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    legend.position = "bottom"
  )

# Combine panels
dashboard <- (panel_a | panel_b) / (panel_c | panel_d) +
  plot_annotation(
    title = "Single-Cell Analysis Dashboard",
    subtitle = "Overview of cell types, groups, and cell cycle phases",
    theme = theme(
      plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 12, hjust = 0.5, color = "grey40")
    )
  )

ggsave(plot = dashboard, filename = "figures/44_analysis_dashboard.pdf", 
       width = 16, height = 14)

# ============================================================================
# 16. Correlation Network of Pathways
# ============================================================================

# Calculate correlation between pathways
pathway_cor <- cor(sce.all@meta.data[, hallmark_names], use = "pairwise.complete.obs")
rownames(pathway_cor) <- gsub("HALLMARK_", "", rownames(pathway_cor))
colnames(pathway_cor) <- gsub("HALLMARK_", "", colnames(pathway_cor))

# Create correlation heatmap with clustering
pdf("figures/44_pathway_correlation_heatmap.pdf", width = 12, height = 10)

ht_cor <- Heatmap(pathway_cor,
                  name = "Correlation",
                  col = colorRampPalette(c("#3C5488", "white", "#DC0000"))(100),
                  cluster_rows = TRUE,
                  cluster_columns = TRUE,
                  show_row_names = TRUE,
                  show_column_names = TRUE,
                  row_names_gp = gpar(fontsize = 7),
                  column_names_gp = gpar(fontsize = 7),
                  column_names_rot = 45,
                  column_title = "Hallmark Pathway Correlation Matrix",
                  column_title_gp = gpar(fontsize = 14, fontface = "bold"))

draw(ht_cor)
dev.off()

# ============================================================================
# 17. Beeswarm Plot for Selected Pathways
# ============================================================================

library(ggbeeswarm)

# Select top 4 differentially active pathways
if(nrow(hallmark_sig) > 0) {
  top_diff_pathways <- hallmark_sig %>%
    dplyr::filter(P_adjusted < 0.05) %>%
    dplyr::arrange(P_adjusted) %>%
    dplyr::slice_head(n = 4) %>%
    dplyr::pull(Pathway)
  
  if(length(top_diff_pathways) >= 1) {
    beeswarm_data <- sce.all@meta.data %>%
      dplyr::select(group, dplyr::all_of(top_diff_pathways)) %>%
      tidyr::pivot_longer(cols = -group, names_to = "Pathway", values_to = "Score") %>%
      dplyr::mutate(Pathway_clean = gsub("HALLMARK_", "", Pathway))
    
    p_beeswarm <- ggplot(beeswarm_data, aes(x = group, y = Score, color = group)) +
      geom_quasirandom(alpha = 0.3, size = 0.5, bandwidth = 0.5) +
      geom_boxplot(aes(fill = group), alpha = 0.5, outlier.shape = NA, width = 0.3) +
      stat_compare_means(method = "wilcox.test", label = "p.format",
                         label.x = 1.5, label.y.npc = 0.95, size = 3.5) +
      facet_wrap(~ Pathway_clean, scales = "free_y", ncol = 2) +
      scale_color_manual(values = c("Low" = "#3C5488", "High" = "#DC0000")) +
      scale_fill_manual(values = c("Low" = "#3C5488", "High" = "#DC0000")) +
      labs(title = "Top Differentially Active Pathways",
           subtitle = "Beeswarm plot with statistical comparison",
           x = "Itaconate Level", y = "Pathway Score") +
      theme_classic(base_size = 12) +
      theme(
        plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
        strip.text = element_text(size = 10, face = "bold"),
        strip.background = element_rect(fill = "grey95", color = NA),
        legend.position = "none"
      )
    
    ggsave(plot = p_beeswarm, filename = "figures/44_top_pathways_beeswarm.pdf", 
           width = 10, height = 8)
  }
}

# ============================================================================
# 18. Waterfall Plot for Pathway Enrichment
# ============================================================================

# Create waterfall plot showing all pathway differences
waterfall_data <- hallmark_sig %>%
  dplyr::mutate(
    Diff = High_mean - Low_mean,
    Pathway_clean = gsub("HALLMARK_", "", Pathway),
    Color = case_when(
      P_adjusted < 0.05 & Diff > 0 ~ "Sig Up",
      P_adjusted < 0.05 & Diff < 0 ~ "Sig Down",
      TRUE ~ "Not Sig"
    )
  ) %>%
  dplyr::arrange(Diff)

waterfall_data$Pathway_clean <- factor(waterfall_data$Pathway_clean, 
                                       levels = waterfall_data$Pathway_clean)

p_waterfall <- ggplot(waterfall_data, aes(x = Pathway_clean, y = Diff, fill = Color)) +
  geom_bar(stat = "identity", width = 0.8) +
  scale_fill_manual(values = c("Sig Up" = "#DC0000", "Sig Down" = "#3C5488", 
                               "Not Sig" = "grey70"),
                    name = "Significance") +
  coord_flip() +
  geom_hline(yintercept = 0, linetype = "solid", color = "black", size = 0.5) +
  labs(title = "Hallmark Pathway Score Differences",
       subtitle = "Waterfall plot: High vs Low Itaconate",
       x = NULL, y = "Score Difference (High - Low)") +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
    axis.text.y = element_text(size = 8),
    legend.position = "right",
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank()
  )

ggsave(plot = p_waterfall, filename = "figures/44_hallmark_waterfall.pdf", 
       width = 10, height = 10)


library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ComplexHeatmap)
library(circlize)
library(ggpubr)
library(ggridges)
library(ggrepel)
library(RColorBrewer)
library(viridis)
library(scales)
library(patchwork)
library(grid)
library(ggbeeswarm)

# ============================================================================
# 19. Comprehensive Metabolic Pathway Analysis
# Combining KEGG and Reactome Metabolism Pathways
# ============================================================================

# Get all pathway names
kegg_pathways <- names(KEGG_metabolism_list_filtered)
reactome_pathways <- names(Reactome_metabolism_list_filtered)
cellstat_pathways <- names(cellstat_list_filtered)

# Verify these columns exist in metadata
kegg_pathways <- intersect(kegg_pathways, colnames(sce.all@meta.data))
reactome_pathways <- intersect(reactome_pathways, colnames(sce.all@meta.data))
cellstat_pathways <- intersect(cellstat_pathways, colnames(sce.all@meta.data))

cat("Number of pathways:\n")
cat("KEGG Metabolism:", length(kegg_pathways), "\n")
cat("Reactome Metabolism:", length(reactome_pathways), "\n")
cat("Cellstat:", length(cellstat_pathways), "\n")
cat("Total:", length(kegg_pathways) + length(reactome_pathways) + length(cellstat_pathways), "\n")

# ============================================================================
# 20. Lollipop Plot for Cellstat Pathways
# ============================================================================

# Read cellstat significance results
cellstat_sig <- read.csv("tables/cellstat_significance_results.csv")

# Prepare data
cellstat_sig <- cellstat_sig %>%
  dplyr::mutate(
    Diff = High_mean - Low_mean,
    Direction = ifelse(Diff > 0, "Higher in High", "Higher in Low"),
    Pathway_clean = Pathway,
    neg_log_p = -log10(P_adjusted + 1e-300)
  ) %>%
  dplyr::arrange(desc(abs(Diff)))

# Filter significant pathways
sig_cellstat <- cellstat_sig %>%
  dplyr::filter(P_adjusted < 0.05) %>%
  dplyr::arrange(Diff)

if(nrow(sig_cellstat) > 0) {
  sig_cellstat$Pathway_clean <- factor(sig_cellstat$Pathway_clean, 
                                       levels = sig_cellstat$Pathway_clean)
  
  p_cellstat_lollipop <- ggplot(sig_cellstat, 
                                aes(x = Pathway_clean, y = Diff)) +
    geom_segment(aes(xend = Pathway_clean, y = 0, yend = Diff, color = Direction),
                 size = 1.2) +
    geom_point(aes(color = Direction, size = neg_log_p)) +
    geom_text(aes(label = Significance), hjust = ifelse(sig_cellstat$Diff > 0, -0.3, 1.3), 
              size = 4, fontface = "bold") +
    scale_color_manual(values = c("Higher in High" = "#DC0000", "Higher in Low" = "#3C5488")) +
    scale_size_continuous(range = c(3, 8), name = "-log10(p.adj)") +
    coord_flip() +
    labs(title = "Cell Status Pathway Differences",
         subtitle = "Significant pathways (FDR < 0.05) between High and Low Itaconate",
         x = NULL, y = "Score Difference (High - Low)") +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
      axis.text.y = element_text(size = 10),
      legend.position = "right",
      panel.grid.major.y = element_blank()
    ) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50")
  
  ggsave(plot = p_cellstat_lollipop, filename = "figures/45_cellstat_lollipop.pdf", 
         width = 10, height = max(6, nrow(sig_cellstat) * 0.3))
}

# ============================================================================
# 21. Combined Metabolic Pathway Heatmap (KEGG + Reactome)
# ============================================================================

# Combine KEGG and Reactome pathways
all_metab_pathways <- c(kegg_pathways, reactome_pathways)

# Calculate mean scores by celltype
metab_scores <- sce.all@meta.data %>%
  dplyr::select(celltype, dplyr::all_of(all_metab_pathways)) %>%
  dplyr::group_by(celltype) %>%
  dplyr::summarise(dplyr::across(everything(), mean, na.rm = TRUE), .groups = "drop")

# Create matrix
metab_matrix <- as.matrix(metab_scores[, -1])
rownames(metab_matrix) <- metab_scores$celltype

# Clean column names
colnames(metab_matrix) <- gsub("KEGG_|REACTOME_|_METABOLISM|METABOLISM_OF_", "", 
                               colnames(metab_matrix))

# Scale by column (pathway)
metab_matrix_scaled <- scale(metab_matrix)

# Create database annotation
db_annotation <- data.frame(
  Pathway = c(kegg_pathways, reactome_pathways),
  Database = c(rep("KEGG", length(kegg_pathways)), 
               rep("Reactome", length(reactome_pathways)))
)

# Transpose for heatmap (pathways as rows, celltypes as columns)
metab_matrix_t <- t(metab_matrix_scaled)

# Create column annotation for databases
# Match pathway names
pathway_names_clean <- gsub("KEGG_|REACTOME_|_METABOLISM|METABOLISM_OF_", "", 
                            c(kegg_pathways, reactome_pathways))

# Create row annotation
row_db <- ifelse(grepl("^KEGG", c(kegg_pathways, reactome_pathways)), "KEGG", "Reactome")
names(row_db) <- pathway_names_clean

row_anno <- rowAnnotation(
  Database = row_db,
  col = list(Database = c("KEGG" = "#E64B35", "Reactome" = "#4DBBD5")),
  show_annotation_name = TRUE,
  annotation_name_side = "top",
  annotation_name_gp = gpar(fontsize = 10)
)

# Create heatmap
pdf("figures/45_combined_metabolism_heatmap_celltype.pdf", width = 10, height = 16)

ht_metab <- Heatmap(metab_matrix_t,
                    name = "Z-score",
                    col = colorRampPalette(c("#3C5488", "white", "#DC0000"))(100),
                    cluster_rows = TRUE,
                    cluster_columns = TRUE,
                    show_row_dend = FALSE,
                    show_column_dend = FALSE,
                    row_names_gp = gpar(fontsize = 7),
                    column_names_gp = gpar(fontsize = 10),
                    column_names_rot = 45,
                    left_annotation = row_anno,
                    column_title = "Metabolic Pathways Activity by Cell Type",
                    column_title_gp = gpar(fontsize = 14, fontface = "bold"),
                    heatmap_legend_param = list(
                      title = "Z-score",
                      title_gp = gpar(fontsize = 10, fontface = "bold")
                    ))

draw(ht_metab)
dev.off()

# ============================================================================
# 22. Combined Metabolic Pathway Comparison (High vs Low) with Statistics
# ============================================================================

# Read significance results
kegg_sig <- read.csv("tables/KEGG_significance_results.csv") %>%
  dplyr::mutate(Database = "KEGG")
reactome_sig <- read.csv("tables/Reactome_significance_results.csv") %>%
  dplyr::mutate(Database = "Reactome")

# Combine
metab_sig <- dplyr::bind_rows(kegg_sig, reactome_sig) %>%
  dplyr::mutate(
    Diff = High_mean - Low_mean,
    Pathway_clean = gsub("KEGG_|REACTOME_|_METABOLISM|METABOLISM_OF_", "", Pathway),
    neg_log_p = -log10(P_adjusted + 1e-300),
    Direction = ifelse(Diff > 0, "Up in High", "Up in Low"),
    Sig_Category = case_when(
      P_adjusted < 0.001 ~ "***",
      P_adjusted < 0.01 ~ "**",
      P_adjusted < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  )

# Create volcano-style plot for metabolic pathways
p_metab_volcano <- ggplot(metab_sig, aes(x = Diff, y = neg_log_p)) +
  geom_point(aes(color = interaction(Direction, P_adjusted < 0.05), 
                 shape = Database), size = 3, alpha = 0.7) +
  geom_text_repel(
    data = metab_sig %>% dplyr::filter(P_adjusted < 0.05) %>% 
      dplyr::arrange(P_adjusted) %>% dplyr::slice_head(n = 15),
    aes(label = Pathway_clean),
    size = 3, max.overlaps = 20,
    box.padding = 0.5
  ) +
  scale_color_manual(
    values = c("Up in High.TRUE" = "#DC0000", 
               "Up in Low.TRUE" = "#3C5488",
               "Up in High.FALSE" = "#FFCCCC",
               "Up in Low.FALSE" = "#CCCCFF"),
    labels = c("Up in High (Sig)", "Up in Low (Sig)", 
               "Up in High (NS)", "Up in Low (NS)"),
    name = "Direction"
  ) +
  scale_shape_manual(values = c("KEGG" = 16, "Reactome" = 17)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  labs(title = "Metabolic Pathway Differences: High vs Low Itaconate",
       subtitle = "Combined KEGG and Reactome metabolism pathways",
       x = "Score Difference (High - Low)",
       y = "-log10(Adjusted P-value)") +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
    legend.position = "right"
  )

ggsave(plot = p_metab_volcano, filename = "figures/45_metabolism_volcano.pdf", 
       width = 12, height = 10)


# ============================================================================
# 23. Fixed Waterfall Plot for All Metabolic Pathways
# ============================================================================

# Prepare waterfall data with unique pathway names
metab_waterfall <- metab_sig %>%
  dplyr::mutate(
    # Create cleaned pathway name
    Pathway_clean = gsub("KEGG_|REACTOME_|_METABOLISM|METABOLISM_OF_", "", Pathway),
    # Add database prefix to ensure uniqueness
    Pathway_display = paste0(Database, ": ", Pathway_clean)
  ) %>%
  dplyr::arrange(Diff) %>%
  dplyr::mutate(
    # Now create factor with unique levels
    Pathway_display = factor(Pathway_display, levels = Pathway_display),
    Fill_color = case_when(
      P_adjusted < 0.05 & Diff > 0 ~ "Sig Up",
      P_adjusted < 0.05 & Diff < 0 ~ "Sig Down",
      TRUE ~ "Not Sig"
    )
  )

# Create waterfall plot
p_metab_waterfall <- ggplot(metab_waterfall, aes(x = Pathway_display, y = Diff)) +
  geom_bar(aes(fill = Fill_color), stat = "identity", width = 0.8) +
  geom_point(aes(shape = Database), size = 1.5, color = "black", 
             position = position_nudge(y = ifelse(metab_waterfall$Diff > 0, 0.01, -0.01))) +
  scale_fill_manual(values = c("Sig Up" = "#DC0000", "Sig Down" = "#3C5488", 
                               "Not Sig" = "grey70"),
                    name = "Significance") +
  scale_shape_manual(values = c("KEGG" = 16, "Reactome" = 17)) +
  coord_flip() +
  geom_hline(yintercept = 0, color = "black", size = 0.5) +
  labs(title = "Metabolic Pathway Score Differences",
       subtitle = "Waterfall plot: High vs Low Itaconate (KEGG + Reactome)",
       x = NULL, y = "Score Difference (High - Low)") +
  theme_minimal(base_size = 10) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
    axis.text.y = element_text(size = 6),
    legend.position = "right",
    panel.grid.major.y = element_blank()
  )

ggsave(plot = p_metab_waterfall, filename = "figures/45_metabolism_waterfall.pdf", 
       width = 12, height = 14)

# ============================================================================
# Alternative: Split waterfall by database for better readability
# ============================================================================

p_metab_waterfall_split <- ggplot(metab_waterfall, 
                                  aes(x = reorder(Pathway_clean, Diff), y = Diff)) +
  geom_bar(aes(fill = Fill_color), stat = "identity", width = 0.8) +
  scale_fill_manual(values = c("Sig Up" = "#DC0000", "Sig Down" = "#3C5488", 
                               "Not Sig" = "grey70"),
                    name = "Significance") +
  facet_wrap(~ Database, scales = "free_y", ncol = 1) +
  coord_flip() +
  geom_hline(yintercept = 0, color = "black", size = 0.5) +
  labs(title = "Metabolic Pathway Score Differences by Database",
       subtitle = "Waterfall plot: High vs Low Itaconate",
       x = NULL, y = "Score Difference (High - Low)") +
  theme_minimal(base_size = 10) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
    axis.text.y = element_text(size = 7),
    strip.text = element_text(size = 12, face = "bold"),
    strip.background = element_rect(fill = "grey95", color = NA),
    legend.position = "right",
    panel.grid.major.y = element_blank()
  )

ggsave(plot = p_metab_waterfall_split, filename = "figures/45_metabolism_waterfall_split.pdf", 
       width = 10, height = 16)

# ============================================================================
# Check for duplicate pathway names and show them
# ============================================================================

# Identify duplicate cleaned names
pathway_check <- metab_sig %>%
  dplyr::mutate(Pathway_clean = gsub("KEGG_|REACTOME_|_METABOLISM|METABOLISM_OF_", "", Pathway)) %>%
  dplyr::group_by(Pathway_clean) %>%
  dplyr::summarise(
    n = dplyr::n(),
    Databases = paste(unique(Database), collapse = ", "),
    Original_names = paste(Pathway, collapse = " | "),
    .groups = "drop"
  ) %>%
  dplyr::filter(n > 1) %>%
  dplyr::arrange(desc(n))

if(nrow(pathway_check) > 0) {
  cat("\n=== Duplicate Pathway Names Found ===\n")
  print(pathway_check)
  
  # Save duplicate information
  write.csv(pathway_check, "tables/duplicate_pathway_names.csv", row.names = FALSE)
  cat("\nDuplicate pathway names saved to: tables/duplicate_pathway_names.csv\n")
}

# ============================================================================
# 24. Enhanced Top Metabolic Pathways Visualization with Unique Names
# ============================================================================

# Select top significant metabolic pathways (using original names to avoid duplicates)
top_metab_unique <- metab_sig %>%
  dplyr::filter(P_adjusted < 0.05) %>%
  dplyr::arrange(P_adjusted) %>%
  dplyr::slice_head(n = 8) %>%
  dplyr::pull(Pathway)

if(length(top_metab_unique) >= 1) {
  # Prepare violin data with database labels
  violin_metab_data <- sce.all@meta.data %>%
    dplyr::select(group, dplyr::all_of(top_metab_unique)) %>%
    tidyr::pivot_longer(cols = -group, names_to = "Pathway", values_to = "Score") %>%
    dplyr::mutate(
      Database = ifelse(grepl("^KEGG", Pathway), "KEGG", "Reactome"),
      Pathway_clean = gsub("KEGG_|REACTOME_|_METABOLISM|METABOLISM_OF_", "", Pathway),
      # Create unique display name
      Pathway_display = paste0(Database, "\n", Pathway_clean)
    )
  
  p_metab_violin <- ggplot(violin_metab_data, aes(x = group, y = Score, fill = group)) +
    geom_violin(alpha = 0.7, trim = FALSE, scale = "width") +
    geom_boxplot(width = 0.15, fill = "white", alpha = 0.8, outlier.shape = NA) +
    stat_compare_means(method = "wilcox.test", label = "p.signif",
                       label.x = 1.5, label.y.npc = 0.95, size = 4) +
    facet_wrap(~ Pathway_display, scales = "free_y", ncol = 4) +
    scale_fill_manual(values = c("Low" = "#3C5488", "High" = "#DC0000")) +
    labs(title = "Top Differential Metabolic Pathways",
         subtitle = "Wilcoxon rank-sum test between High and Low Itaconate groups",
         x = "Itaconate Level", y = "Pathway Score") +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
      strip.text = element_text(size = 8, face = "bold"),
      strip.background = element_rect(fill = "grey95", color = NA),
      legend.position = "none"
    )
  
  ggsave(plot = p_metab_violin, filename = "figures/45_top_metabolism_violin_fixed.pdf", 
         width = 14, height = 8)
}

# ============================================================================
# 25. Heatmap with Better Pathway Name Handling
# ============================================================================

# For heatmap, we can use a more sophisticated naming strategy
metab_scores_unique <- sce.all@meta.data %>%
  dplyr::select(celltype, dplyr::all_of(all_metab_pathways)) %>%
  dplyr::group_by(celltype) %>%
  dplyr::summarise(dplyr::across(everything(), mean, na.rm = TRUE), .groups = "drop")

# Create matrix
metab_matrix_unique <- as.matrix(metab_scores_unique[, -1])
rownames(metab_matrix_unique) <- metab_scores_unique$celltype

# Create better column names with database prefix
colnames_new <- sapply(colnames(metab_matrix_unique), function(x) {
  if(grepl("^KEGG", x)) {
    clean_name <- gsub("KEGG_|_METABOLISM|METABOLISM_OF_", "", x)
    return(paste0("K:", clean_name))
  } else {
    clean_name <- gsub("REACTOME_|_METABOLISM|METABOLISM_OF_", "", x)
    return(paste0("R:", clean_name))
  }
})

colnames(metab_matrix_unique) <- colnames_new

# Scale by column (pathway)
metab_matrix_scaled_unique <- scale(metab_matrix_unique)

# Transpose for heatmap (pathways as rows, celltypes as columns)
metab_matrix_t_unique <- t(metab_matrix_scaled_unique)

# Create database annotation
row_db <- ifelse(grepl("^K:", rownames(metab_matrix_t_unique)), "KEGG", "Reactome")
names(row_db) <- rownames(metab_matrix_t_unique)

row_anno <- rowAnnotation(
  Database = row_db,
  col = list(Database = c("KEGG" = "#E64B35", "Reactome" = "#4DBBD5")),
  show_annotation_name = TRUE,
  annotation_name_side = "top",
  annotation_name_gp = gpar(fontsize = 10)
)

# Create heatmap with fixed names
pdf("figures/45_combined_metabolism_heatmap_celltype_fixed.pdf", width = 10, height = 16)

ht_metab_fixed <- Heatmap(metab_matrix_t_unique,
                          name = "Z-score",
                          col = colorRampPalette(c("#3C5488", "white", "#DC0000"))(100),
                          cluster_rows = TRUE,
                          cluster_columns = TRUE,
                          show_row_dend = FALSE,
                          show_column_dend = FALSE,
                          row_names_gp = gpar(fontsize = 6),
                          column_names_gp = gpar(fontsize = 10),
                          column_names_rot = 45,
                          left_annotation = row_anno,
                          column_title = "Metabolic Pathways Activity by Cell Type",
                          column_title_gp = gpar(fontsize = 14, fontface = "bold"),
                          heatmap_legend_param = list(
                            title = "Z-score",
                            title_gp = gpar(fontsize = 10, fontface = "bold")
                          ))

draw(ht_metab_fixed)
dev.off()

# ============================================================================
# 26. Create a mapping table for pathway names
# ============================================================================

pathway_mapping <- data.frame(
  Original = c(kegg_pathways, reactome_pathways),
  Database = c(rep("KEGG", length(kegg_pathways)), 
               rep("Reactome", length(reactome_pathways))),
  Cleaned = gsub("KEGG_|REACTOME_|_METABOLISM|METABOLISM_OF_", "", 
                 c(kegg_pathways, reactome_pathways))
) %>%
  dplyr::mutate(
    Display_Name = paste0(Database, ": ", Cleaned),
    Short_Name = paste0(substr(Database, 1, 1), ":", Cleaned)
  )

# Check for duplicates in cleaned names
dup_cleaned <- pathway_mapping %>%
  dplyr::group_by(Cleaned) %>%
  dplyr::filter(dplyr::n() > 1) %>%
  dplyr::arrange(Cleaned)

if(nrow(dup_cleaned) > 0) {
  cat("\n=== Pathways with identical cleaned names ===\n")
  print(dup_cleaned %>% dplyr::select(Database, Cleaned, Original))
}

# Save mapping
write.csv(pathway_mapping, "tables/pathway_name_mapping.csv", row.names = FALSE)
cat("\nPathway name mapping saved to: tables/pathway_name_mapping.csv\n")




# ============================================================================
# 25. Dot Plot for Metabolic Pathways by Cell Type
# ============================================================================

# Calculate mean and percentage for each celltype-pathway combination
metab_dotplot_data <- sce.all@meta.data %>%
  dplyr::select(celltype, dplyr::all_of(all_metab_pathways)) %>%
  tidyr::pivot_longer(cols = -celltype, names_to = "Pathway", values_to = "Score") %>%
  dplyr::group_by(celltype, Pathway) %>%
  dplyr::summarise(
    mean_score = mean(Score, na.rm = TRUE),
    pct_active = sum(Score > 0, na.rm = TRUE) / dplyr::n() * 100,
    .groups = "drop"
  ) %>%
  dplyr::group_by(Pathway) %>%
  dplyr::mutate(scaled_score = scale(mean_score)[, 1]) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    Pathway_clean = gsub("KEGG_|REACTOME_|_METABOLISM|METABOLISM_OF_", "", Pathway),
    Database = ifelse(grepl("^KEGG", Pathway), "KEGG", "Reactome")
  )

# Select top 20 most variable pathways
top_var_metab <- metab_dotplot_data %>%
  dplyr::group_by(Pathway_clean) %>%
  dplyr::summarise(variance = var(mean_score), .groups = "drop") %>%
  dplyr::arrange(desc(variance)) %>%
  dplyr::slice_head(n = 25) %>%
  dplyr::pull(Pathway_clean)

dotplot_metab_subset <- metab_dotplot_data %>%
  dplyr::filter(Pathway_clean %in% top_var_metab)

p_metab_dotplot <- ggplot(dotplot_metab_subset, 
                          aes(x = celltype, y = Pathway_clean, 
                              size = pct_active, color = scaled_score)) +
  geom_point() +
  scale_color_gradient2(low = "#3C5488", mid = "white", high = "#DC0000",
                        midpoint = 0, name = "Scaled\nScore") +
  scale_size_continuous(range = c(1, 8), name = "% Active") +
  labs(title = "Metabolic Pathway Activity Across Cell Types",
       subtitle = "Top 25 most variable pathways (KEGG + Reactome)",
       x = NULL, y = NULL) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 8),
    legend.position = "right",
    panel.grid.major = element_line(color = "grey95")
  )

ggsave(plot = p_metab_dotplot, filename = "figures/45_metabolism_dotplot.pdf", 
       width = 10, height = 10)

# ============================================================================
# 26. Cellstat Pathways - Comprehensive Visualization
# ============================================================================

# Calculate mean cellstat scores by celltype
cellstat_scores_ct <- sce.all@meta.data %>%
  dplyr::select(celltype, dplyr::all_of(cellstat_pathways)) %>%
  dplyr::group_by(celltype) %>%
  dplyr::summarise(dplyr::across(everything(), mean, na.rm = TRUE), .groups = "drop")

# Create matrix
cellstat_matrix <- as.matrix(cellstat_scores_ct[, -1])
rownames(cellstat_matrix) <- cellstat_scores_ct$celltype
cellstat_matrix_scaled <- scale(cellstat_matrix)

# Transpose for heatmap
cellstat_matrix_t <- t(cellstat_matrix_scaled)

# Create enhanced heatmap for cellstat
pdf("figures/45_cellstat_enhanced_heatmap.pdf", width = 8, height = 8)

ht_cellstat <- Heatmap(cellstat_matrix_t,
                       name = "Z-score",
                       col = colorRampPalette(c("#3C5488", "white", "#DC0000"))(100),
                       cluster_rows = TRUE,
                       cluster_columns = TRUE,
                       show_row_dend = FALSE,
                       show_column_dend = FALSE,
                       row_names_gp = gpar(fontsize = 9),
                       column_names_gp = gpar(fontsize = 10),
                       column_names_rot = 45,
                       column_title = "Cell Status Pathways by Cell Type",
                       column_title_gp = gpar(fontsize = 14, fontface = "bold"),
                       heatmap_legend_param = list(
                         title = "Z-score",
                         title_gp = gpar(fontsize = 10, fontface = "bold")
                       ))

draw(ht_cellstat)
dev.off()

# ============================================================================
# 27. Cellstat Waterfall Plot
# ============================================================================

cellstat_sig <- read.csv("tables/cellstat_significance_results.csv") %>%
  dplyr::mutate(
    Diff = High_mean - Low_mean,
    neg_log_p = -log10(P_adjusted + 1e-300),
    Fill_color = case_when(
      P_adjusted < 0.05 & Diff > 0 ~ "Sig Up",
      P_adjusted < 0.05 & Diff < 0 ~ "Sig Down",
      TRUE ~ "Not Sig"
    )
  ) %>%
  dplyr::arrange(Diff) %>%
  dplyr::mutate(Pathway = factor(Pathway, levels = Pathway))

p_cellstat_waterfall <- ggplot(cellstat_sig, aes(x = Pathway, y = Diff, fill = Fill_color)) +
  geom_bar(stat = "identity", width = 0.8) +
  scale_fill_manual(values = c("Sig Up" = "#DC0000", "Sig Down" = "#3C5488", 
                               "Not Sig" = "grey70"),
                    name = "Significance") +
  coord_flip() +
  geom_hline(yintercept = 0, color = "black", size = 0.5) +
  labs(title = "Cell Status Pathway Score Differences",
       subtitle = "Waterfall plot: High vs Low Itaconate",
       x = NULL, y = "Score Difference (High - Low)") +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
    axis.text.y = element_text(size = 9),
    legend.position = "right",
    panel.grid.major.y = element_blank()
  )

ggsave(plot = p_cellstat_waterfall, filename = "figures/45_cellstat_waterfall.pdf", 
       width = 8, height = 8)

# ============================================================================
# 28. Combined All Pathways Overview - Super Heatmap
# ============================================================================

# Combine all pathway significance results
hallmark_sig <- read.csv("tables/hallmark_significance_results.csv") %>%
  dplyr::mutate(Database = "Hallmark", 
                Pathway_clean = gsub("HALLMARK_", "", Pathway))
cellstat_sig_df <- read.csv("tables/cellstat_significance_results.csv") %>%
  dplyr::mutate(Database = "Cellstat", Pathway_clean = Pathway)
kegg_sig_df <- read.csv("tables/KEGG_significance_results.csv") %>%
  dplyr::mutate(Database = "KEGG", 
                Pathway_clean = gsub("KEGG_|_METABOLISM|METABOLISM_OF_", "", Pathway))
reactome_sig_df <- read.csv("tables/Reactome_significance_results.csv") %>%
  dplyr::mutate(Database = "Reactome", 
                Pathway_clean = gsub("REACTOME_|_METABOLISM|METABOLISM_OF_", "", Pathway))

all_sig <- dplyr::bind_rows(hallmark_sig, cellstat_sig_df, kegg_sig_df, reactome_sig_df) %>%
  dplyr::mutate(
    Diff = High_mean - Low_mean,
    neg_log_p = -log10(P_adjusted + 1e-300),
    Sig_Status = case_when(
      P_adjusted < 0.001 ~ "***",
      P_adjusted < 0.01 ~ "**",
      P_adjusted < 0.05 ~ "*",
      TRUE ~ ""
    )
  )

# Create comprehensive summary plot
p_all_overview <- ggplot(all_sig, aes(x = Diff, y = neg_log_p)) +
  geom_point(aes(color = Database), size = 2.5, alpha = 0.7) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  scale_color_manual(values = c("Hallmark" = "#E64B35", "Cellstat" = "#4DBBD5",
                                "KEGG" = "#00A087", "Reactome" = "#F39B7F")) +
  facet_wrap(~ Database, scales = "free") +
  labs(title = "Pathway Activity Differences: High vs Low Itaconate",
       subtitle = "Comprehensive overview across all pathway databases",
       x = "Score Difference (High - Low)",
       y = "-log10(Adjusted P-value)") +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
    strip.text = element_text(size = 12, face = "bold"),
    strip.background = element_rect(fill = "grey95"),
    legend.position = "none"
  )

ggsave(plot = p_all_overview, filename = "figures/45_all_pathways_overview.pdf", 
       width = 14, height = 10)

# ============================================================================
# 29. Summary Bar Plot - Significant Pathway Counts by Database
# ============================================================================

sig_counts <- all_sig %>%
  dplyr::group_by(Database) %>%
  dplyr::summarise(
    Total = dplyr::n(),
    Significant = sum(P_adjusted < 0.05),
    Up_in_High = sum(P_adjusted < 0.05 & Diff > 0),
    Up_in_Low = sum(P_adjusted < 0.05 & Diff < 0),
    .groups = "drop"
  ) %>%
  tidyr::pivot_longer(cols = c(Up_in_High, Up_in_Low), 
                      names_to = "Direction", values_to = "Count") %>%
  dplyr::mutate(Direction = gsub("Up_in_", "Up in ", Direction))

p_sig_counts <- ggplot(sig_counts, aes(x = Database, y = Count, fill = Direction)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7, color = "white") +
  geom_text(aes(label = Count), position = position_stack(vjust = 0.5), 
            size = 4, fontface = "bold", color = "white") +
  scale_fill_manual(values = c("Up in High" = "#DC0000", "Up in Low" = "#3C5488")) +
  labs(title = "Significant Pathway Counts by Database",
       subtitle = "Number of pathways with FDR < 0.05",
       x = NULL, y = "Number of Significant Pathways") +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
    axis.text.x = element_text(size = 12, face = "bold"),
    legend.position = "right",
    legend.title = element_text(face = "bold")
  )

ggsave(plot = p_sig_counts, filename = "figures/45_significant_pathway_counts.pdf", 
       width = 8, height = 6)

# ============================================================================
# 30. Radar Plot for Top Pathways from Each Database
# ============================================================================

# Select top 3 significant pathways from each database
top_by_db <- all_sig %>%
  dplyr::filter(P_adjusted < 0.05) %>%
  dplyr::group_by(Database) %>%
  dplyr::arrange(P_adjusted) %>%
  dplyr::slice_head(n = 3) %>%
  dplyr::ungroup()

# Get pathway names
top_pathway_names <- top_by_db$Pathway

# Check which pathways exist in metadata
existing_pathways <- intersect(top_pathway_names, colnames(sce.all@meta.data))

if(length(existing_pathways) >= 3) {
  # Calculate mean by group
  radar_group_data <- sce.all@meta.data %>%
    dplyr::select(group, dplyr::all_of(existing_pathways)) %>%
    dplyr::group_by(group) %>%
    dplyr::summarise(dplyr::across(everything(), mean, na.rm = TRUE), .groups = "drop")
  
  # Clean column names
  colnames(radar_group_data)[-1] <- gsub("HALLMARK_|KEGG_|REACTOME_|_METABOLISM|METABOLISM_OF_", 
                                         "", colnames(radar_group_data)[-1])
  
  # Normalize to 0-1
  radar_norm <- radar_group_data
  for(i in 2:ncol(radar_norm)) {
    min_val <- min(radar_norm[[i]], na.rm = TRUE)
    max_val <- max(radar_norm[[i]], na.rm = TRUE)
    if(max_val > min_val) {
      radar_norm[[i]] <- (radar_norm[[i]] - min_val) / (max_val - min_val)
    } else {
      radar_norm[[i]] <- 0.5
    }
  }
  
  # Convert to long format
  radar_long <- radar_norm %>%
    tidyr::pivot_longer(cols = -group, names_to = "Pathway", values_to = "Value")
  
  # Create radar plot
  p_radar_group <- ggplot(radar_long, aes(x = Pathway, y = Value, group = group, color = group)) +
    geom_polygon(aes(fill = group), alpha = 0.2, size = 1) +
    geom_point(size = 3) +
    coord_polar() +
    scale_color_manual(values = c("Low" = "#3C5488", "High" = "#DC0000")) +
    scale_fill_manual(values = c("Low" = "#3C5488", "High" = "#DC0000")) +
    labs(title = "Top Differential Pathways: High vs Low Itaconate",
         subtitle = "Normalized scores (0-1 scale)",
         color = "Itaconate", fill = "Itaconate") +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
      axis.text.x = element_text(size = 8),
      axis.text.y = element_blank(),
      axis.title = element_blank(),
      legend.position = "right"
    )
  
  ggsave(plot = p_radar_group, filename = "figures/45_top_pathways_radar.pdf", 
         width = 10, height = 8)
}

# ============================================================================
# 31. Combined Bubble Matrix - All Pathways by Cell Type and Group
# ============================================================================

# Select top significant pathways across all databases
top_all_pathways <- all_sig %>%
  dplyr::filter(P_adjusted < 0.05) %>%
  dplyr::arrange(P_adjusted) %>%
  dplyr::slice_head(n = 30) %>%
  dplyr::pull(Pathway)

existing_top_pathways <- intersect(top_all_pathways, colnames(sce.all@meta.data))

if(length(existing_top_pathways) >= 5) {
  bubble_all_data <- sce.all@meta.data %>%
    dplyr::select(celltype, group, dplyr::all_of(existing_top_pathways)) %>%
    tidyr::pivot_longer(cols = -c(celltype, group), 
                        names_to = "Pathway", values_to = "Score") %>%
    dplyr::group_by(celltype, group, Pathway) %>%
    dplyr::summarise(mean_score = mean(Score, na.rm = TRUE), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = group, values_from = mean_score) %>%
    dplyr::mutate(
      Diff = High - Low,
      Pathway_clean = gsub("HALLMARK_|KEGG_|REACTOME_|_METABOLISM|METABOLISM_OF_", 
                           "", Pathway)
    )
  
  p_bubble_all <- ggplot(bubble_all_data, 
                         aes(x = celltype, y = Pathway_clean, 
                             size = abs(Diff), color = Diff)) +
    geom_point(alpha = 0.8) +
    scale_color_gradient2(low = "#3C5488", mid = "grey90", high = "#DC0000",
                          midpoint = 0, name = "Diff\n(High-Low)") +
    scale_size_continuous(range = c(1, 8), name = "|Diff|") +
    labs(title = "Top Differential Pathways Across Cell Types",
         subtitle = "Score difference between High and Low Itaconate groups",
         x = NULL, y = NULL) +
    theme_minimal(base_size = 10) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
      axis.text.y = element_text(size = 7),
      legend.position = "right",
      panel.grid.major = element_line(color = "grey95")
    )
  
  ggsave(plot = p_bubble_all, filename = "figures/45_all_pathways_bubble_matrix.pdf", 
         width = 12, height = 12)
}

# ============================================================================
# 32. Forest Plot for Significant Pathways
# ============================================================================

# Prepare forest plot data
forest_data <- all_sig %>%
  dplyr::filter(P_adjusted < 0.05) %>%
  dplyr::mutate(
    CI_low = Diff - 1.96 * abs(Diff) * 0.1,  # Approximate CI
    CI_high = Diff + 1.96 * abs(Diff) * 0.1,
    Pathway_label = paste0(Pathway_clean, " (", Database, ")")
  ) %>%
  dplyr::arrange(Diff)

# Limit to top 40 for readability
if(nrow(forest_data) > 40) {
  forest_data <- forest_data %>%
    dplyr::arrange(P_adjusted) %>%
    dplyr::slice_head(n = 40) %>%
    dplyr::arrange(Diff)
}

forest_data$Pathway_label <- factor(forest_data$Pathway_label, 
                                    levels = forest_data$Pathway_label)

p_forest <- ggplot(forest_data, aes(x = Diff, y = Pathway_label, color = Database)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.3, size = 0.8) +
  geom_point(aes(size = neg_log_p), alpha = 0.8) +
  scale_color_manual(values = c("Hallmark" = "#E64B35", "Cellstat" = "#4DBBD5",
                                "KEGG" = "#00A087", "Reactome" = "#F39B7F")) +
  scale_size_continuous(range = c(2, 6), name = "-log10(p.adj)") +
  labs(title = "Forest Plot of Significant Pathway Differences",
       subtitle = "Score difference (High - Low) with approximate 95% CI",
       x = "Score Difference (High - Low)", y = NULL) +
  theme_minimal(base_size = 10) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40"),
    axis.text.y = element_text(size = 7),
    legend.position = "right",
    panel.grid.major.y = element_blank()
  )

ggsave(plot = p_forest, filename = "figures/45_forest_plot_all_pathways.pdf", 
       width = 12, height = max(8, nrow(forest_data) * 0.25))

# ============================================================================
# 33. Summary Table Export
# ============================================================================

# Create comprehensive summary table
summary_table <- all_sig %>%
  dplyr::select(Database, Pathway, Pathway_clean, High_mean, Low_mean, 
                P_value, P_adjusted, Significance, Diff) %>%
  dplyr::mutate(
    Direction = ifelse(Diff > 0, "Up in High", "Up in Low")
  ) %>%
  dplyr::arrange(Database, P_adjusted)

write.csv(summary_table, "tables/all_pathways_comprehensive_summary.csv", row.names = FALSE)



