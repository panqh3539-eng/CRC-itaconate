# ============================================================================
# 脚本名称: 07_细胞丰度差异.R
# 功能描述: 使用三种方法分析High vs Low组的细胞类型丰度差异
# 依赖脚本: 06_基因集评分.R
# 输入数据: data/sce.all.qs (包含group分组信息)
# 输出数据:
#   - 细胞丰度统计表格
#   - miloR差异分析结果
#   - Odds Ratio分析结果
#   - 各种可视化图形
# 作者: 单细胞数据分析流程
# 创建日期: 2025
# ============================================================================

# 首先运行环境配置脚本
source("00_环境配置.R")

# 打印脚本开始信息
message("============================================")
message("开始细胞丰度差异分析...")
message("============================================")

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
library(Seurat)
library(ggplot2)
library(cowplot)
library(Matrix)
library(ggsci)
library(scater)
library(SingleR)
library(hdf5r)
library(tidyverse)
library(RColorBrewer)
library(Seurat)
library(ComplexHeatmap)
library(GSVA)
library(GSEABase)
library(limma)
library(ggplot2)
library(qs)
source("00_环境配置.R")
sce.all=qs::qread("data/sce.all.qs")
table(sce.all$celltype)


mydata=sce.all
# 计算PM评分的中位数
Itaconate_median <- median(mydata$Itaconate)
print(paste("PM评分中位数:", Itaconate_median))

# 根据中位数将细胞分为高低两组
mydata$Itaconate_group <- ifelse(mydata$Itaconate >= Itaconate_median, "High", "Low")
table(mydata$Itaconate_group)

# 将AM分组信息加入到元数据中
mydata$Itaconate_group <- factor(mydata$Itaconate_group, levels = c("Low", "High"))

# # 清理环境并加载已有的数据
# rm(list = ls())
# # 已加载所有必需的包
# load("data/BRCA_final.RData")
# mydata <-sce.all
# colnames(mydata@meta.data) <- gsub("\\d+$", "", colnames(mydata@meta.data))
# 
# # 查看原始AM评分的范围
# range(mydata$Itaconate)
# # [1] -0.1619728  0.4022051
# 
# # 计算AM评分的四分位数
# quartiles <- quantile(mydata$Itaconate, probs = c(0.25, 0.75))
# print(paste("AM评分下四分位数:", quartiles[1]))
# print(paste("AM评分上四分位数:", quartiles[2]))
# 
# # 根据四分位数将细胞分为高低两组，中间的舍弃
# mydata$quartile_group <- ifelse(mydata$Itaconate <= quartiles[1], "Low", 
#                                     ifelse(mydata$Itaconate >= quartiles[2], "High", "Middle"))
# 
# # 查看分组结果
# table(mydata$quartile_group)
# 
# # 将AM分组信息加入到元数据中，并设置为因子类型
# mydata$quartile_group <- factor(mydata$quartile_group, levels = c("Low", "Middle", "High"))
# 
# # 创建只包含高组和低组的子集，舍弃中间组
# mydata_subset <- subset(mydata, quartile_group != "Middle")
# 
# # 重新因子化AM分组，只保留高低两组
# mydata_subset$Itaconate_group <- factor(as.character(mydata_subset$quartile_group), levels = c("Low", "High"))

# 检查新的分组结果
# table(mydata_subset$Itaconate_group)

# 查看新子集的细胞数量
# print(paste("总细胞数:", ncol(mydata)))
# print(paste("保留的细胞数:", ncol(mydata_subset)))
# print(paste("舍弃的细胞数:", ncol(mydata) - ncol(mydata_subset)))


# mydata=mydata_subset

# 方法一：直接比较高低分数组细胞比例和数目差异
library(dplyr)
library(ggplot2)
library(cowplot)

# 计算每个细胞类型在高低AM组中的细胞数目
cell_counts <- table(mydata$celltype, mydata$Itaconate_group)
cell_counts_df <- as.data.frame(cell_counts)
colnames(cell_counts_df) <- c("Celltype", "Itaconate_group", "Count")

# 计算每个AM组中各细胞类型的比例
cell_props <- cell_counts_df %>%
  group_by(Itaconate_group) %>%
  mutate(Proportion = Count / sum(Count) * 100)

# 计算每个细胞类型在高低AM组之间的差异
cell_diff <- cell_props %>%
  dplyr::select(Celltype, Itaconate_group, Proportion) %>%
  tidyr::pivot_wider(names_from = Itaconate_group, values_from = Proportion) %>%
  mutate(Difference = High - Low) %>%
  arrange(desc(Difference))

# 绘制细胞数量条形图
p1 <- ggplot(cell_counts_df, aes(x = reorder(Celltype, Count), y = Count, fill = Itaconate_group)) +
  geom_bar(stat = "identity", position = "dodge") +
  coord_flip() +
  scale_fill_manual(values = c("Low" = "dodgerblue4", "High" = "#D8383A")) +
  labs(x = "Cell Type", y = "Cell Count", title = "Cell Count") +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 10),
        legend.position = "right")

# 绘制细胞比例条形图
p2 <- ggplot(cell_props, aes(x = reorder(Celltype, Proportion), y = Proportion, fill = Itaconate_group)) +
  geom_bar(stat = "identity", position = "dodge") +
  coord_flip() +
  scale_fill_manual(values = c("Low" = "dodgerblue4", "High" = "#D8383A")) +
  labs(x = "Cell Type", y = "Proportion (%)", title = "Cell Proportion") +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 10),
        legend.position = "right")

# 绘制高低PM组之间的差异图
p3 <- ggplot(cell_diff, aes(x = reorder(Celltype, Difference), y = Difference)) +
  geom_bar(stat = "identity", aes(fill = Difference > 0)) +
  coord_flip() +
  scale_fill_manual(values = c("TRUE" = "#D8383A", "FALSE" = "dodgerblue4"), guide = "none") +
  labs(x = "Cell Type", y = "Difference in Proportion (High - Low)", 
       title = "Difference in Cell Proportion between High and Low Groups") +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 10))

# 保存图表
combined_plot <- plot_grid(p1, p2, p3, ncol = 1, align = "v", rel_heights = c(1, 1, 1.2))
ggsave("figures/38_celltype_comparison.pdf", combined_plot, width = 8, height = 12)


#  方法二：使用miloR计算并比较
library(miloR)
library(SingleCellExperiment)
library(ggplot2)
library(dplyr)

# 定义绘制beeswarm图的函数
plotDAbeeswarm <- function(da.res, group.by=NULL, alpha=0.1, subset.nhoods=NULL){
  if (!is.null(group.by)) {
    if (!group.by %in% colnames(da.res)) {
      stop(group.by, " is not a column in da.res. Have you forgot to run annotateNhoods(x, da.res, ", group.by,")?")
    }
    if (is.numeric(da.res[,group.by])) {
      # stop(group.by, " is a numeric variable. Please bin to use for grouping.")
    }
    da.res <- mutate(da.res, group_by = da.res[,group.by])
  } else {
    da.res <- mutate(da.res, group_by = "g1")
  }
  if (!is.factor(da.res[,"group_by"])) {
    message("Converting group_by to factor...")
    da.res <- mutate(da.res, group_by = factor(group_by, levels=unique(group_by)))
  }
  if (!is.null(subset.nhoods)) {
    da.res <- da.res[subset.nhoods,]
  }
  # Get position with ggbeeswarm
  beeswarm_pos <- ggplot_build(
    da.res %>%
      mutate(is_signif = ifelse(SpatialFDR < alpha, 1, 0)) %>%
      arrange(group_by) %>%
      ggplot(aes(group_by, logFC)) +
      ggbeeswarm::geom_quasirandom()
  )
  pos_x <- beeswarm_pos$data[[1]]$x
  pos_y <- beeswarm_pos$data[[1]]$y
  n_groups <- unique(da.res$group_by) %>% length()
  da.res %>%
    mutate(is_signif = ifelse(SpatialFDR < alpha, 1, 0)) %>%
    mutate(logFC_color = ifelse(is_signif==1, logFC, NA)) %>%
    arrange(group_by) %>%
    mutate(Nhood=factor(Nhood, levels=unique(Nhood))) %>%
    mutate(pos_x = pos_x, pos_y=pos_y) %>%
    ggplot(aes(pos_x, pos_y, color=logFC_color)) +
    scale_color_gradient2(low="#2166AC",
                          mid = "#92C5DE",
                          high = "#CA0020",limits=c(-4.5,5)) +
    labs(fill = "logFC") +
    xlab(group.by) + ylab("Log Fold Change") +
    scale_x_continuous(
      breaks = seq(1,n_groups),
      labels = setNames(levels(da.res$group_by), seq(1,n_groups))
    ) +
    geom_point() +
    coord_flip() +
    theme_bw(base_size=22) +
    theme(strip.text.y = element_text(angle=0))
}



# 确保Itaconate_group存在于元数据中
mydata$NI <- mydata$Itaconate_group  # 使用NI作为变量名，与示例代码保持一致

# 转换为SingleCellExperiment对象
sce <- as.SingleCellExperiment(mydata)
sce <- miloR::Milo(sce)

# 构建图和社区
traj_milo <- buildGraph(sce, k = 5, d = 30)
traj_milo <- makeNhoods(traj_milo, prop = 0.2, k = 5, d = 30, refined = TRUE)
# prop: 随机采样的细胞比例（通常 0.1 - 0.2 即可）。对于少于 30,000 个细胞的数据集，建议使用 prop = 0.1；对于更大的数据集，可以选择 prop = 0.05，这样计算速度更快。
# 准备元数据
colData(traj_milo)$Sample <- paste(colData(traj_milo)$celltype, colData(traj_milo)$NI, sep="_")
traj_milo <- countCells(traj_milo, meta.data = data.frame(colData(traj_milo)), samples="Sample")

# 设计矩阵
traj_design <- data.frame(colData(traj_milo))[,c("Sample", "NI", "celltype")]
traj_design <- distinct(traj_design)
rownames(traj_design) <- traj_design$Sample
traj_design <- traj_design[colnames(nhoodCounts(traj_milo)), , drop=FALSE]
print(table(traj_design$NI))

# 差异分析
contrast.1 <- c("NIHigh-NILow")
da_results <- testNhoods(traj_milo, design = ~ 0 + NI,
                         design.df = traj_design, model.contrasts = contrast.1,
                         fdr.weighting="graph-overlap")

print(table(da_results$SpatialFDR < 0.1))

# 构建社区图并注释
traj_milo <- buildNhoodGraph(traj_milo)
da_results <- annotateNhoods(traj_milo, da_results, coldata_col = "celltype")


# 按细胞类型进行分组分析
cell_types <- unique(mydata$celltype)
milo_results_list <- list()

# 首先，分析所有细胞
# 由于数据量较大，降低k值和数据维度，一般来说是k = 10, d=30
# all_da_results <- calculate_milo(mydata, 5)
all_da_results=da_results
milo_results_list[["All_Cells"]] <- all_da_results

# 保存总体结果图
p_all <- plotDAbeeswarm(all_da_results, group.by = "celltype", alpha = 0.1) +
  ggtitle("milOR") +  # 设置标题
  theme(plot.title = element_text(hjust = 0.5))  # 标题水平居中（hjust=0.5）
ggsave("figures/38_milo_all_cells.pdf", p_all, width = 8, height = 6)




# 方法三：使用Ro/e方法分析并比较
library(data.table)
library(reshape2)
library(plyr)
library(ggplot2)

# 定义OR分析函数
test.dist.table <- function(count.dist, min.rowSum=0) {
  count.dist <- count.dist[rowSums(count.dist) >= min.rowSum, , drop=F]
  sum.col <- colSums(count.dist)
  sum.row <- rowSums(count.dist)
  count.dist.tb <- as.data.frame(count.dist)
  setDT(count.dist.tb, keep.rownames=T)
  count.dist.melt.tb <- melt(count.dist.tb, id.vars="rn")
  colnames(count.dist.melt.tb) <- c("rid", "cid", "count")
  count.dist.melt.ext.tb <- as.data.table(ldply(seq_len(nrow(count.dist.melt.tb)), function(i) {
    this.row <- count.dist.melt.tb$rid[i]
    this.col <- count.dist.melt.tb$cid[i]
    this.c <- count.dist.melt.tb$count[i]
    other.col.c <- sum.col[this.col] - this.c
    this.m <- matrix(c(this.c,
                       sum.row[this.row] - this.c,
                       other.col.c,
                       sum(sum.col) - sum.row[this.row] - other.col.c),
                     ncol=2)
    res.test <- fisher.test(this.m)
    data.frame(rid=this.row,
               cid=this.col,
               p.value=res.test$p.value,
               OR=res.test$estimate)
  }))
  count.dist.melt.ext.tb <- merge(count.dist.melt.tb, count.dist.melt.ext.tb,
                                  by=c("rid", "cid"))
  return(count.dist.melt.ext.tb)
}

# 计算和绘制OR结果的函数
calculate_plot_OR <- function(data) {
  cellInfo.tb = data.table(data@meta.data)
  meta.cluster = cellInfo.tb$celltype
  cellInfo.tb$meta.cluster = as.character(meta.cluster)
  loc = cellInfo.tb$Itaconate_group
  
  if(is.factor(loc)) {
    cellInfo.tb$loc = loc
  } else {
    cellInfo.tb$loc = as.factor(loc)
  }
  
  loc.avai.vec <- levels(cellInfo.tb[["loc"]])
  count.dist <- unclass(cellInfo.tb[, table(meta.cluster, loc)])[, loc.avai.vec]
  freq.dist <- sweep(count.dist, 1, rowSums(count.dist), "/")
  freq.dist.bin <- floor(freq.dist * 100 / 10)
  
  count.dist.melt.ext.tb <- test.dist.table(count.dist)
  p.dist.tb <- dcast(count.dist.melt.ext.tb, rid ~ cid, value.var="p.value")
  test <- dcast(count.dist.melt.ext.tb, rid ~ cid, value.var="OR")
  
  # 确保OR值有效
  test <- test[is.finite(test$High), ]
  test <- test[is.finite(test$Low), ]
  
  # 对每个细胞类型，只保留较大的OR值，并将较小的设为0
  for (i in 1:length(test$rid)) {
    ifelse(test$High[[i]] > test$Low[[i]], test$Low[[i]] <- 0, test$High[[i]] <- 0)
  }
  
  test <- melt(test)
  test <- test[test$value > 0, ]
  colnames(test) <- c('celltype', 'Itaconate_group', 'OR')
  
  # 将Low组的OR值设为负值
  for (i in 1:length(test$celltype)) {
    if (test$Itaconate_group[i] == 'Low') {
      test$OR[i] = 0 - test$OR[i]
    }
  }
  
  # 按OR值排序
  test <- test[order(test$OR, decreasing = TRUE), ]
  test$celltype <- factor(test$celltype, levels = test$celltype)
  
  # 绘制图形
  p <- ggplot(test, aes(x=celltype, y=OR)) +
    geom_bar(stat="identity", width=0.1) +
    geom_point(size=6, aes(color=Itaconate_group, fill=Itaconate_group)) +
    scale_color_manual(values = c("High" = "#D8383A", "Low" = "dodgerblue4")) +
    scale_fill_manual(values = c("High" = "#D8383A", "Low" = "dodgerblue4")) +
    theme_classic() +
    ylab("OR") +
    xlab("Cell Type") +
    theme(axis.text.x = element_text(size = 6, angle = -45, hjust=-0.03, vjust = 0.3),
          axis.text.y = element_text(size = 8))
  
  return(list(plot = p, data = test,count.dist.melt.ext.tb=count.dist.melt.ext.tb))
}

# 应用于所有细胞
all_or_results <- calculate_plot_OR(mydata)
count.dist.melt.ext.tb=all_or_results$count.dist.melt.ext.tb
ggsave("figures/38_OR_all_cells.pdf", all_or_results$plot, width = 8, height = 6)



# 附加可视化：热图展示细胞丰度差异
library(pheatmap)
library(RColorBrewer)

# 准备热图数据
cell_counts <- table(mydata$celltype, mydata$Itaconate_group)
cell_props <- prop.table(cell_counts, margin = 2) * 100  # 转换为百分比

# 计算高低AM组之间的差异（高组 - 低组）
cell_diff <- cell_props[, "High"] - cell_props[, "Low"]

# 按差异排序
cell_order <- names(sort(cell_diff, decreasing = TRUE))
cell_props_ordered <- cell_props[cell_order, ]
if (dev.cur() > 1) dev.off()
# 绘制热图
pdf("figures/38_celltype_proportion_heatmap.pdf", width = 8, height = 6)
pheatmap(cell_props_ordered, 
         color = colorRampPalette(rev(brewer.pal(n = 7, name = "RdBu")))(100),
         cluster_rows = FALSE, 
         cluster_cols = FALSE,
         display_numbers = TRUE,
         number_format = "%.1f",
         main = "Cell Type Proportions (%)",
         fontsize_row = 8,
         angle_col = 0)
dev.off()


# 统计检验分析
library(stats)

# 对每个细胞类型进行卡方检验或Fisher精确检验
cell_types <- unique(mydata$celltype)
test_results <- data.frame(
  celltype = character(),
  p_value = numeric(),
  method = character(),
  stringsAsFactors = FALSE
)

for (ct in cell_types) {
  # 创建2x2列联表：细胞类型 vs AM组
  cont_table <- table(mydata$celltype == ct, mydata$Itaconate_group)
  
  # 根据期望频数选择合适的检验方法
  if (min(cont_table) < 5 || nrow(cont_table) < 2 || ncol(cont_table) < 2) {
    # 使用Fisher精确检验
    test <- fisher.test(cont_table)
    method <- "Fisher's Exact Test"
  } else {
    # 使用卡方检验
    test <- chisq.test(cont_table)
    method <- "Chi-squared Test"
  }
  
  # 保存结果
  test_results <- rbind(test_results, data.frame(
    celltype = ct,
    p_value = test$p.value,
    method = method,
    stringsAsFactors = FALSE
  ))
}

# 进行多重检验校正
test_results$p_adjusted <- p.adjust(test_results$p_value, method = "BH")

# 按校正后的p值排序
test_results <- test_results[order(test_results$p_adjusted), ]

# 添加显著性标志
test_results$significance <- ifelse(test_results$p_adjusted < 0.05, "*", "")
test_results$significance[test_results$p_adjusted < 0.01] <- "**"
test_results$significance[test_results$p_adjusted < 0.001] <- "***"

# 保存统计结果
write.csv(test_results, "celltype_statistical_tests.csv", row.names = FALSE)

# 绘制显著性结果
sig_results <- test_results[test_results$p_adjusted < 0.05, ]
if(nrow(sig_results) > 0) {
  p_sig <- ggplot(sig_results, aes(x = reorder(celltype, -p_adjusted), y = -log10(p_adjusted))) +
    geom_bar(stat = "identity", fill = "steelblue") +
    geom_text(aes(label = significance), vjust = -0.5) +
    coord_flip() +
    labs(x = "Cell Type", y = "-log10(adjusted p-value)", 
         title = "Significantly Different Cell Types between High and Low AM Groups") +
    theme_minimal() +
    theme(axis.text.y = element_text(size = 8))
  
  ggsave("figures/38_significant_celltypes.pdf", p_sig, width = 10, height = 8)
}
if (dev.cur() > 1) dev.off()


# miloR相关可视化增强


# 1.2 显示显著差异的社区 - 火山图
da_volcano <- ggplot(all_da_results, aes(x = logFC, y = -log10(SpatialFDR))) +
  geom_point(aes(color = SpatialFDR < 0.1, size = -log10(SpatialFDR))) +
  scale_color_manual(values = c("grey", "red")) +
  geom_hline(yintercept = -log10(0.1), linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(x = "Log Fold Change", y = "-log10(FDR)", 
       title = "Volcano Plot of Differential Abundance") +
  theme_bw() +
  theme(legend.position = "none")
ggsave("figures/38_milo_volcano_plot.pdf", da_volcano, width = 8, height = 6)

# 1.3 带细胞类型标签的火山图
da_volcano_labeled <- ggplot(all_da_results, aes(x = logFC, y = -log10(SpatialFDR))) +
  geom_point(aes(color = celltype, size = -log10(SpatialFDR))) +
  geom_hline(yintercept = -log10(0.1), linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(x = "Log Fold Change", y = "-log10(FDR)", 
       title = "Volcano Plot with Cell Type Labels") +
  theme_bw() +
  theme(legend.position = "right")
ggsave("figures/38_milo_volcano_labeled.pdf", da_volcano_labeled, width = 8, height = 6)


# 1.6 使用UMAP展示neighborhood graph
if(exists("traj_milo") && "UMAP" %in% reducedDimNames(traj_milo)) {
  # UMAP可视化
  umap_pl <- scater::plotReducedDim(traj_milo, dimred = "UMAP", 
                                    color_by = "celltype",
                                    point_size = 0.5) + 
    guides(color = guide_legend(override.aes = list(size = 3))) +
    theme(legend.position = "right") +
    ggtitle("Cell Type Distribution in UMAP")
  
  # Neighborhood graph可视化
  if(requireNamespace("igraph", quietly = TRUE)) {
    set.seed(42)  # 确保结果可重复
    nh_graph_pl <- miloR::plotNhoodGraphDA(traj_milo, da_results, 
                                           layout = "UMAP", 
                                           alpha = 0.1) +
      ggtitle("Differential Abundance in Neighborhood Graph")
    
    # 组合图
    library(patchwork)
    combined_graph <- umap_pl + nh_graph_pl + plot_layout(guides = "collect")
    ggsave("figures/38_milo_umap_nhgraph_combined.pdf", combined_graph, width = 16, height = 8)
  }
}
if (dev.cur() > 1) dev.off()


# Ro/e方法相关可视化增强
# 2.1 增强版OR点图 - 添加p值和置信区间
# 从all_or_results中提取数据
or_data <- all_or_results$data

# 从count_dist_melt_ext_tb中提取p值
or_data$p_value <- count.dist.melt.ext.tb$p.value[match(paste0(or_data$celltype, or_data$Itaconate_group), 
                                                        paste0(count.dist.melt.ext.tb$rid, count.dist.melt.ext.tb$cid))]

# 添加显著性标记
or_data$significance <- ifelse(or_data$p_value < 0.001, "***",
                               ifelse(or_data$p_value < 0.01, "**",
                                      ifelse(or_data$p_value < 0.05, "*", "")))

# 增强版OR图
p_or_enhanced <- ggplot(or_data, aes(x = celltype, y = OR)) +
  geom_bar(stat = "identity", width = 0.1) +
  geom_point(size = 6, aes(color = Itaconate_group, fill = Itaconate_group)) +
  scale_color_manual(values = c("High" = "#D8383A", "Low" = "dodgerblue4")) +
  scale_fill_manual(values = c("High" = "#D8383A", "Low" = "dodgerblue4")) +
  geom_text(aes(label = significance), vjust = ifelse(or_data$OR > 0, -0.5, 1.5), size = 5) +
  theme_classic() +
  ylab("Odds Ratio") +
  xlab("Cell Type") +
  ggtitle("Odds Ratio of Cell Types") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        axis.text.y = element_text(size = 8))
ggsave("figures/38_OR_enhanced_plot.pdf", p_or_enhanced, width = 8, height = 6)
library(ggrepel)



# 2.4 OR值按细胞类型分组的热图
# 创建OR矩阵，每行是一个细胞类型，列是High/Low
or_matrix <- reshape2::dcast(or_data, celltype ~ Itaconate_group, value.var = "OR")
rownames(or_matrix) <- or_matrix$celltype
or_matrix <- or_matrix[, -1]
or_matrix_filled <- or_matrix
or_matrix_filled[is.na(or_matrix_filled)] <- 0

# 提取p值矩阵
p_matrix <- reshape2::dcast(or_data, celltype ~ Itaconate_group, value.var = "p_value")
rownames(p_matrix) <- p_matrix$celltype
p_matrix <- p_matrix[, -1]
p_matrix[is.na(p_matrix)] <- 1

# 创建注释标记矩阵
sig_matrix <- matrix("", nrow = nrow(p_matrix), ncol = ncol(p_matrix))
sig_matrix[p_matrix < 0.05] <- "*"
sig_matrix[p_matrix < 0.01] <- "**"
sig_matrix[p_matrix < 0.001] <- "***"
rownames(sig_matrix) <- rownames(p_matrix)
colnames(sig_matrix) <- colnames(p_matrix)

# 使用ComplexHeatmap绘制热图
library(ComplexHeatmap)
library(circlize)

# 设置颜色映射
col_fun <- colorRamp2(c(min(or_matrix_filled, na.rm = TRUE), 
                        0, 
                        max(or_matrix_filled, na.rm = TRUE)), 
                      c("blue", "white", "red"))
if (dev.cur() > 1) dev.off()
if (dev.cur() > 1) dev.off()
# 创建热图
pdf("figures/38_OR_heatmap_with_significance.pdf", width = 4, height = 6)
Heatmap(as.matrix(or_matrix_filled),
        name = "Odds Ratio",
        col = col_fun,
        rect_gp = gpar(col = "white", lwd = 0.5),
        cell_fun = function(j, i, x, y, width, height, fill) {
          if(!is.na(or_matrix_filled[i, j]) && sig_matrix[i, j] != "") {
            grid.text(sig_matrix[i, j], x, y, gp = gpar(fontsize = 12))
          }
        },
        row_names_gp = gpar(fontsize = 10),
        column_names_gp = gpar(fontsize = 10),
        heatmap_legend_param = list(title = "Odds Ratio"),
        row_title = "Cell Type")
dev.off()


# 结合miloR和OR结果的可视化
# 3.1 比较miloR和OR方法的结果散点图
# 为每个细胞类型计算平均logFC
cell_avg_logFC <- aggregate(logFC ~ celltype, data = all_da_results, FUN = mean)

# 为每个细胞类型获取OR值
cell_or <- or_data
# 确保每个细胞类型只有一个OR值（如果有多个，取绝对值最大的）
cell_or_max <- aggregate(OR ~ celltype, data = cell_or, FUN = function(x) x[which.max(abs(x))])

# 合并数据
comparison_data <- merge(cell_avg_logFC, cell_or_max, by = "celltype", all = TRUE)
comparison_data[is.na(comparison_data)] <- 0

# # 绘制散点图
# p_method_comparison <- ggplot(comparison_data, aes(x = OR, y = logFC)) +
#   geom_point(aes(color = sign(OR) == sign(logFC)), size = 3) +
#   geom_text_repel(aes(label = celltype), size = 3, max.overlaps = 15) +
#   geom_hline(yintercept = 0, linetype = "dashed") +
#   geom_vline(xintercept = 0, linetype = "dashed") +
#   scale_color_manual(values = c("FALSE" = "red", "TRUE" = "blue"),
#                      name = "Direction Agreement") +
#   labs(x = "Odds Ratio (OR method)", y = "Log Fold Change (miloR)", 
#        title = "Comparison of miloR and OR Methods") +
#   theme_bw()
# ggsave("method_comparison_scatter.pdf", p_method_comparison, width = 12, height = 10)

# 准备一个包含三种方法结果的数据框
# 直接比较方法的结果
direct_comparison <- cell_diff
direct_comparison=as.data.frame(direct_comparison)
direct_comparison$celltype=rownames(direct_comparison)
colnames(direct_comparison) <- c("direct_diff", "celltype")

# 合并所有结果
all_methods <- merge(comparison_data, direct_comparison, by = "celltype", all = TRUE)
all_methods[is.na(all_methods)] <- 0

# 将数据转为长格式
all_methods_long <- all_methods %>%
  tidyr::pivot_longer(cols = c("logFC", "OR", "direct_diff"),
                      names_to = "Method",
                      values_to = "Value") %>%
  mutate(Method = factor(Method, levels = c("logFC", "OR", "direct_diff"),
                         labels = c("miloR", "Odds Ratio", "Direct Comparison")))

# 创建分面条形图
p_all_methods <- ggplot(all_methods_long, aes(x = reorder(celltype, Value), y = Value)) +
  geom_bar(stat = "identity", aes(fill = Value > 0)) +
  scale_fill_manual(values = c("TRUE" = "#D8383A", "FALSE" = "dodgerblue4"), guide = "none") +
  facet_wrap(~ Method, scales = "free_y", ncol = 1) +
  coord_flip() +
  labs(x = "Cell Type", y = "Value", 
       title = "Comparison of All Methods") +
  theme_bw() +
  theme(strip.background = element_rect(fill = "lightgray"),
        strip.text = element_text(size = 12, face = "bold"),plot.title = element_text(hjust = 0.5))
ggsave("figures/39_all_methods_comparison.pdf", p_all_methods, width = 8, height = 12)



# 4.3 所有细胞类型按照综合得分排序的图
# 计算综合得分 - 标准化每种方法的值并求和
all_methods$scaled_logFC <- scale(all_methods$logFC)[,1]
all_methods$scaled_OR <- scale(all_methods$OR)[,1]
all_methods$scaled_direct <- scale(all_methods$direct_diff)[,1]
all_methods$composite_score <- all_methods$scaled_logFC + all_methods$scaled_OR + all_methods$scaled_direct

# 绘制综合得分排序图
p_composite <- ggplot(all_methods, aes(x = reorder(celltype, composite_score), y = composite_score)) +
  geom_bar(stat = "identity", aes(fill = composite_score > 0)) +
  scale_fill_manual(values = c("TRUE" = "#D8383A", "FALSE" = "dodgerblue4"), guide = "none") +
  coord_flip() +
  labs(x = "Cell Type", y = "Composite Score", 
       title = "Cell Types Ranked by Composite Score from All Methods") +
  theme_minimal()
ggsave("figures/39_composite_score_ranking.pdf", p_composite, width = 8, height = 6)

# 4.4 贡献堆叠图 - 显示每种方法对综合得分的贡献
# 修复贡献堆叠图错误
# 首先确保我们有一个可以在分组操作中使用的composite_score列
all_methods_contrib <- all_methods %>%
  dplyr::select(celltype, scaled_logFC, scaled_OR, scaled_direct, composite_score) %>%
  tidyr::pivot_longer(cols = c("scaled_logFC", "scaled_OR", "scaled_direct"),
                      names_to = "Method",
                      values_to = "Contribution") %>%
  mutate(Method = factor(Method, levels = c("scaled_logFC", "scaled_OR", "scaled_direct"),
                         labels = c("miloR", "Odds Ratio", "Direct Comparison")))

# 现在使用内部的composite_score进行排序
p_contributions <- ggplot(all_methods_contrib, 
                          aes(x = reorder(celltype, composite_score), 
                              y = Contribution, fill = Method)) +
  geom_bar(stat = "identity", position = "stack") +
  coord_flip() +
  scale_fill_brewer(palette = "Set1") +
  labs(x = "Cell Type", y = "Contribution to Composite Score", 
       title = "Contribution of Each Method to Composite Score") +
  theme_bw()
ggsave("figures/39_method_contributions.pdf", p_contributions, width = 8, height = 6)

# 创建展示Ro/e结果的热图，使用圆圈表示，大小表示p值，颜色表示OR值
# 准备数据
or_data_for_heatmap <- all_or_results$data
# 确保数据有p值
or_data_for_heatmap$p_value <- count.dist.melt.ext.tb$p.value[match(paste0(or_data_for_heatmap$celltype, or_data_for_heatmap$Itaconate_group), 
                                                                    paste0(count.dist.melt.ext.tb$rid, count.dist.melt.ext.tb$cid))]

# 为了展示热图，我们需要创建一个矩阵形式的数据
or_matrix_data <- reshape2::dcast(or_data_for_heatmap, celltype ~ Itaconate_group, value.var = "OR")
rownames(or_matrix_data) <- or_matrix_data$celltype
or_matrix_data <- or_matrix_data[, -1]  # 移除celltype列

# 对应的p值矩阵
p_matrix_data <- reshape2::dcast(or_data_for_heatmap, celltype ~ Itaconate_group, value.var = "p_value")
rownames(p_matrix_data) <- p_matrix_data$celltype
p_matrix_data <- p_matrix_data[, -1]  # 移除celltype列

# 使用ggplot2创建圆圈热图
# 首先将数据转为长格式
or_long <- or_matrix_data %>%
  as.data.frame() %>%
  tibble::rownames_to_column("celltype") %>%
  tidyr::pivot_longer(cols = c("High", "Low"), 
                      names_to = "Itaconate_group", 
                      values_to = "OR")

p_long <- p_matrix_data %>%
  as.data.frame() %>%
  tibble::rownames_to_column("celltype") %>%
  tidyr::pivot_longer(cols = c("High", "Low"), 
                      names_to = "Itaconate_group", 
                      values_to = "p_value")

# 合并OR和p值数据
combined_long <- or_long %>%
  left_join(p_long, by = c("celltype", "Itaconate_group"))

# 创建圆圈热图
# 计算-log10(p)值作为圆圈大小
combined_long$neg_log10_p <- -log10(combined_long$p_value)
combined_long$neg_log10_p[is.infinite(combined_long$neg_log10_p)] <- max(combined_long$neg_log10_p[is.finite(combined_long$neg_log10_p)]) + 1

# 为了使展示更加清晰，我们需要调整单元格的大小，创建一个格子图
p_or_circle_heatmap <- ggplot(combined_long, aes(x = Itaconate_group, y = celltype)) +
  # 添加格子背景
  geom_tile(color = "black", fill = "white", size = 0.5) +
  # 添加圆圈，大小表示-log10(p)，颜色表示OR
  geom_point(aes(size = neg_log10_p, color = OR), alpha = 0.8) +
  # 调整颜色映射
  scale_color_gradient2(low = "dodgerblue4", mid = "white", high = "#D8383A", 
                        midpoint = 0, 
                        name = "Odds Ratio") +
  # 调整大小映射
  scale_size_continuous(name = "-log10(p-value)", 
                        range = c(1, 10), 
                        breaks = c(1, 2, 3, 4, 5), 
                        labels = c("0.1", "0.01", "0.001", "0.0001", "0.00001")) +
  # 调整标签和主题
  labs(x = "AM Group", y = "Cell Type", 
       title = "Odds Ratio and Significance by Cell Type and AM Group") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5, size = 12),
        axis.text.y = element_text(size = 10),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right")

ggsave("figures/38_OR_circle_heatmap.pdf", p_or_circle_heatmap, width = 8, height = 6)


# 最后，创建一个更简洁的气泡图版本，特别适合发表
# 这个版本更加聚焦于关键信息
p_or_bubble_publication <- ggplot(combined_long, aes(x = Itaconate_group, y = reorder(celltype, OR))) +
  # 添加背景网格
  geom_tile(fill = "white", color = "grey90") +
  # 添加气泡
  geom_point(aes(size = neg_log10_p, fill = OR), shape = 21, color = "black") +
  # 调整填充颜色
  scale_fill_gradient2(low = "dodgerblue4", mid = "white", high = "#D8383A", 
                       midpoint = 0, 
                       name = "Odds Ratio") +
  # 调整大小
  scale_size_continuous(name = "-log10(p-value)", 
                        range = c(2, 12),
                        breaks = c(1, 2, 3, 4, 5), 
                        labels = c("0.1", "0.01", "0.001", "0.0001", "0.00001")) +
  # 添加显著性标记
  geom_text(data = subset(combined_long, p_value < 0.05),
            aes(label = ifelse(p_value < 0.001, "***",
                               ifelse(p_value < 0.01, "**", "*"))),
            size = 3, position = position_nudge(y = 0.2)) +
  # 调整主题
  labs(x = "Group", y = "Cell Type", 
       title = "Cell Type Enrichment") +
  theme_minimal() +
  theme(axis.text.x = element_text(size = 12, face = "bold"),
        axis.text.y = element_text(size = 10),
        panel.grid = element_blank(),
        legend.position = "right",
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5))

ggsave("figures/38_OR_bubble_plot_publication.pdf", p_or_bubble_publication, width = 8, height = 6)











