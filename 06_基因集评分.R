
# ============================================================================
rm(list = ls())
# 首先运行环境配置脚本
source("00_环境配置.R")

# 打印脚本开始信息
message("============================================")
message("开始基因集评分分析...")
message("============================================")

# ============================================================================
# 第一部分: 加载数据
# ============================================================================

message("\n[步骤1] 正在加载数据...")

# 读取Seurat对象
sce.all <- qs::qread("data/sce.all.qs")

# 打印数据基本信息
message(paste0("  数据维度: ", dim(sce.all)[1], " 基因 x ", dim(sce.all)[2], " 细胞"))
message(paste0("  细胞类型数: ", length(unique(sce.all$celltype))))

# 设置默认分组为细胞类型
Idents(sce.all) <- sce.all$celltype

message("✓ 数据加载完成")

# ============================================================================
# 第二部分: 加载并处理Hallmark基因集
# ============================================================================

message("\n[步骤2] 正在加载Hallmark基因集...")

# Hallmark基因集简介：
# MSigDB Hallmark基因集包含50个精心挑选的通路
# 每个通路代表一个重要的生物学过程或状态
# 包括：代谢、免疫、信号通路、细胞周期等

# 使用getGmt函数读取GMT格式的基因集文件
# GMT (Gene Matrix Transposed) 是一种常用的基因集文件格式
genesets <- getGmt("h.all.v2023.2.Hs.symbols.gmt")

message(paste0("  加载的Hallmark基因集数量: ", length(genesets)))

# 将基因集从GeneSetCollection对象转换为列表格式
# 这样更便于后续的AddModuleScore函数使用
gene_set_list <- list()
for (i in 1:length(genesets)) {
  # 提取每个基因集的基因ID
  gene_set_list[[i]] <- genesets[[i]]@geneIds
  # 设置基因集的名称
  names(gene_set_list)[i] <- genesets[[i]]@setName
}

message(paste0("  基因集转换完成，共 ", length(gene_set_list), " 个通路"))
message(paste0("  示例通路: ", paste(head(names(gene_set_list), 3), collapse = ", ")))

message("✓ Hallmark基因集加载完成")

# ============================================================================
# 第三部分: 计算Hallmark基因集评分
# ============================================================================

message("\n[步骤3] 正在计算Hallmark基因集评分...")
message("  (这可能需要几分钟时间，请耐心等待...)")

# AddModuleScore函数说明：
# 该函数为每个细胞计算基因集的评分
# 原理：
# 1. 对基因集中的基因表达值求平均
# 2. 减去随机选取的对照基因的平均表达值
# 3. 得到该基因集在每个细胞中的富集程度

# 记录开始时间
start_time <- Sys.time()

# 计算Hallmark基因集评分
sce.all <- AddModuleScore(
  object = sce.all,              # Seurat对象
  features = gene_set_list,      # 基因集列表
  name = names(gene_set_list),   # 基因集名称
  seed = 42                      # 随机种子，确保结果可重复
)

# 记录结束时间并计算耗时
end_time <- Sys.time()
time_taken <- difftime(end_time, start_time, units = "mins")

message(paste0("\n✓ Hallmark评分计算完成! 耗时: ", round(time_taken, 2), " 分钟"))

# AddModuleScore函数会在meta.data中添加新列
# 列名为: 原始名称 + 数字后缀（如 "HALLMARK_ADIPOGENESIS1"）
# 我们需要清理这些列名

# 找到第一个Hallmark评分列的位置
num <- which(colnames(sce.all@meta.data) == paste0(names(gene_set_list)[1], "1"))

# 加载简化的Hallmark通路名称
# hallmarkname.RDATA包含50个简化的通路名称
load("hallmarkname.RDATA")

message(paste0("  加载的Hallmark名称数量: ", length(hallmarkname)))

# 重命名评分列为简化的通路名称
# 从第2个评分列开始到第51个（共50个通路）
colnames(sce.all@meta.data)[(num + 1):(num + 50)] <- hallmarkname

# 处理第一个评分列的名称（去除数字后缀）
colnames(sce.all@meta.data)[num] <- gsub("\\d+$", "", colnames(sce.all@meta.data)[num])

message("✓ 列名清理完成")

# 提取所有Hallmark评分到矩阵
# 行=通路，列=细胞
gsvascore <- sce.all@meta.data[, hallmarkname]
gsvascore <- as.data.frame(t(gsvascore))

# 保存GSVA评分矩阵
write.csv(
  as.data.frame(t(gsvascore)),
  "tables/GSVAscore.csv",
  row.names = TRUE
)
message("✓ Hallmark评分矩阵已保存至: tables/GSVAscore.csv")

# ============================================================================
# 第四部分: 加载并评分Itaconate基因集
# ============================================================================

message("\n[步骤4] 正在计算Itaconate基因集评分...")

# Itaconate（衣康酸）代谢通路简介：
# - 衣康酸是三羧酸循环的中间代谢产物
# - 在免疫细胞（特别是巨噬细胞）中具有重要的调控作用
# - 可以调节炎症反应、抗菌活性等

# 设置基因集名称
genesetname <- "Itaconate"

# 读取Itaconate基因集GMT文件
Itaconate_gmt <- getGmt(paste0(genesetname, ".gmt"))

# 提取基因集中的基因名称
genename <- Itaconate_gmt@.Data[[1]]@geneIds

# message(paste0("  Itaconate基因集包含 ", length(genename), " 个基因"))
# message(paste0("  基因: ", paste(genename, collapse = ", ")))

# # 计算Itaconate基因集评分
# sce.all <- AddModuleScore(
#   object = sce.all,
#   features = list(genename),     # 将基因列表包装为列表
#   name = genesetname,
#   seed = 42
# )
# 
# # AddModuleScore会添加名为"Itaconate1"的列
# # 我们将其重命名为"Itaconate"
# colnames(sce.all@meta.data)[which(colnames(sce.all@meta.data) == paste0(genesetname, "1"))] <- genesetname

message("✓ Itaconate评分计算完成")

# ============================================================================
# 第五部分: 根据Itaconate评分分组
# ============================================================================

message("\n[步骤5] 正在根据Itaconate评分分组...")

# 计算Itaconate评分的中位数
Itaconate_median <- median(sce.all$Itaconate)

message(paste0("  Itaconate评分中位数: ", round(Itaconate_median, 4)))
message(paste0("  Itaconate评分范围: ", round(min(sce.all$Itaconate), 4),
               " 到 ", round(max(sce.all$Itaconate), 4)))

# 根据中位数将细胞分为High和Low两组
# 评分 >= 中位数: High组
# 评分 < 中位数: Low组
sce.all$group <- ifelse(
  sce.all$Itaconate >= Itaconate_median,
  "High",
  "Low"
)

# 将分组设置为因子，并指定水平顺序（Low在前，High在后）
sce.all$group <- factor(sce.all$group, levels = c("Low", "High"))

# 统计两组的细胞数
group_counts <- table(sce.all$group)
message("\n  分组结果:")
message(paste0("    Low组: ", group_counts["Low"], " 个细胞 (",
               round(group_counts["Low"]/ncol(sce.all)*100, 2), "%)"))
message(paste0("    High组: ", group_counts["High"], " 个细胞 (",
               round(group_counts["High"]/ncol(sce.all)*100, 2), "%)"))

message("✓ 细胞分组完成")

# ============================================================================
# 第六部分: Itaconate基因表达可视化
# ============================================================================

message("\n[步骤6] 正在生成Itaconate基因表达可视化...")

# 6.1 DotPlot展示Itaconate基因在各细胞类型中的表达
message("  生成Itaconate基因DotPlot...")

pdf("figures/28_Itaconate_genes_dotplot.pdf", height = 14, width = 6)

# DotPlot参数说明：
# - features: 要展示的基因列表
# - assay: 使用RNA assay的数据
# - coord_flip(): 翻转坐标轴，使基因在y轴上
DotPlot(
  sce.all,
  features = genename,
  assay = 'RNA'
) +
  coord_flip() +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    axis.text.y = element_text(hjust = 1, vjust = 0.5),
    axis.text.x = element_text(hjust = 1, vjust = 1, angle = 45),
    axis.title.x = element_text(margin = margin(t = 10)),
    axis.title.y = element_text(margin = margin(r = 10)),
    plot.title = element_text(hjust = 0.5, face = "bold")
  ) +
  labs(x = NULL, y = NULL) +
  guides(size = guide_legend(order = 3)) +
  scale_color_gradientn(
    values = seq(0, 1, 0.2),
    colours = c('#330066', '#336699', '#66CC66', '#FFCC33')
  ) +
  ggtitle("Itaconate Gene Expression")

dev.off()

message("✓ Itaconate基因DotPlot已保存至: figures/28_Itaconate_genes_dotplot.pdf")

# ============================================================================
# 第七部分: Itaconate评分在各细胞类型中的分布
# ============================================================================

message("\n[步骤7] 正在生成Itaconate评分分布图...")

# 准备数据：提取Itaconate评分和细胞类型信息
count <- sce.all@meta.data[, genesetname, drop = FALSE]
colnames(count) <- "geneset"
count$cluster <- as.character(Idents(sce.all))


# 计算每个 cluster 的中位数分数并排序
cluster_order <- count %>%
  dplyr::group_by(cluster) %>%
  dplyr::summarise(median_score = median(geneset, na.rm = TRUE)) %>%
  dplyr::arrange(median_score) %>%
  pull(cluster)

# 将 cluster 转换为因子并按照中位数排序
count$cluster <- factor(count$cluster, levels = cluster_order)

p1 <- ggplot(data = count, aes(x = cluster, y = geneset, fill = cluster)) +
  geom_boxplot(outlier.shape = 21, outlier.size = 1, alpha = 0.8) +
  ylab(label = "Itaconate Score") +
  xlab("Cell Type") +
  theme_classic() +
  theme(
    legend.position = 'none',
    axis.text.x = element_text(angle = 45, size = 10, hjust = 1, vjust = 1, colour = "black"),
    axis.text.y = element_text(colour = "black", size = 10),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.margin = margin(10, 10, 10, 40)
  ) +
  scale_fill_manual(values = mycolors) +  # 命名向量会自动匹配对应的颜色
  ggtitle("Itaconate Score by Cell Type")

ggsave("figures/29_Itaconate_score_by_celltype.pdf", p1, height = 6, width = 8)

message("✓ 箱线图已保存至: figures/29_Itaconate_score_by_celltype.pdf")


# 7.2 箱线图 - 按中位数排序
message("  生成箱线图（按评分排序）...")

# 重新计算中位数排序
cluster_order <- count %>%
  dplyr::group_by(cluster) %>%
  dplyr::summarise(median_score = median(geneset, na.rm = TRUE)) %>%
  dplyr::arrange(median_score) %>%
  pull(cluster)

# 更新因子顺序
count$cluster <- factor(count$cluster, levels = cluster_order)

# 绘制排序后的箱线图
p3 <- ggplot(data = count, aes(x = cluster, y = geneset, fill = cluster)) +
  geom_boxplot(outlier.shape = 21, outlier.size = 1.5, alpha = 0.8) +
  # stat_summary添加均值标记（白色菱形）
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 23,
    size = 3,
    fill = "white",
    color = "black"
  ) +
  ylab(label = "Itaconate Score") +
  xlab("Cell Type (ordered by median score)") +
  theme_classic() +
  theme(
    legend.position = 'none',
    axis.text.x = element_text(angle = 45, size = 10, hjust = 1, vjust = 1, colour = "black"),
    axis.text.y = element_text(colour = "black", size = 10),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    panel.grid.major.y = element_line(color = "grey90", size = 0.3),
    plot.margin = margin(10, 10, 10, 50)
  ) +
  scale_fill_viridis_d(option = "turbo") +
  ggtitle("Itaconate Score by Cell Type (Ordered)")

ggsave("figures/30_Itaconate_score_by_celltype_ordered.pdf", p3, height = 6, width = 8)

message("✓ 排序箱线图已保存至: figures/30_Itaconate_score_by_celltype_ordered.pdf")

# ============================================================================
# 第八部分: Itaconate评分的UMAP可视化
# ============================================================================

message("\n[步骤8] 正在生成Itaconate评分UMAP图...")

# 8.1 Itaconate评分的UMAP图
message("  生成Itaconate评分UMAP图...")

pdf("figures/31_Itaconate_score_umap.pdf", width = 9, height = 6)

# FeaturePlot在UMAP上展示Itaconate评分的分布
# 颜色深浅代表评分高低
FeaturePlot(
  sce.all,
  features = c(genesetname),
  reduction = "umap",
  raster = FALSE,
  cols = viridis(100)
) +
  ggtitle("Itaconate Score Distribution") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

dev.off()

message("✓ Itaconate评分UMAP图已保存至: figures/31_Itaconate_score_umap.pdf")

# 8.2 组合UMAP图：细胞类型 + Itaconate评分 + 分组
message("  生成组合UMAP图...")

pdf("figures/32_combined_umap_celltype_score_group.pdf", width = 18, height = 6)

# 图1: 细胞类型
p1 <- DimPlot(
  sce.all,
  reduction = "umap",
  label = FALSE,
  group.by = "celltype",
  repel = TRUE,
  raster = FALSE,
  cols = mycolors
) +
  ggtitle("Cell Types") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# 图2: Itaconate评分
p2 <- FeaturePlot(
  sce.all,
  features = c(genesetname),
  reduction = "umap",
  cols = viridis(100),
  raster = FALSE
) +
  ggtitle("Itaconate Score") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# 图3: High/Low分组
p3 <- DimPlot(
  sce.all,
  reduction = "umap",
  group.by = "group",
  cols = group_colors,       # 使用全局定义的分组配色
  raster = FALSE
) +
  ggtitle("Itaconate Groups (High/Low)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# 使用patchwork包组合三个图
print(p1 | p2 | p3)

dev.off()

message("✓ 组合UMAP图已保存至: figures/32_combined_umap_celltype_score_group.pdf")

# ============================================================================
# 第九部分: 分组统计分析
# ============================================================================

message("\n[步骤9] 正在进行分组统计分析...")

# 9.1 计算每个细胞类型在High/Low组中的分布
celltype_group <- table(sce.all$celltype, sce.all$group)
celltype_group_df <- as.data.frame.matrix(celltype_group)

# 添加总计和比例
celltype_group_df$Total <- rowSums(celltype_group_df)
celltype_group_df$High_Percentage <- round(celltype_group_df$High / celltype_group_df$Total * 100, 2)
celltype_group_df$Low_Percentage <- round(celltype_group_df$Low / celltype_group_df$Total * 100, 2)

# 保存统计表
write.csv(
  celltype_group_df,
  "tables/celltype_by_Itaconate_group.csv",
  row.names = TRUE
)
message("✓ 细胞类型分组统计已保存至: tables/celltype_by_Itaconate_group.csv")

# 9.2 计算每个细胞类型的Itaconate评分统计量
Itaconate_stats <- sce.all@meta.data %>%
  dplyr::group_by(celltype) %>%
  dplyr::summarise(
    Mean = round(mean(Itaconate), 4),
    Median = round(median(Itaconate), 4),
    SD = round(sd(Itaconate), 4),
    Min = round(min(Itaconate), 4),
    Max = round(max(Itaconate), 4),
    Count = n()
  ) %>%
  dplyr::arrange(desc(Median))

# 保存统计表
write.csv(
  Itaconate_stats,
  "tables/Itaconate_score_statistics.csv",
  row.names = FALSE
)
message("✓ Itaconate评分统计已保存至: tables/Itaconate_score_statistics.csv")

# 打印统计摘要
message("\n  Itaconate评分统计摘要 (按中位数排序):")
print(Itaconate_stats)

# ============================================================================
# 第十部分: 保存更新后的Seurat对象
# ============================================================================

message("\n[步骤10] 正在保存更新后的数据...")

# 保存包含所有评分和分组信息的Seurat对象
qs::qsave(sce.all, file = "data/sce.all.qs")
message("✓ 更新后的Seurat对象已保存至: data/sce.all.qs")

# 保存元数据
phe <- sce.all@meta.data
save(phe, file = 'data/phe_by_markers.Rdata')
message("✓ 元数据已保存至: data/phe_by_markers.Rdata")

# ============================================================================
# 第十一部分: 生成分析摘要报告
# ============================================================================

message("\n[步骤11] 正在生成基因集评分分析摘要...")

# 创建摘要信息
geneset_summary <- c(
  "============================================",
  "基因集评分分析摘要",
  "============================================",
  paste0("分析时间: ", Sys.time()),
  "",
  "## Hallmark基因集",
  paste0("通路数量: ", length(hallmarkname)),
  paste0("评分方法: AddModuleScore"),
  "",
  "## Itaconate基因集",
  paste0("基因数量: ", length(genename)),
  paste0("基因列表: ", paste(genename, collapse = ", ")),
  paste0("评分范围: ", round(min(sce.all$Itaconate), 4), " 至 ", round(max(sce.all$Itaconate), 4)),
  paste0("评分中位数: ", round(Itaconate_median, 4)),
  "",
  "## 分组信息",
  paste0("分组依据: Itaconate评分中位数"),
  paste0("Low组细胞数: ", group_counts["Low"], " (", round(group_counts["Low"]/ncol(sce.all)*100, 2), "%)"),
  paste0("High组细胞数: ", group_counts["High"], " (", round(group_counts["High"]/ncol(sce.all)*100, 2), "%)"),
  "",
  "## 各细胞类型Itaconate评分统计",
  capture.output(print(Itaconate_stats)),
  "",
  "## 输出文件",
  "数据文件:",
  "  - data/sce.all.qs (包含所有评分)",
  "  - data/phe_by_markers.Rdata (元数据)",
  "  - tables/GSVAscore.csv (Hallmark评分矩阵)",
  "  - tables/celltype_by_Itaconate_group.csv",
  "  - tables/Itaconate_score_statistics.csv",
  "",
  "可视化文件:",
  "  - figures/28_Itaconate_genes_dotplot.pdf",
  "  - figures/29_Itaconate_score_by_celltype.pdf",
  "  - figures/30_Itaconate_score_by_celltype_ordered.pdf",
  "  - figures/31_Itaconate_score_umap.pdf",
  "  - figures/32_combined_umap_celltype_score_group.pdf",
  "============================================"
)

# 保存摘要到文本文件
writeLines(geneset_summary, "data/geneset_scoring_summary.txt")
message("✓ 基因集评分分析摘要已保存至: data/geneset_scoring_summary.txt")









