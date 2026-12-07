# ============================================================================
# 脚本名称: 09_干性分析.R
# 功能描述: 使用CytoTRACE进行细胞干性评分和High vs Low组比较
# 依赖脚本: 08_代谢通路分析.R
# 输入数据: data/sce.all.qs
# 输出数据:
#   - CytoTRACE干性评分
#   - High vs Low组干性比较
#   - 各种可视化图形
# 作者: 单细胞数据分析流程
# 创建日期: 2025
# ============================================================================

# 首先运行环境配置脚本
source("00_环境配置.R")

# 打印脚本开始信息
message("============================================")
message("开始细胞干性分析...")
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
message("\n  分组分布:")
print(table(sce.all$group))

message("✓ 数据加载完成")

# ============================================================================
# 第二部分: CytoTRACE干性评分
# ============================================================================

message("\n[步骤2] 正在计算CytoTRACE干性评分...")
message("  (由于细胞数量较大，将采用分批处理策略)")
message("  (这可能需要较长时间，请耐心等待...)")

# CytoTRACE简介：
# CytoTRACE (Cellular (Cyto) Trajectory Reconstruction Analysis using gene Counts and Expression)
# 是一种预测细胞分化潜能（干性）的计算方法
#
# 原理：
# - 基于基因表达的多样性（gene counts）
# - 细胞检测到的基因数越多，干性越高
# - CytoTRACE评分范围：0-1
#   - 接近1：高干性（未分化）
#   - 接近0：低干性（已分化）
#
# 为什么需要分批处理：
# - CytoTRACE对大数据集（>50,000细胞）内存需求很大
# - 分批处理可以避免内存溢出
# - 本数据集>70,000细胞，使用batch_size=15,000

# 2.1 定义分批处理函数
batch_cytotrace <- function(seurat_obj, batch_size = 15000) {
  # seurat_obj: Seurat对象
  # batch_size: 每批处理的细胞数

  all_cells <- colnames(seurat_obj)
  n_batches <- ceiling(length(all_cells) / batch_size)

  message(paste0("  总细胞数: ", length(all_cells)))
  message(paste0("  批次大小: ", batch_size))
  message(paste0("  批次数量: ", n_batches))

  batch_results <- list()

  for (i in 1:n_batches) {
    # 计算当前批次的细胞范围
    start_idx <- (i - 1) * batch_size + 1
    end_idx <- min(i * batch_size, length(all_cells))

    # 提取当前批次的细胞
    batch_cells <- all_cells[start_idx:end_idx]

    # 提取counts数据
    batch_counts <- GetAssayData(seurat_obj, slot = "counts", assay = "RNA")[, batch_cells]

    message(paste0("  处理批次 ", i, "/", n_batches,
                   " (细胞数: ", length(batch_cells), ")..."))

    # 运行CytoTRACE
    # 使用tryCatch捕获可能的错误
    batch_results[[i]] <- tryCatch(
      {
        CytoTRACE(as.matrix(batch_counts), ncores = 1)
      },
      error = function(e) {
        message(paste0("    批次 ", i, " 处理失败: ", e$message))
        return(NULL)
      }
    )
  }

  return(batch_results)
}

# 2.2 运行分批处理
message("\n开始分批运行CytoTRACE...")
start_time <- Sys.time()

batch_results <- batch_cytotrace(sce.all, batch_size = 15000)

end_time <- Sys.time()
time_taken <- difftime(end_time, start_time, units = "mins")

message(paste0("\n✓ CytoTRACE分批处理完成! 总耗时: ", round(time_taken, 2), " 分钟"))

# 2.3 整合分批结果
message("\n[步骤3] 正在整合分批结果...")

# 定义整合函数
integrate_batch_cytotrace <- function(seurat_obj, batch_results, batch_size = 15000) {
  all_cells <- colnames(seurat_obj)
  n_batches <- length(batch_results)

  # 初始化结果向量
  cytotrace_scores <- numeric(length(all_cells))
  cytotrace_ranks <- numeric(length(all_cells))
  names(cytotrace_scores) <- all_cells
  names(cytotrace_ranks) <- all_cells

  # 整合每个批次的结果
  for (i in 1:n_batches) {
    start_idx <- (i - 1) * batch_size + 1
    end_idx <- min(i * batch_size, length(all_cells))
    batch_cells <- all_cells[start_idx:end_idx]

    # 检查结果是否有效
    if (!is.null(batch_results[[i]]) && "CytoTRACE" %in% names(batch_results[[i]])) {
      # 提取CytoTRACE评分
      batch_scores <- batch_results[[i]]$CytoTRACE

      # 确保细胞名称匹配
      if (length(batch_scores) == length(batch_cells)) {
        names(batch_scores) <- batch_cells
        cytotrace_scores[batch_cells] <- batch_scores

        # 计算在该批次内的排名
        cytotrace_ranks[batch_cells] <- rank(-batch_scores)
      } else {
        warning(paste("批次", i, "大小不匹配"))
      }
    } else {
      warning(paste("批次", i, "结果无效"))
    }
  }

  return(list(scores = cytotrace_scores, ranks = cytotrace_ranks))
}

# 整合结果
integrated_results <- integrate_batch_cytotrace(sce.all, batch_results, batch_size = 15000)

# 添加到Seurat对象
sce.all$CytoTRACE <- integrated_results$scores
sce.all$CytoTRACE_rank <- integrated_results$ranks

# 计算全局排名
sce.all$CytoTRACE_global_rank <- rank(-sce.all$CytoTRACE)

message(paste0("✓ 结果整合完成，共 ", sum(sce.all$CytoTRACE > 0), " 个细胞有有效评分"))

# 统计摘要
message("\nCytoTRACE评分统计:")
message(paste0("  最小值: ", round(min(sce.all$CytoTRACE, na.rm = TRUE), 4)))
message(paste0("  最大值: ", round(max(sce.all$CytoTRACE, na.rm = TRUE), 4)))
message(paste0("  中位数: ", round(median(sce.all$CytoTRACE, na.rm = TRUE), 4)))
message(paste0("  平均值: ", round(mean(sce.all$CytoTRACE, na.rm = TRUE), 4)))

# ============================================================================
# 第四部分: CytoTRACE可视化
# ============================================================================

message("\n[步骤4] 正在生成CytoTRACE可视化...")

# 4.1 UMAP展示CytoTRACE评分
message("  生成CytoTRACE评分UMAP图...")

pdf("figures/45_cytotrace_umap.pdf", width = 8, height = 6)

FeaturePlot(
  sce.all,
  features = "CytoTRACE",
  reduction = "umap",
  raster = FALSE
) +
  scale_colour_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0.5
  ) +
  ggtitle("CytoTRACE Stemness Score") +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"))

dev.off()

message("✓ CytoTRACE评分UMAP图已保存至: figures/45_cytotrace_umap.pdf")

# 4.2 按细胞类型展示CytoTRACE评分（小提琴图）
message("  生成CytoTRACE评分小提琴图（按细胞类型）...")

pdf("figures/46_cytotrace_violin_celltype.pdf", width = 10, height = 6)

VlnPlot(
  sce.all,
  features = "CytoTRACE",
  group.by = "celltype",
  pt.size = 0,
  raster = FALSE
) +
  ggtitle("CytoTRACE Score by Cell Type") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

dev.off()

message("✓ CytoTRACE小提琴图（按细胞类型）已保存至: figures/46_cytotrace_violin_celltype.pdf")

# ============================================================================
# 第五部分: High vs Low组干性比较
# ============================================================================

message("\n[步骤5] 正在进行High vs Low组干性比较...")

# 5.1 统计检验
# 提取High和Low组的CytoTRACE评分
high_scores <- sce.all$CytoTRACE[sce.all$group == "High"]
low_scores <- sce.all$CytoTRACE[sce.all$group == "Low"]

# Wilcoxon秩和检验
wilcox_result <- wilcox.test(high_scores, low_scores)

# t检验
t_result <- t.test(high_scores, low_scores)

message("\n  统计检验结果:")
message(paste0("  Wilcoxon检验 p值: ", format.pval(wilcox_result$p.value)))
message(paste0("  t检验 p值: ", format.pval(t_result$p.value)))
message(paste0("  High组平均值: ", round(mean(high_scores), 4)))
message(paste0("  Low组平均值: ", round(mean(low_scores), 4)))
message(paste0("  差值: ", round(mean(high_scores) - mean(low_scores), 4)))

# 5.2 按分组展示CytoTRACE评分（小提琴图带统计）
message("  生成CytoTRACE评分小提琴图（按分组）...")

pdf("figures/47_cytotrace_violin_group.pdf", width = 6, height = 6)

# 使用ggpubr添加统计显著性标注
p <- ggplot(sce.all@meta.data, aes(x = group, y = CytoTRACE, fill = group)) +
  geom_violin(trim = FALSE, alpha = 0.8) +
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  scale_fill_manual(values = group_colors) +
  labs(
    title = "CytoTRACE Score Comparison (High vs Low)",
    x = "Group",
    y = "CytoTRACE Score"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    legend.position = "none"
  ) +
  stat_compare_means(
    method = "wilcox.test",
    label = "p.format",
    size = 5
  )

print(p)

dev.off()

message("✓ CytoTRACE小提琴图（按分组）已保存至: figures/47_cytotrace_violin_group.pdf")

# 5.3 箱线图比较
message("  生成CytoTRACE箱线图...")

pdf("figures/48_cytotrace_boxplot_group.pdf", width = 6, height = 6)

ggplot(sce.all@meta.data, aes(x = group, y = CytoTRACE, fill = group)) +
  geom_boxplot(outlier.size = 0.5, alpha = 0.8) +
  scale_fill_manual(values = group_colors) +
  labs(
    title = "CytoTRACE Score Distribution (High vs Low)",
    x = "Group",
    y = "CytoTRACE Score"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    legend.position = "none"
  ) +
  stat_compare_means(
    method = "t.test",
    label = "p.format",
    size = 5
  )

dev.off()

message("✓ CytoTRACE箱线图已保存至: figures/48_cytotrace_boxplot_group.pdf")

# ============================================================================
# 第六部分: 各细胞类型的CytoTRACE统计
# ============================================================================

message("\n[步骤6] 正在计算各细胞类型的CytoTRACE统计...")

# 计算每个细胞类型的CytoTRACE统计量
cytotrace_stats <- sce.all@meta.data %>%
  dplyr::group_by(celltype) %>%
  dplyr::summarise(
    Mean = round(mean(CytoTRACE, na.rm = TRUE), 4),
    Median = round(median(CytoTRACE, na.rm = TRUE), 4),
    SD = round(sd(CytoTRACE, na.rm = TRUE), 4),
    Min = round(min(CytoTRACE, na.rm = TRUE), 4),
    Max = round(max(CytoTRACE, na.rm = TRUE), 4),
    Count = n()
  ) %>%
  dplyr::arrange(desc(Mean))

message("\n  各细胞类型CytoTRACE评分统计:")
print(cytotrace_stats)

# 保存统计表
write.csv(
  cytotrace_stats,
  "tables/cytotrace_statistics_by_celltype.csv",
  row.names = FALSE
)
message("✓ 细胞类型统计已保存至: tables/cytotrace_statistics_by_celltype.csv")

# 按分组和细胞类型的统计
cytotrace_group_stats <- sce.all@meta.data %>%
  dplyr::group_by(group, celltype) %>%
  dplyr::summarise(
    Mean = round(mean(CytoTRACE, na.rm = TRUE), 4),
    Median = round(median(CytoTRACE, na.rm = TRUE), 4),
    Count = n(),
    .groups = "drop"
  ) %>%
  tidyr::pivot_wider(
    names_from = group,
    values_from = c(Mean, Median, Count),
    names_sep = "_"
  )

# 保存分组统计
write.csv(
  cytotrace_group_stats,
  "tables/cytotrace_statistics_by_group_celltype.csv",
  row.names = FALSE
)
message("✓ 分组统计已保存至: tables/cytotrace_statistics_by_group_celltype.csv")

# ============================================================================
# 第七部分: 保存更新后的Seurat对象
# ============================================================================

message("\n[步骤7] 正在保存更新后的数据...")

# 保存包含CytoTRACE评分的Seurat对象
qs::qsave(sce.all, file = "data/sce.all.qs")
message("✓ 更新后的Seurat对象已保存至: data/sce.all.qs")

# ============================================================================
# 第八部分: 生成分析摘要报告
# ============================================================================

message("\n[步骤8] 正在生成干性分析摘要...")

# 创建摘要信息
stemness_summary <- c(
  "============================================",
  "细胞干性分析摘要 (CytoTRACE)",
  "============================================",
  paste0("分析时间: ", Sys.time()),
  "",
  "## CytoTRACE评分统计",
  paste0("总细胞数: ", ncol(sce.all)),
  paste0("有效评分细胞数: ", sum(sce.all$CytoTRACE > 0)),
  paste0("评分范围: ", round(min(sce.all$CytoTRACE, na.rm = TRUE), 4),
         " - ", round(max(sce.all$CytoTRACE, na.rm = TRUE), 4)),
  paste0("平均值: ", round(mean(sce.all$CytoTRACE, na.rm = TRUE), 4)),
  paste0("中位数: ", round(median(sce.all$CytoTRACE, na.rm = TRUE), 4)),
  "",
  "## High vs Low组比较",
  paste0("High组细胞数: ", sum(sce.all$group == "High")),
  paste0("Low组细胞数: ", sum(sce.all$group == "Low")),
  paste0("High组平均评分: ", round(mean(high_scores), 4)),
  paste0("Low组平均评分: ", round(mean(low_scores), 4)),
  paste0("差值: ", round(mean(high_scores) - mean(low_scores), 4)),
  paste0("Wilcoxon p值: ", format.pval(wilcox_result$p.value)),
  paste0("t检验 p值: ", format.pval(t_result$p.value)),
  "",
  "## 各细胞类型CytoTRACE评分",
  capture.output(print(cytotrace_stats)),
  "",
  "## 输出文件",
  "可视化图形:",
  "  - figures/45_cytotrace_umap.pdf",
  "  - figures/46_cytotrace_violin_celltype.pdf",
  "  - figures/47_cytotrace_violin_group.pdf",
  "  - figures/48_cytotrace_boxplot_group.pdf",
  "",
  "统计表格:",
  "  - tables/cytotrace_statistics_by_celltype.csv",
  "  - tables/cytotrace_statistics_by_group_celltype.csv",
  "============================================"
)

# 保存摘要
writeLines(stemness_summary, "data/stemness_analysis_summary.txt")
message("✓ 干性分析摘要已保存至: data/stemness_analysis_summary.txt")

# ============================================================================
# 脚本结束
# ============================================================================

message("\n============================================")
message("细胞干性分析完成！")
message("============================================")
message("CytoTRACE评分:")
message(paste0("  评分范围: ", round(min(sce.all$CytoTRACE, na.rm = TRUE), 4),
               " - ", round(max(sce.all$CytoTRACE, na.rm = TRUE), 4)))
message(paste0("  High组平均: ", round(mean(high_scores), 4)))
message(paste0("  Low组平均: ", round(mean(low_scores), 4)))
message(paste0("  p值: ", format.pval(wilcox_result$p.value)))
message("\n关键输出文件:")
message("  可视化图形:")
message("    - figures/45-48_cytotrace_*.pdf (共4个)")
message("  统计表格:")
message("    - tables/cytotrace_statistics_*.csv (共2个)")
message("  摘要报告:")
message("    - data/stemness_analysis_summary.txt")
message("============================================")

message("\n✓ 09_干性分析.R 执行完成!")
message("下一步: 运行 10_巨噬细胞亚群.R")
message("")



# ============================================================================
# 第九部分: 优化可视化图形
# ============================================================================

message("\n[步骤9] 正在生成优化后的可视化图形...")
message("  (所有图形将使用英文标注，黑色加粗字体)")

# 9.1 优化的UMAP图 - CytoTRACE评分
message("\n  [9.1] 生成优化的CytoTRACE UMAP图...")

pdf("figures/49_cytotrace_umap_optimized.pdf", width = 10, height = 8)
p1 <- FeaturePlot(
  sce.all,
  features = "CytoTRACE",
  reduction = "umap",
  pt.size = 0.5,
  raster = FALSE
) +
  scale_colour_gradientn(
    colors = c("#2166AC", "#4393C3", "#92C5DE", "#D1E5F0", 
               "#FDDBC7", "#F4A582", "#D6604D", "#B2182B"),
    name = "CytoTRACE\nScore",
    guide = guide_colorbar(
      barwidth = 1.5,
      barheight = 10,
      title.position = "top",
      title.hjust = 0.5
    )
  ) +
  labs(
    title = "CytoTRACE Stemness Score Distribution",
    x = "UMAP 1",
    y = "UMAP 2"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold", color = "black"),
    plot.subtitle = element_text(hjust = 0.5, size = 12, color = "black"),
    axis.title = element_text(size = 14, face = "bold", color = "black"),
    axis.text = element_text(size = 12, color = "black"),
    legend.title = element_text(size = 12, face = "bold", color = "black"),
    legend.text = element_text(size = 10, color = "black")
  )
print(p1)
dev.off()

message("✓ 优化的CytoTRACE UMAP图已保存至: figures/49_cytotrace_umap_optimized.pdf")


# 9.2 优化的UMAP图 - 按分组展示
message("\n  [9.2] 生成按分组分面的CytoTRACE UMAP图...")

pdf("figures/50_cytotrace_umap_by_group.pdf", width = 14, height = 6)
p2 <- FeaturePlot(
  sce.all,
  features = "CytoTRACE",
  reduction = "umap",
  split.by = "group",
  pt.size = 0.5,
  raster = FALSE
) +
  scale_colour_gradientn(
    colors = c("#2166AC", "#4393C3", "#92C5DE", "#D1E5F0", 
               "#FDDBC7", "#F4A582", "#D6604D", "#B2182B"),
    name = "CytoTRACE\nScore",
    guide = guide_colorbar(
      barwidth = 1.5,
      barheight = 10,
      title.position = "top",
      title.hjust = 0.5
    )
  ) +
  labs(
    title = "CytoTRACE Score Comparison Between Groups",
    x = "UMAP 1",
    y = "UMAP 2"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold", color = "black"),
    axis.title = element_text(size = 14, face = "bold", color = "black"),
    axis.text = element_text(size = 12, color = "black"),
    legend.title = element_text(size = 12, face = "bold", color = "black"),
    legend.text = element_text(size = 10, color = "black"),
    strip.text = element_text(size = 14, face = "bold", color = "black"),
    strip.background = element_rect(fill = "white", color = "black", linewidth = 1)
  )
print(p2)
dev.off()

message("✓ 按分组分面的UMAP图已保存至: figures/50_cytotrace_umap_by_group.pdf")


# 9.3 优化的小提琴图 - 按细胞类型，带统计
message("\n  [9.3] 生成优化的小提琴图（按细胞类型）...")

# 准备数据框
plot_data_celltype <- sce.all@meta.data %>%
  dplyr::select(celltype, CytoTRACE) %>%
  dplyr::arrange(desc(CytoTRACE))

# 计算各细胞类型的中位数，用于排序
celltype_order <- plot_data_celltype %>%
  dplyr::group_by(celltype) %>%
  dplyr::summarise(median_score = median(CytoTRACE, na.rm = TRUE)) %>%
  dplyr::arrange(desc(median_score)) %>%
  dplyr::pull(celltype)

plot_data_celltype$celltype <- factor(plot_data_celltype$celltype, levels = celltype_order)

pdf("figures/51_cytotrace_violin_celltype_optimized.pdf", width = 14, height = 8)
p3 <- ggplot(plot_data_celltype, aes(x = celltype, y = CytoTRACE, fill = celltype)) +
  geom_violin(trim = FALSE, alpha = 0.7, scale = "width") +
  geom_boxplot(width = 0.15, fill = "white", outlier.size = 0.5, outlier.alpha = 0.3) +
  stat_summary(
    fun = median, 
    geom = "point", 
    size = 2, 
    color = "black", 
    shape = 18
  ) +
  scale_fill_manual(values = mycolors) +
  labs(
    title = "CytoTRACE Score Distribution Across Cell Types",
    subtitle = "Violin plot with boxplot overlay (ordered by median score)",
    x = "Cell Type",
    y = "CytoTRACE Score",
    fill = "Cell Type"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold", color = "black"),
    plot.subtitle = element_text(hjust = 0.5, size = 12, color = "black"),
    axis.title = element_text(size = 14, face = "bold", color = "black"),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11, face = "bold", color = "black"),
    legend.position = "none",
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.5)
  )
print(p3)
dev.off()

message("✓ 优化的小提琴图（按细胞类型）已保存至: figures/51_cytotrace_violin_celltype_optimized.pdf")


# 9.4 优化的小提琴图 - 按分组比较，带统计检验
message("\n  [9.4] 生成优化的小提琴图（按分组）...")

# 准备数据
plot_data_group <- sce.all@meta.data %>%
  dplyr::select(group, CytoTRACE)

# 计算统计量
library(ggpubr)
compare_means_result <- compare_means(
  CytoTRACE ~ group, 
  data = plot_data_group, 
  method = "wilcox.test"
)

pdf("figures/52_cytotrace_violin_group_with_stats.pdf", width = 8, height = 8)
p4 <- ggplot(plot_data_group, aes(x = group, y = CytoTRACE, fill = group)) +
  geom_violin(trim = FALSE, alpha = 0.7, scale = "width") +
  geom_boxplot(width = 0.2, fill = "white", outlier.size = 1, outlier.alpha = 0.3) +
  stat_summary(
    fun = mean, 
    geom = "point", 
    size = 3, 
    color = "red", 
    shape = 18
  ) +
  scale_fill_manual(values = group_colors) +
  stat_compare_means(
    method = "wilcox.test",
    label = "p.format",
    size = 6,
    label.x = 1.5,
    label.y = max(plot_data_group$CytoTRACE) * 1.05,
    fontface = "bold"
  ) +
  labs(
    title = "CytoTRACE Score Comparison Between Groups",
    subtitle = paste0("Wilcoxon test; Red diamond = Mean; n(High)=", 
                      sum(sce.all$group == "High"),
                      ", n(Low)=", sum(sce.all$group == "Low")),
    x = "Group",
    y = "CytoTRACE Score",
    fill = "Group"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold", color = "black"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "black"),
    axis.title = element_text(size = 14, face = "bold", color = "black"),
    axis.text = element_text(size = 12, face = "bold", color = "black"),
    legend.title = element_text(size = 12, face = "bold", color = "black"),
    legend.text = element_text(size = 11, color = "black"),
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.5)
  )
print(p4)
dev.off()

message("✓ 优化的小提琴图（按分组）已保存至: figures/52_cytotrace_violin_group_with_stats.pdf")


# 9.5 优化的箱线图 - 按分组比较，带详细统计
message("\n  [9.5] 生成优化的箱线图（按分组）...")

# 执行t检验和Wilcoxon检验
t_test_result <- t.test(CytoTRACE ~ group, data = plot_data_group)
wilcox_test_result <- wilcox.test(CytoTRACE ~ group, data = plot_data_group)

# 计算效应量（Cohen's d）
library(effsize)
cohens_d <- cohen.d(
  plot_data_group$CytoTRACE[plot_data_group$group == "High"],
  plot_data_group$CytoTRACE[plot_data_group$group == "Low"]
)

pdf("figures/53_cytotrace_boxplot_group_with_stats.pdf", width = 9, height = 8)
p5 <- ggplot(plot_data_group, aes(x = group, y = CytoTRACE, fill = group)) +
  geom_boxplot(
    alpha = 0.7, 
    outlier.size = 1, 
    outlier.alpha = 0.3,
    width = 0.6
  ) +
  geom_jitter(
    width = 0.15, 
    alpha = 0.1, 
    size = 0.5, 
    color = "black"
  ) +
  stat_summary(
    fun = mean, 
    geom = "point", 
    size = 4, 
    color = "red", 
    shape = 18
  ) +
  scale_fill_manual(values = group_colors) +
  stat_compare_means(
    comparisons = list(c("High", "Low")),
    method = "wilcox.test",
    label = "p.format",
    size = 6,
    bracket.size = 1,
    tip.length = 0.03,
    fontface = "bold"
  ) +
  annotate(
    "text",
    x = 1.5,
    y = min(plot_data_group$CytoTRACE) * 0.95,
    label = paste0(
      "t-test p: ", format.pval(t_test_result$p.value, digits = 3), "\n",
      "Wilcox p: ", format.pval(wilcox_test_result$p.value, digits = 3), "\n",
      "Cohen's d: ", round(cohens_d$estimate, 3)
    ),
    hjust = 0.5,
    size = 4,
    fontface = "bold",
    color = "black"
  ) +
  labs(
    title = "CytoTRACE Score Distribution Between Groups",
    subtitle = "Boxplot with jittered points; Red diamond = Mean",
    x = "Group",
    y = "CytoTRACE Score",
    fill = "Group"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold", color = "black"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "black"),
    axis.title = element_text(size = 14, face = "bold", color = "black"),
    axis.text = element_text(size = 12, face = "bold", color = "black"),
    legend.title = element_text(size = 12, face = "bold", color = "black"),
    legend.text = element_text(size = 11, color = "black"),
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.5)
  )
print(p5)
dev.off()

message("✓ 优化的箱线图（按分组）已保存至: figures/53_cytotrace_boxplot_group_with_stats.pdf")


# 9.6 密度图 - 按分组比较
message("\n  [9.6] 生成CytoTRACE密度图（按分组）...")

pdf("figures/54_cytotrace_density_group.pdf", width = 10, height = 6)
p6 <- ggplot(plot_data_group, aes(x = CytoTRACE, fill = group)) +
  geom_density(alpha = 0.6, linewidth = 1) +
  geom_vline(
    data = plot_data_group %>% 
      dplyr::group_by(group) %>% 
      dplyr::summarise(mean_score = mean(CytoTRACE)),
    aes(xintercept = mean_score, color = group),
    linetype = "dashed",
    linewidth = 1.2
  ) +
  scale_fill_manual(values = group_colors) +
  scale_color_manual(values = group_colors) +
  annotate(
    "text",
    x = mean(high_scores),
    y = max(density(plot_data_group$CytoTRACE)$y) * 0.9,
    label = paste0("High mean: ", round(mean(high_scores), 3)),
    hjust = -0.1,
    size = 4.5,
    fontface = "bold",
    color = group_colors["High"]
  ) +
  annotate(
    "text",
    x = mean(low_scores),
    y = max(density(plot_data_group$CytoTRACE)$y) * 0.8,
    label = paste0("Low mean: ", round(mean(low_scores), 3)),
    hjust = -0.1,
    size = 4.5,
    fontface = "bold",
    color = group_colors["Low"]
  ) +
  labs(
    title = "CytoTRACE Score Density Distribution",
    subtitle = paste0("Comparison between High and Low groups (p = ", 
                      format.pval(wilcox_test_result$p.value, digits = 3), ")"),
    x = "CytoTRACE Score",
    y = "Density",
    fill = "Group",
    color = "Group\n(Mean)"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold", color = "black"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "black"),
    axis.title = element_text(size = 14, face = "bold", color = "black"),
    axis.text = element_text(size = 12, color = "black"),
    legend.title = element_text(size = 12, face = "bold", color = "black"),
    legend.text = element_text(size = 11, color = "black"),
    legend.position = "right",
    panel.grid.major = element_line(color = "gray90", linewidth = 0.5)
  )
print(p6)
dev.off()

message("✓ CytoTRACE密度图已保存至: figures/54_cytotrace_density_group.pdf")


# 9.7 柱状图 - 各细胞类型的平均CytoTRACE评分
message("\n  [9.7] 生成各细胞类型平均CytoTRACE评分柱状图...")

# 计算各细胞类型的统计量
celltype_stats <- sce.all@meta.data %>%
  dplyr::group_by(celltype) %>%
  dplyr::summarise(
    mean_score = mean(CytoTRACE, na.rm = TRUE),
    se = sd(CytoTRACE, na.rm = TRUE) / sqrt(dplyr::n()),
    .groups = "drop"
  ) %>%
  dplyr::arrange(desc(mean_score))

celltype_stats$celltype <- factor(celltype_stats$celltype, 
                                  levels = celltype_stats$celltype)

pdf("figures/55_cytotrace_barplot_celltype.pdf", width = 12, height = 8)
p7 <- ggplot(celltype_stats, aes(x = celltype, y = mean_score, fill = celltype)) +
  geom_bar(stat = "identity", alpha = 0.8, width = 0.7) +
  geom_errorbar(
    aes(ymin = mean_score - se, ymax = mean_score + se),
    width = 0.3,
    linewidth = 0.8,
    color = "black"
  ) +
  geom_text(
    aes(label = round(mean_score, 3)),
    vjust = -0.5,
    size = 3.5,
    fontface = "bold",
    color = "black"
  ) +
  scale_fill_brewer(palette = "Set3") +
  labs(
    title = "Mean CytoTRACE Score by Cell Type",
    subtitle = "Error bars represent standard error (SE)",
    x = "Cell Type",
    y = "Mean CytoTRACE Score",
    fill = "Cell Type"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold", color = "black"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "black"),
    axis.title = element_text(size = 14, face = "bold", color = "black"),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11, face = "bold", color = "black"),
    legend.position = "none",
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.5)
  )
print(p7)
dev.off()

message("✓ 细胞类型平均评分柱状图已保存至: figures/55_cytotrace_barplot_celltype.pdf")


# 9.8 热图 - 各细胞类型在不同组的CytoTRACE评分
message("\n  [9.8] 生成细胞类型×分组的CytoTRACE评分热图...")

# 计算各细胞类型在不同组的平均评分
heatmap_data <- sce.all@meta.data %>%
  dplyr::group_by(celltype, group) %>%
  dplyr::summarise(
    mean_score = mean(CytoTRACE, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  tidyr::pivot_wider(
    names_from = group,
    values_from = mean_score
  ) %>%
  tibble::column_to_rownames("celltype")

# 按High组评分排序
heatmap_data <- heatmap_data[order(heatmap_data$High, decreasing = TRUE), ]

pdf("figures/56_cytotrace_heatmap_celltype_group.pdf", width = 5, height = 7)
library(pheatmap)
pheatmap(
  as.matrix(heatmap_data),
  color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  display_numbers = TRUE,
  number_format = "%.3f",
  number_color = "black",
  fontsize = 12,
  fontsize_number = 10,
  fontsize_row = 11,
  fontsize_col = 12,
  angle_col = 0,
  main = "Mean CytoTRACE Score",
  border_color = "black",
  cellwidth = 60,
  cellheight = 25,
  legend = TRUE,
  legend_breaks = seq(min(heatmap_data), max(heatmap_data), length.out = 5),
  legend_labels = round(seq(min(heatmap_data), max(heatmap_data), length.out = 5), 3)
)
dev.off()

message("✓ 细胞类型×分组热图已保存至: figures/56_cytotrace_heatmap_celltype_group.pdf")


# 9.9 分组柱状图 - 各细胞类型在High vs Low组的比较
message("\n  [9.9] 生成分组柱状图（各细胞类型High vs Low比较）...")

# 准备数据
grouped_bar_data <- sce.all@meta.data %>%
  dplyr::group_by(celltype, group) %>%
  dplyr::summarise(
    mean_score = mean(CytoTRACE, na.rm = TRUE),
    se = sd(CytoTRACE, na.rm = TRUE) / sqrt(dplyr::n()),
    .groups = "drop"
  )

# 计算各细胞类型的总体平均值用于排序
celltype_order_grouped <- grouped_bar_data %>%
  dplyr::group_by(celltype) %>%
  dplyr::summarise(overall_mean = mean(mean_score)) %>%
  dplyr::arrange(desc(overall_mean)) %>%
  dplyr::pull(celltype)

grouped_bar_data$celltype <- factor(grouped_bar_data$celltype, 
                                    levels = celltype_order_grouped)

pdf("figures/57_cytotrace_grouped_barplot_celltype.pdf", width = 14, height = 8)
p8 <- ggplot(grouped_bar_data, aes(x = celltype, y = mean_score, fill = group)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), 
           alpha = 0.8, width = 0.7) +
  geom_errorbar(
    aes(ymin = mean_score - se, ymax = mean_score + se),
    position = position_dodge(width = 0.8),
    width = 0.25,
    linewidth = 0.7,
    color = "black"
  ) +
  scale_fill_manual(values = group_colors) +
  labs(
    title = "CytoTRACE Score Comparison by Cell Type and Group",
    subtitle = "Error bars represent standard error (SE)",
    x = "Cell Type",
    y = "Mean CytoTRACE Score",
    fill = "Group"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold", color = "black"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "black"),
    axis.title = element_text(size = 14, face = "bold", color = "black"),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11, face = "bold", color = "black"),
    legend.title = element_text(size = 12, face = "bold", color = "black"),
    legend.text = element_text(size = 11, color = "black"),
    legend.position = "right",
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.5)
  )
print(p8)
dev.off()

message("✓ 分组柱状图已保存至: figures/57_cytotrace_grouped_barplot_celltype.pdf")


# 9.10 散点图 - High vs Low组各细胞类型的CytoTRACE评分比较
message("\n  [9.10] 生成散点图（High vs Low组各细胞类型比较）...")

# 准备数据
scatter_data <- sce.all@meta.data %>%
  dplyr::group_by(celltype, group) %>%
  dplyr::summarise(
    mean_score = mean(CytoTRACE, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  tidyr::pivot_wider(
    names_from = group,
    values_from = mean_score
  )

# 添加对角线参考线的数据
diagonal_line <- data.frame(
  x = c(min(c(scatter_data$High, scatter_data$Low)), 
        max(c(scatter_data$High, scatter_data$Low))),
  y = c(min(c(scatter_data$High, scatter_data$Low)), 
        max(c(scatter_data$High, scatter_data$Low)))
)

pdf("figures/58_cytotrace_scatter_high_vs_low.pdf", width = 10, height = 9)
p9 <- ggplot(scatter_data, aes(x = Low, y = High, label = celltype)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", 
              color = "gray50", linewidth = 1) +
  geom_point(size = 5, alpha = 0.7, color = "#E41A1C") +
  geom_text_repel(
    size = 3.5,
    fontface = "bold",
    color = "black",
    box.padding = 0.5,
    point.padding = 0.3,
    segment.color = "gray70",
    segment.size = 0.5,
    max.overlaps = 20
  ) +
  annotate(
    "text",
    x = max(scatter_data$Low) * 0.3,
    y = max(scatter_data$High) * 0.95,
    label = "Higher in High group",
    hjust = 0,
    size = 4.5,
    fontface = "bold",
    color = "#E41A1C"
  ) +
  annotate(
    "text",
    x = max(scatter_data$Low) * 0.7,
    y = max(scatter_data$High) * 0.3,
    label = "Higher in Low group",
    hjust = 1,
    size = 4.5,
    fontface = "bold",
    color = "#377EB8"
  ) +
  labs(
    title = "CytoTRACE Score Comparison: High vs Low Group",
    subtitle = "Each point represents mean score of one cell type; Dashed line = equality",
    x = "Mean CytoTRACE Score (Low Group)",
    y = "Mean CytoTRACE Score (High Group)"
  ) +
  coord_fixed() +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold", color = "black"),
    plot.subtitle = element_text(hjust = 0.5, size = 10, color = "black"),
    axis.title = element_text(size = 14, face = "bold", color = "black"),
    axis.text = element_text(size = 12, color = "black"),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.5)
  )
print(p9)
dev.off()

message("✓ 散点图已保存至: figures/58_cytotrace_scatter_high_vs_low.pdf")














