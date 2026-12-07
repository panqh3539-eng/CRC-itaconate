# ============================================================================
# 脚本名称: 05_标记基因分析.R
# 功能描述: 使用COSG算法识别标记基因并进行可视化
# 依赖脚本: 04_细胞类型注释.R
# 输入数据: data/sce.all.qs
# 输出数据: 标记基因列表、热图、点图等可视化
# 作者: 单细胞数据分析流程
# 创建日期: 2025
# ============================================================================

# 首先运行环境配置脚本
source("00_环境配置.R")

# 打印脚本开始信息
message("============================================")
message("开始标记基因识别与分析...")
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
# Seurat的Idents用于指定细胞的默认分组标识
Idents(sce.all) <- sce.all$celltype

message("✓ 数据加载完成")

# ============================================================================
# 第二部分: 使用COSG算法识别标记基因
# ============================================================================

message("\n[步骤2] 正在使用COSG算法识别标记基因...")
message("  (这可能需要几分钟时间，请耐心等待...)")

# COSG (COSine similarity-based Gene marker selection) 算法简介：
# 1. COSG是一种快速准确的标记基因识别算法
# 2. 基于余弦相似度来衡量基因在不同细胞类型间的特异性
# 3. 优点：
#    - 速度快，可扩展到大数据集
#    - 准确性高，不依赖统计检验的假设
#    - 可以同时为多个细胞类型识别标记基因
#
# COSG参数说明：
# - groups='all': 为所有细胞类型识别标记基因
# - assay='RNA': 使用RNA assay的数据
# - slot='data': 使用标准化后的数据（log-transformed）
# - mu=1: 平均表达阈值，基因在目标细胞群中的平均表达必须>mu
# - n_genes_user=100: 每个细胞类型返回前100个标记基因

# 加载COSG包
library(COSG)

# 记录开始时间
start_time <- Sys.time()

# 运行COSG算法
marker_cosg <- cosg(
  sce.all,                     # Seurat对象
  groups = 'all',              # 为所有细胞类型识别标记基因
  assay = 'RNA',               # 使用RNA assay
  slot = 'data',               # 使用标准化后的数据
  mu = 1,                      # 平均表达阈值
  n_genes_user = 100           # 每个细胞类型返回前100个标记基因
)

# 记录结束时间并计算耗时
end_time <- Sys.time()
time_taken <- difftime(end_time, start_time, units = "mins")

message(paste0("\n✓ COSG标记基因识别完成! 耗时: ", round(time_taken, 2), " 分钟"))

# 保存COSG结果对象
save(marker_cosg, file = "data/cosg_celltype_marker_cosg.Rdata")
message("✓ COSG结果已保存至: data/cosg_celltype_marker_cosg.Rdata")

# COSG结果说明：
# marker_cosg是一个列表，包含两个主要元素：
# - marker_cosg$names: 标记基因的名称矩阵（行=排名，列=细胞类型）
# - marker_cosg$scores: 标记基因的得分矩阵（行=排名，列=细胞类型）

# 查看结果结构
message("\nCOSG结果结构:")
message(paste0("  识别的细胞类型数: ", ncol(marker_cosg$names)))
message(paste0("  每个细胞类型的标记基因数: ", nrow(marker_cosg$names)))
message(paste0("  细胞类型: ", paste(colnames(marker_cosg$names), collapse = ", ")))

# ============================================================================
# 第三部分: 提取Top标记基因
# ============================================================================

message("\n[步骤3] 正在提取Top标记基因...")

# 3.1 提取Top10标记基因
# apply函数：对marker_cosg$names的每一列（2表示列）应用head函数，取前10个基因
top_10_markers <- apply(marker_cosg$names, 2, head, 10)

# unique函数：去除重复的基因（因为同一个基因可能是多个细胞类型的标记）
top_10 <- unique(as.character(top_10_markers))

message(paste0("  Top10标记基因总数（去重后）: ", length(top_10)))
message(paste0("  示例: ", paste(head(top_10, 5), collapse = ", ")))

# 3.2 提取Top3标记基因
# 同样的方法，但每个细胞类型只取前3个基因
top_3_markers <- apply(marker_cosg$names, 2, head, 3)
top_3 <- unique(as.character(top_3_markers))

message(paste0("  Top3标记基因总数（去重后）: ", length(top_3)))
message(paste0("  示例: ", paste(head(top_3, 3), collapse = ", ")))

# 3.3 保存所有标记基因到CSV文件
# 将标记基因矩阵转换为长格式（tidy format）便于保存和分析
all_markers_list <- list()
for (celltype in colnames(marker_cosg$names)) {
  # 提取该细胞类型的所有标记基因
  genes <- marker_cosg$names[, celltype]
  scores <- marker_cosg$scores[, celltype]

  # 创建数据框
  markers_df <- data.frame(
    Celltype = celltype,
    Rank = 1:length(genes),
    Gene = genes,
    COSG_Score = scores,
    stringsAsFactors = FALSE
  )

  all_markers_list[[celltype]] <- markers_df
}

# 合并所有细胞类型的标记基因
all_markers <- do.call(rbind, all_markers_list)
rownames(all_markers) <- NULL

# 保存到CSV文件
write.csv(
  all_markers,
  "tables/all_marker_genes.csv",
  row.names = FALSE
)
message("✓ 所有标记基因列表已保存至: tables/all_marker_genes.csv")

# 3.4 保存每个细胞类型的Top10标记基因
top10_per_celltype <- data.frame(
  top_10_markers,
  stringsAsFactors = FALSE
)
write.csv(
  top10_per_celltype,
  "tables/top10_markers_per_celltype.csv",
  row.names = FALSE
)
message("✓ Top10标记基因列表已保存至: tables/top10_markers_per_celltype.csv")

message("✓ 标记基因提取完成")

# ============================================================================
# 第四部分: Top10标记基因可视化
# ============================================================================

message("\n[步骤4] 正在生成Top10标记基因可视化...")

# 4.1 DoHeatmap热图 - Top10标记基因
message("  生成Top10标记基因热图...")

# 为了避免热图过大和内存问题，对每种细胞类型下采样100个细胞
# subset函数：从Seurat对象中随机抽取每种细胞类型的100个细胞
sce_subset <- subset(sce.all, downsample = 100)

# 动态计算图形尺寸
# 宽度根据细胞类型数量调整
width <- 15 + 0.5 * length(unique(Idents(sce_subset)))
# 高度根据标记基因数量调整
height <- 8 + 0.1 * length(top_10)

message(paste0("  图形尺寸: ", width, " x ", height, " cm"))

# 生成热图
pdf("figures/21_DoHeatmap_top10_markers.pdf", width = width/2.54, height = height/2.54)

# DoHeatmap函数绘制基因表达热图
# features: 要展示的基因列表
# size: 基因名称字体大小
DoHeatmap(
  sce_subset,
  features = top_10,
  size = 3
) +
  scale_fill_gradientn(colors = c("blue", "white", "red")) +
  theme(axis.text.y = element_text(size = 8))

dev.off()

message("✓ Top10标记基因热图已保存至: figures/21_DoHeatmap_top10_markers.pdf")

# 4.2 DotPlot点图 - Top10标记基因
message("  生成Top10标记基因点图...")

# 动态计算图形尺寸
width <- 15 + 0.6 * length(unique(Idents(sce.all)))
height <- 8 + 0.2 * length(top_10)

pdf("figures/22_DotPlot_top10_markers.pdf", width = width/2.54, height = height/2.54)

# DotPlot函数绘制点图
# 点的大小表示表达该基因的细胞比例
# 点的颜色表示平均表达水平
# coord_flip(): 翻转坐标轴，使基因名在y轴上更易读
# FontSize: 调整字体大小
DotPlot(
  sce.all,
  features = top_10,
  assay = 'RNA'
) +
  coord_flip() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 8)
  ) +
  labs(title = "Top 10 Marker Genes by Cell Type") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

dev.off()

message("✓ Top10标记基因点图已保存至: figures/22_DotPlot_top10_markers.pdf")

message("✓ Top10标记基因可视化完成")

# ============================================================================
# 第五部分: Top3标记基因可视化
# ============================================================================

message("\n[步骤5] 正在生成Top3标记基因可视化...")

# 5.1 DoHeatmap热图 - Top3标记基因
message("  生成Top3标记基因热图...")

# 动态计算图形尺寸
width <- 15 + 0.2 * length(unique(Idents(sce_subset)))
height <- 8 + 0.1 * length(top_3)

pdf("figures/23_DoHeatmap_top3_markers.pdf", width = width/2.54, height = height/2.54)

DoHeatmap(
  sce_subset,
  features = top_3,
  size = 3
) +
  scale_fill_gradientn(colors = c("blue", "white", "red")) +
  theme(axis.text.y = element_text(size = 10))

dev.off()

message("✓ Top3标记基因热图已保存至: figures/23_DoHeatmap_top3_markers.pdf")

# 5.2 DotPlot点图 - Top3标记基因
message("  生成Top3标记基因点图...")

width <- 8 + 0.2 * length(unique(Idents(sce.all)))
height <- 8 + 0.1 * length(top_3)

pdf("figures/24_DotPlot_top3_markers.pdf", width = width/2.54, height = height/2.54)

DotPlot(
  sce.all,
  features = top_3,
  assay = 'RNA'
) +
  coord_flip() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    axis.text.y = element_text(size = 10)
  ) +
  labs(title = "Top 3 Marker Genes by Cell Type") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

dev.off()

message("✓ Top3标记基因点图已保存至: figures/24_DotPlot_top3_markers.pdf")

message("✓ Top3标记基因可视化完成")

# ============================================================================
# 第六部分: 高级热图可视化（去除重复基因）
# ============================================================================

message("\n[步骤6] 正在生成高级热图（去除重复基因）...")

# 6.1 准备数据：去除在多个细胞类型中都是top3的基因
# 这样可以使每个细胞类型的标记基因更加特异

# 获取细胞类型的顺序
ord <- as.character(unique(Idents(sce_subset)))

# 将细胞类型设置为因子，并指定顺序
sce_subset$celltype <- factor(sce_subset$celltype, levels = ord)

# 将Top3标记基因转换为列表格式
# as.list(): 将矩阵的每一列转换为列表的一个元素
ll <- as.list(as.data.frame(apply(marker_cosg$names, 2, head, 3)))

# 按照细胞类型顺序重新排列列表
ll <- ll[ord]

# 找出在多个细胞类型中重复出现的基因
# unlist(ll): 将列表中所有基因展平为一个向量
# table(): 统计每个基因出现的次数
# table(unlist(ll))[table(unlist(ll)) > 1]: 找出出现次数>1的基因
rmg <- names(table(unlist(ll))[table(unlist(ll)) > 1])

message(paste0("  发现 ", length(rmg), " 个重复的标记基因将被移除"))
if (length(rmg) > 0) {
  message(paste0("  重复基因示例: ", paste(head(rmg, 3), collapse = ", ")))
}

# 从每个细胞类型的标记基因列表中移除重复基因
# lapply(): 对列表的每个元素应用函数
# x[!x %in% rmg]: 保留不在rmg中的基因
ll <- lapply(ll, function(x) x[!x %in% rmg])

# 打印去重后每个细胞类型的标记基因
message("\n  每个细胞类型的特异性标记基因:")
for (ct in names(ll)) {
  message(paste0("    ", ct, ": ", paste(ll[[ct]], collapse = ", ")))
}

# 6.2 绘制去重后的Top3标记基因热图
message("\n  生成去重后的Top3标记基因热图...")

pdf("figures/25_DoHeatmap_top3_markers_unique.pdf", width = 24/2.54, height = 24/2.54)

# unlist(ll): 将列表展平为向量，作为features参数
# group.by: 按细胞类型分组
# label: 是否显示细胞类型标签
DoHeatmap(
  sce_subset,
  features = unlist(ll),
  group.by = "celltype",
  assay = 'RNA',
  label = TRUE
) +
  scale_fill_gradientn(colors = c("white", "grey", "firebrick3")) +
  theme(
    axis.text.y = element_text(size = 10),
    legend.position = "bottom"
  ) +
  labs(title = "Cell Type Specific Markers (Top 3, Unique)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

dev.off()

message("✓ 去重后的Top3标记基因热图已保存至: figures/25_DoHeatmap_top3_markers_unique.pdf")

# ============================================================================
# 第七部分: FeaturePlot可视化部分标记基因
# ============================================================================

message("\n[步骤7] 正在生成标记基因FeaturePlot...")

# 选择几个代表性细胞类型的标记基因进行UMAP上的表达展示
# 这里选择每个细胞类型的前2个特异性标记基因

# 提取前2个标记基因（如果有的话）
ll_top2 <- lapply(ll, function(x) head(x, 2))

# 展平为向量
feature_genes <- unlist(ll_top2)

# 限制基因数量（避免图形过大）
if (length(feature_genes) > 20) {
  feature_genes <- feature_genes[1:20]
  message("  (为避免图形过大，只展示前20个基因)")
}

message(paste0("  将展示 ", length(feature_genes), " 个标记基因在UMAP上的表达"))

pdf("figures/26_FeaturePlot_marker_genes.pdf", width = 12, height = 10)

# FeaturePlot函数在UMAP上展示基因表达
# ncol: 每行显示的子图数量
# order: 是否将高表达细胞绘制在上层
# raster: 是否栅格化（处理大数据集时建议TRUE）
FeaturePlot(
  sce.all,
  features = feature_genes,
  ncol = 4,                    # 每行4个子图
  order = TRUE,                # 高表达细胞在上层
  raster = FALSE
) &
  theme(
    plot.title = element_text(size = 10),
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 6)
  ) &
  scale_colour_gradientn(colors = c("lightgrey", "yellow", "red"))

dev.off()

message("✓ 标记基因FeaturePlot已保存至: figures/26_FeaturePlot_marker_genes.pdf")

# ============================================================================
# 第八部分: 小提琴图可视化
# ============================================================================

message("\n[步骤8] 正在生成标记基因小提琴图...")

# 为每个细胞类型的标记基因绘制小提琴图
# 限制基因数量避免图形过大
ll_violin <- lapply(ll, function(x) head(x, 3))

pdf("figures/27_VlnPlot_marker_genes.pdf", width = 15, height = 20)

# 创建空列表存储图形
plot_list <- list()

# 对每个细胞类型的标记基因绘制小提琴图
for (ct in names(ll_violin)) {
  # 获取该细胞类型的标记基因
  genes <- ll_violin[[ct]]

  # 如果该细胞类型有标记基因
  if (length(genes) > 0) {
    # VlnPlot函数绘制小提琴图
    # features: 要展示的基因
    # stack: 是否堆叠展示
    # flip: 是否翻转坐标轴
    p <- VlnPlot(
      sce.all,
      features = genes,
      group.by = "celltype",
      stack = TRUE,
      flip = TRUE
    ) +
      ggtitle(paste0("Markers for ", ct)) +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))

    plot_list[[ct]] <- p
  }
}

# 使用patchwork包组合所有图形
# wrap_plots函数将列表中的图形组合
if (length(plot_list) > 0) {
  wrap_plots(plot_list, ncol = 2)
}

dev.off()

message("✓ 标记基因小提琴图已保存至: figures/27_VlnPlot_marker_genes.pdf")

# ============================================================================
# 第九部分: 生成标记基因分析摘要报告
# ============================================================================

message("\n[步骤9] 正在生成标记基因分析摘要...")

# 创建摘要信息
marker_summary <- c(
  "============================================",
  "标记基因识别分析摘要",
  "============================================",
  paste0("分析时间: ", Sys.time()),
  "",
  "## 分析方法",
  "算法: COSG (COSine similarity-based Gene marker selection)",
  "参数:",
  "  - mu = 1 (平均表达阈值)",
  "  - n_genes_user = 100 (每个细胞类型返回的基因数)",
  "",
  "## 识别结果",
  paste0("细胞类型数: ", ncol(marker_cosg$names)),
  paste0("每个细胞类型的标记基因数: ", nrow(marker_cosg$names)),
  paste0("Top10标记基因总数（去重）: ", length(top_10)),
  paste0("Top3标记基因总数（去重）: ", length(top_3)),
  "",
  "## 细胞类型列表",
  paste(colnames(marker_cosg$names), collapse = ", "),
  "",
  "## 每个细胞类型的Top5标记基因",
  capture.output({
    for (ct in colnames(marker_cosg$names)) {
      cat(paste0("\n", ct, ":\n"))
      cat(paste("  ", marker_cosg$names[1:5, ct], collapse = "\n"))
      cat("\n")
    }
  }),
  "",
  "## 输出文件",
  "数据文件:",
  "  - data/cosg_celltype_marker_cosg.Rdata",
  "  - tables/all_marker_genes.csv",
  "  - tables/top10_markers_per_celltype.csv",
  "",
  "可视化文件:",
  "  - figures/21_DoHeatmap_top10_markers.pdf",
  "  - figures/22_DotPlot_top10_markers.pdf",
  "  - figures/23_DoHeatmap_top3_markers.pdf",
  "  - figures/24_DotPlot_top3_markers.pdf",
  "  - figures/25_DoHeatmap_top3_markers_unique.pdf",
  "  - figures/26_FeaturePlot_marker_genes.pdf",
  "  - figures/27_VlnPlot_marker_genes.pdf",
  "============================================"
)

# 保存摘要到文本文件
writeLines(marker_summary, "data/marker_gene_summary.txt")
message("✓ 标记基因分析摘要已保存至: data/marker_gene_summary.txt")

# ============================================================================
# 脚本结束
# ============================================================================

message("\n============================================")
message("标记基因识别与分析完成！")
message("============================================")
message(paste0("识别的细胞类型数: ", ncol(marker_cosg$names)))
message(paste0("Top10标记基因总数: ", length(top_10)))
message(paste0("Top3标记基因总数: ", length(top_3)))
message("\n关键输出文件:")
message("  数据文件:")
message("    - data/cosg_celltype_marker_cosg.Rdata")
message("    - tables/all_marker_genes.csv")
message("    - tables/top10_markers_per_celltype.csv")
message("  可视化图形:")
message("    - figures/21-27_*.pdf (共7个可视化图)")
message("  摘要报告:")
message("    - data/marker_gene_summary.txt")
message("============================================")

message("\n✓ 05_标记基因分析.R 执行完成!")
message("下一步: 运行 06_基因集评分.R")
message("")


