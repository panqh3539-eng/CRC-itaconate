# ============================================================================
# 脚本名称: 04_细胞类型注释.R
# 功能描述: 细胞类型可视化和统计分析
# 依赖脚本: 03_批次校正与降维.R
# 输入数据: data/sce.all.qs
# 输出数据: 各种细胞类型可视化图形和统计表格
# 作者: 单细胞数据分析流程
# 创建日期: 2025
# ============================================================================

# 首先运行环境配置脚本
source("00_环境配置.R")

# 打印脚本开始信息
message("============================================")
message("开始细胞类型注释与可视化...")
message("============================================")

# ============================================================================
# 第一部分: 加载批次校正后的数据
# ============================================================================

message("\n[步骤1] 正在加载数据...")

# 读取Harmony批次校正后的Seurat对象
sce.all <- qs::qread("data/sce.all.qs")

# 打印数据基本信息
message(paste0("  数据维度: ", dim(sce.all)[1], " 基因 x ", dim(sce.all)[2], " 细胞"))
message(paste0("  细胞类型数: ", length(unique(sce.all$celltype))))
message(paste0("  数据集数: ", length(unique(sce.all$orig.ident))))

message("✓ 数据加载完成")

# ============================================================================
# 第二部分: 细胞类型分布统计
# ============================================================================

message("\n[步骤2] 正在进行细胞类型分布统计...")

# 2.1 统计每种细胞类型的数量
celltype_counts <- table(sce.all$celltype)

# 转换为数据框便于保存和查看
celltype_df <- data.frame(
  Celltype = names(celltype_counts),
  Count = as.numeric(celltype_counts),
  Percentage = round(as.numeric(celltype_counts) / ncol(sce.all) * 100, 2)
)

# 按细胞数量排序（从大到小）
celltype_df <- celltype_df[order(celltype_df$Count, decreasing = TRUE), ]

# 打印细胞类型分布
message("\n细胞类型分布:")
print(celltype_df)

# 保存细胞类型统计表
write.csv(
  celltype_df,
  "tables/celltype_distribution.csv",
  row.names = FALSE
)
message("✓ 细胞类型统计表已保存至: tables/celltype_distribution.csv")

# 2.2 统计每个数据集中的细胞类型分布
dataset_celltype <- table(sce.all$orig.ident, sce.all$celltype)

# 转换为数据框
dataset_celltype_df <- as.data.frame.matrix(dataset_celltype)

# 添加总计列
dataset_celltype_df$Total <- rowSums(dataset_celltype_df)

# 保存数据集-细胞类型交叉表
write.csv(
  dataset_celltype_df,
  "tables/dataset_celltype_crosstab.csv",
  row.names = TRUE
)
message("✓ 数据集-细胞类型交叉表已保存至: tables/dataset_celltype_crosstab.csv")

# 2.3 统计每个患者的细胞类型分布
patient_celltype <- table(sce.all$Patient, sce.all$celltype)

# 转换为数据框
patient_celltype_df <- as.data.frame.matrix(patient_celltype)

# 添加总计列
patient_celltype_df$Total <- rowSums(patient_celltype_df)

# 保存患者-细胞类型交叉表
write.csv(
  patient_celltype_df,
  "tables/patient_celltype_crosstab.csv",
  row.names = TRUE
)
message("✓ 患者-细胞类型交叉表已保存至: tables/patient_celltype_crosstab.csv")

message("✓ 细胞类型统计分析完成")

# ============================================================================
# 第三部分: UMAP可视化 - 按细胞类型着色
# ============================================================================

message("\n[步骤3] 正在生成UMAP细胞类型可视化...")

# 3.1 基础UMAP图 - 按细胞类型着色（无标签）
message("  生成基础UMAP图（无标签）...")

# pdf("figures/12_umap_celltype_basic.pdf", width = 12, height = 8)
# 
# # 使用DimPlot绘制UMAP
# # reduction: 指定使用umap降维结果
# # group.by: 按细胞类型分组着色
# # pt.size: 点的大小
# # raster: 是否栅格化（FALSE保持矢量图）
# # cols: 使用自定义配色方案
# DimPlot(
#   sce.all,
#   reduction = "umap",
#   group.by = "celltype",
#   label = FALSE,               # 不显示标签
#   pt.size = 0.8,
#   raster = FALSE,
#   cols = mycolors
# ) +
#   ggtitle("UMAP: Cell Types") +
#   theme(
#     plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
#     legend.position = "right"
#   )
# 
# dev.off()
# 
# message("✓ 基础UMAP图已保存至: figures/12_umap_celltype_basic.pdf")
# 
# # 3.2 带标签的UMAP图 - 按细胞类型着色
# message("  生成带标签的UMAP图...")
# 
# pdf("figures/13_umap_celltype_labeled.pdf", width = 12, height = 8)
# 
# # label = TRUE: 显示细胞类型标签
# # label.size: 标签字体大小
# # label.box: 标签是否加边框
# # repel: 使用ggrepel避免标签重叠
# DimPlot(
#   sce.all,
#   reduction = "umap",
#   group.by = "celltype",
#   label = TRUE,                # 显示标签
#   label.size = 5,
#   label.box = TRUE,            # 标签加边框
#   repel = TRUE,                # 避免标签重叠
#   pt.size = 0.8,
#   raster = FALSE,
#   cols = mycolors
# ) +
#   ggtitle("UMAP: Cell Types with Labels") +
#   theme(
#     plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
#     legend.position = "none"   # 有标签时隐藏图例
#   )
# 
# dev.off()
# 
# message("✓ 带标签UMAP图已保存至: figures/13_umap_celltype_labeled.pdf")
# 
# # ============================================================================
# # 第四部分: UMAP可视化 - 按数据集分面展示
# # ============================================================================
# 
# message("\n[步骤4] 正在生成分面UMAP图...")

# # 4.1 按数据集分面展示细胞类型
# message("  生成按数据集分面的UMAP图...")
# 
# pdf("figures/14_umap_split_by_dataset.pdf", width = 20, height = 8)
# 
# # split.by: 按指定列分面展示
# # ncol: 每行显示的子图数量
# DimPlot(
#   sce.all,
#   reduction = "umap",
#   split.by = "orig.ident",     # 按数据集分面
#   group.by = "celltype",
#   label = FALSE,
#   ncol = 3,                    # 每行3个子图
#   pt.size = 0.5,
#   raster = FALSE,
#   cols = mycolors
# ) +
#   ggtitle("UMAP: Cell Types Split by Dataset") +
#   theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16))
# 
# dev.off()
# 
# message("✓ 按数据集分面的UMAP图已保存至: figures/14_umap_split_by_dataset.pdf")
# 
# # 4.2 按数据集分面展示细胞类型（带标签）
# message("  生成按数据集分面的UMAP图（带标签）...")
# 
# pdf("figures/15_umap_split_by_dataset_labeled.pdf", width = 20, height = 8)
# 
# DimPlot(
#   sce.all,
#   reduction = "umap",
#   split.by = "orig.ident",     # 按数据集分面
#   group.by = "celltype",
#   label = TRUE,                # 显示标签
#   label.size = 3,
#   ncol = 3,
#   pt.size = 0.5,
#   raster = FALSE,
#   cols = mycolors
# ) +
#   ggtitle("UMAP: Cell Types Split by Dataset (Labeled)") +
#   theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16))
# 
# dev.off()
# 
# message("✓ 按数据集分面的UMAP图（带标签）已保存至: figures/15_umap_split_by_dataset_labeled.pdf")

# ============================================================================
# 第五部分: UMAP可视化 - 其他元数据
# ============================================================================
# 
# message("\n[步骤5] 正在生成其他元数据的UMAP图...")
# 
# # 5.1 按数据集着色
# message("  生成按数据集着色的UMAP图...")
# 
# pdf("figures/16_umap_by_dataset.pdf", width = 10, height = 8)
# 
# DimPlot(
#   sce.all,
#   reduction = "umap",
#   group.by = "orig.ident",     # 按数据集着色
#   pt.size = 0.8,
#   raster = FALSE
# ) +
#   ggtitle("UMAP: Colored by Dataset") +
#   theme(
#     plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
#     legend.position = "right"
#   )
# 
# dev.off()
# 
# message("✓ 按数据集着色的UMAP图已保存至: figures/16_umap_by_dataset.pdf")
# 
# # 5.2 按患者着色
# message("  生成按患者着色的UMAP图...")
# 
# pdf("figures/17_umap_by_patient.pdf", width = 12, height = 8)
# 
# DimPlot(
#   sce.all,
#   reduction = "umap",
#   group.by = "Patient",        # 按患者着色
#   pt.size = 0.8,
#   raster = FALSE,
#   cols = mycolors
# ) +
#   ggtitle("UMAP: Colored by Patient") +
#   theme(
#     plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
#     legend.position = "right"
#   )
# 
# dev.off()
# 
# message("✓ 按患者着色的UMAP图已保存至: figures/17_umap_by_patient.pdf")

# # 5.3 按样本着色
# message("  生成按样本着色的UMAP图...")
# 
# pdf("figures/18_umap_by_sample.pdf", width = 12, height = 8)
# 
# DimPlot(
#   sce.all,
#   reduction = "umap",
#   group.by = "Sample",         # 按样本着色
#   pt.size = 0.8,
#   raster = FALSE,
#   cols = mycolors
# ) +
#   ggtitle("UMAP: Colored by Sample") +
#   theme(
#     plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
#     legend.position = "right"
#   )
# 
# dev.off()
# 
# message("✓ 按样本着色的UMAP图已保存至: figures/18_umap_by_sample.pdf")

# ============================================================================
# 第六部分: 细胞类型比例可视化
# ============================================================================

message("\n[步骤6] 正在生成细胞类型比例图...")

# 6.1 按数据集的细胞类型比例堆叠柱状图
message("  生成按数据集的细胞类型比例图...")

# 准备数据：计算每个数据集中各细胞类型的比例
prop_data <- sce.all@meta.data %>%
  dplyr::group_by(orig.ident, celltype) %>%              # 按数据集和细胞类型分组
  dplyr::summarise(count = dplyr::n(), .groups = "drop") %>%    # 计数
  dplyr::group_by(orig.ident) %>%                        # 按数据集分组
  dplyr::mutate(proportion = count / sum(count) * 100)   # 计算比例

pdf("figures/19_celltype_proportion_by_dataset.pdf", width = 12, height = 8)

# 绘制堆叠柱状图
# position = "fill": 填充到100%
ggplot(prop_data, aes(x = orig.ident, y = proportion, fill = celltype)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_manual(values = mycolors) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(
    title = "Cell Type Proportion by Dataset",
    x = "Dataset",
    y = "Proportion (%)",
    fill = "Cell Type"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14, face = "bold"),
    legend.position = "right"
  )

dev.off()

message("✓ 细胞类型比例图已保存至: figures/19_celltype_proportion_by_dataset.pdf")

# 6.2 细胞类型数量柱状图
message("  生成细胞类型数量柱状图...")

pdf("figures/20_celltype_barplot.pdf", width = 12, height = 6)

# 将celltype_df按数量排序后绘图
ggplot(celltype_df, aes(x = reorder(Celltype, -Count), y = Count, fill = Celltype)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = mycolors) +
  labs(
    title = "Cell Count by Cell Type",
    x = "Cell Type",
    y = "Number of Cells"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14, face = "bold"),
    legend.position = "none"
  ) +
  # 在柱子上添加数值标签
  geom_text(aes(label = Count), vjust = -0.5, size = 3)

dev.off()

message("✓ 细胞类型数量柱状图已保存至: figures/20_celltype_barplot.pdf")

# ============================================================================
# 第七部分: 生成细胞类型注释摘要报告
# ============================================================================

message("\n[步骤7] 正在生成细胞类型注释摘要...")

# 创建摘要信息
celltype_summary <- c(
  "============================================",
  "细胞类型注释摘要",
  "============================================",
  paste0("分析时间: ", Sys.time()),
  "",
  "## 数据概况",
  paste0("总细胞数: ", ncol(sce.all)),
  paste0("总基因数: ", nrow(sce.all)),
  paste0("细胞类型数: ", length(unique(sce.all$celltype))),
  paste0("数据集数: ", length(unique(sce.all$orig.ident))),
  paste0("患者数: ", length(unique(sce.all$Patient))),
  paste0("样本数: ", length(unique(sce.all$Sample))),
  "",
  "## 细胞类型分布",
  capture.output(print(celltype_df)),
  "",
  "## 各数据集细胞类型分布",
  capture.output(print(dataset_celltype)),
  "",
  "## 主要细胞类型",
  paste0("最多的细胞类型: ", celltype_df$Celltype[1],
         " (", celltype_df$Count[1], " cells, ",
         celltype_df$Percentage[1], "%)"),
  paste0("最少的细胞类型: ", celltype_df$Celltype[nrow(celltype_df)],
         " (", celltype_df$Count[nrow(celltype_df)], " cells, ",
         celltype_df$Percentage[nrow(celltype_df)], "%)"),
  "",
  "## 细胞类型列表",
  paste(unique(sce.all$celltype), collapse = ", "),
  "============================================"
)

# 保存摘要到文本文件
writeLines(celltype_summary, "data/celltype_annotation_summary.txt")
message("✓ 细胞类型注释摘要已保存至: data/celltype_annotation_summary.txt")


