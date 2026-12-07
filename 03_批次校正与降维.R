
# 首先运行环境配置脚本
source("00_环境配置.R")

# 打印脚本开始信息
message("============================================")
message("开始批次效应校正与降维分析...")
message("============================================")

# ============================================================================
# 第一部分: 加载标准化后的数据
# ============================================================================

message("\n[步骤1] 正在加载标准化后的数据...")

# 读取之前标准化处理后的Seurat对象
sce <- qs::qread("data/normalized_seurat_object.qs")

# 打印数据基本信息
message(paste0("  数据维度: ", dim(sce)[1], " 基因 x ", dim(sce)[2], " 细胞"))
message(paste0("  数据集数量: ", length(unique(sce$orig.ident))))
message(paste0("  主成分数量: ", ncol(sce@reductions$pca)))

message("✓ 数据加载完成")

# ============================================================================
# 第二部分: 准备批次校正
# ============================================================================

message("\n[步骤2] 正在准备批次校正...")

# 批次效应是什么？
# 1. 批次效应：由技术因素（而非生物学）导致的系统性差异
# 2. 来源：不同实验批次、测序平台、样本处理时间等
# 3. 影响：可能掩盖真实的生物学差异，或产生虚假的分组
#
# 为什么需要批次校正？
# 1. 本项目整合了5个不同的GEO数据集
# 2. 包含10X和Smart-seq2两种不同的测序技术
# 3. 样本来自不同的实验批次和患者
# 4. 必须校正这些技术性批次效应，才能准确识别生物学差异

# 设置Seurat对象的标识符为样本ID
# 这样可以在可视化时按样本着色
sce <- SetIdent(sce, value = "Sample")

# 将Sample信息也保存到orig.ident列
# Harmony会使用orig.ident列作为批次标识符
sce@meta.data$orig.ident <- sce@meta.data$Sample

# 检查批次分布
message("\n  批次(样本)分布:")
print(table(sce@meta.data$orig.ident))

# 检查每个批次的细胞数量
batch_sizes <- table(sce@meta.data$orig.ident)
message(paste0("\n  最小批次细胞数: ", min(batch_sizes)))
message(paste0("  最大批次细胞数: ", max(batch_sizes)))
message(paste0("  平均批次细胞数: ", round(mean(batch_sizes), 2)))

message("✓ 批次校正准备完成")



# 1. 每个样本的细胞数量
batch_sizes <- table(sce@meta.data$orig.ident)

# 2. 找到细胞数 < 100 的样本
small_batches <- names(batch_sizes[batch_sizes < 100])

# 3. 基于细胞列表过滤（最安全）
cells_to_keep <- rownames(sce@meta.data)[!(sce@meta.data$orig.ident %in% small_batches)]
sce <- subset(sce, cells = cells_to_keep)

# 4. 输出结果
message("删除的样本：")
print(small_batches)

message("\n剩余样本：")
print(table(sce@meta.data$orig.ident))

dim(sce)



# ============================================================================
# 第三部分: Harmony批次效应校正
# ============================================================================

message("\n[步骤3] 正在运行Harmony批次效应校正...")
message("  (这可能需要几分钟时间，请耐心等待...)")

# Harmony算法简介：
# 1. Harmony是一种基于迭代聚类的批次校正方法
# 2. 原理：在保持细胞类型结构的同时，消除批次间的系统性差异
# 3. 优点：
#    - 速度快，可扩展到大数据集
#    - 不需要预先定义细胞类型
#    - 保留数据的生物学结构
#    - 适合整合多个数据集
#
# Harmony的工作流程：
# 1. 在PCA空间中进行聚类
# 2. 对每个聚类，计算批次特异性的中心偏移
# 3. 校正这些偏移，使不同批次的相同细胞类型对齐
# 4. 迭代优化，直到收敛

# 记录开始时间
start_time <- Sys.time()

# 运行Harmony批次校正
seuratObj <- RunHarmony(
  object = sce,                    # Seurat对象
  group.by.vars = "orig.ident",    # 用于批次校正的变量（样本ID）
  dims.use = 1:15,                 # 使用前15个主成分进行校正
  max.iter.harmony = 20,           # 最大迭代次数
  verbose = TRUE                   # 打印详细进度信息
)

# 记录结束时间并计算耗时
end_time <- Sys.time()
time_taken <- difftime(end_time, start_time, units = "mins")

message(paste0("\n✓ Harmony批次校正完成! 耗时: ", round(time_taken, 2), " 分钟"))
message("  校正后的降维结果存储在: seuratObj@reductions$harmony")

# Harmony校正后的数据说明：
# - 原始PCA数据仍保留在@reductions$pca中
# - Harmony校正后的数据存储在@reductions$harmony中
# - 后续分析（UMAP、聚类等）将使用Harmony校正后的数据

# ============================================================================
# 第四部分: UMAP降维可视化
# ============================================================================

message("\n[步骤4] 正在进行UMAP降维...")

# UMAP (Uniform Manifold Approximation and Projection) 介绍：
# 1. UMAP是一种非线性降维方法
# 2. 将高维数据（15个Harmony维度）降到2维或3维进行可视化
# 3. 相比t-SNE，UMAP:
#    - 速度更快
#    - 更好地保留全局结构
#    - 参数更少，结果更稳定
#
# UMAP的作用：
# 1. 将复杂的高维数据投影到2D平面
# 2. 相似的细胞在2D空间中距离更近
# 3. 可以直观地观察细胞类型的分布和分离

# 运行UMAP降维
seuratObj <- RunUMAP(
  object = seuratObj,
  reduction = "harmony",           # 使用Harmony校正后的数据
  dims = 1:15,                     # 使用前15个Harmony维度
  verbose = FALSE                  # 不打印详细信息
)

message("✓ UMAP降维完成")
message("  UMAP坐标存储在: seuratObj@reductions$umap")

# ============================================================================
# 第五部分: 构建邻域图和聚类准备
# ============================================================================

message("\n[步骤5] 正在构建细胞邻域图...")

# K-近邻图(K-Nearest Neighbor graph)的作用：
# 1. 用于后续的聚类分析
# 2. 每个细胞连接到它在高维空间中最近的K个细胞
# 3. 基于这个图可以识别细胞群落（聚类）
#
# 工作原理：
# 1. 在Harmony校正后的空间中计算细胞间的距离
# 2. 对每个细胞，找到最近的K个邻居
# 3. 构建加权图：相似的细胞之间边的权重更大

# FindNeighbors函数构建KNN图
seuratObj <- FindNeighbors(
  object = seuratObj,
  reduction = "harmony",           # 使用Harmony校正后的数据
  dims = 1:15,                     # 使用前15个Harmony维度
  k.param = 20,                    # K值：每个细胞连接到20个最近邻
  verbose = FALSE                  # 不打印详细信息
)

message("✓ 邻域图构建完成")
message("  KNN图存储在: seuratObj@graphs$RNA_nn")
message("  SNN图存储在: seuratObj@graphs$RNA_snn")

# KNN vs SNN:
# - KNN (K-Nearest Neighbors): K个最近邻
# - SNN (Shared Nearest Neighbors): 共享近邻，考虑了邻居的邻居
# - SNN图对聚类通常更稳定

# ============================================================================
# 第六部分: 批次校正效果可视化
# ============================================================================

message("\n[步骤6] 正在生成批次校正效果可视化...")

# 6.1 校正前后的PCA对比
message("  生成PCA对比图...")

pdf("figures/06_batch_effect_pca_comparison.pdf", width = 16, height = 6)

# 校正前：按数据集着色的PCA图
p1 <- DimPlot(
  sce,
  reduction = "pca",
  group.by = "orig.ident",
  pt.size = 0.5,raster=FALSE
) +
  ggtitle("Before Harmony: PCA") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# 校正后：按数据集着色的Harmony图
p2 <- DimPlot(
  seuratObj,
  reduction = "harmony",
  group.by = "orig.ident",
  pt.size = 0.5,raster=FALSE
) +
  ggtitle("After Harmony") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# 并排展示
print(p1 | p2)

dev.off()

message("✓ PCA对比图已保存至: figures/06_batch_effect_pca_comparison.pdf")

# 6.2 UMAP可视化：按数据集着色
message("  生成UMAP数据集分布图...")

pdf("figures/07_umap_by_dataset.pdf", width = 10, height = 8)

DimPlot(
  seuratObj,
  reduction = "umap",
  group.by = "orig.ident",
  pt.size = 0.8,
  raster = FALSE
) +
  ggtitle("UMAP: Colored by Dataset (After Harmony)") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    legend.position = "right"
  )

dev.off()

message("✓ UMAP数据集分布图已保存至: figures/07_umap_by_dataset.pdf")

# 6.3 UMAP可视化：按细胞类型着色
message("  生成UMAP细胞类型分布图...")

pdf("figures/08_umap_by_celltype.pdf", width = 12, height = 8)

DimPlot(
  seuratObj,
  reduction = "umap",
  group.by = "Celltype..minor.lineage.",
  label = FALSE,                   # 不显示标签
  pt.size = 0.8,
  raster = FALSE,
  cols = mycolors                  # 使用全局配色方案
) +
  ggtitle("UMAP: Colored by Cell Type") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    legend.position = "right"
  )

dev.off()

message("✓ UMAP细胞类型分布图已保存至: figures/08_umap_by_celltype.pdf")

# 6.4 UMAP可视化：带标签的细胞类型
message("  生成带标签的UMAP细胞类型图...")

pdf("figures/09_umap_by_celltype_labeled.pdf", width = 12, height = 8)

DimPlot(
  seuratObj,
  reduction = "umap",
  group.by = "Celltype..minor.lineage.",
  label = TRUE,                    # 显示标签
  label.size = 5,
  label.box = TRUE,                # 标签加边框
  repel = TRUE,                    # 标签避免重叠
  pt.size = 0.8,
  raster = FALSE,
  cols = mycolors
) +
  ggtitle("UMAP: Cell Types with Labels") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    legend.position = "none"       # 有标签时隐藏图例
  )

dev.off()

message("✓ 带标签的UMAP图已保存至: figures/09_umap_by_celltype_labeled.pdf")

# 6.5 UMAP可视化：按患者分组
message("  生成UMAP患者分布图...")

# pdf("figures/10_umap_by_patient.pdf", width = 12, height = 8)
# 
# DimPlot(
#   seuratObj,
#   reduction = "umap",
#   group.by = "Patient",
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
# message("✓ UMAP患者分布图已保存至: figures/10_umap_by_patient.pdf")

# # 6.6 分面UMAP：每个数据集单独展示
# message("  生成分面UMAP图...")
# 
# pdf("figures/11_umap_split_by_dataset.pdf", width = 20, height = 8)
# 
# DimPlot(
#   seuratObj,
#   reduction = "umap",
#   split.by = "orig.ident",         # 按数据集分面
#   group.by = "Celltype..minor.lineage.",
#   ncol = 3,                        # 每行3个子图
#   pt.size = 0.5,
#   raster = FALSE,
#   cols = mycolors
# ) +
#   ggtitle("UMAP: Split by Dataset") +
#   theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16))
# 
# dev.off()
# 
# message("✓ 分面UMAP图已保存至: figures/11_umap_split_by_dataset.pdf")

# ============================================================================
# 第七部分: 批次校正质量评估
# ============================================================================

message("\n[步骤7] 正在评估批次校正质量...")

# 提取Harmony校正后的坐标
harmony_embeddings <- Embeddings(seuratObj, reduction = "harmony")

# 计算每个批次在Harmony空间中的中心
batch_centers <- aggregate(
  harmony_embeddings[, 1:2],
  by = list(seuratObj$orig.ident),
  FUN = mean
)
colnames(batch_centers) <- c("Batch", "Harmony_1", "Harmony_2")

message("\n  各批次在Harmony空间的中心坐标:")
print(batch_centers)

# 保存批次中心坐标
write.csv(batch_centers, "tables/batch_centers_harmony.csv", row.names = FALSE)
message("✓ 批次中心坐标已保存至: tables/batch_centers_harmony.csv")

# 计算批次间的距离（评估批次是否被很好地整合）
batch_dist_matrix <- as.matrix(dist(batch_centers[, -1]))
rownames(batch_dist_matrix) <- batch_centers$Batch
colnames(batch_dist_matrix) <- batch_centers$Batch

message("\n  批次间距离矩阵（越小说明整合越好）:")
print(round(batch_dist_matrix, 2))

# 保存距离矩阵
write.csv(batch_dist_matrix, "tables/batch_distance_matrix.csv")
message("✓ 批次距离矩阵已保存至: tables/batch_distance_matrix.csv")

# ============================================================================
# 第八部分: 重命名对象并添加元数据
# ============================================================================

message("\n[步骤8] 正在整理数据对象...")

# 为了保持与原代码一致性，重命名对象为sce.all
sce.all <- seuratObj

# 添加简化的细胞类型列名
# Celltype..minor.lineage. 名字太长，添加一个简短的别名
sce.all$celltype <- sce.all$Celltype..minor.lineage.

# 提取并保存元数据
phe <- sce.all@meta.data

# 保存元数据到RData格式（与原代码保持一致）
save(phe, file = 'data/phe_by_markers.Rdata')
message("✓ 元数据已保存至: data/phe_by_markers.Rdata")

message("✓ 数据对象整理完成")

# ============================================================================
# 第九部分: 保存批次校正后的数据
# ============================================================================

message("\n[步骤9] 正在保存批次校正后的数据...")
dim(sce.all)
# 保存完整的Seurat对象（qs格式，快速）
qs::qsave(sce.all, file = "data/harmony_integrated_object.qs")
message("✓ Harmony校正后的数据已保存至: data/harmony_integrated_object.qs")

# 同时保存为sce.all.qs（与后续脚本保持一致）
qs::qsave(sce.all, file = "data/sce.all.qs")
message("✓ 数据也保存至: data/sce.all.qs（用于后续分析）")

# 保存元数据CSV
write.csv(sce.all@meta.data, "tables/harmony_metadata.csv", row.names = TRUE)
message("✓ 元数据CSV已保存至: tables/harmony_metadata.csv")

# 生成批次校正摘要报告
harmony_summary <- c(
  "============================================",
  "Harmony批次校正摘要",
  "============================================",
  paste0("分析时间: ", Sys.time()),
  "",
  "## 数据维度",
  paste0("细胞数: ", ncol(sce.all)),
  paste0("基因数: ", nrow(sce.all)),
  paste0("批次数: ", length(unique(sce.all$orig.ident))),
  "",
  "## Harmony参数",
  "校正变量: orig.ident (Sample)",
  "使用维度: 1-15 (PCA)",
  "最大迭代: 20",
  "",
  "## 降维方法",
  "UMAP维度: 2D",
  "输入数据: Harmony校正后的15个维度",
  "",
  "## 邻域图",
  "K参数: 20",
  "基于: Harmony空间",
  "",
  "## 批次分布",
  capture.output(print(table(sce.all$orig.ident))),
  "",
  "## 细胞类型分布",
  capture.output(print(table(sce.all$celltype))),
  "",
  "## 批次整合质量",
  "批次间平均距离:",
  capture.output(print(round(mean(batch_dist_matrix[upper.tri(batch_dist_matrix)]), 3))),
  "============================================"
)

writeLines(harmony_summary, "data/harmony_summary.txt")
message("✓ Harmony摘要已保存至: data/harmony_summary.txt")

# ============================================================================
# 脚本结束
# ============================================================================

message("\n============================================")
message("批次效应校正与降维分析完成！")
message("============================================")
message(paste0("处理的细胞数: ", ncol(sce.all)))
message(paste0("整合的批次数: ", length(unique(sce.all$orig.ident))))
message(paste0("细胞类型数: ", length(unique(sce.all$celltype))))
message("\n关键结果文件:")
message("  - data/sce.all.qs: 完整的Seurat对象")
message("  - data/phe_by_markers.Rdata: 元数据")
message("  - figures/: 所有可视化图形")
message("============================================")

message("\n✓ 03_批次校正与降维.R 执行完成!")
message("下一步: 运行 04_细胞类型注释.R 或 05_标记基因分析.R")
message("")


