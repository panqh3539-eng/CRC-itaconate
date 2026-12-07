
# 首先运行环境配置脚本
source("00_环境配置.R")

# 打印脚本开始信息
message("============================================")
message("开始数据质控与标准化...")
message("============================================")

# ============================================================================
# 第一部分: 加载合并后的数据
# ============================================================================

message("\n[步骤1] 正在加载合并后的数据...")

# 使用qs::qread快速读取之前保存的Seurat对象
sce <- qs::qread("data/merged_seurat_object.qs")

# 打印数据基本信息
message(paste0("  加载的数据维度: ", dim(sce)[1], " 基因 x ", dim(sce)[2], " 细胞"))
message(paste0("  细胞类型数量: ", length(unique(sce$Celltype..minor.lineage.))))

# 检查数据对象的类型
message(paste0("  对象类型: ", class(sce)))
print(table(sce$Sample_original))
print(table(sce$Sample))
sce$orig.ident=sce$Sample
# 查看数据集来源分布
message("\n  数据集来源分布:")
print(table(sce$orig.ident))

message("✓ 数据加载完成")

# ============================================================================
# 第二部分: 数据标准化 (Normalization)
# ============================================================================

message("\n[步骤2] 正在进行数据标准化...")

# 使用LogNormalize方法进行数据标准化
# 标准化的目的：
# 1. 消除测序深度差异（不同细胞测到的总reads数不同）
# 2. 使不同细胞的表达值可比较
#
# LogNormalize方法的步骤：
# 1. 将每个细胞的counts除以该细胞的总counts
# 2. 乘以scale.factor（默认10000），得到CPM (counts per 10000)
# 3. 取log1p（即log(x+1)），避免log(0)的问题
#
# 公式: log1p(counts / total_counts * scale_factor)

sce <- NormalizeData(
  object = sce,                               # Seurat对象
  normalization.method = "LogNormalize",      # 标准化方法
  scale.factor = 1e4                          # 缩放因子10000 (1e4)
)

message("  标准化方法: LogNormalize")
message("  缩放因子: 10000")
message("✓ 数据标准化完成")

# ============================================================================
# 第三部分: 识别高变基因 (Highly Variable Features)
# ============================================================================

message("\n[步骤3] 正在识别高变基因...")

# 为什么要识别高变基因？
# 1. 单细胞数据通常有20000+个基因，大部分基因在细胞间表达相似
# 2. 高变基因(highly variable genes)在细胞间表达差异大
# 3. 这些基因携带了区分细胞类型的主要信息
# 4. 使用高变基因进行下游分析可以：
#    - 减少计算量
#    - 降低噪音
#    - 突出生物学差异

# FindVariableFeatures函数寻找高变基因
# 默认使用vst方法（variance stabilizing transformation）
sce <- FindVariableFeatures(
  object = sce,                   # Seurat对象
  selection.method = "vst",       # 特征选择方法（vst、mean.var.plot、dispersion）
  nfeatures = 2000                # 选择前2000个高变基因
)

# 提取高变基因的名称
variable_genes <- VariableFeatures(sce)

message(paste0("  识别的高变基因数量: ", length(variable_genes)))
message(paste0("  高变基因示例: ", paste(head(variable_genes, 10), collapse = ", ")))

# 保存高变基因列表到文件
write.csv(
  data.frame(gene = variable_genes),
  "tables/highly_variable_genes.csv",
  row.names = FALSE
)
message("✓ 高变基因列表已保存至: tables/highly_variable_genes.csv")

# 可视化高变基因的选择
# VariableFeaturePlot展示基因的平均表达vs方差关系
# 标记出被选中的高变基因（红色）
message("\n  正在生成高变基因可视化图...")

pdf("figures/01_highly_variable_genes.pdf", width = 10, height = 6)

# 创建高变基因散点图
plot1 <- VariableFeaturePlot(sce)

# 添加前10个高变基因的标签
plot2 <- LabelPoints(
  plot = plot1,
  points = head(variable_genes, 10),
  repel = TRUE,                    # 使用ggrepel避免标签重叠
  xnudge = 0,
  ynudge = 0
)

print(plot2)
dev.off()

message("✓ 高变基因可视化图已保存至: figures/01_highly_variable_genes.pdf")

# ============================================================================
# 第四部分: 数据缩放 (Scaling)
# ============================================================================

message("\n[步骤4] 正在进行数据缩放...")

# 为什么要进行数据缩放？
# 1. 消除不同基因表达水平差异的影响
# 2. 使每个基因的贡献相等（防止高表达基因主导分析）
# 3. PCA等降维方法要求数据是中心化和标准化的
#
# ScaleData的操作：
# 1. 对每个基因（按行）计算均值和标准差
# 2. 将表达值减去均值，再除以标准差
# 3. 结果：每个基因的均值=0，标准差=1
#
# 公式: (x - mean(x)) / sd(x)

# 这里我们对所有基因进行缩放
# 也可以只对高变基因缩放以节省时间：features = variable_genes
sce <- ScaleData(
  object = sce,                   # Seurat对象
  features = NULL                 # NULL表示对所有基因缩放；也可以指定基因子集
)

message("  缩放的基因数量: 所有基因")
message("  缩放后的数据存储在: sce@assays$RNA@scale.data")
message("✓ 数据缩放完成")

# ============================================================================
# 第五部分: 主成分分析 (PCA)
# ============================================================================

message("\n[步骤5] 正在进行主成分分析(PCA)...")

# 主成分分析(Principal Component Analysis, PCA)的作用：
# 1. 降维：将高维数据（2000个基因）转换为低维数据（50个PC）
# 2. 去噪：前几个PC捕获主要的生物学变异，去除技术噪音
# 3. 加速：后续分析使用PC而非原始基因，大幅提速
#
# PCA的原理：
# 1. 寻找数据变异最大的方向（第一主成分PC1）
# 2. 在与PC1正交的方向中寻找变异第二大的方向（PC2）
# 3. 依此类推，得到PC3, PC4, ...
# 4. 每个PC是基因的线性组合

# 运行PCA，默认使用之前识别的高变基因
sce <- RunPCA(
  object = sce,                        # Seurat对象
  features = VariableFeatures(sce),    # 使用高变基因进行PCA
  npcs = 50,                           # 计算前50个主成分
  verbose = FALSE                      # 不打印详细信息
)

message(paste0("  计算的主成分数量: 50"))
message("  PCA结果存储在: sce@reductions$pca")

# 打印前5个PC对应的基因
message("\n  前5个主成分的代表性基因:")
print(sce[["pca"]], dims = 1:5, nfeatures = 5)

# 可视化PCA结果
message("\n  正在生成PCA可视化图...")

# 创建肘部图(Elbow Plot)
# 用于选择合适的PC数量进行下游分析
# x轴：主成分编号，y轴：标准差
# 在"肘部"（曲线变平缓处）之前的PC包含主要的生物学变异
pdf("figures/02_pca_elbow_plot.pdf", width = 8, height = 6)
ElbowPlot(sce, ndims = 50) +
  ggtitle("PCA Elbow Plot") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
dev.off()

message("✓ 肘部图已保存至: figures/02_pca_elbow_plot.pdf")

# 绘制前两个主成分的散点图
# 按数据集来源着色
pdf("figures/03_pca_by_dataset.pdf", width = 8, height = 6)
DimPlot(
  sce,
  reduction = "pca",
  group.by = "orig.ident",
  pt.size = 0.5,raster=FALSE
) +
  ggtitle("PCA: Colored by Dataset") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
dev.off()

message("✓ PCA数据集分布图已保存至: figures/03_pca_by_dataset.pdf")

# 按细胞类型着色
pdf("figures/04_pca_by_celltype.pdf", width = 10, height = 6)
DimPlot(
  sce,
  reduction = "pca",
  group.by = "Celltype..minor.lineage.",
  pt.size = 0.5,raster=FALSE
) +
  ggtitle("PCA: Colored by Cell Type") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
dev.off()

message("✓ PCA细胞类型分布图已保存至: figures/04_pca_by_celltype.pdf")

# ============================================================================
# 第六部分: 生成质控报告
# ============================================================================

message("\n[步骤6] 正在生成质控报告...")

# 提取元数据用于质控分析
metadata <- sce@meta.data

# 计算每个细胞的基因数和UMI数统计
# nFeature_RNA: 每个细胞检测到的基因数
# nCount_RNA: 每个细胞的UMI总数（总reads数）

# 统计摘要
qc_summary <- data.frame(
  Metric = c(
    "Total Cells",
    "Total Genes",
    "Mean Genes per Cell",
    "Median Genes per Cell",
    "Mean UMIs per Cell",
    "Median UMIs per Cell",
    "Number of Cell Types",
    "Number of Datasets"
  ),
  Value = c(
    ncol(sce),
    nrow(sce),
    round(mean(metadata$nFeature_RNA), 2),
    median(metadata$nFeature_RNA),
    round(mean(metadata$nCount_RNA), 2),
    median(metadata$nCount_RNA),
    length(unique(metadata$Celltype..minor.lineage.)),
    length(unique(metadata$orig.ident))
  )
)

# 保存质控摘要
write.csv(qc_summary, "tables/qc_summary.csv", row.names = FALSE)
message("✓ 质控摘要已保存至: tables/qc_summary.csv")

# 打印摘要信息
message("\n质控摘要:")
print(qc_summary)

# 绘制质控指标的小提琴图
pdf("figures/05_qc_violin_plots.pdf", width = 12, height = 5)

# 基因数分布
p1 <- VlnPlot(
  sce,
  features = "nFeature_RNA",
  group.by = "orig.ident",
  pt.size = 0
) +
  ggtitle("Genes per Cell") +
  theme(plot.title = element_text(hjust = 0.5))

# UMI数分布
p2 <- VlnPlot(
  sce,
  features = "nCount_RNA",
  group.by = "orig.ident",
  pt.size = 0
) +
  ggtitle("UMIs per Cell") +
  theme(plot.title = element_text(hjust = 0.5))

# 组合图形
print(p1 | p2)

dev.off()

message("✓ 质控小提琴图已保存至: figures/05_qc_violin_plots.pdf")

# ============================================================================
# 第七部分: 保存标准化后的数据
# ============================================================================

message("\n[步骤7] 正在保存标准化后的数据...")

# 保存完整的Seurat对象
qs::qsave(sce, file = "data/normalized_seurat_object.qs")
message("✓ 标准化后的数据已保存至: data/normalized_seurat_object.qs")

# 保存处理后的元数据
write.csv(sce@meta.data, "tables/normalized_metadata.csv", row.names = TRUE)
message("✓ 元数据已保存至: tables/normalized_metadata.csv")

# 生成处理摘要报告
processing_summary <- c(
  "============================================",
  "数据标准化与质控摘要",
  "============================================",
  paste0("处理时间: ", Sys.time()),
  "",
  "## 数据维度",
  paste0("总基因数: ", nrow(sce)),
  paste0("总细胞数: ", ncol(sce)),
  "",
  "## 标准化参数",
  "方法: LogNormalize",
  "缩放因子: 10000",
  "",
  "## 特征选择",
  paste0("高变基因数量: ", length(VariableFeatures(sce))),
  "选择方法: vst",
  "",
  "## 数据缩放",
  "缩放范围: 所有基因",
  "",
  "## PCA降维",
  "主成分数量: 50",
  "使用的特征: 高变基因",
  "",
  "## 质控指标",
  paste0("平均基因数/细胞: ", round(mean(metadata$nFeature_RNA), 2)),
  paste0("中位基因数/细胞: ", median(metadata$nFeature_RNA)),
  paste0("平均UMI数/细胞: ", round(mean(metadata$nCount_RNA), 2)),
  paste0("中位UMI数/细胞: ", median(metadata$nCount_RNA)),
  "",
  "## 数据集分布",
  capture.output(print(table(sce$orig.ident))),
  "",
  "## 细胞类型分布",
  capture.output(print(table(sce$Celltype..minor.lineage.))),
  "============================================"
)

writeLines(processing_summary, "data/normalization_summary.txt")
message("✓ 处理摘要已保存至: data/normalization_summary.txt")

# ============================================================================
# 脚本结束
# ============================================================================

message("\n============================================")
message("数据标准化与质控完成！")
message("============================================")
message(paste0("处理的细胞数: ", ncol(sce)))
message(paste0("处理的基因数: ", nrow(sce)))
message(paste0("高变基因数: ", length(VariableFeatures(sce))))
message(paste0("主成分数: 50"))
message("============================================")

message("\n✓ 02_质控与标准化.R 执行完成!")
message("下一步: 运行 03_批次校正与降维.R")
message("")


