# ============================================================================
# 脚本名称: 10_巨噬细胞亚群.R
# 功能描述: 巨噬细胞亚群分析 - 重聚类、功能模块评分、标记基因、相关性分析
# 依赖脚本: 09_干性分析.R
# 输入数据: data/sce.all.qs
# 输出数据:
#   - 巨噬细胞亚群注释
#   - 12个功能模块评分
#   - 标记基因列表
#   - 相关性分析结果
#   - 22个可视化图形
# 作者: 单细胞数据分析流程
# 创建日期: 2025
# ============================================================================

# 首先运行环境配置脚本
source("00_环境配置.R")

# 打印脚本开始信息
message("============================================")
message("开始巨噬细胞亚群分析...")
message("============================================")

# ============================================================================
# 第一部分: 加载数据并提取巨噬细胞
# ============================================================================

message("\n[步骤1] 正在加载数据并提取巨噬细胞...")

# 读取Seurat对象
sce.all <- qs::qread("data/sce.all.qs")

message(paste0("  总细胞数: ", ncol(sce.all)))
message(paste0("  细胞类型数: ", length(unique(sce.all$celltype))))

# 统计巨噬细胞数量
macro_count <- sum(sce.all$celltype == "Mono.Macro")
message(paste0("  巨噬细胞数量: ", macro_count, " (",
               round(macro_count/ncol(sce.all)*100, 2), "%)"))

# 子集提取巨噬细胞
# subset函数：从Seurat对象中筛选满足条件的细胞
sce.all <- subset(sce.all, subset = celltype == "Mono.Macro")

message(paste0("✓ 巨噬细胞提取完成，共 ", ncol(sce.all), " 个细胞"))

# ============================================================================
# 第二部分: 重新标准化和降维
# ============================================================================

message("\n[步骤2] 正在对巨噬细胞进行重新标准化和降维...")
message("  (这可能需要几分钟时间，请耐心等待...)")

# 2.1 标准化
# NormalizeData: 对原始count进行log标准化
# normalization.method="LogNormalize": 使用log(count/总count*10000 + 1)
# scale.factor=10000: 缩放因子
message("  正在进行标准化...")
sce.all <- NormalizeData(
  sce.all,
  normalization.method = "LogNormalize",
  scale.factor = 10000
)

# 2.2 识别高变基因
# FindVariableFeatures: 识别在细胞间表达变异最大的基因
# selection.method="vst": 使用方差稳定化转换方法
# nfeatures=2000: 选择top2000高变基因
message("  正在识别高变基因...")
sce.all <- FindVariableFeatures(
  sce.all,
  selection.method = "vst",
  nfeatures = 2000
)

# 2.3 数据缩放
# ScaleData: 对基因表达进行Z-score标准化
# vars.to.regress: 回归掉技术变异因素（nCount_RNA和线粒体比例）
message("  正在进行数据缩放...")
sce.all <- ScaleData(
  sce.all,
  vars.to.regress = c("nCount_RNA", "percent.mt")
)

# 2.4 PCA降维
# RunPCA: 主成分分析
# npcs=50: 计算前50个主成分
message("  正在进行PCA降维...")
sce.all <- RunPCA(
  sce.all,
  features = VariableFeatures(object = sce.all),
  npcs = 50,
  verbose = FALSE
)

# 2.5 UMAP降维
# RunUMAP: 非线性降维，用于可视化
# dims=1:30: 使用前30个主成分
message("  正在进行UMAP降维...")
sce.all <- RunUMAP(
  sce.all,
  dims = 1:30,
  verbose = FALSE
)

message("✓ 标准化和降维完成")

# ============================================================================
# 第三部分: 多分辨率聚类分析
# ============================================================================

message("\n[步骤3] 正在进行多分辨率聚类分析...")

# 3.1 构建KNN图
# FindNeighbors: 构建K近邻图
# dims=1:30: 使用前30个主成分
# k.param=20: 每个细胞的最近邻数量
message("  构建K近邻图...")
sce.all <- FindNeighbors(
  sce.all,
  dims = 1:30,
  k.param = 20,
  verbose = FALSE
)

# 3.2 多分辨率聚类
# FindClusters: Louvain聚类算法
# resolution: 分辨率参数，越大聚类数越多
# 测试4个不同的分辨率：0.1, 0.3, 0.5, 0.8
message("  进行多分辨率聚类 (resolution = 0.1, 0.3, 0.5, 0.8)...")
sce.all <- FindClusters(
  sce.all,
  resolution = c(0.01,0.05,0.1, 0.3, 0.5, 0.8),
  verbose = FALSE
)

# 查看每个分辨率的聚类数量
message("\n  各分辨率聚类数量:")
for (res in c(0.01,0.05,0.1, 0.3, 0.5, 0.8)) {
  col_name <- paste0("RNA_snn_res.", res)
  n_clusters <- length(unique(sce.all@meta.data[[col_name]]))
  message(paste0("    Resolution ", res, ": ", n_clusters, " 个聚类"))
}

# 3.3 使用clustree可视化不同分辨率的聚类关系
message("\n  生成clustree聚类树图...")

# 创建巨噬细胞分析输出目录
output_dir <- "Macrophage_Analysis_Results/"
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# clustree包可视化不同分辨率间的聚类关系
# prefix: 聚类列名前缀
# node_colour: 节点颜色编码
library(clustree)

pdf(paste0(output_dir, "01_Clustree_resolution_comparison.pdf"), width = 12, height = 10)

clustree(
  sce.all@meta.data,
  prefix = "RNA_snn_res.",
  node_colour = "sc3_stability",
  node_size = 5,
  node_alpha = 0.8
) +
  ggtitle("Clustering Resolution Tree (Mono.Macros)") +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"))

dev.off()

message("✓ Clustree聚类树图已保存至: ", output_dir, "01_Clustree_resolution_comparison.pdf")

message("✓ 多分辨率聚类分析完成")

# ============================================================================
# 第四部分: 定义巨噬细胞亚型
# ============================================================================

message("\n[步骤4] 正在定义巨噬细胞亚型...")

# 根据聚类结果，选择resolution=0.1作为最终亚型划分
# 将聚类0-5重命名为Macro1-6
sce.all$Macro.subtype <- factor(
  sce.all$RNA_snn_res.0.1,
  levels = 0:4,
  labels = paste0("Macro", 1:5)
)

# 统计各亚型的细胞数
subtype_counts <- table(sce.all$Macro.subtype)
message("\n  巨噬细胞亚型分布:")
for (i in 1:length(subtype_counts)) {
  message(paste0("    ", names(subtype_counts)[i], ": ",
                 subtype_counts[i], " 个细胞 (",
                 round(subtype_counts[i]/ncol(sce.all)*100, 2), "%)"))
}

message("✓ 巨噬细胞亚型定义完成")

# ============================================================================
# 第五部分: UMAP可视化
# ============================================================================

message("\n[步骤5] 正在生成UMAP可视化...")

# 5.1 按亚型着色的UMAP图
message("  生成巨噬细胞亚型UMAP图...")

pdf(paste0(output_dir, "02_UMAP_by_subtype.pdf"), width = 9, height = 7)

DimPlot(
  sce.all,
  reduction = "umap",
  group.by = "Macro.subtype",
  label = TRUE,
  label.size = 6,
  repel = TRUE,
  cols = macro_colors,
  raster = FALSE
) +
  ggtitle("Mono.Macro Subtypes (UMAP)") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    legend.position = "right"
  )

dev.off()

message("✓ 巨噬细胞亚型UMAP图已保存")

# 5.2 按Itaconate分组着色的UMAP图
message("  生成Itaconate分组UMAP图...")

pdf(paste0(output_dir, "03_UMAP_by_Itaconate_group.pdf"), width = 9, height = 7)

DimPlot(
  sce.all,
  reduction = "umap",
  group.by = "group",
  cols = group_colors,
  raster = FALSE
) +
  ggtitle("Mono.Macros: Itaconate High vs Low") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    legend.position = "right"
  )

dev.off()

message("✓ Itaconate分组UMAP图已保存")

# 5.3 Itaconate评分的UMAP图
message("  生成Itaconate评分UMAP图...")

pdf(paste0(output_dir, "04_UMAP_Itaconate_score.pdf"), width = 9, height = 7)

FeaturePlot(
  sce.all,
  features = "Itaconate",
  reduction = "umap",
  cols = viridis(100),
  raster = FALSE
) +
  ggtitle("Itaconate Score (Mono.Macros)") +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"))

dev.off()

message("✓ Itaconate评分UMAP图已保存")

message("✓ UMAP可视化完成")

# ============================================================================
# 第六部分: 定义功能模块基因集
# ============================================================================

message("\n[步骤6] 正在定义功能模块基因集...")

# ============================================================================
# 第六部分: 定义TAM功能模块基因集
# ============================================================================
message("\n[步骤6] 正在定义功能模块基因集...")

# 1. IFN-TAMs (Interferon-priming Tumor-Associated Macrophages)
IFN_TAMs_genes <- c("CASP1", "CASP4", "CCL2", "CCL3", "CCL4", "CCL7", "CCL8",
                    "CD274", "CD40", "CXCL2", "CXCL3", "CXCL9", "CXCL10", "CXCL11",
                    "IDO1", "IFI6", "IFIT1", "IFIT2", "IFIT3", "IFITM1", "IFITM3",
                    "IRF1", "IRF7", "ISG15", "LAMP3", "PDCD1LG2", "TNFSF10",
                    "C1QA", "C1QC", "CD38", "IL4I1", "IFI44L")

# 2. Inflam-TAMs (Inflammatory Tumor-Associated Macrophages)
Inflam_TAMs_genes <- c("CCL2", "CCL3", "CCL4", "CCL5", "CCL20",
                       "CCL3L1", "CCL3L3", "CCL4L2", "CCL4L4",
                       "CXCL1", "CXCL2", "CXCL3", "CXCL5", "CXCL8",
                       "G0S2", "IL1B", "IL1RN", "IL6", "INHBA",
                       "KLF2", "KLF6", "NEDD9", "PMAIP1",
                       "S100A8", "S100A9", "SPP1")

# 3. LA-TAMs (Lipid-Associated Tumor-Associated Macrophages)
LA_TAMs_genes <- c("ACP5", "APOE", "APOC1", "ATF1", "C1QA", "C1QB", "C1QC",
                   "CCL18", "CD163", "CD36", "CD63", "CHI3L1", "CTSB", "CTSD",
                   "CTSL", "F13A1", "FABP5", "FOLR2", "GPNMB", "IRF3", "LGALS3",
                   "LIPA", "LPL", "MARCO", "MERTK", "MMP7", "MMP9", "MMP12",
                   "MRC1", "NR1H3", "NRF1", "NUPR1", "PLA2G7", "RNASE1",
                   "SPARC", "SPP1", "TFDP2", "TREM2", "ZEB1")

# 4. Angio-TAMs (Angiogenic Tumor-Associated Macrophages)
Angio_TAMs_genes <- c("ADAM8", "AREG", "BNIP3", "CCL2", "CCL4", "CCL20",
                      "CD163", "CD300E", "CD44", "CD55", "CEBPB", "CLEC5A",
                      "CTSB", "EREG", "FCN1", "FLT1", "FN1", "HES1", "IL1B",
                      "IL1RN", "IL8", "MAF", "MIF", "NR1H3", "OLR1", "PPARG",
                      "S100A8", "S100A9", "S100A12", "SERPINB2", "SLC2A1",
                      "SPIC", "SPP1", "THBS1", "TIMP1", "VCAN", "VEGFA")



# 5. Reg-TAMs (Regulatory Tumor-Associated Macrophages)
Reg_TAMs_genes <- c("CCL2", "CD274", "CD40", "CD80", "CD86", "CHIT1",
                    "CX3CR1", "HLA-A", "HLA-C", "HLA-DQA1", "HLA-DQB1",
                    "HLA-DRA", "HLA-DRB1", "HLA-DRB5", "ICOSLG", "IL10",
                    "ITGA4", "LGALS9", "MARCO", "MRC1", "TGFB2")

# 6. Prolif-TAMs (Proliferative Tumor-Associated Macrophages)
Prolif_TAMs_genes <- c("CCNA2", "CDC45", "CDK1", "H2AFC", "HIST1H4C",
                       "HMGB1", "HMGN2", "MKI67", "RRM2", "STMN1",
                       "TOP2A", "TUBA1B", "TUBB", "TYMS")

# 7. Kupffer cell-like TAMs (库普弗细胞样肿瘤相关巨噬细胞)
# Kupffer_like_TAMs_genes <- c("C1QA", "C1QB", "C1QC", "CCL7", "CD163", "CD5L",
#                              "CD74", "CETP", "FOLR2", "HLA-DPA1", "HLA-DPB1",
#                              "HLA-DRB1", "MARCO", "MAF", "MS4A7", "SLC40A1",
#                              "VCAM1", "VSIG4")

# 8. Classical TIMs (Classical Tumor-Infiltrating Myeloid cells)
Classical_TIMs_genes <- c("S100A4", "S100A6", "S100A8", "S100A9", "S100A12", "S100A13",
                          "AREG", "CCL4", "CCR2", "CD14", "CD300E", "CD36", "CEBPD",
                          "CLEC11A", "CLEC12A", "CSF1R", "CTSS", "CX3CR1", "CXCL2",
                          "CXCR4", "EGR1", "FCN1", "FOS", "FTH1", "IL1B", "ITGAM",
                          "JUNB", "LGALS2", "LY6C1", "LY6C2", "LYZ", "MAF", "MAFB",
                          "MPEG1", "NFKB1", "NFKBIA", "NLRP3", "NR4A1", "NR4A2", "OSM",
                          "PTGS2", "RGS2", "SELL", "THBS1", "VCAN")

# 9. Nonclassical monocytes (人源非经典单核细胞)
Nonclassical_monocytes_genes <- c("CX3CR1", "CCL5", "CD52", "CDH23", "CDKN1C",
                                  "FCGR3A", "FCGR3B", "FCGR4", "GNLY", "GZMB",
                                  "ICAM2", "IFITM1", "KLRC4", "KLRK1", "LILRA1",
                                  "LILRB1", "MS4A7", "MTSS1", "PRF1", "SLC44A2")

# 10. Intermediate monocytes (人源中间型单核细胞)
Intermediate_monocytes_genes <- c("CCL2", "CCL8", "CX3CR1", "CXCL10", "FCGR3A",
                                  "IFITM2", "IL1RN", "IRF7", "ISG15", "ISG20",
                                  "LILRB1", "LILRA1", "MS4A7", "MTSS1", "RHOC",
                                  "SERPINA1", "SIGLEC10", "STAT1", "TCF7L2",
                                  "TNFSF10", "TNFSF13B")

# 将所有基因集组合成列表
function_modules <- list(
  IFN_TAMs = IFN_TAMs_genes,
  Inflam_TAMs = Inflam_TAMs_genes,
  LA_TAMs = LA_TAMs_genes,
  Angio_TAMs = Angio_TAMs_genes,
  Reg_TAMs = Reg_TAMs_genes,
  Prolif_TAMs = Prolif_TAMs_genes,
  # Kupffer_like_TAMs = Kupffer_like_TAMs_genes,
  Classical_TIMs = Classical_TIMs_genes,
  Nonclassical_monocytes = Nonclassical_monocytes_genes,
  Intermediate_monocytes = Intermediate_monocytes_genes
)

message(paste0("  定义了 ", length(function_modules), " 个功能模块"))
for (i in 1:length(function_modules)) {
  message(paste0("    ", names(function_modules)[i], ": ",
                 length(function_modules[[i]]), " 个基因"))
}
message("✓ 功能模块基因集定义完成")

# ============================================================================
# 第七部分: 计算功能模块评分
# ============================================================================
message("\n[步骤7] 正在计算功能模块评分...")
message("  (这可能需要几分钟时间，请耐心等待...)")

# 使用AddModuleScore为每个功能模块计算评分
# AddModuleScore原理：
# 1. 计算模块基因的平均表达
# 2. 减去随机对照基因的平均表达
# 3. 得到该模块在每个细胞中的富集评分

# 记录开始时间
start_time <- Sys.time()

# 计算所有功能模块评分
sce.all <- AddModuleScore(
  object = sce.all,
  features = function_modules,
  name = names(function_modules),
  seed = 42
)

# 记录结束时间
end_time <- Sys.time()
time_taken <- difftime(end_time, start_time, units = "secs")
message(paste0("✓ 功能模块评分完成! 耗时: ", round(time_taken, 1), " 秒"))

# AddModuleScore会在列名后添加数字，需要重命名
# 找到第一个评分列的位置
first_score_col <- paste0(names(function_modules)[1], "1")
num <- which(colnames(sce.all@meta.data) == first_score_col)

# 重命名所有评分列
score_cols <- paste0(names(function_modules), 1:length(function_modules))
colnames(sce.all@meta.data)[num:(num + length(function_modules) - 1)] <- names(function_modules)

# 保存评分列名供后续使用
score_cols <- names(function_modules)
message("✓ 评分列重命名完成")

# ============================================================================
# 第八部分: 细胞计数和分布统计
# ============================================================================
message("\n[步骤8] 正在生成细胞计数和分布统计...")

# 8.1 各亚型的细胞数柱状图
message("  生成细胞数柱状图...")
count_data <- data.frame(table(sce.all$Macro.subtype))
colnames(count_data) <- c("Subtype", "Count")

pdf(paste0(output_dir, "05_Cell_counts_by_subtype.pdf"), width = 8, height = 6)
ggplot(count_data, aes(x = Subtype, y = Count, fill = Subtype)) +
  geom_bar(stat = "identity", color = "black", size = 0.5) +
  geom_text(aes(label = Count), vjust = -0.5, size = 5) +
  scale_fill_manual(values = macro_colors) +
  labs(
    title = "Cell Counts by Mono.Macro Subtype",
    x = "Subtype",
    y = "Number of Cells"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 11),
    legend.position = "none"
  )
dev.off()
message("✓ 细胞数柱状图已保存")

# 8.2 各亚型在High/Low组中的分布
message("  生成分组分布柱状图...")
dist_data <- as.data.frame(table(sce.all$Macro.subtype, sce.all$group))
colnames(dist_data) <- c("Subtype", "Group", "Count")

pdf(paste0(output_dir, "06_Cell_distribution_by_group.pdf"), width = 10, height = 6)
ggplot(dist_data, aes(x = Subtype, y = Count, fill = Group)) +
  geom_bar(stat = "identity", position = "dodge", color = "black", size = 0.3) +
  geom_text(aes(label = Count), position = position_dodge(width = 0.9),
            vjust = -0.5, size = 4) +
  scale_fill_manual(values = group_colors) +
  labs(
    title = "Mono.Macro Subtype Distribution (High vs Low)",
    x = "Subtype",
    y = "Number of Cells",
    fill = "Itaconate Group"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 11),
    legend.position = "right"
  )
dev.off()
message("✓ 分组分布柱状图已保存")

# 8.3 比例堆叠图
message("  生成比例堆叠图...")
pdf(paste0(output_dir, "07_Cell_proportion_stacked.pdf"), width = 10, height = 6)
ggplot(dist_data, aes(x = Subtype, y = Count, fill = Group)) +
  geom_bar(stat = "identity", position = "fill", color = "black", size = 0.3) +
  scale_fill_manual(values = group_colors) +
  scale_y_continuous(labels = scales::percent) +
  labs(
    title = "Mono.Macro Subtype Proportions (High vs Low)",
    x = "Subtype",
    y = "Proportion (%)",
    fill = "Itaconate Group"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 11),
    legend.position = "right"
  )
dev.off()
message("✓ 比例堆叠图已保存")

message("✓ 细胞计数和分布统计完成")

# ============================================================================
# 第九部分: Itaconate评分在各亚型中的分布
# ============================================================================
message("\n[步骤9] 正在分析Itaconate评分在各亚型中的分布...")

# 9.1 小提琴图 + 箱线图
message("  生成Itaconate评分小提琴图...")
library(ggpubr)

pdf(paste0(output_dir, "08_Itaconate_violin_by_subtype.pdf"), width = 10, height = 6)
ggviolin(
  sce.all@meta.data,
  x = "Macro.subtype",
  y = "Itaconate",
  fill = "Macro.subtype",
  palette = macro_colors,
  add = "boxplot",
  add.params = list(fill = "white", width = 0.1)
) +
  stat_compare_means(
    method = "kruskal.test",
    label.y = max(sce.all$Itaconate) * 1.1
  ) +
  labs(
    title = "Itaconate Score Distribution Across Subtypes",
    x = "Mono.Macro Subtype",
    y = "Itaconate Score"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.text.x = element_text(size = 12),
    legend.position = "none"
  )
dev.off()
message("✓ Itaconate评分小提琴图已保存")

# 9.2 箱线图 + 统计检验
message("  生成Itaconate评分箱线图（带统计检验）...")

# 定义需要比较的亚型组合（根据实际cluster数量调整）
# 这里生成所有可能的两两比较
all_subtypes <- paste0("Macro", 1:n_clusters)
if (n_clusters >= 4) {
  comparisons_list <- list(
    c(all_subtypes[1], all_subtypes[2]),
    c(all_subtypes[1], all_subtypes[3]),
    c(all_subtypes[2], all_subtypes[3])
  )
  if (n_clusters >= 4) {
    comparisons_list <- c(comparisons_list, list(c(all_subtypes[1], all_subtypes[4])))
  }
} else {
  comparisons_list <- combn(all_subtypes, 2, simplify = FALSE)
}

pdf(paste0(output_dir, "09_Itaconate_boxplot_with_stats.pdf"), width = 11, height = 7)
ggboxplot(
  sce.all@meta.data,
  x = "Macro.subtype",
  y = "Itaconate",
  fill = "Macro.subtype",
  palette = macro_colors,
  outlier.shape = NA
) +
  stat_compare_means(
    comparisons = comparisons_list,
    method = "wilcox.test",
    label = "p.signif",
    size = 5
  ) +
  labs(
    title = "Itaconate Score Comparison Between Subtypes",
    x = "Mono.Macro Subtype",
    y = "Itaconate Score"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.text.x = element_text(size = 12),
    legend.position = "none"
  )
dev.off()
message("✓ Itaconate评分箱线图（带统计检验）已保存")

# 9.3 按High/Low分组的比较
message("  生成按分组的Itaconate评分对比图...")
pdf(paste0(output_dir, "10_Itaconate_comparison_by_group.pdf"), width = 10, height = 6)
ggviolin(
  sce.all@meta.data,
  x = "Macro.subtype",
  y = "Itaconate",
  fill = "group",
  palette = group_colors,
  add = "boxplot",
  add.params = list(width = 0.1, color = "black")
) +
  labs(
    title = "Itaconate Score: High vs Low Groups per Subtype",
    x = "Mono.Macro Subtype",
    y = "Itaconate Score",
    fill = "Group"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.text.x = element_text(size = 12),
    legend.position = "right"
  )
dev.off()
message("✓ 按分组的Itaconate评分对比图已保存")

message("✓ Itaconate评分分布分析完成")

# ============================================================================
# 第十部分: 功能模块热图
# ============================================================================
message("\n[步骤10] 正在生成功能模块热图...")

# 提取所有功能评分列
score_matrix <- sce.all@meta.data[, score_cols]
score_names <- score_cols

# 10.1 各亚型的功能模块热图
message("  生成各亚型功能模块热图...")

# 计算每个亚型的平均评分
avg_scores <- score_matrix %>%
  dplyr::mutate(Subtype = sce.all$Macro.subtype) %>%
  dplyr::group_by(Subtype) %>%
  dplyr::summarise(across(everything(), mean)) %>%
  column_to_rownames("Subtype")

library(pheatmap)

pdf(paste0(output_dir, "11_Functional_heatmap_by_subtype.pdf"), width = 7, height = 5)
pheatmap(
  t(avg_scores),
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  color = colorRampPalette(c("#3C5488", "white", "#E64B35"))(100),
  border_color = "grey60",
  cellwidth = 40,
  cellheight = 20,
  fontsize = 11,
  angle_col = 0,
  main = "Functional States of Mono.Macro Subtypes"
)
dev.off()
message("✓ 各亚型功能模块热图已保存")

# 10.2 按Itaconate High/Low分组的功能热图
message("  生成按Itaconate分组的功能模块热图...")

avg_scores_group <- score_matrix %>%
  dplyr::mutate(Group = sce.all$group) %>%
  dplyr::group_by(Group) %>%
  dplyr::summarise(across(everything(), mean)) %>%
  column_to_rownames("Group")

pdf(paste0(output_dir, "12_Functional_heatmap_by_Itaconate_group.pdf"), width = 6, height = 4)
pheatmap(
  t(avg_scores_group),
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  color = colorRampPalette(c("#3C5488", "white", "#E64B35"))(100),
  border_color = "grey60",
  cellwidth = 60,
  cellheight = 20,
  fontsize = 11,
  main = "Functional States: Itaconate High vs Low"
)
dev.off()
message("✓ 按Itaconate分组的功能模块热图已保存")

# 10.3 各亚型 × Itaconate分组的详细热图
message("  生成详细功能模块热图...")

avg_scores_detailed <- score_matrix %>%
  dplyr::mutate(Subtype_Group = paste(sce.all$Macro.subtype, sce.all$group, sep = "_")) %>%
  dplyr::group_by(Subtype_Group) %>%
  dplyr::summarise(across(everything(), mean)) %>%
  column_to_rownames("Subtype_Group")

pdf(paste0(output_dir, "13_Functional_heatmap_detailed.pdf"), width = 7, height = 5)
pheatmap(
  t(avg_scores_detailed),
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  color = colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(100),
  border_color = "grey60",
  cellwidth = 25,
  cellheight = 20,
  fontsize = 10,
  fontsize_row = 9,
  angle_col = 45,
  main = "Detailed Functional States"
)
dev.off()
message("✓ 详细功能模块热图已保存")

message("✓ 功能模块热图生成完成")

# ============================================================================
# 第十一部分: 关键功能模块小提琴图
# ============================================================================
message("\n[步骤11] 正在生成关键功能模块小提琴图...")

# 选择所有功能模块（因为都是关键的TAM相关模块）
key_function_cols <- score_cols

# 为每个关键功能绘制小提琴图
for (i in seq_along(key_function_cols)) {
  func_name <- key_function_cols[i]
  message(paste0("  生成 ", func_name, " 小提琴图..."))
  
  pdf(paste0(output_dir, sprintf("14_%02d_Violin_%s.pdf", i, func_name)),
      width = 10, height = 6)
  
  p <- ggviolin(
    sce.all@meta.data,
    x = "Macro.subtype",
    y = func_name,
    fill = "Macro.subtype",
    palette = macro_colors,
    add = "boxplot",
    add.params = list(fill = "white", width = 0.1)
  ) +
    stat_compare_means(method = "kruskal.test", label.y.npc = 0.95) +
    labs(
      title = paste(func_name, "Score Across Subtypes"),
      x = "Mono.Macro Subtype",
      y = paste(func_name, "Score")
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      axis.text.x = element_text(size = 12),
      legend.position = "none"
    )
  
  print(p)
  dev.off()
}

message(paste0("✓ 关键功能模块小提琴图已保存 (共 ", length(key_function_cols), " 个)"))

# ============================================================================
# 第十二部分: 标记基因识别
# ============================================================================
message("\n[步骤12] 正在识别各亚型的标记基因...")
message("  (这可能需要几分钟时间，请耐心等待...)")

# 设置细胞身份为亚型
Idents(sce.all) <- "Macro.subtype"

# FindAllMarkers: 寻找每个亚型特异的标记基因
# only.pos=TRUE: 只保留上调的基因
# min.pct=0.25: 基因至少在25%的细胞中表达
# logfc.threshold=0.5: log2 fold change阈值为0.5
all_markers <- FindAllMarkers(
  sce.all,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.5,
  verbose = T
)

# 保存marker基因
write.csv(
  all_markers,
  paste0(output_dir, "All_markers_by_subtype.csv"),
  row.names = FALSE
)

message(paste0("✓ 标记基因识别完成，共发现 ", nrow(all_markers), " 个标记基因"))

# 12.1 Top10 marker热图
message("  生成Top10标记基因热图...")

# 提取每个亚型的top10标记基因
top10_markers <- all_markers %>%
  group_by(cluster) %>%
  top_n(n = 10, wt = avg_log2FC)

pdf(paste0(output_dir, "15_Top10_markers_heatmap.pdf"), width = 12, height = 10)
DoHeatmap(
  sce.all,
  features = top10_markers$gene,
  group.by = "Macro.subtype",
  group.colors = macro_colors,
  size = 4,
  angle = 0,
  hjust = 0.5
) +
  scale_fill_gradientn(colors = c("#2166AC", "#F7F7F7", "#B2182B")) +
  theme(axis.text.y = element_text(size = 8))
dev.off()
message("✓ Top10标记基因热图已保存")

# 12.2 Top5 marker点图
message("  生成Top5标记基因点图...")

# 提取每个亚型的top5标记基因
top5_markers <- all_markers %>%
  group_by(cluster) %>%
  top_n(n = 5, wt = avg_log2FC)

pdf(paste0(output_dir, "16_Top5_markers_dotplot.pdf"), width = 14, height = 8)
DotPlot(
  sce.all,
  features = unique(top5_markers$gene),
  group.by = "Macro.subtype",
  cols = c("lightgrey", "#B2182B"),
  dot.scale = 8
) +
  coord_flip() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
    axis.text.y = element_text(size = 9)
  ) +
  labs(title = "Top 5 Marker Genes per Subtype")
dev.off()
message("✓ Top5标记基因点图已保存")

message("✓ 标记基因分析完成")

# ============================================================================
# 第十三部分: 功能模块相关性分析
# ============================================================================
message("\n[步骤13] 正在进行功能模块相关性分析...")

# 13.1 计算相关性矩阵
message("  计算相关性矩阵...")
colnames(sce.all@meta.data)
# 提取功能评分数据
correlation_data <- sce.all@meta.data %>%
  dplyr::select(all_of(score_cols),"Itaconate")
colnames(correlation_data) <- c(score_names,"Itaconate")

library(corrplot)

# Pearson相关性（线性相关）
cor_matrix_pearson <- cor(correlation_data, method = "pearson", use = "complete.obs")
cor_pvalues_pearson <- cor.mtest(correlation_data, method = "pearson")$p

# Spearman相关性（秩相关，更适合非线性关系）
cor_matrix_spearman <- cor(correlation_data, method = "spearman", use = "complete.obs")
cor_pvalues_spearman <- cor.mtest(correlation_data, method = "spearman")$p

message("✓ 相关性矩阵计算完成")

# 13.2 Pearson相关性热图
message("  生成Pearson相关性热图...")

pdf(paste0(output_dir, "17_Correlation_heatmap_Pearson.pdf"), width = 10, height = 9)
corrplot(
  cor_matrix_pearson,
  method = "color",
  type = "full",
  order = "hclust",
  col = colorRampPalette(c("#2166AC", "white", "#B2182B"))(200),
  addCoef.col = "black",
  number.cex = 0.7,
  tl.col = "black",
  tl.srt = 45,
  tl.cex = 0.9,
  cl.cex = 0.8,
  p.mat = cor_pvalues_pearson,
  sig.level = 0.05,
  insig = "blank",
  title = "Pearson Correlation: TAM Functional Modules",
  mar = c(0, 0, 2, 0)
)
dev.off()
message("✓ Pearson相关性热图已保存")

# 13.3 Spearman相关性热图
message("  生成Spearman相关性热图...")

pdf(paste0(output_dir, "18_Correlation_heatmap_Spearman.pdf"), width = 10, height = 9)
corrplot(
  cor_matrix_spearman,
  method = "color",
  type = "full",
  order = "hclust",
  col = colorRampPalette(c("#2166AC", "white", "#B2182B"))(200),
  addCoef.col = "black",
  number.cex = 0.7,
  tl.col = "black",
  tl.srt = 45,
  tl.cex = 0.9,
  cl.cex = 0.8,
  p.mat = cor_pvalues_spearman,
  sig.level = 0.05,
  insig = "blank",
  title = "Spearman Correlation: TAM Functional Modules",
  mar = c(0, 0, 2, 0)
)
dev.off()
message("✓ Spearman相关性热图已保存")

# 13.4 提取与各功能模块的相关性（如果有Itaconate评分）
message("  分析功能模块间的相关性...")

# 创建相关性总结
correlation_summary <- data.frame(
  Module1 = character(),
  Module2 = character(),
  Pearson_R = numeric(),
  Pearson_P = numeric(),
  Spearman_R = numeric(),
  Spearman_P = numeric(),
  stringsAsFactors = FALSE
)

# 提取显著相关的模块对
for (i in 1:(length(score_names)-1)) {
  for (j in (i+1):length(score_names)) {
    if (cor_pvalues_spearman[i, j] < 0.05) {
      correlation_summary <- rbind(
        correlation_summary,
        data.frame(
          Module1 = score_names[i],
          Module2 = score_names[j],
          Pearson_R = cor_matrix_pearson[i, j],
          Pearson_P = cor_pvalues_pearson[i, j],
          Spearman_R = cor_matrix_spearman[i, j],
          Spearman_P = cor_pvalues_spearman[i, j]
        )
      )
    }
  }
}

# 按Spearman相关性绝对值排序
correlation_summary <- correlation_summary %>%
  arrange(desc(abs(Spearman_R))) %>%
  mutate(Significance = case_when(
    Spearman_P < 0.001 ~ "***",
    Spearman_P < 0.01 ~ "**",
    Spearman_P < 0.05 ~ "*",
    TRUE ~ "ns"
  ))

# 保存相关性结果
write.csv(
  correlation_summary,
  paste0(output_dir, "Module_correlation_summary.csv"),
  row.names = FALSE
)
message("✓ 功能模块相关性结果已保存")

# 13.5 如果数据中有Itaconate评分，分析其与TAM模块的相关性
if ("Itaconate" %in% colnames(sce.all@meta.data)) {
  message("  检测到Itaconate评分，进行相关性分析...")
  
  # 提取Itaconate与TAM功能的相关性
  Itaconate_cor <- data.frame(
    Function = score_names,
    Pearson_R = sapply(score_names, function(x) {
      cor.test(sce.all$Itaconate, sce.all@meta.data[[x]], 
               method = "pearson")$estimate
    }),
    Pearson_P = sapply(score_names, function(x) {
      cor.test(sce.all$Itaconate, sce.all@meta.data[[x]], 
               method = "pearson")$p.value
    }),
    Spearman_R = sapply(score_names, function(x) {
      cor.test(sce.all$Itaconate, sce.all@meta.data[[x]], 
               method = "spearman")$estimate
    }),
    Spearman_P = sapply(score_names, function(x) {
      cor.test(sce.all$Itaconate, sce.all@meta.data[[x]], 
               method = "spearman")$p.value
    })
  )
  
  # 按Spearman相关性绝对值排序
  Itaconate_cor <- Itaconate_cor %>%
    arrange(desc(abs(Spearman_R))) %>%
    mutate(Significance = case_when(
      Spearman_P < 0.001 ~ "***",
      Spearman_P < 0.01 ~ "**",
      Spearman_P < 0.05 ~ "*",
      TRUE ~ "ns"
    ))
  
  # 保存相关性结果
  write.csv(
    Itaconate_cor,
    paste0(output_dir, "Itaconate_TAM_correlation_summary.csv"),
    row.names = FALSE
  )
  message("✓ Itaconate-TAM相关性结果已保存")
  
  # 13.6 相关性柱状图
  message("  生成Itaconate-TAM相关性柱状图...")
  Itaconate_cor$Function <- factor(Itaconate_cor$Function,
                                   levels = Itaconate_cor$Function)
  if (dev.cur() > 1) dev.off()
  if (dev.cur() > 1) dev.off()
  pdf(paste0(output_dir, "19_Itaconate_TAM_correlation_barplot.pdf"), width = 12, height = 7)
  ggplot(Itaconate_cor, aes(x = Function, y = Spearman_R, fill = Spearman_R)) +
    geom_bar(stat = "identity", color = "black", size = 0.3) +
    geom_text(
      aes(label = Significance,
          y = Spearman_R + ifelse(Spearman_R > 0, 0.05, -0.05)),
      size = 5,
      fontface = "bold"
    ) +
    scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      limits = c(-1, 1)
    ) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey30") +
    labs(
      title = "Spearman Correlation between Itaconate and TAM Functional States",
      x = "TAM Functional Module",
      y = "Spearman Correlation Coefficient",
      fill = "Correlation"
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
      legend.position = "right"
    ) +
    coord_cartesian(ylim = c(-1, 1))
  dev.off()
  message("✓ Itaconate-TAM相关性柱状图已保存")
  
  # 13.7 散点图展示相关性最强的前6个功能
  message("  生成Itaconate-TAM相关性散点图...")
  
  # 筛选显著相关的模块
  sig_correlations <- Itaconate_cor %>%
    filter(Spearman_P < 0.05)
  
  # 选择相关性最强的前6个功能（或所有显著相关的功能）
  top_correlations <- head(sig_correlations, min(6, nrow(sig_correlations)))
  
  # 为每个功能绘制散点图
  for (i in 1:nrow(top_correlations)) {
    func_name <- top_correlations$Function[i]
    func_col <- as.character(func_name)
    cor_value <- round(top_correlations$Spearman_R[i], 3)
    p_value <- top_correlations$Spearman_P[i]
    p_label <- ifelse(p_value < 0.001, "p < 0.001",
                      paste("p =", round(p_value, 4)))
    
    pdf(paste0(output_dir, sprintf("20_%02d_Scatter_Itaconate_vs_%s.pdf", i, func_name)),
        width = 8, height = 7)
    
    p <- ggplot(sce.all@meta.data, aes(x = Itaconate, y = .data[[func_col]])) +
      geom_point(aes(color = Macro.subtype), size = 1.5, alpha = 0.6) +
      geom_smooth(method = "lm", color = "#E64B35", fill = "#E64B35", alpha = 0.2, size = 1.5) +
      scale_color_manual(values = macro_colors) +
      annotate(
        "text",
        x = min(sce.all$Itaconate),
        y = max(sce.all@meta.data[[func_col]]),
        label = paste0("Spearman R = ", cor_value, "\n", p_label),
        hjust = 0,
        vjust = 1,
        size = 5,
        fontface = "bold"
      ) +
      labs(
        title = paste("Correlation: Itaconate vs", func_name),
        x = "Itaconate Score",
        y = paste(func_name, "Score"),
        color = "Subtype"
      ) +
      theme_classic() +
      theme(
        plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
        legend.position = "right"
      )
    
    print(p)
    dev.off()
  }
  message(paste0("✓ Itaconate-TAM相关性散点图已保存 (共 ", nrow(top_correlations), " 个)"))
  
} else {
  message("  未检测到Itaconate评分列，跳过Itaconate相关性分析")
  sig_correlations <- correlation_summary %>% filter(abs(Spearman_R) > 0.3)
}

message("✓ 功能模块相关性分析完成")

# ============================================================================
# 第十四部分: 各亚型内的相关性分析
# ============================================================================
message("\n[步骤14] 正在进行各亚型内的相关性分析...")

# 14.1 计算每个亚型内的相关性
message("  计算各亚型内的相关性...")

subtype_correlations <- list()
all_subtypes <- unique(sce.all$Macro.subtype)

for (subtype in all_subtypes) {
  # 提取该亚型的数据
  subset_data <- sce.all@meta.data %>%
    dplyr::filter(Macro.subtype == subtype) %>%
    dplyr::select(all_of(score_cols))
  colnames(subset_data) <- score_names
  
  # 计算该亚型内各功能模块的相关性
  if (nrow(subset_data) > 10) {  # 确保有足够的细胞
    cor_matrix <- cor(subset_data, method = "spearman", use = "complete.obs")
    subtype_correlations[[subtype]] <- cor_matrix
  }
}

# 14.2 如果有Itaconate，计算每个亚型内Itaconate与TAM功能的相关性
if ("Itaconate" %in% colnames(sce.all@meta.data)) {
  message("  计算各亚型内Itaconate-TAM相关性...")
  
  Itaconate_subtype_cor <- list()
  
  for (subtype in all_subtypes) {
    # 提取该亚型的数据
    subset_data <- sce.all@meta.data %>%
      filter(Macro.subtype == subtype) %>%
      dplyr::select(Itaconate, all_of(score_cols))
    colnames(subset_data) <- c("Itaconate", score_names)
    
    if (nrow(subset_data) > 10) {
      # 计算该亚型内Itaconate与其他功能的相关性
      cor_values <- sapply(score_names, function(func) {
        cor.test(subset_data$Itaconate, subset_data[[func]], 
                 method = "spearman")$estimate
      })
      
      p_values <- sapply(score_names, function(func) {
        cor.test(subset_data$Itaconate, subset_data[[func]], 
                 method = "spearman")$p.value
      })
      
      Itaconate_subtype_cor[[subtype]] <- data.frame(
        Function = score_names,
        Correlation = cor_values,
        P_value = p_values
      )
    }
  }
  
  # 14.3 合并成矩阵
  cor_by_subtype_matrix <- do.call(cbind, lapply(Itaconate_subtype_cor, 
                                                 function(x) x$Correlation))
  colnames(cor_by_subtype_matrix) <- names(Itaconate_subtype_cor)
  rownames(cor_by_subtype_matrix) <- score_names
  
  # 保存详细数据
  write.csv(
    cor_by_subtype_matrix,
    paste0(output_dir, "Itaconate_correlation_by_subtype_matrix.csv")
  )
  message("✓ 各亚型内Itaconate相关性矩阵已保存")
  
  # 14.4 热图展示各亚型的相关性模式
  message("  生成各亚型Itaconate相关性热图...")
  
  pdf(paste0(output_dir, "21_Itaconate_correlation_by_subtype_heatmap.pdf"), 
      width = 6, height = 3)
  pheatmap(
    cor_by_subtype_matrix,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
    breaks = seq(-1, 1, length.out = 101),
    border_color = "grey60",
    cellwidth = 40,
    cellheight = 20,
    fontsize = 11,
    fontsize_row = 9,
    fontsize_col = 11,
    angle_col = 0,
    display_numbers = round(cor_by_subtype_matrix, 2),
    number_color = "black",
    fontsize_number = 9,
    main = "Itaconate-TAM Correlation per Subtype"
  )
  dev.off()
  message("✓ 各亚型Itaconate相关性热图已保存")
}

message("✓ 各亚型内相关性分析完成")

# ============================================================================
# 第十五部分: 相关性网络分析
# ============================================================================
message("\n[步骤15] 正在进行相关性网络分析...")

library(igraph)
library(ggraph)

# 15.1 构建功能模块相关性网络
message("  构建功能模块相关性网络...")

# 筛选显著相关的功能模块对
network_correlations <- correlation_summary %>%
  filter(abs(Spearman_R) > 0.3, Spearman_P < 0.05)

if (nrow(network_correlations) > 0) {
  # 创建边数据
  edges <- data.frame(
    from = network_correlations$Module1,
    to = network_correlations$Module2,
    weight = network_correlations$Spearman_R,
    abs_weight = abs(network_correlations$Spearman_R)
  )
  
  # 创建节点数据
  all_nodes <- unique(c(edges$from, edges$to))
  nodes <- data.frame(
    name = all_nodes,
    type = "TAM_Module"
  )
  
  # 创建图对象
  g <- graph_from_data_frame(d = edges, vertices = nodes, directed = FALSE)
  
  # 15.2 绘制网络图
  message("  绘制功能模块相关性网络图...")
  
  pdf(paste0(output_dir, "22_TAM_module_correlation_network.pdf"), width = 12, height = 10)
  set.seed(123)
  ggraph(g, layout = "fr") +
    geom_edge_link(aes(edge_width = abs_weight, color = weight),
                   alpha = 0.8) +
    geom_node_point(aes(size = 8), color = "#4DBBD5") +
    geom_node_text(aes(label = name), repel = TRUE, size = 3.5, fontface = "bold") +
    scale_edge_color_gradient2(
      low = "#2166AC",
      mid = "grey80",
      high = "#B2182B",
      midpoint = 0,
      limits = c(-1, 1),
      name = "Correlation"
    ) +
    scale_edge_width(range = c(0.5, 3), name = "Abs. Correlation") +
    scale_size_identity() +
    theme_void() +
    labs(title = "TAM Functional Module Correlation Network") +
    theme(
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
      legend.position = "right"
    )
  dev.off()
  message("✓ 功能模块相关性网络图已保存")
  
  # 15.3 计算网络拓扑参数
  message("  计算网络拓扑参数...")
  
  # 节点度（连接数）
  node_degree <- degree(g)
  # 介数中心性
  node_betweenness <- betweenness(g, normalized = TRUE)
  # 接近中心性
  node_closeness <- closeness(g, normalized = TRUE)
  
  # 整合网络参数
  network_metrics <- data.frame(
    Module = names(node_degree),
    Degree = node_degree,
    Betweenness = node_betweenness,
    Closeness = node_closeness
  ) %>%
    arrange(desc(Degree))
  
  # 保存网络参数
  write.csv(
    network_metrics,
    paste0(output_dir, "TAM_module_network_metrics.csv"),
    row.names = FALSE
  )
  message("✓ 网络拓扑参数已保存")
  
} else {
  message("  未发现显著相关的功能模块对，跳过网络分析")
}

message("✓ 相关性网络分析完成")


# ============================================================================
# 第十六部分: 保存更新后的Seurat对象
# ============================================================================

message("\n[步骤16] 正在保存更新后的数据...")

# 保存包含巨噬细胞亚型注释和功能评分的Seurat对象
qs::qsave(sce.all, file = "data/sce.Mono.Macros.qs")
message("✓ 巨噬细胞Seurat对象已保存至: data/sce.Mono.Macros.qs")

# 保存元数据
macro_metadata <- sce.all@meta.data
save(macro_metadata, file = "data/Mono.Macro_metadata.Rdata")
message("✓ 巨噬细胞元数据已保存至: data/Mono.Macro_metadata.Rdata")

# ============================================================================
# 第十七部分: 生成分析摘要报告
# ============================================================================

message("\n[步骤17] 正在生成巨噬细胞分析摘要...")

# 创建摘要信息
macro_summary <- c(
  "============================================",
  "巨噬细胞亚群分析摘要",
  "============================================",
  paste0("分析时间: ", Sys.time()),
  "",
  "## 细胞数量",
  paste0("巨噬细胞总数: ", ncol(sce.all)),
  paste0("亚型数量: ", length(unique(sce.all$Macro.subtype))),
  "",
  "## 各亚型细胞数",
  capture.output(print(table(sce.all$Macro.subtype))),
  "",
  "## 功能模块",
  paste0("功能模块数: ", length(function_modules)),
  "模块名称:",
  paste("  ", names(function_modules), collapse = "\n"),
  "",
  "## 标记基因",
  paste0("识别的标记基因数: ", nrow(all_markers)),
  paste0("每个亚型平均标记基因数: ", round(nrow(all_markers)/length(unique(all_markers$cluster)), 1)),
  "",
  "## 相关性分析",
  "与Itaconate显著相关的功能模块 (p < 0.05):",
  capture.output(print(sig_correlations[, c("Function", "Spearman_R", "Spearman_P")])),
  "",
  "## 输出文件",
  "数据文件:",
  "  - data/sce.Mono.Macros.qs",
  "  - data/Mono.Macro_metadata.Rdata",
  paste0("  - ", output_dir, "All_markers_by_subtype.csv"),
  paste0("  - ", output_dir, "Itaconate_correlation_summary.csv"),
  paste0("  - ", output_dir, "Correlation_by_subtype_matrix.csv"),
  "",
  "可视化文件:",
  paste0("  - ", output_dir, "01-22_*.pdf (共22个可视化图)"),
  "  包括: UMAP、细胞计数、Itaconate分布、功能热图、标记基因、",
  "        相关性分析、散点图、网络图等",
  "============================================"
)

# 保存摘要到文本文件
writeLines(macro_summary, "data/Mono.Macro_analysis_summary.txt")
message("✓ 巨噬细胞分析摘要已保存至: data/Mono.Macro_analysis_summary.txt")

