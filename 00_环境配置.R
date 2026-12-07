# ============================================================================
# 脚本名称: 00_环境配置.R
# 功能描述: 加载所有必需的R包并设置全局参数
# 作者: 单细胞数据分析流程整理
# 创建日期: 2025
# 使用说明: 在运行任何其他脚本前，请先运行本脚本进行环境配置
# ============================================================================

# ----------------------------------------------------------------------------
# 第一步: 清空工作环境
# ----------------------------------------------------------------------------

# 清除R工作环境中的所有对象，确保从干净的状态开始分析
rm(list = ls())

# 打印提示信息
message("============================================")
message("开始配置单细胞分析环境...")
message("============================================")

# ----------------------------------------------------------------------------
# 第二步: 加载所有必需的R包
# ----------------------------------------------------------------------------

# 使用suppressPackageStartupMessages()函数抑制包加载时的启动消息，使输出更简洁
suppressPackageStartupMessages({

  # === 单细胞分析核心包 ===
  library(Seurat)          # 单细胞RNA测序数据分析的主要工具包
  library(SingleR)         # 基于参考数据集的细胞类型自动注释工具
  library(scater)          # 单细胞数据质量控制和可视化包

  # === 数据处理包 ===
  library(Matrix)          # 处理稀疏矩阵，大幅节省内存
  library(dplyr)           # 数据框操作和转换的核心包
  library(tidyverse)       # 数据整理和转换工具集（包含dplyr, ggplot2等）
  library(data.table)      # 高效的大数据表操作包
  library(qs)              # 快速数据序列化和读写，比RDS更快
  library(tidyr)           # 数据重塑工具（gather, spread等函数）
  library(reshape2)        # 数据重塑工具（melt, dcast等函数）

  # === 数据导入包 ===
  library(hdf5r)           # 读取HDF5格式的10X Genomics数据

  # === 批次效应校正 ===
  library(harmony)         # Harmony批次效应校正算法

  # === 可视化包 ===
  library(ggplot2)         # 高级绘图系统，用于创建各种统计图形
  library(cowplot)         # 组合多个ggplot图形为一个面板
  library(ggsci)           # 提供科研期刊配色方案（Nature, Science等）
  library(RColorBrewer)    # 提供多种颜色调色板
  library(viridis)         # 色盲友好的渐变配色方案
  library(patchwork)       # 更灵活的图形布局组合工具
  library(ggpubr)          # 向ggplot图形添加统计检验结果
  library(ComplexHeatmap)  # 绘制复杂的热图，支持多重注释
  library(pheatmap)        # 快速绘制简单热图
  library(scRNAtoolVis)    # 单细胞RNA-seq专用可视化工具
  library(EnhancedVolcano) # 增强版火山图绘制
  library(clustree)        # 聚类树可视化，展示不同分辨率的聚类关系
  library(corrplot)        # 相关性矩阵可视化
  library(ggbeeswarm)      # 绘制蜂群图（beeswarm plot）
  library(igraph)          # 网络图构建和分析
  library(ggraph)          # 基于ggplot2的网络图可视化
  library(ggrepel)         # 避免ggplot中文字标签重叠
  library(ggalluvial)      # 绘制桑基图/冲积图
  library(svglite)         # 输出SVG矢量图
  library(gplots)          # 各种高级绘图函数（如balloonplot）
  library(paletteer)       # 访问各种R包的调色板

  # === 基因集富集分析包 ===
  library(GSVA)            # 基因集变异分析（Gene Set Variation Analysis）
  library(GSEABase)        # 基因集的定义和操作基础包
  library(clusterProfiler) # GO/KEGG等功能富集分析
  library(ReactomePA)      # Reactome通路富集分析
  library(msigdbr)         # MSigDB基因集数据库的R接口
  library(org.Hs.eg.db)    # 人类基因注释数据库
  library(org.Mm.eg.db)    # 小鼠基因注释数据库

  # === 差异分析包 ===
  library(limma)           # 线性模型进行差异表达分析

  # === 细胞丰度分析包 ===
  library(miloR)           # 基于邻域（neighborhood）的差异丰度分析
  library(SingleCellExperiment) # 单细胞实验数据的标准对象格式

  # === 标记基因鉴定包 ===
  library(COSG)            # 快速准确的标记基因识别算法

  # === 细胞通讯分析包 ===
  library(CellChat)        # 细胞间配体-受体通讯分析

  # === 干性分析包 ===
  library(CytoTRACE)       # 预测细胞分化状态和轨迹

  # === 拷贝数变异分析包 ===
  library(copykat)         # 从单细胞数据推断拷贝数变异（CNV），区分肿瘤和正常细胞

  # === 统计检验包 ===
  library(rstatix)         # 统计检验工具集

  # === 其他工具包 ===
  library(plyr)            # 数据拆分-应用-组合策略
  library(stringr)         # 字符串处理工具
  library(circlize)        # 循环可视化工具
  library(grid)            # R底层图形系统
  library(future)          # 并行计算支持
  library(rmarkdown)       # R Markdown报告生成
  library(openxlsx)        # 读写Excel文件（.xlsx格式）
  library(sur)             # 统计工具包

})

# 打印包加载完成信息
message("所有R包加载完成!")

# ----------------------------------------------------------------------------
# 第三步: 设置全局参数
# ----------------------------------------------------------------------------

# 设置系统语言为英文，避免中文环境下可能出现的乱码问题
Sys.setenv(LANGUAGE = "en")

# 禁止自动将字符串转换为因子类型，保持数据原始类型
# 这是R 4.0之前版本的重要设置，避免意外的数据类型转换
options(stringsAsFactors = FALSE)

# 设置随机种子为42，确保所有涉及随机过程的分析结果可重复
# 例如：UMAP降维、随机抽样等
set.seed(42)

# 设置future包的全局变量最大大小为约890GB
# 这对处理大型单细胞数据集时的并行计算很重要
options(future.globals.maxSize = 891289600000)

# 设置并行计算策略：使用multicore模式，启用16个CPU核心
# 注意：Windows系统可能需要使用multisession模式
plan("multicore", workers = 16)

message("全局参数设置完成:")
message("  - 语言: 英文")
message("  - 字符串自动转因子: 禁用")
message("  - 随机种子: 42")
message("  - 并行核心数: 16")

# ----------------------------------------------------------------------------
# 第四步: 创建输出目录结构
# ----------------------------------------------------------------------------

# 定义所有需要创建的输出目录
output_dirs <- c(
  "tables",                     # 存放所有表格文件（CSV/Excel等）
  "data",                       # 存放中间数据和最终结果对象
  "Macrophage_Analysis_Results" # 巨噬细胞分析结果目录
)

# 循环创建所有目录
for (dir in output_dirs) {
  if (!dir.exists(dir)) {
    # recursive=TRUE参数允许创建多级嵌套目录
    dir.create(dir, recursive = TRUE)
    message(paste0("  创建目录: ", dir))
  } else {
    message(paste0("  目录已存在: ", dir))
  }
}

message("输出目录创建完成!")

# ----------------------------------------------------------------------------
# 第五步: 定义全局配色方案
# ----------------------------------------------------------------------------

# === 细胞类型配色方案（26种颜色） ===
# 适用于多达26种不同的细胞类型可视化
mycolors <- c(
  '#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3',
  '#E95C59', '#E59CC4', '#AB3282', '#BD956A', '#9FA3A8', '#E0D4CA',
  '#C5DEBA', '#F7F398', '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B',
  '#712820', '#DCC1DD', '#CCE0F5', '#CCC9E6', '#625D9E', '#68A180',
  '#3A6963', '#968175'
)

# === 巨噬细胞亚型配色方案 ===
# 为6种巨噬细胞亚型（Macro1-6）定义专属颜色
macro_colors <- c(
  "#E64B35",  # Macro1: 红色
  "#4DBBD5",  # Macro2: 青色
  "#00A087",  # Macro3: 绿色
  "#3C5488",  # Macro4: 深蓝色
  "#F39B7F",  # Macro5: 橙色
  "#8491B4"   # Macro6: 紫色
)
names(macro_colors) <- paste0("Macro", 1:6)

# === High/Low分组配色方案 ===
# 用于Itaconate高低表达组的可视化
group_colors <- c(
  "Low" = "#3C5488",   # 低表达组用深蓝色
  "High" = "#E64B35"   # 高表达组用红色
)

# === 细胞周期配色方案 ===
# 用于展示细胞处于不同细胞周期的状态
cell_cycle_colors <- c(
  "G1" = "#FF6B6B",    # G1期：红色
  "S" = "#4ECDC4",     # S期：青色
  "G2M" = "#45B7D1"    # G2/M期：蓝色
)

message("全局配色方案定义完成!")

# ----------------------------------------------------------------------------
# 第六步: 打印环境信息摘要
# ----------------------------------------------------------------------------

message("============================================")
message("环境配置完成!")
message("============================================")
message(paste0("R版本: ", R.version.string))
message(paste0("Seurat版本: ", packageVersion("Seurat")))
message(paste0("当前工作目录: ", getwd()))
message(paste0("可用CPU核心数: ", future::availableCores()))
message(paste0("设置的并行核心数: 16"))
message("============================================")

# ----------------------------------------------------------------------------
# 第七步: 保存配置信息到文件
# ----------------------------------------------------------------------------

# 将环境配置信息写入文本文件，便于追溯分析环境
config_info <- c(
  "============================================",
  "单细胞数据分析环境配置信息",
  "============================================",
  paste0("R版本: ", R.version.string),
  paste0("操作系统: ", Sys.info()["sysname"], " ", Sys.info()["release"]),
  paste0("Seurat版本: ", packageVersion("Seurat")),
  "============================================",
  "",
  "主要R包版本:",
  paste0("  Seurat: ", packageVersion("Seurat")),
  paste0("  dplyr: ", packageVersion("dplyr")),
  paste0("  ggplot2: ", packageVersion("ggplot2")),
  paste0("  Harmony: ", packageVersion("harmony")),
  paste0("  CellChat: ", packageVersion("CellChat")),
  paste0("  COSG: ", packageVersion("COSG")),
  paste0("  miloR: ", packageVersion("miloR")),
  "============================================"
)

# 写入到data目录下的environment_info.txt文件
writeLines(config_info, "data/environment_info.txt")
message("环境信息已保存至: data/environment_info.txt")

# ----------------------------------------------------------------------------
# 第八步: 使用提示
# ----------------------------------------------------------------------------

message("")
message("============================================")
message("使用提示:")
message("============================================")
message("1. 请在运行后续任何脚本前先运行本配置脚本")
message("2. 使用方法: source('00_环境配置.R')")
message("3. 如果遇到包加载错误，请先安装缺失的包")
message("4. 建议在RStudio中使用，以获得最佳体验")
message("5. 大数据集分析建议使用64位R和至少32GB内存")
message("============================================")
message("")

# 脚本执行完成标记
message("✓ 环境配置脚本执行完成!")
message("✓ 现在可以运行后续分析脚本了")
message("")

# ============================================================================
# 脚本结束
# ============================================================================
