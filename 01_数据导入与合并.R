# ============================================================================
# 脚本名称: 01_数据导入与合并.R
# 功能描述: 自动识别并导入目录下所有肝癌单细胞数据集并进行合并
# 依赖脚本: 00_环境配置.R
# 输入数据: 目录下所有 *_expression.h5 和对应的 *_CellMetainfo_table.tsv 文件
# 输出数据: data/merged_seurat_object.qs
# 作者: 单细胞数据分析流程
# 创建日期: 2025
# ============================================================================

# 首先运行环境配置脚本，加载所有必需的包和设置
source("00_环境配置.R")

# 打印脚本开始信息
message("============================================")
message("开始数据导入与合并...")
message("============================================")

# ============================================================================
# 第一部分: 自动识别目录下的数据文件
# ============================================================================

message("\n[Step 1] 正在扫描目录下的数据文件...")

# 获取当前目录下所有h5文件
h5_files <- list.files(pattern = "_expression\\.h5$", full.names = FALSE)

# 检查是否找到文件
if (length(h5_files) == 0) {
  stop("错误: 当前目录下未找到任何 *_expression.h5 文件！")
}

message(paste0("  发现 ", length(h5_files), " 个h5文件:"))
for (f in h5_files) {
  message(paste0("    - ", f))
}

# 从h5文件名提取数据集名称
# 例如: CRC_GSE146115_expression.h5 -> CRC_GSE146115
dataset_names <- gsub("_expression\\.h5$", "", h5_files)

# 构建对应的metadata文件名
meta_files <- paste0(dataset_names, "_CellMetainfo_table.tsv")

# 检查metadata文件是否存在
missing_meta <- meta_files[!file.exists(meta_files)]
if (length(missing_meta) > 0) {
  stop(paste0("错误: 以下metadata文件不存在:\n  ", paste(missing_meta, collapse = "\n  ")))
}

message(paste0("\n  所有metadata文件已确认存在"))

# ============================================================================
# 第二部分: 循环读取所有数据集
# ============================================================================

message("\n[Step 2] 开始逐个读取数据集...")

# 创建空列表存储所有Seurat对象
seurat_list <- list()

# 循环读取每个数据集
for (i in seq_along(h5_files)) {
  
  # 当前数据集信息
  h5_file <- h5_files[i]
  meta_file <- meta_files[i]
  dataset_name <- dataset_names[i]
  
  # 提取简短的项目名称（去掉CRC_前缀，如果有的话）
  project_name <- gsub("^CRC_", "", dataset_name)
  
  message(paste0("\n[", i, "/", length(h5_files), "] 正在导入 ", project_name, " 数据集..."))
  
  # 读取h5表达矩阵
  mydata <- Read10X_h5(h5_file)
  
  # 创建Seurat对象
  pbmc <- CreateSeuratObject(
    counts = mydata,
    project = project_name,
    min.cells = 5,
    min.features = 300
  )
  
  # 设置默认标识
  pbmc <- SetIdent(pbmc, value = project_name)
  
  message(paste0("  表达矩阵维度: ", dim(pbmc)[1], " 基因 x ", dim(pbmc)[2], " 细胞"))
  
  # 读取metadata
  phe <- data.table::fread(meta_file)
  phe <- as.data.frame(phe)
  rownames(phe) <- phe$Cell
  
  # 添加metadata到Seurat对象
  pbmc <- AddMetaData(pbmc, phe, col.name = colnames(phe))
  
  # ========================================================================
  # 为Sample和Patient添加数据集前缀，避免不同数据集的重名问题
  # ========================================================================
  
  # 添加数据集来源列
  pbmc$Dataset <- project_name
  
  # 为Sample添加前缀
  if ("Sample" %in% colnames(pbmc@meta.data)) {
    # 保留原始Sample信息
    pbmc$Sample_original <- pbmc$Sample
    # 添加数据集前缀
    pbmc$Sample <- paste0(project_name, "_", pbmc$Sample)
  } else {
    # 如果没有Sample列，使用Patient或创建默认值
    if ("Patient" %in% colnames(pbmc@meta.data)) {
      pbmc$Sample_original <- pbmc$Patient
      pbmc$Sample <- paste0(project_name, "_", pbmc$Patient)
      message("  注意: 未找到Sample列，使用Patient信息创建Sample")
    } else {
      pbmc$Sample_original <- project_name
      pbmc$Sample <- project_name
      message("  注意: 未找到Sample和Patient列，使用数据集名称作为Sample")
    }
  }
  
  # 为Patient添加前缀
  if ("Patient" %in% colnames(pbmc@meta.data)) {
    # 保留原始Patient信息
    pbmc$Patient_original <- pbmc$Patient
    # 添加数据集前缀
    pbmc$Patient <- paste0(project_name, "_", pbmc$Patient)
  } else {
    # 如果没有Patient列，从Sample推断或使用默认值
    if ("Sample_original" %in% colnames(pbmc@meta.data)) {
      pbmc$Patient_original <- pbmc$Sample_original
      pbmc$Patient <- paste0(project_name, "_", pbmc$Sample_original)
      message("  注意: 未找到Patient列，使用Sample信息创建Patient")
    } else {
      pbmc$Patient_original <- project_name
      pbmc$Patient <- project_name
      message("  注意: 未找到Patient列，使用数据集名称作为Patient")
    }
  }
  
  # ========================================================================
  # 智能识别Tumor组织列并过滤
  # ========================================================================
  
  # 检查可能包含组织信息的列
  tissue_col <- NULL
  
  # 优先检查 Tissue 列
  if ("Tissue" %in% colnames(phe)) {
    if ("Tumor" %in% unique(phe$Tissue)) {
      tissue_col <- "Tissue"
    }
  }
  
  # 如果Tissue列不存在或不包含Tumor，检查Source列
  if (is.null(tissue_col) && "Source" %in% colnames(phe)) {
    if ("Tumor" %in% unique(phe$Source)) {
      tissue_col <- "Source"
    }
  }
  
  # 如果还没找到，检查其他可能的列名
  if (is.null(tissue_col)) {
    possible_cols <- c("tissue", "source", "TissueType", "tissue_type", "sample_type", "SampleType")
    for (col in possible_cols) {
      if (col %in% colnames(phe)) {
        col_values <- unique(phe[[col]])
        if (any(grepl("tumor", col_values, ignore.case = TRUE))) {
          tissue_col <- col
          break
        }
      }
    }
  }
  
  # 根据找到的列进行过滤
  if (!is.null(tissue_col)) {
    message(paste0("  组织信息列: ", tissue_col))
    message(paste0("  组织来源分布:"))
    print(table(pbmc@meta.data[[tissue_col]]))
    
    # 获取该列的值，找出包含"Tumor"的值（不区分大小写）
    col_values <- pbmc@meta.data[[tissue_col]]
    tumor_values <- unique(col_values)[grepl("tumor", unique(col_values), ignore.case = TRUE)]
    
    if (length(tumor_values) > 0) {
      # 过滤只保留肿瘤细胞
      tumor_cells <- col_values %in% tumor_values
      pbmc <- pbmc[, tumor_cells]
      message(paste0("  过滤后保留肿瘤细胞: ", ncol(pbmc), " 个"))
    } else {
      warning(paste0("  警告: ", tissue_col, " 列中未找到Tumor相关值，保留所有细胞"))
    }
  } else {
    warning(paste0("  警告: 未找到组织类型列，保留所有细胞"))
  }
  
  # 打印样本和患者信息（使用添加前缀后的信息）
  message("  样本分布 (添加前缀后):")
  print(table(pbmc$Sample))
  
  message("  患者分布 (添加前缀后):")
  print(table(pbmc$Patient))
  
  # 打印细胞类型信息（如果存在）
  celltype_cols <- c("Celltype..minor.lineage.", "Celltype", "cell_type", "CellType")
  for (ct_col in celltype_cols) {
    if (ct_col %in% colnames(pbmc@meta.data)) {
      message(paste0("  细胞类型分布 (", ct_col, "):"))
      print(table(pbmc@meta.data[[ct_col]]))
      break
    }
  }
  
  # 将Seurat对象添加到列表
  seurat_list[[project_name]] <- pbmc
  
  message(paste0("✓ ", project_name, " 数据集导入完成"))
}





# ============================================================================
# 第三部分: 合并所有数据集
# ============================================================================

message("\n[Step 3] 正在合并所有数据集...")

# 获取所有数据集名称
all_names <- names(seurat_list)

message(paste0("  待合并数据集: ", paste(all_names, collapse = ", ")))

# 合并Seurat对象
if (length(seurat_list) == 1) {
  # 如果只有一个数据集，直接使用
  pbmc <- seurat_list[[1]]
  message("  只有一个数据集，无需合并")
} else {
  # 多个数据集需要合并
  pbmc <- merge(
    x = seurat_list[[1]],
    y = seurat_list[-1],
    add.cell.ids = all_names,
    project = "CRC"
  )
}

# ============================================================================
# 第四部分: 打印合并结果摘要
# ============================================================================

message("\n============================================")
message("数据导入与合并完成!")
message("============================================")
message(paste0("\n合并后数据维度: ", dim(pbmc)[1], " 基因 x ", dim(pbmc)[2], " 细胞"))

message("\n各数据集细胞数:")
print(table(pbmc$Dataset))

# 打印样本和患者统计
message(paste0("\n总样本数 (唯一): ", length(unique(pbmc$Sample))))
message(paste0("总患者数 (唯一): ", length(unique(pbmc$Patient))))

# 打印每个数据集的样本数和患者数
message("\n各数据集样本数和患者数:")
for (ds in unique(pbmc$Dataset)) {
  cells_in_ds <- pbmc$Dataset == ds
  n_samples <- length(unique(pbmc$Sample[cells_in_ds]))
  n_patients <- length(unique(pbmc$Patient[cells_in_ds]))
  n_cells <- sum(cells_in_ds)
  message(paste0("  ", ds, ": ", n_patients, " 患者, ", n_samples, " 样本, ", n_cells, " 细胞"))
}


# ============================================================================
# 第七部分: 统一细胞类型命名
# ============================================================================

message("\n正在统一细胞类型命名...")

# 查看原始细胞类型分布
message("原始细胞类型分布:")
print(table(pbmc$Celltype..minor.lineage.))

# 将M1和M2巨噬细胞合并为Mono.Macro（单核/巨噬细胞）
# 这里使用基础R的索引方式进行替换
pbmc$Celltype..minor.lineage.[pbmc$Celltype..minor.lineage. %in% c("M1", "M2")] <- "Mono.Macro"

# 将单核细胞也合并到Mono.Macro
pbmc$Celltype..minor.lineage.[pbmc$Celltype..minor.lineage. %in% c("Monocyte")] <- "Mono.Macro"

# 将Mono/Macro命名也统一为Mono.Macro
pbmc$Celltype..minor.lineage.[pbmc$Celltype..minor.lineage. %in% c("Mono/Macro")] <- "Mono.Macro"

# 合并CD8T细胞的各种亚型
# CD8Tcm: 中央记忆T细胞
# CD8Tex: 耗竭T细胞
# CD8Tn: 初始T细胞
# CD8Teff: 效应T细胞
pbmc$Celltype..minor.lineage.[pbmc$Celltype..minor.lineage. %in%
                                c("CD8Tcm", "CD8Tex", "CD8Tn", "CD8Teff","CD8Tem")] <- "CD8T"

# 合并CD4T细胞亚型
# CD4Tconv: 常规CD4 T细胞
# CD4Tn: 初始CD4 T细胞
pbmc$Celltype..minor.lineage.[pbmc$Celltype..minor.lineage. %in%
                                c("CD4Tconv", "CD4Tn","CD4Teff")] <- "CD4T"

# 修正拼写错误: Tproilf -> Tprolif (增殖T细胞)
pbmc$Celltype..minor.lineage.[pbmc$Celltype..minor.lineage. %in% c("Tproilf")] <- "Tprolif"

# 将Myofibroblasts（肌成纤维细胞）归为Fibroblasts（成纤维细胞）
pbmc$Celltype..minor.lineage.[pbmc$Celltype..minor.lineage. %in% c("Myofibroblasts")] <- "Fibroblasts"

# 合并树突状细胞亚型
# cDC1: 1型常规树突状细胞
# cDC2: 2型常规树突状细胞
pbmc$Celltype..minor.lineage.[pbmc$Celltype..minor.lineage. %in% c("cDC1", "cDC2","pDC")] <- "DC"

# 将肝细胞归为上皮细胞类
pbmc$Celltype..minor.lineage.[pbmc$Celltype..minor.lineage. %in% c("Hepatocytes")] <- "Epithelial"

# 打印统一命名后的数据维度
message(paste0("统一命名后数据维度: ", dim(pbmc)[1], " 基因 x ", dim(pbmc)[2], " 细胞"))

message("统一后细胞类型分布:")
print(table(pbmc$Celltype..minor.lineage.))


# ============================================================================
# 第八部分: 清理内存并保存合并结果
# ============================================================================

message("\n清理中间对象，释放内存...")

# 删除不再需要的中间Seurat对象，释放内存
# 大型单细胞数据分析中内存管理很重要

message("\n清理中间对象，释放内存...")

# 删除不再需要的中间Seurat对象列表，释放内存
rm(seurat_list)

# 同时清理其他中间变量
rm(mydata, phe)

# 强制进行垃圾回收，立即释放内存
gc()



# 打印最终的数据集统计信息
message("\n============================================")
message("数据合并完成！最终数据集信息:")
message("============================================")
message(paste0("总基因数: ", dim(pbmc)[1]))
message(paste0("总细胞数: ", dim(pbmc)[2]))
message("\n细胞类型分布:")
print(table(pbmc$Celltype..minor.lineage.))
message("\n数据集来源分布:")
print(table(pbmc$orig.ident))
message("============================================")

# 保存合并后的Seurat对象
# 使用qs::qsave进行快速序列化，比saveRDS更快
message("\n正在保存合并后的数据...")
qs::qsave(pbmc, file = "data/merged_seurat_object.qs")
message("✓ 数据已保存至: data/merged_seurat_object.qs")

# 同时保存元数据为CSV文件，便于查看和分析
metadata <- pbmc@meta.data
write.csv(metadata, "tables/merged_metadata.csv", row.names = TRUE)
message("✓ 元数据已保存至: tables/merged_metadata.csv")

# 保存数据集统计摘要
summary_info <- c(
  "============================================",
  "数据合并摘要",
  "============================================",
  paste0("分析时间: ", Sys.time()),
  paste0("总基因数: ", dim(pbmc)[1]),
  paste0("总细胞数: ", dim(pbmc)[2]),
  "",
  "细胞类型分布:",
  capture.output(print(table(pbmc$Celltype..minor.lineage.))),
  "",
  "数据集来源分布:",
  capture.output(print(table(pbmc$orig.ident))),
  "",
  "质控参数:",
  "  - min.cells: 5",
  "  - min.features: 300",
  "  - 组织类型: Tumor only",
  "============================================"
)

writeLines(summary_info, "data/merge_summary.txt")
message("✓ 合并摘要已保存至: data/merge_summary.txt")

# ============================================================================
# 脚本结束
# ============================================================================

message("\n✓ 01_数据导入与合并.R 执行完成!")
message("下一步: 运行 02_质控与标准化.R")
message("")

