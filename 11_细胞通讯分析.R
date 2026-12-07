
rm(list = ls())
# 首先运行环境配置脚本




#多个标准10X数据读取
###### step1:导入数据 ###### 
rm(list=ls())
source("00_环境配置.R")
options(stringsAsFactors = F)
library(Seurat)
library(ggplot2)
library(clustree)
library(cowplot)
library(dplyr)

sce.all=qs::qread("data/sce.all.qs")

options(stringsAsFactors = F)
library(Seurat)
library(ggplot2)
library(clustree)
library(cowplot)
library(dplyr)

sce.all <- SetIdent(sce.all, value = "celltype")


library(CellChat)
library(patchwork)
library(ggplot2)
library(ggalluvial)
library(svglite)
library(Seurat)
library(openxlsx)

# 创建输出目录
cellchat_dir <- "CellChat_Results/"
if (!dir.exists(cellchat_dir)) {
  dir.create(cellchat_dir, recursive = TRUE)
}

# 为每个组创建子目录
low_dir <- paste0(cellchat_dir, "Low/")
high_dir <- paste0(cellchat_dir, "High/")
comparison_dir <- paste0(cellchat_dir, "Comparison/")

for (dir in c(low_dir, high_dir, comparison_dir)) {
  if (!dir.exists(dir)) {
    dir.create(dir, recursive = TRUE)
  }
}


# stim用于分组，
sce.all$stim=sce.all$group
table(sce.all$stim)
stim="Low"
Idents(sce.all)="celltype" 



data.input = sce.all$RNA@data[, sce.all$stim==stim]
head(data.input)
meta = data.frame(labels = Idents(sce.all)[sce.all$stim==stim], row.names = colnames(sce.all)[sce.all$stim==stim])
head(meta)



cellchat <- createCellChat(object = data.input, meta = meta, group.by = "labels")
CellChatDB <- CellChatDB.human
cellchat@DB <- CellChatDB
cellchat <- subsetData(cellchat)
# future::plan("multicore", workers = 4) 
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

##耗时
cellchat <- projectData(cellchat, PPI.human)
cellchat <- computeCommunProb(cellchat,population.size = F)

# # 检查当前因子水平
# print(levels(cellchat@idents))
# # 删除未使用的因子水平
# cellchat@idents <- droplevels(cellchat@idents)
# # 验证修正后的因子水平
# print(levels(cellchat@idents))
# 
# # 重新运行通信概率计算
# cellchat <- computeCommunProb(cellchat, population.size = F)

cellchat <- filterCommunication(cellchat, min.cells = 10) #设置最低细胞数
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
df.net <- subsetCommunication(cellchat)
write.xlsx(df.net,file='CellChat_Results/Low/low_Cell-Cell_Communications_At_L-R.xlsx', rowNames=F, colNames=T)
df.net <- subsetCommunication(cellchat, slot.name = "netP")
write.xlsx(df.net,file='CellChat_Results/Low/low_Cell-Cell_Communications_At_Pathway.xlsx', rowNames=F, colNames=T)



groupSize <- as.numeric(table(cellchat@idents))
##  NumberOfInteractions
mat <- cellchat@net$count
write.xlsx(mat, file='CellChat_Results/Low/low_NumberOfInteractions.xlsx', rowNames=T, colNames=T)
pdf("CellChat_Results/Low/low_NumberOfInteractions.pdf")
netVisual_circle(mat, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
dev.off()
# pdf("1.NumberOfInteractions_Split.pdf")
# for (i in 1:nrow(mat)) {
#   mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
#   mat2[i, ] <- mat[i, ]
#   p = netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
#   print(p)
# }
# dev.off()
##  InteractionWeights
mat <- cellchat@net$weight
write.xlsx(mat, file='CellChat_Results/Low/low_InteractionWeights.xlsx', rowNames=T, colNames=T)
pdf("CellChat_Results/Low/low_InteractionWeights.pdf")
netVisual_circle(mat, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")
dev.off()
# pdf("2.InteractionWeights_Split.pdf")
# for (i in 1:nrow(mat)) {
#   mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
#   mat2[i, ] <- mat[i, ]
#   p = netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
#   print(p)
# }
# dev.off()

##  cellchat@netP$pathways:  the signaling pathways showing significant communications
pathways = cellchat@netP$pathways
##  the left portion shows autocrine and paracrine signaling to certain cell groups of interest (i.e, the defined vertex.receiver)
##  the right portion shows autocrine and paracrine signaling to the remaining cell groups in the dataset
vertex.receiver = seq(1,5)

# pdf("3.Sig_Pathway_Hierarchy_Plot.pdf")
# for(i in pathways){
#   print(i)
#   p = netVisual_aggregate(cellchat, signaling = i,vertex.receiver = vertex.receiver, vertex.label.cex = 0.4)
#   print(p)
# }
# dev.off()

# pdf("3.Sig_Pathway_Circle_Plot.pdf")
# for(i in pathways){
#   print(i)
#   p = netVisual_aggregate(cellchat, signaling = i,vertex.receiver = vertex.receiver, layout = "circle")
#   print(p)
# }
# dev.off()
# 
# pdf("CellChat_Results/Low/low_Sig_Pathway_L-R_pair_Contribution.pdf")
# for(i in pathways){
#   print(i)
#   p = netAnalysis_contribution(cellchat, signaling = i, title = paste0(i, " signaling pathway", " Contribution of each L-R pair"))
#   print(p)
# }
# dev.off()

pdf("CellChat_Results/Low/low_Sig_Pathway_L-R_pair_bubbleplot.pdf", width=25, height=20)
p = netVisual_bubble(cellchat, remove.isolate = FALSE)
print(p)
dev.off()

cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
pdf("CellChat_Results/Low/low_Signaling_Roles_Of_Cell_Groups_Heatmap.pdf")
for(i in pathways){
  print(i)
  p = netAnalysis_signalingRole_network(cellchat, signaling = i, width = 8, height = 2.5, font.size = 10)
  print(p)
}
dev.off()


pdf("CellChat_Results/Low/low_Signaling_Roles_Of_Cell_Groups_2D.pdf")
p = netAnalysis_signalingRole_scatter(cellchat)
print(p)
dev.off()

pdf("CellChat_Results/Low/low_signals_Contribution_Of_Cell_Groups_Heatmap.pdf", width=10,height = 18)
ht1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing", font.size = 5)
ht2 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming", font.size = 5)
print(ht1 + ht2)
dev.off()


pdf("CellChat_Results/Low/low_指定细胞对其他细胞CCC.pdf", width=8,height = 15)
netVisual_bubble(cellchat, sources.use = which(as.character(unique(cellchat@idents) ) == "HS_Macro"), 
                 targets.use = c(1:length(as.character(unique(cellchat@idents) ))), remove.isolate = FALSE)
dev.off()
save(cellchat, file = paste0("cellchat_",stim,"_.RData"))


# stim用于分组，这里不需要分组
stim="High"



data.input = sce.all$RNA@data[, sce.all$stim==stim]
head(data.input)
meta = data.frame(labels = Idents(sce.all)[sce.all$stim==stim], row.names = colnames(sce.all)[sce.all$stim==stim])
head(meta)



cellchat <- createCellChat(object = data.input, meta = meta, group.by = "labels")
CellChatDB <- CellChatDB.human
cellchat@DB <- CellChatDB
cellchat <- subsetData(cellchat)
# future::plan("multicore", workers = 4) 
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

##耗时
cellchat <- projectData(cellchat, PPI.human)
cellchat <- computeCommunProb(cellchat,population.size = F)

# # 检查当前因子水平
# print(levels(cellchat@idents))
# # 删除未使用的因子水平
# cellchat@idents <- droplevels(cellchat@idents)
# # 验证修正后的因子水平
# print(levels(cellchat@idents))
# 
# # 重新运行通信概率计算
# cellchat <- computeCommunProb(cellchat, population.size = F)

cellchat <- filterCommunication(cellchat, min.cells = 10) #设置最低细胞数
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
df.net <- subsetCommunication(cellchat)
write.xlsx(df.net,file='CellChat_Results/High/high_Cell-Cell_Communications_At_L-R.xlsx', rowNames=F, colNames=T)
df.net <- subsetCommunication(cellchat, slot.name = "netP")
write.xlsx(df.net,file='CellChat_Results/High/high_Cell-Cell_Communications_At_Pathway.xlsx', rowNames=F, colNames=T)
groupSize <- as.numeric(table(cellchat@idents))
##  NumberOfInteractions
mat <- cellchat@net$count
write.xlsx(mat, file='CellChat_Results/High/high_NumberOfInteractions.xlsx', rowNames=T, colNames=T)
pdf("CellChat_Results/High/high_NumberOfInteractions.pdf")
netVisual_circle(mat, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
dev.off()
# pdf("1.NumberOfInteractions_Split.pdf")
# for (i in 1:nrow(mat)) {
#   mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
#   mat2[i, ] <- mat[i, ]
#   p = netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
#   print(p)
# }
# dev.off()
##  InteractionWeights
mat <- cellchat@net$weight
write.xlsx(mat, file='CellChat_Results/High/high_InteractionWeights.xlsx', rowNames=T, colNames=T)
pdf("CellChat_Results/High/high_InteractionWeights.pdf")
netVisual_circle(mat, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")
dev.off()
# pdf("2.InteractionWeights_Split.pdf")
# for (i in 1:nrow(mat)) {
#   mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
#   mat2[i, ] <- mat[i, ]
#   p = netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
#   print(p)
# }
# dev.off()

##  cellchat@netP$pathways:  the signaling pathways showing significant communications
pathways = cellchat@netP$pathways
##  the left portion shows autocrine and paracrine signaling to certain cell groups of interest (i.e, the defined vertex.receiver)
##  the right portion shows autocrine and paracrine signaling to the remaining cell groups in the dataset
vertex.receiver = seq(1,5)

# pdf("3.Sig_Pathway_Hierarchy_Plot.pdf")
# for(i in pathways){
#   print(i)
#   p = netVisual_aggregate(cellchat, signaling = i,vertex.receiver = vertex.receiver, vertex.label.cex = 0.4)
#   print(p)
# }
# dev.off()

# pdf("3.Sig_Pathway_Circle_Plot.pdf")
# for(i in pathways){
#   print(i)
#   p = netVisual_aggregate(cellchat, signaling = i,vertex.receiver = vertex.receiver, layout = "circle")
#   print(p)
# }
# dev.off()

pdf("CellChat_Results/High/high_Sig_Pathway_L-R_pair_Contribution.pdf")
for(i in pathways){
  print(i)
  p = netAnalysis_contribution(cellchat, signaling = i, title = paste0(i, " signaling pathway", " Contribution of each L-R pair"))
  print(p)
}
dev.off()

pdf("CellChat_Results/High/high_Sig_Pathway_L-R_pair_bubbleplot.pdf", width=25, height=20)
p = netVisual_bubble(cellchat, remove.isolate = FALSE)
print(p)
dev.off()

cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
pdf("CellChat_Results/High/high_Signaling_Roles_Of_Cell_Groups_Heatmap.pdf")
for(i in pathways){
  print(i)
  p = netAnalysis_signalingRole_network(cellchat, signaling = i, width = 8, height = 2.5, font.size = 10)
  print(p)
}
dev.off()


pdf("CellChat_Results/High/high_Signaling_Roles_Of_Cell_Groups_2D.pdf")
p = netAnalysis_signalingRole_scatter(cellchat)
print(p)
dev.off()

pdf("CellChat_Results/High/high_signals_Contribution_Of_Cell_Groups_Heatmap.pdf", width=10,height = 18)
ht1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing", font.size = 5)
ht2 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming", font.size = 5)
print(ht1 + ht2)
dev.off()


pdf("CellChat_Results/High/high_指定细胞对其他细胞CCC.pdf", width=8,height = 15)
netVisual_bubble(cellchat, sources.use = which(as.character(unique(cellchat@idents) ) == "HS_Macro"), 
                 targets.use = c(1:length(as.character(unique(cellchat@idents) ))), remove.isolate = FALSE)
dev.off()
save(cellchat, file = paste0("cellchat_",stim,"_.RData"))



####  00加载包  ####
library(CellChat)
library(patchwork)
library(Seurat)

####  05两组间比较  ####
CellChatDB <- CellChatDB.human # use CellChatDB.mouse if running on mouse data
showDatabaseCategory(CellChatDB)
# Show the structure of the database
dplyr::glimpse(CellChatDB$interaction)
# use a subset of CellChatDB for cell-cell communication analysis
# CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling", key = "annotation") # use Secreted Signaling
# use all CellChatDB for cell-cell communication analysis
CellChatDB.use <- CellChatDB # simply use the default CellChatDB

#  构建对象

load("cellchat_High_.RData")
cellchat_High=cellchat
load("cellchat_Low_.RData")
cellchat_Low=cellchat

object.list <- list("High" = cellchat_High,"Low" = cellchat_Low)


cellchat_merge <- mergeCellChat(object.list, add.names = names(object.list))
#> Merge the following slots: 'data.signaling','images','net', 'netP','meta', 'idents', 'var.features' , 'DB', and 'LR'.
cellchat_merge
# An object of class CellChat created from a merged object with multiple datasets 
# 1092 signaling genes.
# 7563 cells. 
# CellChat analysis of single cell RNA-seq data! 


##  比较交互总数和交互强度


gg1 <- compareInteractions(cellchat_merge, show.legend = F, group = c(1,2))
gg2 <- compareInteractions(cellchat_merge, show.legend = F, group = c(1,2), measure = "weight")
pdf("CellChat_Results/Comparison/CCC比较交互总数和交互强度.pdf",height = 8,width = 8)
gg1 + gg2
dev.off()

# ##  不同细胞群之间的相互作用次数或相互作用强度的差异
# par(mfrow = c(1,2), xpd=TRUE)
# netVisual_diffInteraction(cellchat_merge, weight.scale = T)
# netVisual_diffInteraction(cellchat_merge, weight.scale = T, measure = "weight")
# 
# library(ComplexHeatmap)
# gg1 <- netVisual_heatmap(cellchat_merge,color.heatmap = c('#2166ac','#b2182b'))
# gg2 <- netVisual_heatmap(cellchat_merge, measure = "weight",color.heatmap = c('#2166ac','#b2182b'))
# gg1 + gg2


weight.max <- getMaxWeight(object.list, attribute = c("idents","count"))#提取两个通讯作用中最大的值，用于后续画图比较
pdf("CellChat_Results/Comparison/CCC.Number of interactions.pdf",height = 6,width = 10)
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_circle(object.list[[i]]@net$count, weight.scale = T, label.edge= T, edge.weight.max = weight.max[2], 
                   edge.width.max = 12, title.name = paste0("Number of interactions - ", names(object.list)[i]))
}
dev.off()

# 提取部分细胞展示
# group.cellType <- c(rep("Endothelial", 4), rep("Fibroblasts", 4), rep("Malignant", 4))
# group.cellType <- factor(group.cellType, levels = c("Endothelial", "Fibroblasts", "Malignant"))
# object.list.grouped <- lapply(object.list, function(x) {mergeInteractions(x, group.cellType)})
# cellchat.grouped <- mergeCellChat(object.list.grouped, add.names = names(object.list.grouped))
# 
# ##  对比看一下两组的强弱
# weight.max <- getMaxWeight(object.list.grouped, slot.name = c("idents", "net", "net"), attribute = c("idents","count", "count.merged"))
# par(mfrow = c(1,2), xpd=TRUE)
# for (i in 1:length(object.list.grouped)) {
#   netVisual_circle(object.list.grouped[[i]]@net$count.merged, weight.scale = T, label.edge= T, edge.weight.max = weight.max[3], 
#                    edge.width.max = 12, title.name = paste0("Number of interactions - ", names(object.list.grouped)[i]))
# }
# 
# par(mfrow = c(1,2), xpd=TRUE)
# netVisual_diffInteraction(cellchat.grouped, weight.scale = T, measure = "count.merged", label.edge = T)
# netVisual_diffInteraction(cellchat.grouped, weight.scale = T, measure = "weight.merged", label.edge = T)
# 


##  比较每个信号通路的整体信息流
gg1 <- rankNet(cellchat_merge, mode = "comparison", stacked = T, do.stat = TRUE)
gg2 <- rankNet(cellchat_merge, mode = "comparison", stacked = F, do.stat = TRUE)
pdf("CellChat_Results/Comparison/CCC比较每个信号通路的整体信息流.pdf",height = 12,width = 8)
gg1 + gg2
dev.off()

unique(cellchat_merge@meta$labels)
##  通过比较通信概率来识别功能失调的信号
pdf("CellChat_Results/Comparison/CCC功能失调的信号.pdf",height = 18,width = 12)
netVisual_bubble(cellchat_merge, sources.use = 10, targets.use = c(1:17),  comparison = c(1, 2), angle.x = 45)
dev.off()




##  分别看增强和减弱的配受体对
gg1 <- netVisual_bubble(cellchat_merge, sources.use = 10, targets.use = c(1:17),  
                        comparison = c(1, 2), max.dataset = 2, 
                        title.name = "Increased signaling in LS", angle.x = 45, remove.isolate = T)
#> Comparing communications on a merged object
gg2 <- netVisual_bubble(cellchat_merge, sources.use = 10, targets.use = c(1:17),  
                        comparison = c(1, 2), max.dataset = 1, 
                        title.name = "Decreased signaling in LS", angle.x = 45, remove.isolate = T)
#> Comparing communications on a merged object
pdf("CellChat_Results/Comparison/CCC分别看增强和减弱的配受体对.pdf",height = 14,width = 16)
gg1 + gg2
dev.off()





cellchat_merge@meta$datasets = factor(cellchat_merge@meta$datasets, levels = c("High", "Low")) # set factor level

pdf("CellChat_Results/Comparison/CCC.signaling基因表达.pdf",height = 12,width = 8)
plotGeneExpression(cellchat_merge, signaling = "CXCL", split.by = "datasets", colors.ggplot = T)
dev.off()

table(cellchat_High@meta)
names(cellchat_High)
list(cellchat_High)





# 加载必要的包
library(CellChat)
library(patchwork)
library(ggplot2)
library(dplyr)
library(ComplexHeatmap)
library(openxlsx)

# 确保数据已加载
# cellchat_merge, cellchat_High, cellchat_Low 应该已经存在

# 1. 提取两组间差异显著的通路
# 获取所有通路信息
pathways_High <- cellchat_High@netP$pathways
pathways_Low <- cellchat_Low@netP$pathways

# 比较通路数量
pathway_comparison <- data.frame(
  High = length(pathways_High),
  Low = length(pathways_Low),
  Common = length(intersect(pathways_High, pathways_Low)),
  High_specific = length(setdiff(pathways_High, pathways_Low)),
  Low_specific = length(setdiff(pathways_Low, pathways_High))
)

# 保存通路比较结果
write.xlsx(pathway_comparison, "通路数量比较.xlsx")

# 2. 通路强度比较热图
pdf("CellChat_Results/Comparison/通路强度比较热图.pdf", width = 12, height = 8)
gg1 <- netAnalysis_signalingRole_heatmap(cellchat_High, pattern = "all", 
                                         title = "High Group Signaling Pathways", 
                                         font.size = 8, height = 15)
gg2 <- netAnalysis_signalingRole_heatmap(cellchat_Low, pattern = "all", 
                                         title = "Low Group Signaling Pathways", 
                                         font.size = 8, height = 15)
print(gg1)
print(gg2)
dev.off()


# 4. 关键细胞类型间的通路差异分析
# 重点关注几个重要的细胞类型

# 4. 关键细胞类型间的通路差异分析
# 重点关注几个重要的细胞类型
key_celltypes <- c("Mono.Macro", "CD8T", "Fibroblasts", "Malignant")


library(pdftools)
library(magick)

celltype_indices_High <- which(levels(cellchat_High@idents) %in% key_celltypes)
celltype_indices_Low <- which(levels(cellchat_Low@idents) %in% key_celltypes)


library(magick)

# 分别保存为临时PDF
pdf("temp_high.pdf", width = 8, height = 8)
netVisual_circle(cellchat_High@net$weight, 
                 sources.use = celltype_indices_High,
                 targets.use = celltype_indices_High,
                 title.name = "")  # 移除原标题
dev.off()

pdf("temp_low.pdf", width = 8, height = 8)
netVisual_circle(cellchat_Low@net$weight,
                 sources.use = celltype_indices_Low, 
                 targets.use = celltype_indices_Low,
                 title.name = "")  # 移除原标题
dev.off()

# 读取PDF转为图像
img1 <- image_read_pdf("temp_high.pdf", density = 300)
img2 <- image_read_pdf("temp_low.pdf", density = 300)

# 为每张图添加标题（在顶部中央）
img1_titled <- image_annotate(img1, "High Group", 
                              size = 30, 
                              color = "black", 
                              weight = 700,
                              gravity = "north",  # 顶部中央
                              location = "+0+30")

img2_titled <- image_annotate(img2, "Low Group", 
                              size = 30, 
                              color = "black", 
                              weight = 700,
                              gravity = "north",  # 顶部中央
                              location = "+0+30")

# 横向合并
combined <- image_append(c(img1_titled, img2_titled))

# # 可选：添加总标题
# combined <- image_annotate(combined, 
#                            "Key Cell Type Communications Comparison", 
#                            size = 80, 
#                            color = "black", 
#                            weight = 700,
#                            gravity = "north",
#                            location = "+0+10")

# 保存为PDF
image_write(combined, 
            path = "CellChat_Results/Comparison/关键细胞类型通讯比较.pdf", 
            format = "pdf",
            density = 300)

# 清理临时文件
file.remove("temp_high.pdf", "temp_low.pdf")


# 5. 具体的配体受体基因表达差异分析
# 获取所有配体受体对
all_lr_High <- subsetCommunication(cellchat_High)
all_lr_Low <- subsetCommunication(cellchat_Low)

# 合并并比较
all_lr_High$Group <- "High"
all_lr_Low$Group <- "Low"
all_lr_combined <- rbind(all_lr_High, all_lr_Low)


# 保存所有配体受体对比较
write.xlsx(all_lr_combined, "CellChat_Results/Comparison/所有配体受体对比较.xlsx")

# 6. Top差异通路的基因表达热图
top_pathways <- names(sort(table(all_lr_combined$pathway_name), decreasing = TRUE))[1:8]

for(pathway in top_pathways) {
  pdf(paste0("CellChat_Results/Comparison/基因表达热图_", pathway, ".pdf"), width = 8, height = 8)
  tryCatch({
    p <- plotGeneExpression(cellchat_merge, signaling = pathway, 
                            split.by = "datasets", colors.ggplot = TRUE)
    print(p)
  }, error = function(e) {
    plot.new()
    text(0.5, 0.5, paste0("Error plotting ", pathway, ": ", e$message))
  })
  dev.off()
}

# 7. 配体受体对的差异表达分析
# 提取差异最大的配体受体对
lr_diff_analysis <- all_lr_combined %>%
  dplyr::group_by(interaction_name, pathway_name) %>%
  dplyr::summarise(
    High_mean_prob = mean(prob[Group == "High"], na.rm = TRUE),
    Low_mean_prob = mean(prob[Group == "Low"], na.rm = TRUE),
    .groups = 'drop'
  ) %>%
  mutate(
    prob_diff = High_mean_prob - Low_mean_prob,
    fold_change = ifelse(Low_mean_prob > 0, High_mean_prob / Low_mean_prob, Inf),
    direction = ifelse(prob_diff > 0, "Higher_in_High", "Higher_in_Low")
  ) %>%
  arrange(desc(abs(prob_diff)))

# 保存差异分析结果
write.xlsx(lr_diff_analysis, "CellChat_Results/Comparison/配体受体对差异分析.xlsx")

# 8. Top差异配体受体对的可视化
top_diff_lr <- head(lr_diff_analysis, 20)

pdf("CellChat_Results/Comparison/Top差异配体受体对.pdf", width = 8, height = 8)
ggplot(top_diff_lr, aes(x = reorder(interaction_name, prob_diff), 
                        y = prob_diff, fill = direction)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  theme_minimal() +
  labs(title = "Top 20 Differential L-R Pairs",
       x = "Ligand-Receptor Pairs",
       y = "Probability Difference (High - Low)",
       fill = "Direction") +
  theme(axis.text.y = element_text(size = 8))
dev.off()

# 9. 特定配体受体对在不同细胞类型中的表达
# 选择几个最有差异的配体受体对进行详细分析
top_5_lr <- head(top_diff_lr$interaction_name, 5)

for(lr_pair in top_5_lr) {
  # 提取该配体受体对的信息
  lr_info_High <- all_lr_High[all_lr_High$interaction_name == lr_pair, ]
  lr_info_Low <- all_lr_Low[all_lr_Low$interaction_name == lr_pair, ]
  
  if(nrow(lr_info_High) > 0 && nrow(lr_info_Low) > 0) {
    # 创建比较数据
    comparison_data <- rbind(
      data.frame(lr_info_High, Group = "High"),
      data.frame(lr_info_Low, Group = "Low")
    )
    
    # 绘制该配体受体对的细胞类型特异性表达
    pdf(paste0("CellChat_Results/Comparison/配体受体对细胞表达_", gsub("[^A-Za-z0-9]", "_", lr_pair), ".pdf"), 
        width = 12, height = 8)
    
    p <- ggplot(comparison_data, aes(x = source, y = target, 
                                     size = prob, color = Group)) +
      geom_point(alpha = 0.7) +
      scale_size_continuous(range = c(1, 8)) +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
      labs(title = paste0("Expression of ", lr_pair),
           x = "Source Cell Type",
           y = "Target Cell Type",
           size = "Communication Probability") +
      facet_wrap(~Group)
    
    print(p)
    dev.off()
  }
}

# 10. 通路富集分析总结
pathway_summary <- all_lr_combined %>%
  dplyr::group_by(pathway_name, Group) %>%
  dplyr::summarise(
    n_interactions = n(),
    mean_prob = mean(prob, na.rm = TRUE),
    max_prob = max(prob, na.rm = TRUE),
    .groups = 'drop'
  ) %>%
  pivot_wider(names_from = Group, values_from = c(n_interactions, mean_prob, max_prob),
              names_sep = "_")

# 计算差异
pathway_summary$interaction_diff <- pathway_summary$n_interactions_High - pathway_summary$n_interactions_Low
pathway_summary$mean_prob_diff <- pathway_summary$mean_prob_High - pathway_summary$mean_prob_Low

# 保存通路总结
write.xlsx(pathway_summary, "CellChat_Results/Comparison/通路富集分析总结.xlsx")

# 11. 通路差异的条形图
pdf("CellChat_Results/Comparison/通路差异条形图.pdf", width = 8, height = 8)
pathway_plot_data <- pathway_summary %>%
  arrange(desc(abs(interaction_diff))) %>%
  head(15)

p1 <- ggplot(pathway_plot_data, aes(x = reorder(pathway_name, interaction_diff), 
                                    y = interaction_diff)) +
  geom_bar(stat = "identity", fill = ifelse(pathway_plot_data$interaction_diff > 0, 
                                            "red", "blue"), alpha = 0.7) +
  coord_flip() +
  theme_minimal() +
  labs(title = "Pathway Interaction Number Differences (High - Low)",
       x = "Pathway",
       y = "Interaction Difference")

p2 <- ggplot(pathway_plot_data, aes(x = reorder(pathway_name, mean_prob_diff), 
                                    y = mean_prob_diff)) +
  geom_bar(stat = "identity", fill = ifelse(pathway_plot_data$mean_prob_diff > 0, 
                                            "red", "blue"), alpha = 0.7) +
  coord_flip() +
  theme_minimal() +
  labs(title = "Pathway Mean Probability Differences (High - Low)",
       x = "Pathway", 
       y = "Mean Probability Difference")

print(p1)

dev.off()

print("分析完成！所有结果已保存为PDF文件和Excel文件。")
















