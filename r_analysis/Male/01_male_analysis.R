##### Packages ##### 
library(Seurat)
library(SeuratData)
library(SeuratDisk)
library(ggplot2)
library(tidyverse)
library(DoubletFinder)
library(monocle3)
library(dplyr)
library(SeuratWrappers)
library(patchwork)
library(plyr)
library(cowplot)
library(data.table)

set.seed(666)
#
##### Data Loading #####
control_expression_matrix <- ReadMtx(mtx = "rawdata/new/LepRN3NICD_control_S3.filtered.mtx.gz", cells = "rawdata/new/LepRN3NICD_control_S3.filtered.barcodes.tsv", features = "rawdata/new/LepRN3NICD_control_S3.filtered.genes.tsv")
control <- CreateSeuratObject(counts = control_expression_matrix)

n3icd_expression_matrix <- ReadMtx(mtx = "rawdata/new/LepRN3NICD_RN26_S4.filtered.mtx.gz", cells = "rawdata/new/LepRN3NICD_RN26_S4.filtered.barcodes.tsv", features = "rawdata/new/LepRN3NICD_RN26_S4.filtered.genes.tsv")
n3icd <- CreateSeuratObject(counts = n3icd_expression_matrix)


alldata<- merge(control, c(n3icd), add.cell.ids = c("Control", "N3ICD"))

rm(control_expression_matrix, n3icd_expression_matrix, control, n3icd)

alldata$mitoPercent<- PercentageFeatureSet(alldata, pattern = '^mt-')
data.filt<- subset(alldata, subset = nCount_RNA > 250 & 
                     nFeature_RNA < 10000 & 
                     mitoPercent < 10)
data.filt
# An object of class Seurat 
# 55414 features across 1011 samples within 1 assay 
# Active assay: RNA (55414 features, 0 variable features)
# 2 layers present: counts.1, counts.2

data.filt<- JoinLayers(data.filt)

rm(alldata)
##### QC Metrics #####

VlnPlot(data.filt, features = c("nFeature_RNA", "nCount_RNA", "mitoPercent"), pt.size = 0.25, ncol = 3)
p1<-FeatureScatter(data.filt, feature1 = "nCount_RNA", feature2 = "mitoPercent")
p2<-FeatureScatter(data.filt, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")

(p1+p2)

rm(p1, p2)

dim(data.filt)
# 55414  1011
ncol(data.filt)
# 1011

data.filt <- NormalizeData(data.filt, normalization.method = "LogNormalize", scale.factor = 10000)

data.filt$sample<- rownames(data.filt@meta.data)
data.filt@meta.data<- separate(data.filt@meta.data, col = 'sample', into = c('condition', 'barcode'), sep = '_')
data.filt = FindVariableFeatures(data.filt, selection.method = "vst", nfeatures = 2000, assay = "RNA")

top10vf<- head(VariableFeatures(data.filt), 10)
vfplot<- VariableFeaturePlot(data.filt)
LabelPoints(plot = vfplot, points = top10vf, repel = TRUE)

data.filt = ScaleData(data.filt, vars.to.regress = c("nFeature_RNA", "mitoPercent"),verbose = TRUE)

data.filt <- RunPCA(data.filt, features = VariableFeatures(object = data.filt))
print(data.filt[["pca"]], dims = 1:5, nfeatures = 5)

ElbowPlot(data.filt)

data.filt = RunUMAP(data.filt, dims = 1:11, verbose = T)

data.filt<- JoinLayers(data.filt)

rm(vfplot, top10vf)
#
##### DOUBLET FINDER #####
# if error in getGlobalsAndPackages occurs:
# options(future.globals.maxSize = 8000 * 1024^2)

sweep.res<- paramSweep(data.filt, PCs = 1:11, sct = TRUE)
sweep.stats<- summarizeSweep(sweep.res, GT = FALSE)
bcmvn<- find.pK(sweep.stats)
ggplot(bcmvn, aes(pK, BCmetric, group = 1)) +
  geom_point() +
  geom_line()
pK<- bcmvn%>%
  filter(BCmetric == max(BCmetric)) %>%
  select(pK)
pK<- as.numeric(as.character(pK[[1]]))
nExp<- round(ncol(data.filt) * 0.008) 
data.filt<- doubletFinder(data.filt, pN = 0.25, pK = pK, nExp = nExp, PCs = 1:9)
table(data.filt@meta.data$DF.classifications_0.25_0.11_8)
# Doublet Singlet 
#   8     1003 
DF.name = colnames(data.filt@meta.data)[grepl("DF.classifications_0.25_0.11_8", colnames(data.filt@meta.data))]
cowplot::plot_grid(ncol = 2, DimPlot(data.filt, group.by = "condition") + NoAxes(), DimPlot(data.filt, group.by = DF.name) + NoAxes())
VlnPlot(data.filt, features = "nFeature_RNA", group.by = DF.name, pt.size = 0.1)
data.filt = data.filt[, data.filt@meta.data[, DF.name] == "Singlet"]
dim(data.filt)
# 55414  1003

rm(sweep.res, sweep.stats, nExp, pK, bcmvn, DF.name)

data.filt@meta.data$DF.classifications_0.25_0.11_8<- NULL
data.filt@meta.data$pANN_0.25_0.11_8<- NULL
#
##### Data Integration #####
data.filt.split<- SplitObject(data.filt, split.by = "condition")

for (i in 1:length(data.filt.split)) {
  data.filt.split[[i]]<- NormalizeData(data.filt.split[[i]])
  data.filt.split[[i]]<- FindVariableFeatures(data.filt.split[[i]], selection.method = "vst", nfeatures = 2000)
}

features<- SelectIntegrationFeatures(data.filt.split)
for (i in seq_along(along.with = data.filt.split)) {
  data.filt.split[[i]]<- ScaleData(data.filt.split[[i]], features = features)
  data.filt.split[[i]]<- RunPCA(data.filt.split[[i]], features = features)
}

anchors<- FindIntegrationAnchors(object.list = data.filt.split)
data.filt.integrated<- IntegrateData(anchorset = anchors)
data.filt.integrated<- ScaleData(data.filt.integrated)
data.filt.integrated<- RunPCA(data.filt.integrated)
data.filt.integrated<- RunUMAP(data.filt.integrated, dims = 1:11, reduction.name = "UMAP")
data.filt.integrated<- FindNeighbors(data.filt.integrated, dims = 1:11)
data.filt.integrated<- FindClusters(data.filt.integrated)
# Number of nodes: 1003
# Number of edges: 29493
# Maximum modularity in 10 random starts: 0.8580
# Number of communities: 11

DimPlot(data.filt.integrated, label = TRUE)
DimPlot(data.filt.integrated, split.by = "condition", label = TRUE)

rm(data.filt, data.filt.split, anchors, features, i)
DefaultAssay(data.filt.integrated)<- "RNA"
data.filt.integrated<- JoinLayers(data.filt.integrated, assay = 'RNA')
#
save.image("~/Documents/RStudio/scRNA/2025_02_RosaNotch3LepR 5mo Males Whole Bone (BioRad)/datafiltint.RData")
#
##### BARCHART #####
barchart_10<-table(Idents(data.filt.integrated), data.filt.integrated$condition)
barchart_10<-as.data.frame(barchart_10)
barchart_10$Cluster<-as.character(barchart_10$Var1)
print(barchart_10)
barchart_10_sorted<-arrange(barchart_10, Var2, Var1)
head(barchart_10_sorted)
barchart_10_cumsum<-ddply(barchart_10_sorted, "Var2", transform, label_ypos=cumsum(Freq)-0.5*Freq)
head(barchart_10_cumsum)
mt10_barchart<-ggplot(barchart_10_cumsum[which(barchart_10$Freq>0),], aes(x=Var2, y=Freq, fill=Var1))+
  geom_bar(position= 'stack', stat = 'identity')+
  geom_text(aes(label=Freq), size=1.5, position = position_stack(vjust=0.5, reverse = FALSE))+
  labs(x=NULL, y=NULL, title = 'Number of Cells for Each Cluster of Each Condition')+
  theme_bw()
print(mt10_barchart)

rm(barchart_10, barchart_10_cumsum, barchart_10_sorted, mt10_barchart)
#
##### Dot Plot#####
markers.to.plot.typing<- c("Cxcl12", "Pdgfra", "Prrx1", "Lepr", "Sp7", "Runx2", "Bglap", "Spp1", "Alpl", "Col1a1", "Col1a2", "Dmp1", "Sost", "Reln", "Fgf23", "Pdpn", "Mepe", "Phex", "Gdf5", "Sox2", "Sox9", "Sox10", "Acan", "Prg4", "Col2a1", "Nfatc1", "Dcstamp", "Ocstamp", "Atp6v0d2", "Cited2", "Bcl6", "Mafb", "Prdm1", "Oscar", "Calcr", "Acp5", "Ctsk", "Itgav", "Mmp9", "Ninj1", "Tnfrsf11b", "Tnfsf11", "Lyz2", "Cx3cr1", "Csf1r", "Tnfrsf11a", "Irf8", "Cd19", "Cd22", "Cd72", "Cebpa", "Cebpb", "Cebpd", "Pparg", "Adipoq", "Fabp4", "Fabp5", "Eng", "Cdh5", "Tek", "Tagln", "Myh11", "Itga8", "Itgam", "Cd44", "Myod1", "Ngp", "Thy1", "Hba-a1", "Notch1", "Notch2", "Notch3", "Notch4", "Hes1", "Hey1", "Hey2", "Heyl", "Jag1", "Jag2", "Dll1", "Dll3", "Dll4")

DotPlot(data.filt.integrated, features = c(markers.to.plot.typing), 
        cols = c("blue", "red"), 
        dot.scale = 10,
        scale = FALSE,
        group.by = "condition") + RotatedAxis()

markers.to.plot.typing<- c("Igf1", "Igf2", "Igfbp1", "Igfbp2", "Igfbp3", "Igfbp4", "Igfbp5", "Igfbp6")



rm(markers.to.plot.typing)
#
##### Trajectory & Pseudotime #####
splitdata<- SplitObject(data.filt.integrated, split.by = "condition")

control<- splitdata$Control
n3icd<- splitdata$N3ICD
control<- JoinLayers(control, assay = 'RNA')
n3icd<- JoinLayers(n3icd, assay = 'RNA')
control$CellType <- Idents(control)
n3icd$CellType <- Idents(n3icd)
DefaultAssay(control)<- "RNA"
DefaultAssay(n3icd)<- "RNA"

cds<- as.cell_data_set(n3icd)
cds<- cluster_cells(cds, cluster_method = 'louvain')
cds<- learn_graph(cds)
plot_cells(cds, 
           color_cells_by = "ident", 
           label_groups_by_cluster = FALSE,
           label_cell_groups = FALSE,
           label_leaves = FALSE, 
           label_branch_points = FALSE,
           label_roots = FALSE)
cds<- order_cells(cds)
plot_cells(cds, 
           color_cells_by = "pseudotime", 
           group_cells_by = "cluster", 
           label_cell_groups = FALSE, 
           label_groups_by_cluster = FALSE, 
           label_leaves = FALSE, 
           label_branch_points = FALSE, 
           label_roots = FALSE, 
           trajectory_graph_color = "black")
cds$monocle3_pseudotime<- pseudotime(cds)
data.pseudo<- as.data.frame(colData(cds))
ggplot(data.pseudo, aes(monocle3_pseudotime, reorder(ident, monocle3_pseudotime), fill = ident)) + geom_boxplot()
#
rm(splitdata, control, n3icd, cds, data.pseudo)
#
##### Cell Chat #####
library(CellChat)
library(patchwork)
options(stringsAsFactors = FALSE)
#
data.filt.integrated<- JoinLayers(data.filt.integrated, assay = 'RNA')
DefaultAssay(data.filt.integrated)<- "RNA"

data.filt.integrated<- RenameIdents(data.filt.integrated, c(`0` = "Endo", `1` = "Endo", `2` = "PreOE", `3` = "PreO", `4` = "NS", `5` = "SM", `6` = "Ost", `7` = "NS", `8` = "RBC", `9` = "Endo", `10` = "RBC"))

data.filt.integrated$CellType <- Idents(data.filt.integrated)
DefaultAssay(data.filt.integrated)<- "RNA"

DimPlot(data.filt.integrated, label = TRUE)
#
data.input<- data.filt.integrated[["RNA"]]$data
labels <- Idents(data.filt.integrated)
meta <- data.frame(labels = labels, row.names = names(labels))

cellChat <- createCellChat(object = data.filt.integrated, group.by = "ident", assay = "RNA")

cellChat <- addMeta(cellChat, meta = meta)
cellChat <- setIdent(cellChat, ident.use = "labels")
groupSize <- as.numeric(table(cellChat@idents))

CellChatDB <- CellChatDB.mouse
CellChatDB.use <- subsetDB(CellChatDB)
cellChat@DB <- CellChatDB.use

cellChat <- subsetData(cellChat)

cellChat <- identifyOverExpressedGenes(cellChat)
cellChat <- identifyOverExpressedInteractions(cellChat)
# The number of highly variable ligand-receptor pairs used for signaling inference is 1242 

cellChat <- computeCommunProb(cellChat)
# triMean is used for calculating the average gene expression per cell group. 
# [1] ">>> Run CellChat on sc/snRNA-seq data <<< [2026-09-18 08:31:12.572197]"
# |===========================================================================================| 100%
# [1] ">>> CellChat inference is done. Parameter values are stored in `object@options$parameter` <<< [2026-09-18 08:31:36.534386]"
cellChat <- computeCommunProbPathway(cellChat)

cellChat <- aggregateNet(cellChat)

groupSize <- as.numeric(table(cellChat@idents))
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellChat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
netVisual_circle(cellChat@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")

mat <- cellChat@net$weight
par(mfrow = c(3,4), xpd=TRUE)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
}

cellChat <- netAnalysis_computeCentrality(cellChat, slot.name = "netP")


cellChat@netP$pathways
# [1] "COLLAGEN"    "LAMININ"     "GAP"         "CXCL"        "SPP1"        "THBS"       
# [7] "CDH5"        "JAM"         "NCAM"        "FN1"         "ANGPTL"      "VEGF"       
# [13] "TENASCIN"    "NOTCH"       "GAS"         "ESAM"        "ADIPONECTIN" "MK"         
# [19] "APP"         "PDGF"        "PECAM1"      "ADGRG"       "VTN"         "FGF"        
# [25] "HSPG"        "GALECTIN"    "CADM"        "BMP"         "PROS"        "BSP"        
# [31] "VCAM"        "SEMA7"       "AGT"         "CDH"         "SEMA3"       "EDN"        
# [37] "SEMA6"       "MIF"         "CCL"         "Netrin"      "ANGPT"       "PTPRM"      
# [43] "CEACAM"      "UNC5"        "FLRT"        "NPR2"        "PERIOSTIN"   "MPZ"        
# [49] "IGF"

save(cellChat, file = "cellchat.RData")

ht1 <- netAnalysis_signalingRole_heatmap(cellChat, pattern = "outgoing", font.size = 3)
ht2 <- netAnalysis_signalingRole_heatmap(cellChat, pattern = "incoming", font.size = 3)
ht1 + ht2

rm(ht1, ht2)
#

library(NMF)
library(ggalluvial)

selectK(cellChat, pattern = "outgoing")
nPatterns = 5
cellChat <- identifyCommunicationPatterns(cellChat, pattern = "outgoing", k = nPatterns)
# river plot
netAnalysis_river(cellChat, pattern = "outgoing")
# dot plot
netAnalysis_dot(cellChat, pattern = "outgoing")


selectK(cellChat, pattern = "incoming")
nPatterns = 5
cellChat <- identifyCommunicationPatterns(cellChat, pattern = "incoming", k = nPatterns)
# river plot
netAnalysis_river(cellChat, pattern = "incoming")
# dot plot
netAnalysis_dot(cellChat, pattern = "incoming")
#
rm(cellChat, CellChatDB, CellChatDB.use, data.input, mat, mat2, meta, groupSize, i, labels, nPatterns)
#
save.image("~/Documents/RStudio/scRNA/2025_02_RosaNotch3LepR 5mo Males Whole Bone (BioRad)/datafiltlabeled.RData")
#
#
##### Cell Chat Comparison Control vs N3ICD #####
splitdata<- SplitObject(data.filt.integrated, split.by = "condition")
#
#
### Control
control<- splitdata$Control
control<- JoinLayers(control, assay = 'RNA')
control$CellType <- Idents(data.filt.integrated)
DefaultAssay(control)<- "RNA"

data.input.control<- control[["RNA"]]$data
labels.control <- Idents(control)
meta.control <- data.frame(labels = labels.control, row.names = names(labels))

cellchat.control <- createCellChat(object = data.input.control, meta = meta.control, group.by = "labels")

cellchat.control <- addMeta(cellchat.control, meta = meta.control)
cellchat.control <- setIdent(cellchat.control, ident.use = "labels")
groupSize.control <- as.numeric(table(cellchat.control@idents))

CellChatDB <- CellChatDB.mouse
CellChatDB.use <- subsetDB(CellChatDB)
#CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling", key = "annotation")
cellchat.control@DB <- CellChatDB.use

cellchat.control <- subsetData(cellchat.control)

cellchat.control <- identifyOverExpressedGenes(cellchat.control)
cellchat.control <- identifyOverExpressedInteractions(cellchat.control)
# The number of highly variable ligand-receptor pairs used for signaling inference is 1072
cellchat.control <- computeCommunProb(cellchat.control)
# triMean is used for calculating the average gene expression per cell group. 
# [1] ">>> Run CellChat on sc/snRNA-seq data <<< [2026-09-18 08:53:35.051232]"
# |===========================================================================================| 100%
# [1] ">>> CellChat inference is done. Parameter values are stored in `object@options$parameter` <<< [2026-09-18 08:53:56.464953]"
#
#cellchat.control <- filterCommunication(cellchat.control, min.cells = 10)

cellchat.control <- computeCommunProbPathway(cellchat.control)

cellchat.control <- aggregateNet(cellchat.control)

groupSize <- as.numeric(table(cellchat.control@idents))
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat.control@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
netVisual_circle(cellchat.control@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")

cellchat.control <- netAnalysis_computeCentrality(cellchat.control, slot.name = "netP")

ht1 <- netAnalysis_signalingRole_heatmap(cellchat.control, pattern = "outgoing", font.size = 3)
ht2 <- netAnalysis_signalingRole_heatmap(cellchat.control, pattern = "incoming", font.size = 3)
ht1 + ht2

rm(ht1, ht2)

save(cellchat.control, file = "cellchat_control.RData")
#
#
#
### N3ICD
n3icd<- splitdata$N3ICD
n3icd<- JoinLayers(n3icd, assay = 'RNA')
n3icd$CellType <- Idents(data.filt.integrated)
DefaultAssay(n3icd)<- "RNA"

data.input.n3icd<- n3icd[["RNA"]]$data
labels.n3icd <- Idents(n3icd)
meta.n3icd <- data.frame(labels = labels.n3icd, row.names = names(labels))

cellchat.n3icd <- createCellChat(object = data.input.n3icd, meta = meta.n3icd, group.by = "labels")

cellchat.n3icd <- addMeta(cellchat.n3icd, meta = meta.n3icd)
cellchat.n3icd <- setIdent(cellchat.n3icd, ident.use = "labels")
groupSize.n3icd <- as.numeric(table(cellchat.n3icd@idents))

CellChatDB <- CellChatDB.mouse
CellChatDB.use <- subsetDB(CellChatDB)
#CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling", key = "annotation")
cellchat.n3icd@DB <- CellChatDB.use

cellchat.n3icd <- subsetData(cellchat.n3icd)

cellchat.n3icd <- identifyOverExpressedGenes(cellchat.n3icd)
cellchat.n3icd <- identifyOverExpressedInteractions(cellchat.n3icd)
# The number of highly variable ligand-receptor pairs used for signaling inference is 1034
cellchat.n3icd <- computeCommunProb(cellchat.n3icd)
# triMean is used for calculating the average gene expression per cell group. 
# [1] ">>> Run CellChat on sc/snRNA-seq data <<< [2026-09-18 08:59:14.22202]"
# |===========================================================================================| 100%
# [1] ">>> CellChat inference is done. Parameter values are stored in `object@options$parameter` <<< [2026-09-18 08:59:35.247287]"
#
# cellchat.n3icd <- filterCommunication(cellchat.n3icd, min.cells = 10)

cellchat.n3icd <- computeCommunProbPathway(cellchat.n3icd)

cellchat.n3icd <- aggregateNet(cellchat.n3icd)


groupSize <- as.numeric(table(cellchat.n3icd@idents))
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat.n3icd@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
netVisual_circle(cellchat.n3icd@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")

cellchat.n3icd <- netAnalysis_computeCentrality(cellchat.n3icd, slot.name = "netP")

ht1 <- netAnalysis_signalingRole_heatmap(cellchat.n3icd, pattern = "outgoing", font.size = 3)
ht2 <- netAnalysis_signalingRole_heatmap(cellchat.n3icd, pattern = "incoming", font.size = 3)
ht1 + ht2

rm(ht1, ht2)

save(cellchat.n3icd, file = "cellchat_n3icd.RData")
#
#
#
load("~/Documents/RStudio/scRNA/2025_02_RosaNotch3LepR 5mo Males Whole Bone (BioRad)/cellchat_control.RData")
load("~/Documents/RStudio/scRNA/2025_02_RosaNotch3LepR 5mo Males Whole Bone (BioRad)/cellchat_n3icd.RData")

object.list <- list(Control = cellchat.control, N3ICD = cellchat.n3icd)
cellchat.comparison <- mergeCellChat(object.list, add.names = names(object.list))
# Merge the following slots: 'data.signaling','images','net', 'netP','meta', 'idents', 'var.features' , 'DB', and 'LR'.

cellchat.comparison
# An object of class CellChat created from a merged object with multiple datasets 
# 1241 signaling genes.
# 1003 cells. 
# CellChat analysis of single cell RNA-seq data! 
#
gg1 <- compareInteractions(cellchat.comparison, show.legend = F, group = c(1,2))
gg2 <- compareInteractions(cellchat.comparison, show.legend = F, group = c(1,2), measure = "weight")
gg1 + gg2

rm(gg1, gg2)
# 
par(mfrow = c(1,2), xpd=TRUE)
netVisual_diffInteraction(cellchat.comparison, weight.scale = T)
netVisual_diffInteraction(cellchat.comparison, weight.scale = T, measure = "weight")

gg1 <- netVisual_heatmap(cellchat.comparison)
gg2 <- netVisual_heatmap(cellchat.comparison, measure = "weight")
gg1 + gg2

rm(gg1, gg2)
#
weight.max <- getMaxWeight(object.list, attribute = c("idents","count"))
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_circle(object.list[[i]]@net$count, weight.scale = T, label.edge= F, edge.weight.max = weight.max[2], edge.width.max = 12, title.name = paste0("Number of interactions - ", names(object.list)[i]))
}
#
gg1 <- rankNet(cellchat.comparison, mode = "comparison", measure = "weight", sources.use = NULL, targets.use = NULL, stacked = T, do.stat = TRUE)
gg2 <- rankNet(cellchat.comparison, mode = "comparison", measure = "weight", sources.use = NULL, targets.use = NULL, stacked = F, do.stat = TRUE)

gg1 + gg2

rm(gg1, gg2)
#
#
#
library(ComplexHeatmap)

i = 1

pathway.union <- union(object.list[[i]]@netP$pathways, object.list[[i+1]]@netP$pathways)
ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]], pattern = "outgoing", signaling = pathway.union, title = names(object.list)[i], width = 5, height = 6, font.size = 3)
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "outgoing", signaling = pathway.union, title = names(object.list)[i+1], width = 5, height = 6, font.size = 3)
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))

ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]], pattern = "incoming", signaling = pathway.union, title = names(object.list)[i], width = 5, height = 6, font.size = 3)
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "incoming", signaling = pathway.union, title = names(object.list)[i+1], width = 5, height = 6, font.size = 3)
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))

#
save(cellchat.comparison, file = "cellchat_comparison.RData")
#
#
#
##### IPA #####
splitdata<- SplitObject(data.filt.integrated, split.by = "condition")

control<- splitdata$Control
n3icd<- splitdata$N3ICD

control<- JoinLayers(control, assay = 'RNA')
n3icd<- JoinLayers(n3icd, assay = 'RNA')

control$CellType <- Idents(control)
n3icd$CellType <- Idents(n3icd)

DefaultAssay(control)<- "RNA"
DefaultAssay(n3icd)<- "RNA"


contmulti<- FindMarkers(control, ident.1 = c("2"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
contmulti<- rownames_to_column(contmulti)
write_csv(contmulti, "./IPA/contmulti.csv")

n3icdmulti<- FindMarkers(n3icd, ident.1 = c("2"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
n3icdmulti<- rownames_to_column(n3icdmulti)
write_csv(n3icdmulti, "./IPA/n3icdmulti.csv")
#
#
contpreob<- FindMarkers(control, ident.1 = c("3"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
contpreob<- rownames_to_column(contpreob)
write_csv(contpreob, "./IPA/contpreob.csv")

n3icdpreob<- FindMarkers(n3icd, ident.1 = c("3"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
n3icdpreob<- rownames_to_column(n3icdpreob)
write_csv(n3icdpreob, "./IPA/n3icdpreob.csv")
#
#
contob<- FindMarkers(control, ident.1 = c("6"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
contob<- rownames_to_column(contob)
write_csv(contob, "./IPA/contob.csv")

n3icdob<- FindMarkers(n3icd, ident.1 = c("6"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
n3icdob<- rownames_to_column(n3icdob)
write_csv(n3icdob, "./IPA/n3icdob.csv")
#
#
multi<- FindMarkers(data.filt.integrated, ident.1 = c("2"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
multi<- rownames_to_column(multi)
write_csv(multi, "./IPA/multi.csv")

preob<- FindMarkers(data.filt.integrated, ident.1 = c("3"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
preob<- rownames_to_column(preob)
write_csv(preob, "./IPA/preob.csv")

ob<- FindMarkers(data.filt.integrated, ident.1 = c("6"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
ob<- rownames_to_column(ob)
write_csv(ob, "./IPA/ob.csv")
#
#
rm(splitdata, control, n3icd, contmulti, n3icdmulti, contpreob, n3icdpreob, contob, n3icdob, multi, preob, ob)
#
#
#
