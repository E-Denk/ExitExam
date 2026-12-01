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
control_expression_matrix <- ReadMtx(mtx = "rawdata/LepRN3NICD_control_S3.filtered.mtx.gz", cells = "rawdata/LepRN3NICD_control_S3.filtered.barcodes.tsv", features = "rawdata/LepRN3NICD_control_S3.filtered.genes.tsv")
control <- CreateSeuratObject(counts = control_expression_matrix)

n3icd_expression_matrix <- ReadMtx(mtx = "rawdata/LepRN3NICD_RN26_S4.filtered.mtx.gz", cells = "rawdata/LepRN3NICD_RN26_S4.filtered.barcodes.tsv", features = "rawdata/LepRN3NICD_RN26_S4.filtered.genes.tsv")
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

data.filt = RunUMAP(data.filt, dims = 1:10, verbose = T)

data.filt<- JoinLayers(data.filt)

rm(vfplot, top10vf)
#
##### DOUBLET FINDER #####
# if error in getGlobalsAndPackages occurs:
# options(future.globals.maxSize = 8000 * 1024^2)

sweep.res<- paramSweep(data.filt, PCs = 1:10, sct = TRUE)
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
data.filt<- doubletFinder(data.filt, pN = 0.25, pK = pK, nExp = nExp, PCs = 1:10)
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
data.filt.integrated<- RunUMAP(data.filt.integrated, dims = 1:10, reduction.name = "UMAP")
data.filt.integrated<- FindNeighbors(data.filt.integrated, dims = 1:10)
data.filt.integrated<- FindClusters(data.filt.integrated)
# Number of nodes: 1003
# Number of edges: 28660
# Maximum modularity in 10 random starts: 0.8583
# Number of communities: 11

DimPlot(data.filt.integrated, label = TRUE)
DimPlot(data.filt.integrated, split.by = "condition", label = TRUE)

rm(data.filt, data.filt.split, anchors, features, i)
DefaultAssay(data.filt.integrated)<- "RNA"
data.filt.integrated<- JoinLayers(data.filt.integrated, assay = 'RNA')
#
save.image("~/Documents/RStudio/scRNA/2025_02_RosaNotch3LepR 5mo Males Whole Bone (BioRad)/Introns/INTdatafiltint.RData")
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
##### Dot Plot #####
markers.to.plot.typing<- c("Cxcl12", "Pdgfra", "Prrx1", "Lepr", "Sp7", "Runx2", "Bglap", "Spp1", "Alpl", "Col1a1", "Col1a2", "Dmp1", "Sost", "Reln", "Fgf23", "Pdpn", "Mepe", "Phex", "Gdf5", "Sox2", "Sox9", "Sox10", "Acan", "Prg4", "Col2a1", "Nfatc1", "Dcstamp", "Ocstamp", "Atp6v0d2", "Cited2", "Bcl6", "Mafb", "Prdm1", "Oscar", "Calcr", "Acp5", "Ctsk", "Itgav", "Mmp9", "Ninj1", "Tnfrsf11b", "Tnfsf11", "Lyz2", "Cx3cr1", "Csf1r", "Tnfrsf11a", "Irf8", "Cd19", "Cd22", "Cd72", "Cebpa", "Cebpb", "Cebpd", "Pparg", "Adipoq", "Fabp4", "Fabp5", "Eng", "Cdh5", "Tek", "Tagln", "Myh11", "Itga8", "Itgam", "Cd44", "Myod1", "Ngp", "Thy1", "Hba-a1", "Notch1", "Notch2", "Notch3", "Notch4", "Hes1", "Hey1", "Hey2", "Heyl", "Jag1", "Jag2", "Dll1", "Dll3", "Dll4")

DotPlot(data.filt.integrated, features = c(markers.to.plot.typing), 
        cols = c("blue", "red"), 
        dot.scale = 10,
        scale = FALSE,
        group.by = "seurat_clusters") + RotatedAxis()

rm(markers.to.plot.typing)
#
##### Velocity Input #####
data.velo<- RenameIdents(data.filt.integrated, c(`0` = "Endothelial", `1` = "Endothelial", `2` = "Multipotent", `3` = "Preosteoblast", `4` = "Nonspecific", `5` = "SmoothMuscle", `6` = "Osteoblast", `7` = "Nonspecific", `8` = "RedBloodCell", `9` = "Endothelial", `10` = "RedBloodCell"))

data.velo$CellType <- Idents(data.velo)
DimPlot(data.velo, label = TRUE)
DimPlot(data.velo, split.by = "condition", label = TRUE)
#
split<- SplitObject(data.velo, split.by = "condition")

control<- split$Control
n3icd<- split$N3ICD

control$CellType<- Idents(control)
n3icd$CellType<- Idents(n3icd)

#
library(Matrix)

control$barcode <- colnames(control)
control$UMAP_1 <- control@reductions$UMAP@cell.embeddings[,1]
control$UMAP_2 <- control@reductions$UMAP@cell.embeddings[,2]
write.csv(control@meta.data, file='velocity/controlmetadata.csv', quote=F, row.names=F)

control<- JoinLayers(control)
counts_matrixcontrol <- GetAssayData(control, assay = 'RNA', layer = 'counts')
writeMM(counts_matrixcontrol, file=paste0('velocity/controlcounts.mtx'))

write.csv(control@reductions$pca@cell.embeddings, file='velocity/controlpca.csv', quote=F, row.names=F)

write.table(
  data.frame('gene'=rownames(counts_matrixcontrol)),file='velocity/controlgene_names.csv', quote=F,row.names=F,col.names=F)

#
n3icd$barcode <- colnames(n3icd)
n3icd$UMAP_1 <- n3icd@reductions$UMAP@cell.embeddings[,1]
n3icd$UMAP_2 <- n3icd@reductions$UMAP@cell.embeddings[,2]
write.csv(n3icd@meta.data, file='velocity/n3icdmetadata.csv', quote=F, row.names=F)

n3icd<- JoinLayers(n3icd)
counts_matrixn3icd <- GetAssayData(n3icd, assay = 'RNA', layer = 'counts')
writeMM(counts_matrixn3icd, file=paste0('velocity/n3icdcounts.mtx'))

write.csv(n3icd@reductions$pca@cell.embeddings, file='velocity/n3icdpca.csv', quote=F, row.names=F)

write.table(
  data.frame('gene'=rownames(counts_matrixn3icd)),file='velocity/n3icdgene_names.csv', quote=F,row.names=F,col.names=F)
#
rm(control, n3icd, counts_matrixcontrol, counts_matrixn3icd, split, data.filt.integrated)
#
save.image("~/Documents/RStudio/scRNA/2025_02_RosaNotch3LepR 5mo Males Whole Bone (BioRad)/Introns/INTdatavelo.RData")
#
#####
