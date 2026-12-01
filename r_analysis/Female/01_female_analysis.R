##### Packages #####
library(Seurat)
library(hdf5r)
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
wt<- Read10X_h5("Cellranger_out/WT_filtered_feature_bc_matrix.h5")
het<- Read10X_h5("Cellranger_out/Het_filtered_feature_bc_matrix.h5")

sdata.wt<- CreateSeuratObject(wt)
sdata.het<- CreateSeuratObject(het)

alldata<- merge(sdata.wt, c(sdata.het), add.cell.ids = c("WildType", "Het"))

rm(wt, het, sdata.wt, sdata.het)

save.image("~/Documents/RStudio/scRNA/RosaNotch LepR Whole Bone/MergedH5Data.RData")

alldata$mitoPercent<- PercentageFeatureSet(alldata, pattern = '^mt-')
data.filt<- subset(alldata, subset = nCount_RNA > 250 & 
                     nFeature_RNA < 10000 & 
                     mitoPercent < 10)
data.filt
# An object of class Seurat 
# 32285 features across 3895 samples within 1 assay 
# Active assay: RNA (32285 features, 0 variable features)
# 2 layers present: counts.1, counts.2

rm(alldata)

# QC Metrics
VlnPlot(data.filt, features = c("nFeature_RNA", "nCount_RNA", "mitoPercent"), pt.size = 0.25, ncol = 3)
FeatureScatter(data.filt, feature1 = "nCount_RNA", feature2 = "mitoPercent")
FeatureScatter(data.filt, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")

dim(data.filt)
# 32285 3895
ncol(data.filt)
# 3895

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

VizDimLoadings(data.filt, dims = 1:2, reduction = "pca")
VizDimLoadings(data.filt, dims = 3:4, reduction = "pca")
VizDimLoadings(data.filt, dims = 5, reduction = "pca")

ElbowPlot(data.filt)

data.filt = RunUMAP(data.filt, dims = 1:11, verbose = T)

data.filt<- JoinLayers(data.filt)

rm(vfplot, top10vf)

##### DF #####
sweep.res<- paramSweep(data.filt, PCs = 1:8, sct = TRUE)
sweep.stats<- summarizeSweep(sweep.res, GT = FALSE)
bcmvn<- find.pK(sweep.stats)
ggplot(bcmvn, aes(pK, BCmetric, group = 1)) +
  geom_point() +
  geom_line()
pK<- bcmvn%>%
  filter(BCmetric == max(BCmetric)) %>%
  select(pK)
pK<- as.numeric(as.character(pK[[1]]))
nExp<- round(ncol(data.filt) * 0.029) 
# based on amount of cells loaded ~6000
data.filt<- doubletFinder(data.filt, pN = 0.25, pK = pK, nExp = nExp, PCs = 1:8)
table(data.filt@meta.data$DF.classifications_0.25_0.005_113)
# Doublet Singlet 
# 113    3782 
DF.name = colnames(data.filt@meta.data)[grepl("DF.classifications_0.25_0.005_113", colnames(data.filt@meta.data))]
cowplot::plot_grid(ncol = 2, DimPlot(data.filt, group.by = "condition") + NoAxes(), DimPlot(data.filt, group.by = DF.name) + NoAxes())
VlnPlot(data.filt, features = "nFeature_RNA", group.by = DF.name, pt.size = 0.1)
data.filt = data.filt[, data.filt@meta.data[, DF.name] == "Singlet"]
dim(data.filt)
# 32285  3782

rm(sweep.res, sweep.stats, nExp, pK, bcmvn, DF.name)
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
# Number of nodes: 3782
# Number of edges: 120223
# Maximum modularity in 10 random starts: 0.9105
# Number of communities: 19
DimPlot(data.filt.integrated, group.by = c("condition", "seurat_clusters"))
DimPlot(data.filt.integrated, label = TRUE)
DimPlot(data.filt.integrated, split.by = "condition", label = TRUE)

rm(data.filt, data.filt.split, anchors, vfplot)

##### TOP 50 GENES FOR EACH CLUSTER #####
data.filt.integrated<- JoinLayers(data.filt.integrated, assay = 'RNA')

markers<-FindAllMarkers(data.filt.integrated, only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.25, return.thresh = 0.01, assay = "RNA")
top_markers50<-lapply(unique(markers$cluster), function(x) {
  markers_sub50<-markers[markers$cluster == x,] 
  markers_sub50<-markers_sub50[order(-markers_sub50$avg_log2FC),]
  markers_sub50[1:min(nrow(markers_sub50), 50), "gene"]})
names(top_markers50)<-paste0("Cluster", unique(markers$cluster))
print(top_markers50)

top50<- as_data_frame(top_markers50)
write_csv(top50, file = "top50.csv")
rm(top_markers50, top50, markers)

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

DimPlot(data.filt.integrated, split.by = "condition", label = TRUE)

##### Trajectory #####
cds<- as.cell_data_set(data.filt.integrated)
cds<- cluster_cells(cds, cluster_method = 'louvain')
cds<- learn_graph(cds)
plot_cells(cds, 
           color_cells_by = "ident", 
           label_groups_by_cluster = FALSE,
           label_cell_groups = TRUE,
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

##### Dot Plot#####

DefaultAssay(data.filt.integrated)<- "RNA"

markers.to.plot.typing<- c("Cxcl12", "Pdgfra", "Prrx1", "Lepr", "Sp7", "Runx2", "Bglap", "Spp1", "Alpl", "Col1a1", "Col1a2", "Dmp1", "Sost", "Reln", "Fgf23", "Pdpn", "Mepe", "Phex", "Gdf5", "Sox2", "Sox9", "Sox10", "Acan", "Prg4", "Col2a1", "Nfatc1", "Dcstamp", "Ocstamp", "Atp6v0d2", "Cited2", "Bcl6", "Mafb", "Prdm1", "Oscar", "Calcr", "Acp5", "Ctsk", "Itgav", "Mmp9", "Ninj1", "Tnfrsf11b", "Tnfsf11", "Lyz2", "Cx3cr1", "Csf1r", "Tnfrsf11a", "Irf8", "Cd19", "Cd22", "Cd72", "Cebpa", "Cebpb", "Cebpd", "Pparg", "Adipoq", "Fabp4", "Fabp5", "Eng", "Cdh5", "Tek", "Tagln", "Myh11", "Itga8", "Itgam", "Cd44", "Myod1", "Ngp", "Thy1", "Hba-a1", "Notch1", "Notch2", "Notch3", "Notch4", "Hes1", "Hey1", "Hey2", "Heyl", "Jag1", "Jag2", "Dll1", "Dll3", "Dll4")

DotPlot(data.filt.integrated, features = c(markers.to.plot.typing), 
        cols = c("blue", "red"), 
        dot.scale = 10,
        scale = FALSE,
        group.by = "condition") + RotatedAxis()



markers.to.plot.fab<- c("Fabp4", "Fabp5")
DotPlot(data.filt.integrated, features = c(markers.to.plot.fab), 
        cols = c("blue", "red"),
        dot.scale = 10,
        scale = FALSE,
        group.by = "condition" ) + RotatedAxis()

##### Trajectory & Pseudotime #####
data.filt.integrated<- JoinLayers(data.filt.integrated, assay = "RNA")
splitdata<- SplitObject(data.filt.integrated, split.by = "condition")

wt<- splitdata$WildType
het<- splitdata$Het
wt<- JoinLayers(wt, assay = 'RNA')
het<- JoinLayers(het, assay = 'RNA')
wt$CellType <- Idents(wt)
het$CellType <- Idents(het)
DefaultAssay(wt)<- "RNA"
DefaultAssay(het)<- "RNA"

cds<- as.cell_data_set(het)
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

##### IPA #####

WTendo<- FindMarkers(wt, ident.1 = c("0", "1", "2", "17"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
WTendo<- rownames_to_column(WTendo)
write_csv(WTendo, "./WTendo.csv")

Hetendo<- FindMarkers(het, ident.1 = c("0", "1", "2", "17"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
Hetendo<- rownames_to_column(Hetendo)
write_csv(Hetendo, "./Hetendo.csv")


WTblast<- FindMarkers(wt, ident.1 = c("13"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
WTblast<- rownames_to_column(WTblast)
write_csv(WTblast, "./WTblast.csv")

Hetblast<- FindMarkers(het, ident.1 = c("13"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
Hetblast<- rownames_to_column(Hetblast)
write_csv(Hetblast, "./Hetblast.csv")


WTlepr<- FindMarkers(wt, ident.1 = c("16"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
WTlepr<- rownames_to_column(WTlepr)
write_csv(WTlepr, "./WTlepr.csv")

Hetlepr<- FindMarkers(het, ident.1 = c("16"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
Hetlepr<- rownames_to_column(Hetlepr)
write_csv(Hetlepr, "./Hetlepr.csv")



##### Elimintating Clusters #####
data.filt.fewer<- RenameIdents(data.filt.integrated, c(`0` = "0_1_2_17", `1` = "0_1_2_17", `2` = "0_1_2_17", `3` = "3_4_11", `4` = "3_4_11", `5` = "5_8", `6` = "6", `7` = "7_15", `8` = "5_8", `9` = "9", `10` = "10", `11` = "3_4_11", `12` = "12", `13` = "13", `14` = "14", `15` = "7_15", `16` = "16",`17` = "0_1_2_17", `18` = "18"))

DimPlot(data.filt.fewer, label = TRUE)

cds<- as.cell_data_set(data.filt.fewer)
cds<- cluster_cells(cds, cluster_method = 'louvain')
cds<- learn_graph(cds)
plot_cells(cds, 
           color_cells_by = "ident", 
           label_groups_by_cluster = FALSE,
           label_cell_groups = TRUE,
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

barchart_10<-table(Idents(data.filt.fewer), data.filt.fewer$condition)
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


markers.to.plot.email<- c("Lepr", "Adipoq","Adam10", "Tspan1", "Tspan2", "Tspan3", "Tspan4", "Tspan5", "Tspan6", "Tspan7", "Tspan8", "Tspan9", "Tspan10", "Tspan11","Tspan12", "Tspan13", "Tspan14", "Tspan15", "Tspan17", "Tspan18", "Upk1b", "Upk1a", "Prph2", "Rom1", "Cd151", "Cd53", "Cd37", "Cd82", "Cd81", "Cd9", "Cd63", "Tspan31", "Tspan32", "Tspan33", "Sost", "Dkk1")

DotPlot(data.filt.integrated, features = c(markers.to.plot.email), 
        cols = c("blue", "red"),
        dot.scale = 10,
        scale = FALSE,
        group.by = "seurat_clusters") + RotatedAxis()

markers.to.plot.today<- c("Sost", "Dkk1")

DotPlot(data.filt.integrated, features = c(markers.to.plot.today), 
        cols = c("blue", "red"),
        dot.scale = 10,
        scale = FALSE,
        group.by = "seurat_clusters") + RotatedAxis()


markers.to.plot.cdh5<- c("Cdh5")
markers.to.plot.tie2<- c("Tek")
markers.to.plot.eng<- c("Eng")
markers.to.plot.notch4<- c("Notch4")
markers.to.plot.cd44<- c("Cd44")
markers.to.plot.tagln<- c("Tagln")
markers.to.plot.myh11<- c("Myh11")
markers.to.plot.vegfr2<- c("Kdr")
markers.to.plot.pdgfb<- c("Pdgfb")
markers.to.plot.sox17<- c("Sox17")
markers.to.plot.bmx<- c("Bmx")
markers.to.plot.acta2<- c("Acta2")
markers.to.plot.itga8<- c("Itga8")
markers.to.plot.srf<- c("Srf")
markers.to.plot.cnn1<- c("Cnn1")
markers.to.plot.jph2<- c("Jph2")


DotPlot(data.filt.integrated, features = c(markers.to.plot.cdh5,
                                           markers.to.plot.tie2,
                                           markers.to.plot.eng, 
                                           markers.to.plot.vegfr2,
                                           markers.to.plot.pdgfb,
                                           markers.to.plot.notch4,
                                           markers.to.plot.sox17,
                                           markers.to.plot.bmx,
                                           markers.to.plot.tagln,
                                           markers.to.plot.myh11,
                                           markers.to.plot.acta2,
                                           markers.to.plot.itga8,
                                           markers.to.plot.srf,
                                           markers.to.plot.cnn1,
                                           markers.to.plot.jph2
), 
cols = c("blue", "red"),
dot.scale = 10,
scale = FALSE,
group.by = "condition") + RotatedAxis()


DefaultAssay(data.filt.fewer)<- "RNA"
markers.to.plot.fab<- c("Fabp4", "Fabp5", "Saa3")


DotPlot(data.filt.fewer, features = c(markers.to.plot.fab), 
        cols = c("blue", "red"),
        dot.scale = 10,
        scale = TRUE,
        group.by = "condition") + RotatedAxis()


DefaultAssay(data.filt.fewer)<- "RNA"
markers.to.plot.fab<- c("Fabp4", "Fabp5")


DotPlot(data.filt.fewer, features = c(markers.to.plot.fab), 
        cols = c("blue", "red"),
        dot.scale = 10,
        scale = TRUE,
        group.by = "seurat_clusters") + RotatedAxis()


markers.to.plot.pparpath<- c("Cd36", "Fabp3", "Fabp4", "Fabp5", "Sorbs1", "Adipoq", "Lpl", "Acsl1", "Acsl3", "Acsl4", "Acsl5", "Acaa1a", "Scp2", "Acox1", "Acox3")


plot<-FeaturePlot(data.filt.fewer, features = "Fabp4")
HoverLocator(plot = plot, information = FetchData(data.filt.fewer, vars = c("ident", "PC_1", "nFeature_RNA")))

FeaturePlot(data.filt.fewer, features = "Fabp4", split.by = "condition") + RotatedAxis()

FeaturePlot(data.filt.fewer, features = c("Fabp4", "Fabp5"), blend = TRUE)

DotPlot(data.filt.fewer, features = c(markers.to.plot.pparpath), 
        cols = c("blue", "red"),
        dot.scale = 10,
        scale = FALSE,
        group.by = "seurat_clusters") + RotatedAxis()
#####
splitdata<- SplitObject(data.filt.fewer, split.by = "condition")

wt<- splitdata$WildType
het<- splitdata$Het

wt<- JoinLayers(wt, assay = 'RNA')
het<- JoinLayers(het, assay = 'RNA')

DefaultAssay(wt)<- "RNA"
DefaultAssay(het)<- "RNA"

##### IPA Sheets #####
Endothelial<- FindMarkers(data.filt.fewer, ident.1 = c("0_1_2_17"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
Endothelial<- rownames_to_column(Endothelial)
write_csv(Endothelial, "./Endothelial.csv")

Unknown1<- FindMarkers(data.filt.fewer, ident.1 = c("3_4_11"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
Unknown1<- rownames_to_column(Unknown1)
write_csv(Unknown1, "./Unknown1.csv")

Unknown2<- FindMarkers(data.filt.fewer, ident.1 = c("5_8"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
Unknown2<- rownames_to_column(Unknown2)
write_csv(Unknown2, "./Unknown2.csv")

Myeloid<- FindMarkers(data.filt.fewer, ident.1 = c("6"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
Myeloid<- rownames_to_column(Myeloid)
write_csv(Myeloid, "./Myeloid.csv")

SmoothMuscle<- FindMarkers(data.filt.fewer, ident.1 = c("7_15"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
SmoothMuscle<- rownames_to_column(SmoothMuscle)
write_csv(SmoothMuscle, "./SmoothMuscle.csv")

OsteoclastPrecursor<- FindMarkers(data.filt.fewer, ident.1 = c("9"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
OsteoclastPrecursor<- rownames_to_column(OsteoclastPrecursor)
write_csv(OsteoclastPrecursor, "./OsteoclastPrecursor.csv")

Sox2_10_Undiff<- FindMarkers(data.filt.fewer, ident.1 = c("10"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
Sox2_10_Undiff<- rownames_to_column(Sox2_10_Undiff)
write_csv(Sox2_10_Undiff, "./Sox2_10_Undiff.csv")

PdgfraPOS<- FindMarkers(data.filt.fewer, ident.1 = c("12"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
PdgfraPOS<- rownames_to_column(PdgfraPOS)
write_csv(PdgfraPOS, "./PdgfraPOS.csv")

OsteoblastChondrocyte<- FindMarkers(data.filt.fewer, ident.1 = c("13"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
OsteoblastChondrocyte<- rownames_to_column(OsteoblastChondrocyte)
write_csv(OsteoblastChondrocyte, "./OsteoblastChondrocyte.csv")

OsteoclastProgenitor<- FindMarkers(data.filt.fewer, ident.1 = c("14"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
OsteoclastProgenitor<- rownames_to_column(OsteoclastProgenitor)
write_csv(OsteoclastProgenitor, "./OsteoclastProgenitor.csv")

LepR_Cxcl12<- FindMarkers(data.filt.fewer, ident.1 = c("16"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
LepR_Cxcl12<- rownames_to_column(LepR_Cxcl12)
write_csv(LepR_Cxcl12, "./LepR_Cxcl12.csv")


Unknown3<- FindMarkers(data.filt.fewer, ident.1 = c("18"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
Unknown3<- rownames_to_column(Unknown3)
write_csv(Unknown3, "./Unknown3.csv")

##### WT #####
WTEndothelial<- FindMarkers(wt, ident.1 = c("0_1_2_17"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
WTEndothelial<- rownames_to_column(WTEndothelial)
write_csv(WTEndothelial, "./WTEndothelial.csv")

WTUnknown1<- FindMarkers(wt, ident.1 = c("3_4_11"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
WTUnknown1<- rownames_to_column(WTUnknown1)
write_csv(WTUnknown1, "./WTUnknown1.csv")

WTUnknown2<- FindMarkers(wt, ident.1 = c("5_8"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
WTUnknown2<- rownames_to_column(WTUnknown2)
write_csv(WTUnknown2, "./WTUnknown2.csv")

WTMyeloid<- FindMarkers(wt, ident.1 = c("6"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
WTMyeloid<- rownames_to_column(WTMyeloid)
write_csv(WTMyeloid, "./WTMyeloid.csv")

WTSmoothMuscle<- FindMarkers(wt, ident.1 = c("7_15"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
WTSmoothMuscle<- rownames_to_column(WTSmoothMuscle)
write_csv(WTSmoothMuscle, "./WTSmoothMuscle.csv")

WTOsteoclastPrecursor<- FindMarkers(wt, ident.1 = c("9"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
WTOsteoclastPrecursor<- rownames_to_column(WTOsteoclastPrecursor)
write_csv(WTOsteoclastPrecursor, "./WTOsteoclastPrecursor.csv")

WTSox2_10_Undiff<- FindMarkers(wt, ident.1 = c("10"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
WTSox2_10_Undiff<- rownames_to_column(WTSox2_10_Undiff)
write_csv(WTSox2_10_Undiff, "./WTSox2_10_Undiff.csv")

WTPdgfraPOS<- FindMarkers(wt, ident.1 = c("12"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
WTPdgfraPOS<- rownames_to_column(WTPdgfraPOS)
write_csv(WTPdgfraPOS, "./WTPdgfraPOS.csv")

WTOsteoblastChondrocyte<- FindMarkers(wt, ident.1 = c("13"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
WTOsteoblastChondrocyte<- rownames_to_column(WTOsteoblastChondrocyte)
write_csv(WTOsteoblastChondrocyte, "./WTOsteoblastChondrocyte.csv")

WTOsteoclastProgenitor<- FindMarkers(wt, ident.1 = c("14"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
WTOsteoclastProgenitor<- rownames_to_column(WTOsteoclastProgenitor)
write_csv(WTOsteoclastProgenitor, "./WTOsteoclastProgenitor.csv")

WTLepR_Cxcl12<- FindMarkers(wt, ident.1 = c("16"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
WTLepR_Cxcl12<- rownames_to_column(WTLepR_Cxcl12)
write_csv(WTLepR_Cxcl12, "./WTLepR_Cxcl12.csv")

WTUnknown3<- FindMarkers(wt, ident.1 = c("18"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
WTUnknown3<- rownames_to_column(WTUnknown3)
write_csv(WTUnknown3, "./WTUnknown3.csv")



##### HET #####
HETEndothelial<- FindMarkers(het, ident.1 = c("0_1_2_17"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
HETEndothelial<- rownames_to_column(HETEndothelial)
write_csv(HETEndothelial, "./HETEndothelial.csv")

HETUnknown1<- FindMarkers(het, ident.1 = c("3_4_11"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
HETUnknown1<- rownames_to_column(HETUnknown1)
write_csv(HETUnknown1, "./HETUnknown1.csv")

HETUnknown2<- FindMarkers(het, ident.1 = c("5_8"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
HETUnknown2<- rownames_to_column(HETUnknown2)
write_csv(HETUnknown2, "./HETUnknown2.csv")

HETMyeloid<- FindMarkers(het, ident.1 = c("6"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
HETMyeloid<- rownames_to_column(HETMyeloid)
write_csv(HETMyeloid, "./HETMyeloid.csv")

HETSmoothMuscle<- FindMarkers(het, ident.1 = c("7_15"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
HETSmoothMuscle<- rownames_to_column(HETSmoothMuscle)
write_csv(HETSmoothMuscle, "./HETSmoothMuscle.csv")

HETOsteoclastPrecursor<- FindMarkers(het, ident.1 = c("9"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
HETOsteoclastPrecursor<- rownames_to_column(HETOsteoclastPrecursor)
write_csv(HETOsteoclastPrecursor, "./HETOsteoclastPrecursor.csv")

HETSox2_10_Undiff<- FindMarkers(het, ident.1 = c("10"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
HETSox2_10_Undiff<- rownames_to_column(HETSox2_10_Undiff)
write_csv(HETSox2_10_Undiff, "./HETSox2_10_Undiff.csv")

HETPdgfraPOS<- FindMarkers(het, ident.1 = c("12"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
HETPdgfraPOS<- rownames_to_column(HETPdgfraPOS)
write_csv(HETPdgfraPOS, "./HETPdgfraPOS.csv")

HETOsteoblastChondrocyte<- FindMarkers(het, ident.1 = c("13"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
HETOsteoblastChondrocyte<- rownames_to_column(HETOsteoblastChondrocyte)
write_csv(HETOsteoblastChondrocyte, "./HETOsteoblastChondrocyte.csv")

HETOsteoclastProgenitor<- FindMarkers(het, ident.1 = c("14"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
HETOsteoclastProgenitor<- rownames_to_column(HETOsteoclastProgenitor)
write_csv(HETOsteoclastProgenitor, "./HETOsteoclastProgenitor.csv")

HETLepR_Cxcl12<- FindMarkers(het, ident.1 = c("16"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
HETLepR_Cxcl12<- rownames_to_column(HETLepR_Cxcl12)
write_csv(HETLepR_Cxcl12, "./HETLepR_Cxcl12.csv")

HETUnknown3<- FindMarkers(het, ident.1 = c("18"), only.pos = TRUE, min.pct = 0.1, return.thresh = 0.01, assay = "RNA")
HETUnknown3<- rownames_to_column(HETUnknown3)
write_csv(HETUnknown3, "./HETUnknown3.csv")
#####
barchart_10<-table(Idents(data.filt.fewer), data.filt.fewer$condition)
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


cds<- as.cell_data_set(data.filt.fewer)
cds<- cluster_cells(cds, cluster_method = 'louvain')
cds<- learn_graph(cds)
plot_cells(cds, 
           color_cells_by = "ident", 
           label_groups_by_cluster = FALSE,
           label_cell_groups = TRUE,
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



