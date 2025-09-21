
##Mann-Whitney U test
# install.packages("ggcorrplot")
# BiocManager::install("ComplexHeatmap")
library(gmodels)
library("data.table")
library("dplyr")
library(ggplot2)
library(ggpubr)
library(effectsize)
library("ComplexHeatmap")

# Mann-Whitney U test based on RPKM values ------------------------------------
riskgene<-read.table("riskgenes.CSV",header=TRUE,sep=",",row.names=1)
str(riskgene)
braingene<-read.table("expression_matrix-ave.CSV",header=TRUE,sep=",",row.names=1)
str(braingene)
dim(braingene)
gene <- rownames(braingene)
length(gene)
P_values <- data.frame()
W<-data.frame()
r_rank_biserial<-data.frame()
for (i in 1:length(riskgene))
{
  interesting_genes <- c(riskgene[, i])
  interesting_genes <- interesting_genes[interesting_genes[] != ""]
  selected_genes <- braingene[interesting_genes,]
  dim(selected_genes)
  selected_genes <- na.omit(selected_genes)
  dim(selected_genes)
  remaining_genes <-
    braingene[!rownames(braingene) %in% interesting_genes,]
  dim(remaining_genes)
  remaining_genes
  for (j in 1:524) {
    mwu_test_result <-
      wilcox.test(selected_genes[, j],
                  remaining_genes[, j],
                  alternative = "greater",
                  verbose = FALSE)
    EFS_result <-
      cliffs_delta(
        selected_genes[, j],
        remaining_genes[, j],
        mu = 0,
        alternative = "greater",
        verbose = F
      )
    P_values[j, i] <- mwu_test_result$p.value
    r_rank_biserial[j, i] <- EFS_result$r_rank_biserial
  }
}
rownames(P_values)<-c(colnames(braingene))
rownames(P_values)
colnames(P_values)<-c(colnames(riskgene))
colnames(P_values)
rownames(r_rank_biserial)<-c(colnames(braingene))
colnames(r_rank_biserial)<-c(colnames(riskgene))
write.csv(P_values,  file="P_Value.CSV", quote = F,row.names = T)
write.csv(r_rank_biserial,file="r_rank_biserial.CSV",
          quote=F,row.names = T)

##complexheatmap of risk gene enrichment patterns
brain<-read.table("brian regions.CSV",header=TRUE,sep=",")
head(brain)
brain_order<-brain[order(brain$column_num),]
head(brain_order)
data1<-read.table("r_rank_biserial.CSV",header=TRUE,sep=",",row.names=1)
data1<-data1[brain_order$sample,]
head(data1)
data2<- t(data1)
dim(data2)
data2 <- as.matrix(data2) 
str(data2)
row_anno <-read.table("disease_Annotation_peak age onset.CSV",header=TRUE,sep=",",row.names=1,encoding = "UTF-8")
dim(row_anno)
str(row_anno)
row_anno$peak_age_onset<-factor(row_anno$peak_age_onset,
                                levels = c("Y4.5","Y5.5","Y8","Y9.5","Y15.5","Y19.5","Y12.8_Y24.9","Y20.5","Childhood_Y60","Y85","Y87"))
col_anno <-read.table("brain_region_Annotation.CSV",header=TRUE,sep=",",row.names=1)
str(col_anno)
col_anno<-col_anno[,-c(2:3)]
col_anno<-col_anno[brain_order$sample,]
head(col_anno)
col_anno$structure<-factor(col_anno$structure,
                           levels = c("frontal_cortex","parietal_cortex","temporal_cortex","occipital_cortex","ganglionic_eminence","striatum","thalamus","limbic_system","brain_stem","cerebellum"))
col_anno$dev_stage<-factor(col_anno$dev_stage,
                           levels = c("Early_prenatal","Early_mid_prenatal","Late_mid_prenatal","Late_prenatal","Early_infancy","Late_infancy","Early_childhood","Late_childhood","Adolescence","Young_adulthood","Middle_adulthood" ))

ann_colors = list(peak_age_onset = c(Y4.5 = "#CCFFCC",Y5.5="#CCFF00", Y8="#00CC99", Y9.5="#00CC00",  Y15.5="#FF99FF", Y19.5="#FF33FF",
                                     Y12.8_Y24.9="#00FFFF" , Y20.5="#33CCCC",  Childhood_Y60="#3366CC", Y85="#333399", Y87="#111111"),
                  dev_stage=c(Early_prenatal="#000000",Early_mid_prenatal="#333333",Late_mid_prenatal="#666666",Late_prenatal="#888888",Early_infancy="#DDDDDD", Late_infancy="#EEEEEE", Early_childhood="#00FFCC",Late_childhood="#00CC99",Adolescence="#FFCCFF",Young_adulthood="#33CCCC",Middle_adulthood="#333399"),
                  structure= c(frontal_cortex="#FFFF00",parietal_cortex="pink",temporal_cortex="#CCFF00",occipital_cortex="orange" , limbic_system = "#CC0000", striatum = "#00CC66", thalamus = "#00FF00",brain_stem="#CC00FF",  ganglionic_eminence="blue", cerebellum = "#330066")
)
pdf(file = "complexheatmap-r_rank_biserial.pdf", width = 12, height = 8)

pheatmap(data2, scale = "row",show_rownames = T,
         clustering_method="ward.D2",
         show_colnames = F,
         cluster_cols=F,cluster_rows=F,drop_levels=T,
         col = colorRampPalette(c("blue","white","red"))(100),
         annotation_col = col_anno, 
         annotation_row = row_anno,
         annotation_colors = ann_colors,
         heatmap_legend_param = list(title = "normalized r") ,
         annotation_names_row = T,
         annotation_names_col = T ,
         column_title = NULL
)
dev.off()

# ##t_SNE analysis -----------------------------------------------------------------
install.packages("Rtsne")
library(ggplot2)
library(Rtsne)

data1<-read.table("r_rank_biserial.CSV",header=TRUE,sep=",",row.names=1)
head(data1)
data2<- scale(data1)
data2<- t(data2)
str(data2)
pca_result <- prcomp(data2)
summary(pca_result)
plot(pca_result, type = "barplot")
pca_result$x
set.seed(2) 
tsne_result <- Rtsne(pca_result$x, perplexity =9, max_iter = 1000)
tsne_df <- as.data.frame(tsne_result$Y)
colnames(tsne_df) <- c("t_SNE1", "t_SNE2")
rownames(tsne_df) <- rownames(pca_result$x)
head(tsne_df)
disord<-read.table("disease_Annotation_Didsorder.CSV",header=TRUE,sep=",",row.names=1)
tsne_df<- cbind(disord, tsne_df)
tsne_df
tsne_df$disorder <- factor(tsne_df$disorder, levels = c("IQ","ASD","TS","Neuroticism","ADHD","OCD","ANO","PanicDisorder","BIP","MDD","SZes","SZgw","Epilepsy","AD","PD"))

# creat a t-SNE plot
tsne_plot <- ggplot(tsne_df, aes(x = t_SNE1, y = t_SNE2, color =disorder)) +
  geom_point() 
tsne_plot + geom_text(aes(label = rownames(tsne_df)), hjust = 0.34, vjust = -1.2, size=3)+
  scale_color_manual(values = c("IQ"="darkgrey", "ASD"="red","TS" ="firebrick", "Neuroticism"="darkgreen", "ADHD"="#FFFF00",  "OCD" ="#0099FF", "ANO" = "#00CC00","PanicDisorder" ="#FF99FF", "BIP"="#FF33FF","MDD"= "orange", "SZes"="#33CCCC", "SZgw"="blue", 
                                "Epilepsy"= "#3366CC", "AD"="purple", "PD"="#111111"))+
    coord_cartesian(xlim = c(-35, 45), ylim = c(-35,40))



# WGCNA  -----------------------------------------------------------------
# BiocManager::install("WGCNA")
# BiocManager::install("preprocessCore")
library("WGCNA")
library("glue")
## export dir
outdir <- "C:/WGCNA"
dir.create(file.path(outdir), showWarnings = FALSE)

data1<-read.table("expression matrix_RPKM.CSV",header=TRUE,sep=",",row.names=1)
dim(data1)
row_sums <- rowSums(data1)
sort(row_sums)[1:10]
# delete very low expression genes
row_sums
data2 <- data1[row_sums >10, ]
dim(data2)
data2<-t(data2)
head(data2)
## Plot a sample dendrogram
setwd("C:/WGCNA")
sampleTree <- hclust(dist(data2), method = "average")
pdf(file = "Sample_dendrogram_rm_outlier.pdf", width = 12, height = 9)
par(cex = 0.6)
par(mar = c(2,5,5,1))
plot(sampleTree, main = "Sample clustering to detect outliers", 
     sub="", xlab="", cex.lab = 1.5, cex.axis = 1.5, cex.main = 2)
abline(h = 100000, col = "red")
dev.off()
## clust 1 contains the samples we want to keep
clust <- cutreeStatic(sampleTree, cutHeight = 100000, minSize = 5)
clust
keepSamples <- (clust != 0)
notkeepSamples <- clust[clust == 0]
length(notkeepSamples)
datExpr <-  data2[keepSamples, ]
str(datExpr)
keepSamples
write.csv(datExpr, file = "datExpr.csv")

## Determination of the soft-thresholding power====================================================================================
powers <- c(1:20)  # often 20 in practice 
sft <- pickSoftThreshold(datExpr, powerVector = powers, RsquaredCut = 0.85)
sft 
pdf("Soft_Threshold.pdf")
par(mfrow = c(1, 2))
plot(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2], 
     xlab = "Soft Threshold (power)", ylab = "SFT, signed R^2", 
     type = "n", main = paste("Scale independence"))
text(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2], 
     labels = powers, col = "red")
abline(h = 0.85, col = "red")   ## 阈值线
plot(sft$fitIndices[, 1], sft$fitIndices[, 5], type = "n",
     xlab = "Soft Threshold (power)", ylab = "Mean Connectivity", 
     main = paste("Mean connectivity"))
text(sft$fitIndices[, 1], sft$fitIndices[, 5], 
     labels = powers, col = "red")
dev.off()

## Obtain an appropriate soft-threshold
power <- sft$powerEstimate 
if (is.na(power))
{  
  nSamples <- ncol(datExpr)
  power <- ifelse(nSamples < 20, 9, ifelse(nSamples < 30, 8, ifelse(nSamples < 40, 7, 6)))
}
power

#Module identification====================================================================================
module_detect_dir <- "C:/WGCNA"
dir.create(file.path(module_detect_dir), showWarnings = FALSE)
enableWGCNAThreads(nThreads = 2)
str(datExpr)
nGenes <- ncol(datExpr)
block_thred <- 40000
if(nGenes <= block_thred){
  net <- blockwiseModules(datExpr, corType = "pearson", maxBlockSize = 1.1 * nGenes, 
                          networkType = "unsigned", power = power, minModuleSize = 40, 
                          mergeCutHeight = 0.25, numericLabels = TRUE, saveTOMs = TRUE,
                          pamRespectsDendro = FALSE, saveTOMFileBase = glue("{module_detect_dir}/TOM"))
} else {
  net <- blockwiseModules(datExpr, corType = "pearson", maxBlockSize = block_thred, 
                          networkType = "unsigned", power = power, minModuleSize = 40, 
                          mergeCutHeight = 0.25, numericLabels = TRUE, saveTOMs = TRUE,
                          pamRespectsDendro = FALSE, saveTOMFileBase = glue("{module_detect_dir}/TOM"))
}

moduleLables <- net$colors
moduleColors <- labels2colors(moduleLables)
moduleLables
# #Extract the whole-genome module color table--------------------------------------
str(moduleLables)
head(moduleLables)
genome_module<-cbind(moduleLables,moduleColors)
genome_module<-as.data.frame(genome_module)
factor_modules<-factor(genome_module$moduleColors)
dummy_modules<-model.matrix(~factor(factor_modules)-1)
str(dummy_modules)
genome_module_dummy<-cbind(genome_module,dummy_modules)
colnames(genome_module_dummy) <- gsub("factor\\(factor_modules\\)", "", colnames(genome_module_dummy))
write.csv(genome_module_dummy, file = glue("{module_detect_dir}/genome_module_dummy.csv"),  row.names = TRUE)


## save the results
MEs <- net$MEs
geneTree <- net$dendrograms[[1]]
save(MEs, moduleLables, moduleColors, geneTree, net, 
     file = glue("{module_detect_dir}/networkConstruction_and_modules.RData"))

## Plot the clustering tree and co-expression modules
blocks <- length(unique(net$blocks))
if(blocks == 1){
  pdf(glue("{module_detect_dir}/Gene_Cluster_Dendrogram.pdf"))
  plotDendroAndColors(net$dendrogram[[1]], moduleColors[net$blockGenes[[1]]], 
                      groupLabels = "Module colors", dendroLabels = FALSE, 
                      hang = 0.03, addGuide = TRUE, guideHang = 0.05)
  dev.off()
} else {
  pdf(glue("{module_detect_dir}/Gene_Cluster_Dendrogram.pdf"))
  for (i in 1:blocks){
    plotDendroAndColors(net$dendrogram[[i]], moduleColors[net$blockGenes[[i]]], 
                        groupLabels = "Module colors", 
                        main = glue("Gene dendrogram and module colors in block {i}"),
                        dendroLabels = FALSE, 
                        hang = 0.03, addGuide = TRUE, guideHang = 0.05)
  }
  dev.off()
}


#  Co-expression network visualization
dissTOM <- 1 - TOMsimilarityFromExpr(datExpr, power = power)
set.seed(123)  
select <- sample(nGenes, size = as.numeric(400))
selectTOM <- dissTOM[select, select]
selectColors <- moduleColors[select]
selectTree <- hclust(as.dist(selectTOM), method = "average")
plotDiss = selectTOM^7
diag(plotDiss) = NA
pdf(glue("{outdir}/Network_heatmap_plot_selectGenes.pdf"))
TOMplot(plotDiss, selectTree, selectColors, main = "Network heatmap plot, selected genes", col = heat.colors(12))
dev.off()

# compute module eigengenes
MEs0 <- moduleEigengenes(datExpr, moduleColors)$eigengenes
MEs0
MEsCol <- orderMEs(MEs0)
str(MEsCol)
write.csv(MEsCol,file=glue("{module_detect_dir}/mescol.csv"),  row.names = T, quote = FALSE)
MEsCol <- read.csv(glue("{module_detect_dir}/mescol.csv"), sep=",", row.names = 1)
MEsCol 

#=## Phenotypic data association analysis - 21 Variables ====================================================================================
## Read phenotypic data 
data1 <- read.csv("brian regions-wgcna.csv", sep=",", row.names = 1)
allTraits<-data1[,1:3]
str(allTraits)
Sample <- rownames(datExpr)
str(Sample)
traitRows <- match(Sample, rownames(allTraits))
traitRows
datTraits <- data.frame(allTraits[traitRows, ])
table(rownames(datTraits) == rownames(datExpr))
dev_stage<-factor(datTraits$dev_stage)
coarse_structure<-factor(datTraits$coarse_structure)
dummy_dev<-model.matrix(~factor(dev_stage)-1)
dummy_structure<-model.matrix(~factor(coarse_structure)-1)
str(dummy_dev)
str(dummy_structure)

# #21 var regression analysis for 41 MEs  -----------------------------------------------------

library(dplyr)
str(MEsCol)
head(dummy_structure)
MEsColall<-cbind(MEsCol,dummy_structure,dummy_dev)
write.csv(MEsColall,file=glue("{module_detect_dir}/MEsColall-21Var.csv"),  row.names = T, quote = FALSE)
PValues<-data.frame(matrix(nrow = 21, ncol = length(MEsCol)))
BS<-data.frame(matrix(nrow = 21, ncol = length(MEsCol)))
str(BS)
colnames(MEsCol)
for (i in 1:length(MEsCol)) 
{
  formula <- as.formula(paste(colnames(MEsCol)[i], "~ dummy_structure+ dummy_dev"))
  model <- lm(formula, data = MEsColall)
  summary(model)
  # 进行其他处理，如汇总结果等
  PValue<-summary(model)$ coefficients[, "Pr(>|t|)"]
  B<-summary(model)$coefficients[,"Estimate"]
  PValues[,i]<-unname(PValue)
  BS[,i]<-unname(B)
}
str(PValues)
head(PValues)
colnames(PValues)<-colnames(MEsCol)
colnames(BS)<-colnames(MEsCol)
rownames(PValues)<-names(PValue)
rownames(BS)<-names(PValue)
names(PValue)
head(BS)
tBS<-t(BS)
tPValues<-t(PValues)
colnames(tPValues) <- gsub("dummy_devfactor\\(dev_stage\\)", "", colnames(tPValues))
colnames(tPValues) <- gsub("dummy_structurefactor\\(coarse_structure\\)", "", colnames(tPValues))
colnames(tBS) <- gsub("dummy_devfactor\\(dev_stage\\)", "", colnames(tBS))
colnames(tBS) <- gsub("dummy_structurefactor\\(coarse_structure\\)", "", colnames(tBS))

tBS2<-tBS[,c("(Intercept)","Frontal_cortex","Parietal_cortex","Temporal_cortex","Occipital_cortex","Striatum","Ganglionic_eminence","Amygdala",
             "Hippocampus","Brain_stem","Cerebellum","Early prenatal", "Early mid-prenatal", "Late mid-prenatal","Late prenatal","Early infancy","Late infancy","Early childhood","Late childhood","Adolescence","Middle adulthood")]
tPValues2<-tPValues[,c("(Intercept)","Frontal_cortex","Parietal_cortex","Temporal_cortex","Occipital_cortex","Striatum","Ganglionic_eminence","Amygdala",
                       "Hippocampus","Brain_stem","Cerebellum","Early prenatal", "Early mid-prenatal", "Late mid-prenatal","Late prenatal","Early infancy","Late infancy","Early childhood","Late childhood","Adolescence","Middle adulthood")]
colnames(tBS2)[1] <- "Tha @ Young Adult (Intercept)"
colnames(tPValues2)[1] <- "Tha @ Young Adult (Intercept)"
head(tPValues2)

## Select the modules with most significant spatiotemporal enrichment (at least one regression coefficient greater than 0.05).
threshold<-0.05
threshold
tBS2_sig <- tBS2[apply(tBS2, 1, max) > threshold, ]
str(tBS2_sig)
tPValues2_sig<-tPValues2[c(rownames(tBS2_sig)),]
str(tBS2_sig)
textMatrix <- paste(signif(tBS2_sig, 2), "\n(", signif(tPValues2_sig, 1), ")", sep = "")
dim(textMatrix) <- dim(tBS2_sig)

# Plot a heatmap for the 32 modules (MEs) with any B > 0.05.
png(glue("{outdir}/Module-trait_relationship_dev_str_covari-21var-B0.05.png"), width = 8, height =10, units = "in", res = 300,bg = "transparent")
par(mar = c(9, 9, 3, 3),cex.main = 2)
labeledHeatmap(Matrix = tBS2_sig, xLabels = colnames(tBS2_sig), yLabels = rownames(tBS2_sig),
               ySymbols = rownames(tBS2_sig), colorLabels = FALSE, colors = blueWhiteRed(50), 
               cex.lab=1.0, 
               textMatrix = textMatrix, setStdMargins = FALSE, cex.text = 0.4, zlim = c(-0.25, 0.25), 
               main = paste("Module-trait relationships"),
               verticalSeparator.x=11)
dev.off()
par(cex.main = 1)


# Chi-square test between module genes and the 15 merged risk gene sets -----------------------------------------
#Create a loop to batch integrate risk gene data into genome module data
library("data.table")
riskgene<-read.table("15 disorder_merged gene.CSV",header=TRUE,sep=",",row.names=1)
str(riskgene)
braingene<-fread("genome_module_dummy.CSV",header=TRUE,sep=",")
braingene<-braingene[,-c(2,3)]
colnames(braingene)[1]<-"gene"
colnames(braingene)[2:42]<-paste("ME",colnames(braingene)[2:42],sep="")
colnames(braingene)
str(braingene)
colname=c(colnames(riskgene))
str(riskgene)
dim(riskgene)
dim(braingene)
braingeneXrisk<-braingene

for(i in 1:15){
  v2<-colname[i]
  riskgenei<-data.table(c(riskgene[,i]),"1")
  names(riskgenei) <- c("gene", v2)
  str(riskgenei)
  braingeneXrisk<-dplyr::left_join(braingeneXrisk,riskgenei,by="gene")
}
braingeneXrisk[is.na(braingeneXrisk)]<-0
str(braingeneXrisk)
braingeneXrisk<-braingeneXrisk[!duplicated(braingeneXrisk,by="gene"),]
str(braingeneXrisk)

##Chi-square test
library(gmodels)
library("data.table")
library("dplyr")
str(braingeneXrisk)
colnames(braingeneXrisk)
setDT(braingeneXrisk, keep.rownames=FALSE, key=NULL, check.names=FALSE)
variables<-c(colnames(braingeneXrisk))
variables
ncol(braingene)
ncol(braingeneXrisk)
p_values<-data.frame()
OR<-data.frame()
Risk_Positive_prop<-data.frame()
imax<-ncol(braingene)
imax
jmax<-ncol(braingeneXrisk)-ncol(braingene)
jmax
c(imax+1:jmax)
variables[2:ncol(braingene)]
variables[ncol(braingene)+1:jmax]
braingeneXrisk[[1]]

for (i in 2:imax)
{for (j in c(imax+1:jmax))
{result<-CrossTable(braingeneXrisk[[i]], braingeneXrisk[[j]],expected = F, format = "SAS",fisher = T, prop.c = F,prop.t = F,prop.chisq = F)
p_values[i-1,j-ncol(braingene)]<-result$fisher.gt$p.value
OR[i-1,j-ncol(braingene)]<-result$fisher.gt$estimate[[1]]
Risk_Positive_prop[i-1,j-ncol(braingene)]<-result$prop.col[2,2]
}
}
rownames(p_values)<-c(variables[2:imax])
colnames(p_values)<-c(variables[imax+1:jmax])
rownames(OR)<-c(variables[2:imax])
colnames(OR)<-c(variables[imax+1:jmax])
rownames(Risk_Positive_prop)<-c(variables[2:imax])
colnames(Risk_Positive_prop)<-c(variables[imax+1:jmax])
rownames(Risk_Positive_prop)

write.csv(p_values,  file="P_Values-41ME.CSV", quote = F,row.names = T)
write.csv(OR,file="OR-41ME.CSV", quote=F,row.names = T)


##Conduct enrichment analysis with the enrich function in the clusterProfiler package
library(dplyr)
library(stringr)
library(rlang)
library(ggplot2)
require(clusterProfiler)
library(clusterProfiler)
library(biomaRt)
library(AnnotationHub)
library(AnnotationDbi)
library(ggstar)
library("org.Hs.eg.db")
library("ggtext")

# enriChKEGG---------------
# KEGG analysis of significantly enriched modules---------------------------------------------------------------
sig_module<-read.table("sig modules-16.CSV",header=TRUE,sep=",",row.names=1)
colnames(sig_module)
posi_gene_Entrez<-vector("list", ncol(sig_module))
names(posi_gene_Entrez)<-colnames(sig_module)
colnames(sig_module)

for (j in 1:16)
{
  posi_sig_module<-sig_module[,j]
  length(posi_sig_module)
  posi_sig_module <- posi_sig_module[!posi_sig_module==""]
  length(posi_sig_module)
  posi_sig_module
  entrezid_all = mapIds(x = org.Hs.eg.db,  
                        keys = posi_sig_module, 
                        keytype = "SYMBOL", 
                        column = "ENTREZID")
  entrezid_all
  entrezid_all = na.omit(entrezid_all) 
  entrezid_all = data.frame(entrezid_all) 
  posi_gene_Entrez[[j]]<- entrezid_all[,1]
}
summary(posi_gene_Entrez)

save(posi_gene_Entrez, file ='KEGG_sig module gene.RData')

load('KEGG_sig module gene.RData')
summary(posi_gene_Entrez)
###qvalueCutoff=0.05###
###Compare multiple enrichment results using the compareCluster function in clusterProfiler
KEGG_result<-compareCluster(posi_gene_Entrez, fun="enrichKEGG", organism="hsa",qvalueCutoff=0.05)
table(KEGG_result@compareClusterResult$Cluster)
str(KEGG_result)
KEGG_result@compareClusterResult$Description<-str_replace_all(KEGG_result@compareClusterResult$Description, " - Homo sapiens \\(.*?\\)", "")
str(KEGG_result@compareClusterResult$Description)
KEGG_result@compareClusterResult$Log_qvalue<- -log(KEGG_result@compareClusterResult$qvalue,10)
write.csv(KEGG_result,"KEGG_sig module gene-q0.05.csv")
dotpl<- dotplot(KEGG_result, x="Cluster",color= "Log_qvalue",  
                showCategory =3,  
                by="Log_qvalue", 
                size ="GeneRatio",
                font.size = 10,
                label_format = 30)+
  theme(axis.text.x = element_text(angle = 45, hjust = 1,size=8),axis.text.y  = element_text(hjust = 1,size=8),plot.title = element_text(size = 10, hjust = 0.5))+
  labs(title="Enrichment analysis of module genes for KEGG pathways",x = '', y = '')
ggsave(dotpl,filename="KEGG_sig module gene-q0.05.png", width =6, height =7,units = "in", dpi = 300, bg = "transparent")


##enrichGO--export go terms top 10 significant 
for (j in 1:16)
  {
  summary(posi_gene_Entrez)
  enrichGO_result<-enrichGO(posi_gene_Entrez[[j]], OrgDb=org.Hs.eg.db, keyType = "ENTREZID", ont = "ALL",
                            pvalueCutoff = 0.05,   pAdjustMethod = "BH",    qvalueCutoff = 0.05,
                            minGSSize =3,  maxGSSize = 500,
                            readable = FALSE,
                            pool = FALSE
  )
  str(enrichGO_result)
  
  go <- enrichGO_result
  str(go) 
  go <- go[order(go$ONTOLOGY, go$qvalue, decreasing = F),]
  go_top10 <- go %>%
    group_by(ONTOLOGY) %>%
    slice_head(n = 10) %>%
    ungroup()
  go_top10 <- go_top10[order(go_top10$ONTOLOGY, go_top10$qvalue, decreasing = T),]
  go_exp<-data.frame(ID=go_top10 $ID ,mlogP= -log(go_top10 $qvalue))
  go_exp
  write.csv(go_exp,file=paste0("GO_export_",colnames(sig_module)[j],'.csv'))
}

