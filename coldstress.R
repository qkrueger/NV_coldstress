

#PRE-ALIGNED ON HPC#

library(Rsubread)
library(DESeq2)
library(utils)
library(pheatmap)
library(ggplot2)
library(calibrate)
library(Biobase)
library(BiocGenerics)
library(dplyr)
library(tidyverse)
library(ggVennDiagram)
library(ggforce)
library(ggfortify)
library(ggalt)
library(reshape2)


setwd("/Users/qkrueger/Documents/terminal_env/coldstress")

###PICK ONE FILE TO READ IN###
rm(countdata)
allcounts_vienna_v2 <- read.delim("coldstresscounts.txt")



countdata <- allcounts_vienna_v2
rm(allcounts_vienna_v2)



#countdata <- countdata[,-ncol(countdata)]
countdata <- as.matrix(countdata)

countdata <- trimws(countdata)
rownames(countdata) <- countdata[,1]
countdata <- countdata[,-1]

#condition <- colnames(countdata)
#condition <- sub("_[^_]+$", "", condition)
condition <- read.delim("sample_key.txt")

condition <- condition[,-1:-2]
condition <- condition[,-2:-4]
condition
condition <- substr(condition,1,nchar(condition)-2)

condition <- as.data.frame(condition)
rownames(condition) <- colnames(countdata)


colData <- data.frame(row.names = colnames(countdata), condition)
colData
class(countdata) <- "numeric"

qcountdf <- data.frame(t(countdata))
qcountdf$sample <- rownames(qcountdf)
qcountdf <- melt(qcountdf,id.vars = "sample")
qcond <- condition
qcond$sample <- rownames(qcond)

qcount <- left_join(qcountdf,qcond,by="sample")

ggplot(qcount, aes(x=condition,y=value))+
  #geom_point()+
  geom_violin()+
  scale_y_log10()





#class(countdata_PCA) <- "numeric"
#countdata_PCA <- as.data.frame(countdata_PCA)

write.csv(countdata, "RNAseq.counts")

dds <- DESeqDataSetFromMatrix(countData = countdata, colData = colData, design = ~condition)
df <- as.data.frame(colData(dds))
rld <- rlogTransformation(dds, fitType = "mean")
plotPCA(rld, intgroup = "condition",ntop=1000)


###########
design(dds) <- ~condition
dds <- DESeq(dds)
resultsNames(dds)
dds
res <- results(dds)


############################################################
dds$condition <- relevel(dds$condition, ref = "20C_24h")
dds <- DESeq(dds)
resultsNames(dds)
dds
res <- results(dds)

res <- as.data.frame(res)

res <- res %>% replace(is.na(res), 0)
sig_WGCNA <- res[res$padj <0.1,]
sig_WGCNA <- as.data.frame(sig_WGCNA)
write.csv(sig_WGCNA, "NTC_all.csv")
############################################################









########PCA###########
rld <- rlogTransformation(countdata, fitType = "mean")
rld <- t(rld)
rld <- rld[,which(apply(rld, 2, var)!=0)]

# calculate variance per column
variances <- apply(X=rld, MARGIN=2, FUN=var)

# sort variance, grab index of the first 2
sorted <- sort(variances, decreasing=TRUE, index.return=TRUE)$ix[1:1000] # replace 2 with 100 ...

# use that to subset the original data
dat.highvariance <- rld[, sorted]
dat.highvariance


pca_res <- prcomp(rld, scale = TRUE)
pca_res <- prcomp(dat.highvariance, scale = TRUE)
str(pca_res)
summary(pca_res)






p1 <- autoplot(pca_res, data = as.data.frame(condition), size = 2.5, colour = 'condition',
               frame = TRUE) + theme(axis.title = element_text(size = rel(6))) +
  #scale_colour_manual(values = c("dodgerblue3", "firebrick3", "gray50")) +
  #scale_fill_manual(values = c("dodgerblue3", "firebrick3", "gray50")) +
  #scale_shape_manual(values = c(1,2,3,4,5,6,7,8,9,1,2,3,4,5,6,7,8,9,1)) +
  theme_bw() + theme(axis.text=element_text(size=15),
                     axis.title=element_text(size=22,face="bold"),
                     legend.text = element_text(size=18),
                     legend.title = element_text(size=22,face = "bold"))


p1

pdf("pca_all.pdf", width = 12,height = 6)
p1
dev.off()




#Normalize the data
rld <- rlogTransformation(countdata, fitType = "mean")
rld <- t(rld)
rld <- rld[,which(apply(rld, 2, var)!=0)]
pca_res <- prcomp(rld, scale = TRUE)
str(pca_res)
summary(pca_res)


num_norm <- scale(num_df)
head(num_norm)


# convert to pca object
pca_res <- prcomp(num_norm) 


#check variances
#str(pca_res)
summary(pca_res)
print(pca_res)


#check general trends across the components
pca_res$x #all components e.g. measured variables
pca_res$x[,1:2]#only the first two that have the highest contributrions to the variance in the data

#visualize variance over components
fviz_screeplot(pca_res,addlabels=T)
pdf("scree_new.pdf", width = 12, height = 8)
fviz_screeplot(pca_res,addlabels=T)
dev.off()

#biplot to determine the impact on samples
fviz_pca_biplot(pca_res)




#determine contribution of each variable
fviz_cos2(pca_res,choice = "var", axes = 1:2)
pdf("contributions_to_variance_new.pdf", width = 12, height = 8)
fviz_cos2(pca_res,choice = "var", axes = 1:2)
dev.off()


#combine biplot and contributions
fviz_pca_var(pca_res, col.var = "cos2",
             gradient.cols = c("black", "orange", "green"),
             repel = TRUE)



# Extract PC axes
PCAvalues <- data.frame(Particle = df$Particle, pca_res$x)

# Extract loadings of the variables
PCAloadings <- data.frame(Variables = rownames(pca_res$rotation), pca_res$rotation)

# Calculate the angles and the label offset
PCAloadings$Angle = ((180/pi) * atan(PCAloadings$PC2/PCAloadings$PC1))
PCAloadings$Offset <- ((-2 * sign(PCAloadings$PC1))/2)

# Plot






g <-  
  ggplot(PCAvalues, aes(x = PC1, y = PC2, colour = df$Shape)) +
  stat_ellipse(level = 0.85, size = 1, show.legend = FALSE) +
  geom_point(aes(group=as.factor(df$Shape),shape=as.factor(df$Shape),
                 color=as.factor(df$Shape),
                 size=df$`Proportion of Strands (RNA/DNA)`))+
  
  scale_color_viridis(discrete = TRUE, option = "B")+
  scale_size_continuous(range = c(0.1,10))+
  scale_shape_manual(name = "NANPs", values=c(12,16,15,17))+
  geom_segment(data = PCAloadings, aes(x = 0, y = 0, xend = (PC1), yend = (PC2)),
               arrow = arrow(length = unit(1/2, "picas")), color = "black") +
  geom_text(data = PCAloadings, aes(label = Variables, x = (PC1), y = (PC2)), 
            color = "black", size = 8, angle = PCAloadings$Angle, hjust = 
              #  PCAloadings$Offset
              c(1,1,0,0,0,1,1)) +
  theme_classic() +
  theme(
    axis.text=element_text(size=20),
    axis.title=element_text(size=30,face="bold"),
    legend.text = element_text(size=24),
    legend.title = element_text(size=30,face = "bold"))+
  #theme(legend.justification = c(1,1), legend.position = c(1,1))
  ggtitle("PCA of NANP Conformations") +
  guides(size = guide_legend(title = "Nucleic Acid Ratio", order = 2),
         color = guide_legend(title = "NANPs", order = 1,
                              override.aes = aes(label = "", size = 8),
                              #fill = "none" ,
                              shape = c(12,16,15,17)
         ),
         shape = guide_legend(order = 1))
g




pdf("shape_is_shape_all_biplot.pdf",width = 24,height = 12)
g
dev.off()

gref <-  
  ggplot(PCAvalues, aes(x = PC1, y = PC2, colour = df$Shape)) +
  stat_ellipse(level = 0.85, size = 1, show.legend = FALSE) +
  geom_point(aes(group=as.factor(df$Shape),shape=as.factor(df$Shape),
                 color=as.factor(df$Shape),
                 size=df$`Proportion of Strands (RNA/DNA)`))+
  
  scale_color_viridis(discrete = TRUE, option = "B")+
  scale_size_continuous(range = c(0.1,10))+
  scale_shape_manual(values=c(12,16,15,17), name = "NANPs")+
  geom_segment(data = PCAloadings, aes(x = 0, y = 0, xend = (PC1), yend = (PC2)),
               arrow = arrow(length = unit(1/2, "picas")), color = "black") +
  geom_text(data = PCAloadings, aes(label = Variables, x = (PC1), y = (PC2)), 
            color = "black", size = 8, angle = PCAloadings$Angle, hjust = 
              #  PCAloadings$Offset
              c(1,1,0,0,0,1,1)) +
  geom_text_repel(data = PCAvalues, size =4, 
                  aes(x = (PC1), y = (PC2)), label = PCAvalues$Particle, col = "black")+
  theme_classic() +
  theme(
    axis.text=element_text(size=20),
    axis.title=element_text(size=30,face="bold"),
    legend.text = element_text(size=24),
    legend.title = element_text(size=30,face = "bold"))+
  ggtitle("PCA of NANP Conformations") +
  guides(size = guide_legend(title = "Nucleic Acid Ratio", order = 2),
         color = guide_legend(title = "NANPs", order = 1,
                              override.aes = aes(label = "", size = 8),
                              #fill = "none" ,
                              shape = c(12,16,15,17)
         ),
         shape = guide_legend(order = 1))

gref

pdf("shape_is_shape_all_biplot_NAME_reference.pdf",width = 24,height = 12)
gref
dev.off()


















#### GET GENE NAMES ####
library(AnnotationDbi)
library(plyranges)
library(readxl)
gr <- read_excel("nve_master_ortholog_table.20180327.xlsx")
#gr <- read_gff("nveGenes.vienna130208.nemVec1.gtf") %>% select(gene_id, product)
gr <- gr %>% select(GeneId, "BLAST Hit", "Emapper Annotation", "Emapper GO Terms")
gr <- as.data.frame(gr)
#gr <- gr[,6:7]
gr <- na.omit(gr)

gr


######GET PROTEIN SEQS FOR GO ANALYSIS############
library(seqinr)
library(Biostrings)
library(biomaRt)
library(plyranges)
library(readxl)

#pr_trans <- read.fasta("NVErna.fna", as.string = TRUE, forceDNAtolower = FALSE)
pr_trans <- readDNAStringSet("nveGenes.vienna130208.fasta") 
#pr_trans <- readAAStringSet("nveGenes.vienna130208.protein.fasta")
pr_trans <- data.frame(seq=pr_trans, GeneId=names(pr_trans))
pr_trans$GeneId <- sub(" .*", "", pr_trans$GeneId)

### USE THIS FOR VIENNA V2 ###

ortho <- read_xlsx("nve_master_ortholog_table.20180327.xlsx")
ortho <- data.frame(GeneId=ortho$GeneId,`Emapper GO Terms`=ortho$`Emapper GO Terms`,`BLAST Hit`=ortho$`BLAST Hit`)

geneinfo <- left_join(ortho,pr_trans)

#######DEGS INDIVIDUAL COMPARE#########

setwd("/Users/qkrueger/Documents/terminal_env/coldstress/new_comp1/")




##### FOR LOOP #####

### PREP LOOP CONDITIONS

dds$condition
comp <- as.data.frame(unique(colData))

comploop <- as.data.frame(unique(colData))

comploop
rownames(comploop) = NULL
trimws(comploop)
resultsNames(dds)
rm(j)
str(comploop)

omg=1
i=2


for (omg in 1:5){
  
  comp <- comploop[omg,1]
  comp
  
  
  try({for (i in 1:6){
    
    j <- comploop[i,1]
    j
    
    if (comp == j){
      j <- comploop[i+1,1]
      j
    }  
  res_C_AI <- data.frame(results(dds, contrast = c("condition",j,comp)))
  res_C_AI$padj[is.na(res_C_AI$padj)] <- 1
  res_C_AI$GeneId <- rownames(res_C_AI)
  res_C_AI <- left_join(res_C_AI,geneinfo)
  #res_C_AI <- na.omit(res_C_AI)
  sig_C_AI <- res_C_AI[res_C_AI$padj <0.05,]
  sig_C_AI <- sig_C_AI[(abs(sig_C_AI$log2FoldChange) > 1.5),]
  write.csv(sig_C_AI, file = paste(comp, "_", j, ".csv", sep=""))
  write.csv(res_C_AI, file = paste(comp,"_", j, "_all.csv", sep = ""))
  lfc <- data.frame(SeqIDs = rownames(res_C_AI),
                    l2fc = res_C_AI[,2])
  write_csv(lfc, paste(comp,"_", j, "_all_lfc.csv", sep = ""))

  res_C_AI$diffexpressed <- "Not Significant"
  res_C_AI$diffexpressed[res_C_AI$log2FoldChange < -1.5 & res_C_AI$padj < 0.05] <- "Down-regulated"
  res_C_AI$diffexpressed[res_C_AI$log2FoldChange > 1.5 & res_C_AI$padj < 0.05] <- "Up-regulated"
  
  table(res_C_AI$diffexpressed)
  res_C_AI$diffexpressed <- factor(res_C_AI$diffexpressed, levels = c("Up-regulated", "Down-regulated", "Not Significant"))
  
  volc <- ggplot(data = res_C_AI, aes(x=log2FoldChange, y=-log10(padj), col = diffexpressed)) + geom_point() + theme_minimal()
  volcano <- volc + geom_vline(xintercept = c(-1.5, 1.5), col = "red") + geom_hline(yintercept = -log10(0.05), col = "red")
  volcano1 <- volcano + scale_color_manual(values = c("red", "blue", "black")) + ggtitle(paste(comp," ", j, sep = "")) + guides(color = guide_legend(title = "Differential Expression"))
  
  volcano1
  
  ggsave(filename = paste(comp,"_", j, ".png", sep = ""), bg = "transparent")
  
  
  print(j)
  print(comp)
  rm(j)}
  })}


#########








################HEATMAP####################

significant <- read.csv("~/Documents/terminal_env/coldstress/significantgenes.csv", header = F)

siggenes <- data.frame(GeneId = unique(x = significant$V2))


qcoldata <- read.delim("sample_key.txt")
colnames(countdata) <- qcoldata$sample.ID
rownames(colData)<- qcoldata$sample.ID
rownames(condition)<- qcoldata$sample.ID

dds <- DESeqDataSetFromMatrix(countData = countdata, colData = colData, design = ~condition)
design(dds) <- ~condition
dds <- DESeq(dds)
rlog <- rlog(dds)

res <- results(dds)
res
#sigs <- na.omit(res)
sigs <- res

####SORT BY SIGNIFICANCE####


#sigs <- sigs[sigs$padj < 0.05,]
#sigs <- sigs[siggenes, ]
sigs

df <- as.data.frame(sigs)
df$GeneId <- rownames(df)

df <- left_join(siggenes,df)


library(AnnotationDbi)
library(plyranges)
library(readxl)
gr <- read_excel("nve_master_ortholog_table.20180327.xlsx")
gr <- gr %>% select(GeneId, "BLAST Hit", "Emapper Annotation", "Emapper GO Terms")

df <- left_join(df,gr, by = "GeneId")


df.top <- df

####FIND MITO GENES####


immune <- read_delim("~/Documents/terminal_env/vienna_r_degs/testloop/Immune.txt")


immune1 <- unique(immune[4])
#immune2 <- unique(immune$)

rownames(immune1) <- immune1$`Gene ID`

matrix <- assay(rlog)[rownames(immune1), qcoldata$sample.ID]
colnames(matrix) <- rownames(colData)
matrix_scaled <- t(apply(matrix, 1, scale))
colnames(matrix_scaled) <- colnames(matrix)

rlabs <- data.frame(genes = paste(immune$`Gene ID`,"\t",immune$symbol))
rlabs <- unique(rlabs)

library(ComplexHeatmap)
library(RColorBrewer)
library(circlize)


heatmap <- HeatmapAnnotation(summary = anno_summary(gp = gpar(fill = 2),
                                                    height = unit(10,"cm")))
heatmap

heat1 <- Heatmap(matrix_scaled, 
                 col = c("#33CCFF", "#363636", "#FFD700"),
                 cluster_rows = T,
                 column_labels = colnames(countdata), name = "Z-score",
                 row_labels = rlabs$genes,
                 column_names_centered = TRUE,
                 cluster_columns = T, cluster_column_slices = TRUE,
                 row_names_rot = 0,
                 show_heatmap_legend = TRUE,
                 column_names_rot = 90)
heat1

pdf("heatmap.pdf",width=12,height=8)
heat1
dev.off()






bluemodule <- read.csv("~/Documents/terminal_env/coldstress/WGCNA/LocusLinkIDsblue.txt",header = F)


rownames(immune1) <- bluemodule$V1

matrix <- assay(rlog)[rownames(immune1), qcoldata$sample.ID]
colnames(matrix) <- rownames(colData)
matrix_scaled <- t(apply(matrix, 1, scale))
colnames(matrix_scaled) <- colnames(matrix)

rlabs <- data.frame(genes = paste(immune$`Gene ID`,"\t",immune$symbol))
rlabs <- unique(rlabs)

library(ComplexHeatmap)
library(RColorBrewer)
library(circlize)


heatmap <- HeatmapAnnotation(summary = anno_summary(gp = gpar(fill = 2),
                                                    height = unit(10,"cm")))
heatmap

heat1 <- Heatmap(matrix_scaled, 
                 col = c("#33CCFF", "#363636", "#FFD700"),
                 cluster_rows = T,
                 column_labels = colnames(countdata), name = "Z-score",
                 row_labels = rlabs$genes,
                 column_names_centered = TRUE,
                 cluster_columns = T, cluster_column_slices = TRUE,
                 row_names_rot = 0,
                 show_heatmap_legend = TRUE,
                 column_names_rot = 90)
heat1

pdf("blue_module_heatmap.pdf",width=12,height=8)
heat1
dev.off()


















####################################################################
#UPSET
####################################################################


###UpsetR Program

library(plyr)
library(dplyr)
library(reshape2)
library(UpSetR)
library(ComplexUpset)
library(DESeq2)
library(ggplot2)
library(tidyverse)
library(ggplot2movies)
library(ComplexHeatmap)



setwd("/Users/qkrueger/Documents/terminal_env/coldstress/comparisons/upset/")


# make a list of input files to be read
filelist = list.files(pattern = "*csv$")

filelist

res<-lapply(filelist, function(x){
  data.frame(
  set=x,
  conds=read.csv(x),
  val=1
  )
})



res<-ldply(res)


res1 <- res[,-3:-11]

# turn the 3 column long table into a wide
res1<-acast(res1,conds.X~set,value.var="val",fill=0) 

# force as dataframe
res1<-as.data.frame(res1)

# 1st column must be a name
res1$name=rownames(res1)

# rearrange columns
res1=res1[,c(ncol(res1),1:(ncol(res1)-1))]
write.csv(res1,file="../upset.csv")

table(res$set)
table(res$set,res$diffexpressed)

unres2 <- res1[-1]


mres2 <- make_comb_mat(unres2)
mres2<-mres2[comb_size(mres2) >= 10]
ss = set_size(mres2)
cs = comb_size(mres2)


ht = UpSet(mres2, 
           set_order = order(ss),
           comb_order = order(comb_degree(mres2), -cs),
           top_annotation = HeatmapAnnotation(
             "Gene Intersections" = anno_barplot(cs, 
                                                 ylim = c(0, 150),
                                                 border = FALSE, 
                                                 gp = gpar(fill = "red"), 
                                                 height = unit(10, "cm")
             ), 
             annotation_name_side = "left", 
             annotation_name_rot = 90),
           right_annotation = rowAnnotation(
             "Total Genes" = anno_barplot(ss, 
                                          baseline = 0,
                                          add_numbers = TRUE,
                                          #ylim = -300,
                                          axis_param = list(
                                            at = c(0, 100, 200, 300),
                                            labels = c(0, 100,200,300),
                                            labels_rot = 0),
                                          border = FALSE, 
                                          gp = gpar(fill = "red"), 
                                          width = unit(4, "cm")
             )
             
           ), 
           left_annotation = rowAnnotation(
             set_name = anno_text(set_name(mres2), 
                                  location = 0.5, 
                                  just = "center",
                                  width = max_text_width(set_name(mres2)) + unit(4, "mm"))
           ),
           show_row_names = FALSE)

ht = draw(ht)
od = column_order(ht)
yeet <- decorate_annotation("Gene Intersections", {
  grid.text(cs[od], x = seq_along(cs), y = unit(cs[od], "native") + unit(15, "pt"), 
            default.units = "native", just = "center", 
            gp = gpar(fontsize = 16, col = "#404040"), rot = 0)
})

pdf("../gene_intersections.pdf",width = 8,height = 6)

ht = UpSet(mres2, 
           set_order = order(ss),
           comb_order = order(comb_degree(mres2), -cs),
           top_annotation = HeatmapAnnotation(
             "Gene Intersections" = anno_barplot(cs, 
                                                 ylim = c(0, 150),
                                                 border = FALSE, 
                                                 gp = gpar(fill = "red"), 
                                                 height = unit(8, "cm")
             ), 
             annotation_name_side = "left", 
             annotation_name_rot = 90),
           left_annotation = rowAnnotation(
             "Total Genes" = anno_barplot(-ss, 
                                          baseline = 0,
                                          add_numbers = TRUE,
                                          #ylim = -300,
                                          axis_param = list(
                                            at = c(0, -100, -200, -300),
                                            labels = c(0, -100,-200,-300),
                                            labels_rot = 0),
                                          border = FALSE, 
                                          gp = gpar(fill = "red"), 
                                          width = unit(4, "cm")
             )
             
           ), 
           right_annotation = rowAnnotation(
             set_name = anno_text(set_name(mres2), 
                                  location = 0.5, 
                                  just = "center",
                                  width = max_text_width(set_name(mres2)) + unit(4, "mm"))
           ),
           show_row_names = FALSE)

ht = draw(ht)
od = column_order(ht)
yeet <- decorate_annotation("Gene Intersections", {
  grid.text(cs[od], x = seq_along(cs), y = unit(cs[od], "native") + unit(11, "pt"), 
            default.units = "native", just = "center", 
            gp = gpar(fontsize = 11, col = "#404040"), rot = 0)
})
dev.off()


##########now do it down


res <- res[,-5:-11]
res <- res[,-3]
res$diffexpressed <- "Not Significant"
res$diffexpressed[res$conds.log2FoldChange < -1.5] <- "Down-regulated"
resdown <- res[res$diffexpressed== "Down-regulated",]

table(resdown$diffexpressed)
table(resdown$set,resdown$diffexpressed)

# turn the 3 column long table into a wide
resdown<-acast(resdown,conds.X~set,value.var="val",fill=0) 

# force as dataframe
resdown<-as.data.frame(resdown)

# 1st column must be a name
resdown$name=rownames(resdown)

# rearrange columns
resdown=resdown[,c(ncol(resdown),1:(ncol(resdown)-1))]
write.csv(resdown,file="../downupset.csv")


resdown2 <- resdown[-1]


mdownres2 <- make_comb_mat(resdown2,mode="distinct")
mdownres2<-mdownres2[comb_size(mdownres2) >= 10]
downss = set_size(mdownres2)
downcs = comb_size(mdownres2)



downht = UpSet(mdownres2, 
           set_order = order(downss),
           comb_order = order(comb_degree(mdownres2), -downcs),
           top_annotation = HeatmapAnnotation(
             "Gene Intersections" = anno_barplot(downcs, 
                                                 ylim = c(0, 150),
                                                 border = FALSE, 
                                                 gp = gpar(fill = "blue"), 
                                                 height = unit(10, "cm")
             ), 
             annotation_name_side = "left", 
             annotation_name_rot = 90),
           right_annotation = rowAnnotation(
             "Total Genes" = anno_barplot(downss, 
                                          baseline = 0,
                                          add_numbers = TRUE,
                                          #ylim = -300,
                                          axis_param = list(
                                            at = c(0, 100, 200, 300),
                                            labels = c(0, 100,200,300),
                                            labels_rot = 0),
                                          border = FALSE, 
                                          gp = gpar(fill = "blue"), 
                                          width = unit(4, "cm")
             )
             
           ), 
           left_annotation = rowAnnotation(
             set_name = anno_text(set_name(mdownres2), 
                                  location = 0.5, 
                                  just = "center",
                                  width = max_text_width(set_name(mdownres2)) + unit(4, "mm"))
           ),
           show_row_names = FALSE)

downht = draw(downht)
downod = column_order(downht)
yeet <- decorate_annotation("Gene Intersections", {
  grid.text(downcs[downod], x = seq_along(downcs), y = unit(downcs[downod], "native") + unit(15, "pt"), 
            default.units = "native", just = "center", 
            gp = gpar(fontsize = 16, col = "#404040"), rot = 0)
})




pdf("../down_gene_intersections.pdf",width = 6,height = 6)
downht = UpSet(mdownres2, 
               set_order = order(downss),
               comb_order = order(comb_degree(mdownres2), -downcs),
               top_annotation = HeatmapAnnotation(
                 "Gene Intersections" = anno_barplot(downcs, 
                                                     ylim = c(0, 150),
                                                     border = FALSE, 
                                                     gp = gpar(fill = "blue"), 
                                                     height = unit(10, "cm")
                 ), 
                 annotation_name_side = "left", 
                 annotation_name_rot = 90),
               right_annotation = rowAnnotation(
                 "Total Genes" = anno_barplot(downss, 
                                              baseline = 0,
                                              add_numbers = TRUE,
                                              #ylim = -300,
                                              axis_param = list(
                                                at = c(0, 100, 200, 300),
                                                labels = c(0, 100,200,300),
                                                labels_rot = 0),
                                              border = FALSE, 
                                              gp = gpar(fill = "blue"), 
                                              width = unit(4, "cm")
                 )
                 
               ), 
               left_annotation = rowAnnotation(
                 set_name = anno_text(set_name(mdownres2), 
                                      location = 0.5, 
                                      just = "center",
                                      width = max_text_width(set_name(mdownres2)) + unit(4, "mm"))
               ),
               show_row_names = FALSE)

downht = draw(downht)
downod = column_order(downht)
yeet <- decorate_annotation("Gene Intersections", {
  grid.text(downcs[downod], x = seq_along(downcs), y = unit(downcs[downod], "native") + unit(15, "pt"), 
            default.units = "native", just = "center", 
            gp = gpar(fontsize = 16, col = "#404040"), rot = 0)
})
dev.off()





















###### MULTICOMPARISON OF IMMUNE GENES ######


library(readxl)
library(ggplot2)
library(ggprism)
library(ggnewscale)
library(ggalt)
library(dplyr)
library(tidyr)
library(MASS)
library(ggpubr)
library(rstatix)
library(car)
library(vegan)
library(cowplot)


setwd("~/Documents/terminal_env/coldstress/")

immune <- read_delim("~/Documents/terminal_env/vienna_r_degs/testloop/Immune.txt")


immune1 <- unique(immune[4])
#immune2 <- unique(immune$)

rownames(immune1) <- immune1$`Gene ID`


rldc <- vst(countdata, fitType = "mean")
rldc <- t(rldc) #transpose
rldc <- rldc[,which(apply(rldc, 2, var)!=0)] # rm 0's

rldc <- t(rldc) #transpose
rldc <- data.frame(rldc)
rldc$`Gene ID` <- rownames(rldc)

immunevst <- left_join(immune1,rldc)
immunevst <- immunevst[,-1]
immunevst <- t(immunevst)
colnames(immunevst) <- immune1$`Gene ID`


pca_res <- prcomp(immunevst, scale = T) # convert to pca object
str(pca_res)
summary(pca_res)

smeta <- read_xlsx("../sample_key.xlsx")

rownames(smeta)<-rownames(colData)



diss <- dist(immunevst)
plot(hclust(diss))


don <- adonis2(diss ~ Time + Temp, 
               data = smeta,
               permutations = 999,
               by = "terms")

don

write.csv(don,"PCAimmuneadonis2.csv")



man <- aov(immunevst ~ Time + Temp,data = smeta)
#summary(man)
manaov <- Anova(man, type = 'II')
manaov
hist(man$residuals)

tuk <- TukeyHSD(man)
tuk
plot(TukeyHSD(man))

f <- 1

loop <- rownames(manaov)

for (f in 1:length(loop)-1){
  tuk[loop[f]]
  loop[f]
}

tuk[[loop[7]]]

for (f in 1:4){
  write.csv(tuk[loop[f]],file = paste0("immunevstcounts_",loop[f],"_TukHSD.csv",sep = ""))
}


for (f in 5:7){
  write.csv(tuk[[loop[f]]],file = paste0("immunevstcounts_",loop[f],"_TukHSD.csv",sep = ""))
}





pca_res

tcountdata <- t(countdata)

#otherwise continue
df <- NA
df$PC1 <- as.numeric(pca_res$x[,1]) / (pca_res$sdev[1] * sqrt(nrow(tcountdata)))
df$PC2 <- as.numeric(pca_res$x[,2]) / (pca_res$sdev[2] * sqrt(nrow(tcountdata)))

df <- as.data.frame(df)
df <- df[-1]

df <- cbind(df,smeta)
propvar <-summary(pca_res)
pervar <- propvar$importance

Ndf <- df[grep("24h",df$`sample ID`),]
Adf <- df[grep("7d",df$`sample ID`),]



pgg1 <- ggplot(data = Ndf, aes(x=PC1, y=PC2)) + 
  geom_encircle(aes(group=Temp, fill= Temp), s_shape=1, expand=0, alpha = 0.1, size = 3, data = Adf) +
  geom_encircle(aes(group=Temp, fill= Temp), s_shape=1, expand=0, alpha = 0.75, size = 3) +
  geom_point(aes(), size = 3,alpha = 0.25, data = Adf) +
  geom_point(aes(), size = 3) +
  scale_fill_manual(values=c("blue","yellow","red"))+
  scale_color_manual(values=c("blue","yellow","red"), aesthetics = "color")+
  theme_bw() + #labs(fill="Time", color = "Time", shape = "Temp") + 
  xlab(paste("PC1 - ",round((pervar[2,1]*100), 2),"%", sep = "")) +
  ylab(paste("PC2 - ",round((pervar[2,2]*100), 2),"%", sep = "")) +
  ggtitle("24H Thermal Exposure") +
  theme(axis.text=element_text(size=15),
        axis.title=element_text(size=22,face="bold"),
        legend.text = element_text(size=18),
        legend.title = element_text(size=22,face = "bold"),
        plot.title = element_text(color="black", size=24),
        legend.position = "none")

pgg1

pgg2 <- ggplot(data = Adf, aes(x=PC1, y=PC2)) + 
  geom_encircle(aes(group=Temp, fill= Temp), s_shape=1, expand=0, alpha = 0.1, size = 3, data = Ndf) +
  geom_point(aes(), size = 3,alpha = 0.25, data = Ndf) +
  scale_fill_manual(values=c("blue","yellow","red"))+
  scale_color_manual(values=c("blue","yellow","red"), aesthetics = "color")+
  geom_encircle(aes(group=Temp, fill= Temp), s_shape=1, expand=0, alpha = 0.75, size = 3) +
  geom_point(aes(), size = 3) +
  theme_bw() + labs(fill="Temperature") + 
  xlab(paste("PC1 - ",round((pervar[2,1]*100), 2),"%", sep = "")) +
  ylab(paste("PC2 - ",round((pervar[2,2]*100), 2),"%", sep = "")) +
  ggtitle("7D Thermal Exposure")+
  theme(axis.text=element_text(size=15),
        axis.title=element_text(size=22,face="bold"),
        legend.text = element_text(size=18),
        legend.title = element_text(size=22,face = "bold"),
        plot.title = element_text(color="black", size=24)
        ,legend.position = "none"
  )

pgg2

#legg <- get_legend(pgg2)
legg

plot_grid(pgg1,pgg2,nrow = 2, greedy = F)
immholla <- plot_grid(pgg1,pgg2,nrow = 2, greedy = F)
immholla1 <- plot_grid(immholla,legg, nrow = 1, greedy = T,
                       rel_widths = c(2.5,1))
immholla1

#ggsave(pgg, filename = "PCA_all.png", bg = "transparent")
#ggsave(holla, filename = "PCA_all_split.pdf", bg = "transparent")

pdf("PCA_immune_all.pdf", width = 8, height = 10)  
immholla1
dev.off()



ab="#EC2411"
nt="#e9d8a6"
bv="#B45A00"
ps="#00738A"
vd="#FF575D"
lpl="#fff000"
lph="#fff000"
cfs="black"
ctrl="#D6008B"
liv="orange"
lps="#00B419"


setwd("~/Documents/terminal_env/coldstress/new_comp1/")
library(viridis)
library(readxl)
library(cowplot)
immune <- read_csv("~/Documents/terminal_env/coldstress/new_comp1/immune.csv")


immune24 <- immune[grep("20C24", immune$`Cond_1`),]
immune24 <- immune24[grep("24", immune24$`Cond_2`),]

immune7 <- immune[grep("20C7", immune$`Cond_1`),]
immune7 <- immune7[grep("7", immune7$`Cond_2`),]

immune1 <- immune24
immune2 <- immune7
dodge <- 0.75


dt <- ggplot(immune1, aes(x=Short, y=`log2FoldChange`, colour=Cond_2)) +
  #facet_grid(cols = vars(immune1$`Condition 2`)) +
  scale_y_continuous(breaks=seq(-6,6,by=0.5)) +
  #geom_abline(data = hlines, aes(intercept = s, slope = 0)) +
  geom_hline(yintercept = rep(1.5,nrow(immune1)), col = "#919191") +
  geom_hline(yintercept = rep(-1.5,nrow(immune1)), col = "#919191") +
  geom_hline(yintercept = rep(0,nrow(immune1)), col = "#D3D3D3") +
  #geom_vline(data = ddply(immune1, "Short", summarize, wavg = sum(contrib)), aes(xintercept=wavg)) +
  #scale_color_viridis(discrete = TRUE, option = "C") +
  scale_fill_viridis(discrete = TRUE) +
  #color for ntc
  scale_color_manual(values = c("#000CFF","yellow"))+
  
  #color for ab
  #scale_color_manual(values = c("#000CFF","orange","#000CFF","#FF0000","orange","black"))+
  
  geom_linerange(aes(ymin=`log2FoldChange`-lfcSE, ymax=`log2FoldChange`+lfcSE), position = position_dodge(width = dodge)) +
  geom_point(position=position_dodge(width = dodge), stat="identity", size = 2) +
  
  ggtitle("24H")+
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90),
        legend.position = "none")

dt


dt2 <- ggplot(immune2, aes(x=Short, y=`log2FoldChange`, colour=`Cond_2`)) +
  #facet_grid(cols = vars(immune2$`Condition 2`)) +
  scale_y_continuous(breaks=seq(-6,6,by=0.5)) +
  #geom_abline(data = hlines, aes(intercept = s, slope = 0)) +
  geom_hline(yintercept = rep(1.5,nrow(immune2)), col = "#919191") +
  geom_hline(yintercept = rep(-1.5,nrow(immune2)), col = "#919191") +
  geom_hline(yintercept = rep(0,nrow(immune2)), col = "#D3D3D3") +
  #geom_vline(data = ddply(immune1, "Short", summarize, wavg = sum(contrib)), aes(xintercept=wavg)) +
  #scale_color_viridis(discrete = TRUE, option = "C") +
  scale_fill_viridis(discrete = TRUE) +
  #color for ntc
  #scale_color_manual(values = c("#000CFF","#FF0000","orange","#00FF00","#FF0000","orange","black"))+
  #color for ab
  scale_color_manual(values = c("#000CFF","yellow"))+
  
  geom_linerange(aes(ymin=log2FoldChange-lfcSE, ymax=log2FoldChange+lfcSE), position = position_dodge(width = dodge)) +
  geom_point(position=position_dodge(width = dodge), stat="identity", size = 2) +
  
  ggtitle("7D")+
  theme_classic()+
  theme(axis.text.x = element_text(angle = 90))


dt2


plot_grid(dt,dt2, greedy = T,ncol = 1,nrow = 2, align = "v")



pdf("time_immune.pdf", width = 6, height = 12)

plot_grid(dt,dt2, greedy = T,ncol = 1,nrow = 2, align = "v")


dev.off()






immunetemp <- immune[grep("24", immune$`Cond_1`),]
immunetemp <- immunetemp[grep("7", immunetemp$`Cond_2`),]

immune0 <- immunetemp[grep("^0", immunetemp$`Cond_2`),]
immune0 <- immune0[grep("^0", immune0$`Cond_1`),]

immune10 <- immunetemp[grep("^10", immunetemp$`Cond_2`),]
immune10 <- immune10[grep("^10", immune10$`Cond_1`),]

immune20 <- immunetemp[grep("^20", immunetemp$`Cond_2`),]
immune20 <- immune20[grep("^20", immune20$`Cond_1`),]



immunetemp <- rbind(immune0,immune10,immune20)


dodge = 0.5

dtemp <- ggplot(immunetemp, aes(x=Short, y=`log2FoldChange`, colour=`Cond_2`)) +
  #facet_grid(cols = vars(immunetemp$`Condition 2`)) +
  xlab(immunetemp$Short) +
  scale_y_continuous(breaks=seq(-6,6,by=0.5)) +
  #geom_abline(data = hlines, aes(intercept = s, slope = 0)) +
  geom_hline(yintercept = rep(1.5,nrow(immunetemp)), col = "#919191") +
  geom_hline(yintercept = rep(-1.5,nrow(immunetemp)), col = "#919191") +
  geom_hline(yintercept = rep(0,nrow(immunetemp)), col = "#D3D3D3") +
  #geom_vline(data = ddply(immune1, "Short", summarize, wavg = sum(contrib)), aes(xintercept=wavg)) +
  #scale_color_viridis(discrete = TRUE, option = "C") +
  scale_fill_viridis(discrete = TRUE) +
  #color for ntc
  scale_color_manual(values = c("#000CFF","yellow","red"))+
  
  #color for ab
  #scale_color_manual(values = c("#000CFF","orange","#000CFF","#FF0000","orange","black"))+
  

  geom_linerange(aes(ymin=`log2FoldChange`-lfcSE, ymax=`log2FoldChange`+lfcSE), position = position_dodge(width = dodge)) +
  geom_point(position=position_dodge(width = dodge), stat="identity", size = 2) +
  ggtitle("Time")+
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90))

dtemp



pdf("temp_immune.pdf", width = 12, height = 6)

dtemp

dev.off()

