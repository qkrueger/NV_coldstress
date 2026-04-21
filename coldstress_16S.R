

library(dplyr)
library("ggplot2")
library(cowplot)
library(readr)
library(amplicon)
library(ampvis2)
library(viridis)
library(Biobase)
library(readxl)
library(caret)
library(vegan)

setwd("~/Documents/terminal_env/coldstress/16S_new/")


#counts <- read.csv("per-sample-fastq-counts.tsv", sep = "\t", header = TRUE)
sample_metadata <- read.csv("sample-metadata.tsv", sep = "\t", header = TRUE)
sample_metadata <- sample_metadata[-1,]
#samples <- left_join(counts,sample_metadata, by = "sample.id")

smeta_trunc <- sample_metadata[-grep("^2",sample_metadata$Replicate),]
smeta_2 <- sample_metadata[grep("^2",sample_metadata$Replicate),]



asvtab <- read_xlsx("taxontable.xlsx")
rownames(asvtab) <- asvtab$ASV
#asvtab<- asvtab[,-1]

asvtab <- asvtab[,-match(smeta_2$sample.id, colnames(asvtab))]

str(asvtab)

pca1 <- amp_load(asvtab,smeta_trunc)
pca1


pdf("group_ASV_heat.pdf", width = 18, height = 6)
heatorder <- amp_heatmap(
  data = pca1,
  tax_aggregate = "Family",
  tax_show = 25,
  #group_by = "Time",#uncomment to group replicates
  facet_by = "Group",
  measure = "mean",
  #tax_empty = "remove",
  #order_x_by = c("Control","DMSO","Ampicillin","Neomycin","Rifampicin","Streptomycin","Mix"),
  showRemainingTaxa = TRUE,
  round = 1,
  #min_abundance = 0,
  color_vector = viridis(n = 3, alpha = 0.95, direction = -1, begin = 0.5, end = 1, option = "A"),
  #color_vector = c("black","#FFF000","#FF8D2E","#FF1616"),
  #plot_colorscale = "sqrt",
  plot_legendbreaks = c(10,20,30,40,50,100),
  #color_vector = viridis(n = 2, alpha = 1, direction = -1, begin = 0.7, end = 0.99, option = "F"),
  #plot_legendbreaks = c(0,10,20,30,40,50,60,70,80,90,100),
  #min_abundance = 1,
  #max_abundance = 45
  normalise = T,
  plot_values = T
)
heatorder

dev.off() 


ord <- amp_ordinate(
  pca1,
  type = "RDA",
  distmeasure = "hellinger",
  sample_color_by = "Group",
  sample_colorframe = T,
  sample_colorframe_label = "Group",
  filter_species = 0,
  transform = "Hellinger"
  
  
)+ theme(legend.position = "blank")
ord





pdf("RDA_ord.pdf", width = 8, height = 8)

ordcca <- amp_ordinate(
  pca1,
  type = "RDA",
  constrain = c("Time","Temperature"),
  sample_color_by = "Group",
  sample_colorframe = T,
  sample_colorframe_label = "Group",
  transform = "log",
  detailed_output = F,
  filter_species = 0,
  print_caption = T
  
)
ordcca

dev.off() 







boxy <- amp_boxplot(
  pca1,
  group_by = "Group",
  tax_aggregate = "Family",
  tax_show = 15,normalise = T
  
)
boxy


pdf("group_order_heat.pdf", width = 12, height = 6)
heatorder <- amp_heatmap(
  data = pca1,
  tax_aggregate = "Order",
  tax_show = 14,
  group_by = "AB",
  facet_by = "AType",
  #order_x_by = c("Control","DMSO","Ampicillin","Neomycin","Rifampicin","Streptomycin","Mix"),
  showRemainingTaxa = TRUE,
  round = 1,
  color_vector = viridis(n = 2, alpha = 1, direction = -1, begin = 0.7, end = 0.99, option = "F"),
  
  plot_legendbreaks = c(1,25,50),
  min_abundance = 1,
  max_abundance = 45
)
heatorder

dev.off() 


pdf("all_heat.pdf", width = 36, height = 6)


heatgen <- amp_heatmap(
  data = pca1,
  tax_aggregate = "Order",
  tax_show = 14,
  #group_by = "Exp",
  #tax_empty = "remove",
  #facet_by = "AType",
  showRemainingTaxa = TRUE,
  round = 1,
  color_vector = viridis(n = 2, alpha = 1, direction = -1, begin = 0.7, end = 0.99, option = "F"),
  plot_legendbreaks = c(0,50,100),
  min_abundance = 0.01,
  max_abundance = 95
)
heatgen

dev.off() 


d <- amp_ordinate(
  data = pca1,
  type = "nmds",
  distmeasure = "bray",
  #filter_species = 0,
  #distmeasure = "none",
  transform = "none",
  sample_color_by = "AB",
  sample_colorframe = TRUE,
  sample_colorframe_label = "AB"
  #sample_shape_by = "AConc"
)

d

pcaasv <- asvtab[,-1]
pcaasv <- pcaasv[,1:77]

pcaasv1 <- princomp(pcaasv)
summary(pcaasv1)


pac <- adonis2(t(pcaasv)~Time+Temperature,smeta_trunc,method = "bray")
pac


library(phyloseq)

asvtab1 <- asvtab[,1:78]
rownames(asvtab1)<-asvtab1$ASV
asvtab1<-asvtab1[,-1]
asvtab1 <- otu_table(asvtab1, taxa_are_rows = T)
taxa <- asvtab[,79:ncol(asvtab)]
taxa<-tax_table(taxa)
microbiome <- merge_phyloseq(asvtab1, taxa, smeta_trunc)

rank_names(microbiome)
#sample_variables(microbiome)
sample_data(microbiome)

any(taxa_sums(microbiome) == 0)
sum(taxa_sums(microbiome) == 0)

topotus = names(sort(taxa_sums(microbiome), TRUE)[1:25])
taxtab = cbind(tax_table(microbiome), Family = NA)

taxtab[topotus, "Family"] <- as(tax_table(microbiome)[topotus, "ta4"], 
                                "character")
tax_table(microbiome) <- tax_table(taxtab)
microbiome <- transform_sample_counts(microbiome, function(x) 100 * x/sum(x))
microbiomeprune <- prune_taxa(topotus, microbiome)

dat.dataframe = psmelt(microbiomeprune)
#dat.agr = aggregate(Abundance~AType+AB+AConc, data=dat.dataframe, FUN=mean)

#Absolute
#ggplot(dat.dataframe, aes(x=AB, y=Abundance, fill)) + geom_bar(stat="identity", position="stack") + facet_grid(~AType, scale="free") + labs(colour = "Rank5")

#View(dat.dataframe)
table(dat.dataframe$Family)
dat.dataframe<- left_join(dat.dataframe,smeta_trunc)


pdf("Boxplot_replicates.pdf", width = 9, height = 6)
BOX <-  ggplot(dat.dataframe, aes(x=reorder(Customer.id,Group), y=Abundance, fill = ta3)) + 
  geom_bar(stat="identity", position="fill") + 
  #facet_grid(cols = vars(Time)) + 
  #scale_color_viridis(discrete = TRUE, option = "C") +
  #scale_fill_viridis(discrete = TRUE) +
  # scale_fill_discrete(name = "Order", labels = dat.dataframe$family19)
  theme(axis.text.x = element_text(angle = 45))


BOX
dev.off()  


############ASV Distribution###############
sample_metadata$Label <- reorder(sample_metadata$AB,sample_metadata$Order)
sample_metadata$LabelAType <- reorder(sample_metadata$AType,sample_metadata$Order)

ggplot(sample_metadata, aes (x=Label, y=ASVs, fill=LabelAType)) +
  geom_boxplot() +
  scale_fill_brewer(palette = "Pastel1") +
  geom_point(position=position_jitterdodge(jitter.width=0.5, dodge.width = 0.3, seed = 333)) +
  theme_classic()
sample_metadata$AB


############Faith Diversity Boxplot###############

fpd <- read.csv("table/alpha-diversity.tsv",sep = "\t", header = TRUE)
fpd$sample.id <- fpd$X 
fpd <- fpd[,-1]

fpd <- left_join(fpd,sample_metadata)

sample_metadata$Label <- reorder(sample_metadata$AB,sample_metadata$Order)
sample_metadata$LabelAType <- reorder(sample_metadata$AType,sample_metadata$Order)

ggplot(fpd, aes (x=Group, y=faith_pd, fill=Group)) +
  geom_boxplot() +
  scale_fill_brewer(palette = "Pastel1") +
  geom_point(position=position_jitterdodge(jitter.width=0.5, dodge.width = 0.3, seed = 333)) +
  theme_classic()
sample_metadata$AB

pdf("faith.pdf",width=6.5,height = 5)
ggplot(fpd, aes (x=Group, y=faith_pd, fill=Group)) +
  geom_boxplot() +
  scale_fill_brewer(palette = "Pastel1") +
  geom_point(position=position_jitterdodge(jitter.width=0.5, dodge.width = 0.3, seed = 333)) +
  theme_classic()
dev.off()



##########ANCOM VENN DIAGRAM###############
library(ComplexUpset)
library(ggVennDiagram)



setwd("~/Documents/terminal_env/coldstress/")

vn <- read.csv("venn_coldstress.csv")
table(vn$Condition)

vn_list <- list("1_0" = vn$Bacteria[grep("1_0",vn$Condition)],
                  "1_10" = vn$Bacteria[grep("1_10",vn$Condition)],
                  "1_20" = vn$Bacteria[grep("1_20",vn$Condition)],
                  "7_0" = vn$Bacteria[grep("7_0",vn$Condition)],
                  "7_10" = vn$Bacteria[grep("7_10",vn$Condition)],
                  "7_20" = vn$Bacteria[grep("7_20",vn$Condition)]
                  )


abc_venn = (
  ggVennDiagram(vn_list,
                force_upset = T)
  #+ coord_fixed()
  #+ theme_bw()
  #+ geom_text()
  #+ geom_venn_circle(vn_list,radius = 1.75)
  #+ scale_fill_manual(values=c("blue","yellow","red"), aesthetics = c("color", "fill"))
  #+ geom_venn_label_set(cassrng[1:3], aes(label=region))
  #+ geom_venn_label_region(
  #  cassrng[1:3], aes(label=size),
  #  outwards_adjust=2,
  #  position=position_nudge(y=0.5))
  #+ geom_venn_region(data=cassrng[1:3]#, resolution = 600
  )
  

abc_venn



