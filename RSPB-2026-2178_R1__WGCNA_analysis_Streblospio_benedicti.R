# WGCNA analysis for RSPB-2026-2178.R1
# Main --------------------------------------------------------------------
setwd("path/to/data/")
library(tidyverse)

# WGCNA Central Hypothesis:
# Genes with similar expression patterns are of interest because they may be
# - tightly co-regulated
# - functionally related
# - members of the same or similar regulatory pathway

# Metadata ----------------------------------------------------------------
# Read in metadata
data.meta <- utils::read.table(file = "Master_metadata.txt", header = TRUE, sep = "\t")
# Trim metadata to project metadata
data.meta <- data.meta[data.meta$Project == "timecourse",]
# Set factor levels of metadata categories
data.meta$sampleName <- as.character(data.meta$sampleName)
data.meta$sampleID <- as.character(paste(data.meta$sampleName, data.meta$Replicate, data.meta$seq_Run, sep = "_"))
data.meta$Generation <- factor(data.meta$Generation, levels = c("P0", "F1"))
data.meta$Genotype <- factor(data.meta$Genotype, levels = c("PP", "LL", "PL", "LP"))
data.meta$crossID <- factor(data.meta$crossID, levels = unique(data.meta$crossID))
data.meta$TissueType <- factor(data.meta$TissueType, levels = c("16cell", "blastula", "gastrula", "prototroch", "swimming", "1week"))
data.meta$seq_Run <- factor(data.meta$seq_Run, levels = unique(data.meta$seq_Run))
data.meta$multiFactor <- factor(paste(data.meta$Genotype, data.meta$TissueType, sep = "_"))
# Check to make sure all required files are present in the data directory
files <- list.files(path = "transcripts_sf/")
if(any(!data.meta$fileName %in% files)) {
  warning("Some expected data files are missing. Please check that all input files are present in 'transcripts_sf/'.")
  warning(paste0("\nFiles missing: ", data.meta$fileName[!(data.meta$fileName %in% files)]))
} else { print("All expected input files are present") }
data.meta <- data.meta[data.meta$fileName %in% files,]

# Gene Annotations --------------------------------------------------------
library(ape)
# Import Streblospio benedicti reference annotations
annotations.file <- ape::read.gff(file = "Genome_assm2.annotated.gff", GFF3 = TRUE)
annotations.gene <- dplyr::filter(annotations.file, annotations.file$type == "gene")
annotations.gene <- tidyr::separate(data = annotations.gene, col = attributes, into = c("ID","attributes"), sep = ";", extra = "merge")
annotations.gene$ID <- sub(pattern = "ID=", replacement = "", x = annotations.gene$ID)
annotations.gene$gene.id <- str_extract(string = annotations.gene$attributes, pattern = "gene_id=\".{5,}\"$")
annotations.gene$gene.id <- gsub(pattern = "\"", x = sub(pattern = "gene_id=", replacement = "", x = annotations.gene$gene.id), replacement = "")
annotations.df <- data.frame("ID" = annotations.gene$ID, "gene" = annotations.gene$gene.id)
annotations.tx <- dplyr::filter(annotations.file, grepl("mRNA|tRNA", annotations.file$type))
annotations.tx <- tidyr::separate(data = annotations.tx, col = attributes, sep = ";",fill = "right", into = c("ID", "Parent", NA))

# TxImport ----------------------------------------------------------------
library(tximport)
# Make a transcript to gene mapping database for TxImport.
tx2gene.df <- data.frame("tx" = stringr::str_remove(string = annotations.tx$ID, pattern = "ID="), "gene" = stringr::str_remove(string = annotations.tx$Parent, pattern = "Parent="))
# Import transcript expression data from Salmon (mapper) using TxImport.
tximported <- tximport(files = paste0("transcripts_sf/", data.meta$fileName),
                       type = "salmon", txIn = TRUE, txOut = FALSE,
                       countsFromAbundance = "lengthScaledTPM", tx2gene = tx2gene.df)
colnames(tximported[["counts"]]) <- data.meta$sampleID

# Count Matrix ------------------------------------------------------------
# Build initial count matrix
Count.Matrix.raw <- as.data.frame(tximported[["counts"]])
# Combine any technical replicates by taking the mean of count estimates across replicates for each sample
replicated <- data.meta$sampleName[data.meta$Replicate > 1]
for (i in seq_along(replicated)){
  replicates <- data.meta$sampleID[data.meta$sampleName %in% replicated[i]]
  Count.Matrix.raw[,replicates[1]] <- base::rowMeans(Count.Matrix.raw[,colnames(Count.Matrix.raw) %in% replicates])
  Count.Matrix.raw <- Count.Matrix.raw[!colnames(Count.Matrix.raw) %in% replicates[2:length(replicates)]]
}
# Round count estimates to nearest integer
Count.Matrix.raw <- round(Count.Matrix.raw, digits = 0)

# Sample Filtering --------------------------------------------------------
# Remove samples with unexpectedly low total sequencing reads
Count.Matrix.filter <- Count.Matrix.raw[, colSums(Count.Matrix.raw) > 2000000]
# Fix swapped sample adapters (verified accident)
Count.Matrix.filter[,c("BayPP_swimming_1_tc1","BayYY_gastrula_1_tc1")] <- Count.Matrix.filter[,c("BayYY_gastrula_1_tc1","BayPP_swimming_1_tc1")]
# Other poorly sequenced samples
poor_samples <- c("BayXX_swimming_1_tc1", "BayOO_16cell_1_tc2", "BayVV_16cell_1_tc2", "LBnewO_blastula_1_tc1")
# Remove from Count Matrix
Count.Matrix.filter <- Count.Matrix.filter[, !colnames(Count.Matrix.filter) %in% poor_samples]
# Remove the filtered samples from the metadata data-frame
data.meta.trim <- data.meta[data.meta$sampleID %in% colnames(Count.Matrix.filter),]
if(ncol(Count.Matrix.filter) != nrow(data.meta.trim)) { warning("data.meta.trim has samples that are not present in Count.Matrix.filter")}
# Make a Count Matrix without F1 samples (they will not be needed for this analysis; Note: remove these from import eventually)
Count.Matrix.filter <- Count.Matrix.filter[,colnames(Count.Matrix.filter) %in% data.meta.trim$sampleID[data.meta.trim$Generation == "P0"]]
data.meta.trim <- data.meta.trim[data.meta.trim$Generation == "P0",]

# Data Normalization ------------------------------------------------------
library(DESeq2)
data.meta.trim$multiFactor <- factor(paste(data.meta.trim$Genotype, data.meta.trim$TissueType, sep = "_"))
DataSet <- DESeqDataSetFromMatrix(countData = Count.Matrix.filter, colData = data.meta.trim, design = ~ multiFactor)
dds <- DESeq(DataSet)
normalized_counts <- counts(dds, normalized = TRUE)

# WGCNA Set-up ------------------------------------------------------------
#BiocManager::install("WGCNA")
#BiocManager::install('flashClust')
library(WGCNA)
library(flashClust)

# WGCNA Expression Data ---------------------------------------------------
# Set up the required data objects for WGCNA
expression.data <- as.data.frame(t(normalized_counts))
colnames(expression.data) <- rownames(normalized_counts)

# WGCNA Gene and Sample Filtering ----------------------------------------
# Gene & Sample filtering
gsg <- WGCNA::goodSamplesGenes(expression.data)
if (!gsg$allOK) {
  if (sum(!gsg$goodGenes)>0) {
    printFlush(paste0(sum(!gsg$goodGenes), " Outlier genes identified and removed"))
    #printFlush(paste("Removing genes:", paste(names(expression.data)[!gsg$goodGenes], collapse = ", "))); #Identifies and prints outlier genes
  }
  if (sum(!gsg$goodSamples)>0) {
    printFlush(paste0(sum(!gsg$goodSamples), " Outlier samples identified and removed"))
    printFlush(paste("Removing samples:", paste(rownames(expression.data)[!gsg$goodSamples], collapse = ", "))); #Identifies and prints outlier samples
  }
  expression.data <- expression.data[gsg$goodSamples == TRUE, gsg$goodGenes == TRUE] # Removes the offending genes and samples from the data
}

sampleTree <- hclust(dist(expression.data), method = "average") #Clustering samples based on distance
#Setting the graphical parameters
par(cex = 0.5);
par(mar = c(0,4,2,0))
#Plotting the cluster dendrogram
plot(sampleTree, main = "Sample clustering to detect outliers", sub="", xlab="", cex.lab = 1.5, cex.axis = 1.5, cex.main = 2)
#draw on line to show cutoff height
abline(h = 2.1e+5, col = "red");

# Remove outlier samples
cut.sampleTree <- cutreeStatic(sampleTree, cutHeight = 2.1e+5, minSize = 10)
expression.data <- expression.data[cut.sampleTree==1,]
data.meta.trim <- data.meta.trim[data.meta.trim$sampleID %in% rownames(expression.data), ]

# Estimating spt ----------------------------------------------------------
spt <- pickSoftThreshold(expression.data)
par(mar=c(1,1,1,1))
plot(spt$fitIndices[,1],spt$fitIndices[,2],
     xlab="Soft Threshold (power)",ylab="Scale Free Topology Model Fit,signed R^2",type="n",
     main = paste("Scale independence"))
text(spt$fitIndices[,1],spt$fitIndices[,2],col="red")
abline(h=0.80,col="red")
par(mar=c(1,1,1,1))
plot(spt$fitIndices[,1], spt$fitIndices[,5],
     xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n",
     main = paste("Mean connectivity"))
text(spt$fitIndices[,1], spt$fitIndices[,5], labels= spt$fitIndices[,1],col="red")
# You can determine the soft power threshold should be set to 11 as it is the
# threshold that retains the highest mean connectivity while reaching an R^2 value above 0.80.

# Adjacency ---------------------------------------------------------------
# This function calculates the similarity measurement and transforms the
# similarity by the adjacency function and generates a weighted network adjacency matrix.
softPower <- 8
adjacency <- adjacency(expression.data, power = softPower)

# Dissimilarity -----------------------------------------------------------
# Once the network is constructed, you can begin to extract some meaningful
# relationships. You can use hierarchical clustering yet again to cluster the
# network into modules. In order to utilize the clustering functions in R you
# must transform the adjacency matrix into measures of gene dissimilarity
# (distance of a gene from every other gene in the system). The Topological
# Overlap Matrix (TOM)-based dissimilarity is preferentially used over
# dissimilarity based on correlation coefficients because TOM-based
# dissimilarity generates more distinct modules.
# To convert the adjacency matrix into a TOM similarity matrix we can call
# the WGCNA function TOMsimilarity().
# TOM similarity matrix
TOM <- TOMsimilarity(adjacency)
# To convert this matrix into a dissimilarity matrix you can subtract the TOM object from 1.
TOM.dissimilarity <- (1 - TOM)

# Hierarchical Clustering Analysis ----------------------------------------
# The dissimilarity/distance measures are then clustered using linkage
# hierarchical clustering and a dendrogram (cluster tree) of genes is constructed.
geneTree <- hclust(as.dist(TOM.dissimilarity), method = "average")
sizeGrWindow(12,9)
plot(geneTree, xlab="", sub="", main = "Gene clustering on TOM-based dissimilarity",
     labels = FALSE, hang = 0.04)

# To identify modules from this gene dendrogram, you can use the
# cutreeDynamic() function. This will allow you to set a minimum cluster size.
# For genomic data like this it is more beneficial to set minimum module sizes
# relatively high as you are working with high loads of data. The authors of
# WGCNA recommend to start at a minClusterSize = 30.
Modules <- cutreeDynamic(dendro = geneTree, method = "hybrid", distM = TOM.dissimilarity, deepSplit = 3, pamRespectsDendro = FALSE, minClusterSize = 10, cutHeight = 0.95)
table(Modules)

# Here you can see 62 modules were created. The Label 0 Module is reserved
# for unassigned genes (genes that do not fit in any module).
ModuleColors <- labels2colors(Modules) #assigns each module number a color
#table(ModuleColors) #returns the counts for each color (aka the number of genes within each module)
#plots the gene dendrogram with the module colors
plotDendroAndColors(geneTree, ModuleColors,"Module",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05,
                    main = "Gene dendrogram and module colors")

# Module Eigengene Identification -----------------------------------------
# A ME (Module Eigengene) is the standardized gene expression profile for a
# given module. To identify the Module Eigengene you can call on the expression
# data into the moduleEigengenes() function.
MElist <- moduleEigengenes(expression.data, colors = ModuleColors)
MEs <- MElist$eigengenes

# Module Merging ----------------------------------------------------------
# To further condense the clusters (branches) into more meaningful modules you
# can cluster modules based on pairwise eigengene correlations and merge the
# modules that have similar expression profiles. In order to do cluster analysis
# you must first find a measurement of dissimilarity (distance) between module
# eigengenes. However, because there are missing values present in the input
# variable, you will need to add an argument use= "complete". This command
# removes rows of the matrix which have NA values. Removing these NAs allows
# ME.dissimilarity to run. This may or may not be necessary depending on your data set.
ME.dissimilarity = 1-cor(MElist$eigengenes, use="complete") #Calculate eigengene dissimilarity
# Now, using the new found measurements of dissimilarity, you can construct a
# cluster tree. You will also be adding a line at the height of .25. This
# height corresponds to a correlation of over 75%. Any branches below this
# line are more than 75% related, and you will thus be merging them!
METree = hclust(as.dist(ME.dissimilarity), method = "average") #Clustering eigengenes
par(mar = c(0,4,2,0)) #seting margin sizes
par(cex = 0.6);#scaling the graphic
plot(METree)
abline(h=.1, col = "red") #a height of .25 corresponds to correlation of .75
# This figure shows all of the modules which are more than 75% similar.
# For example you can see that MEcyan and MEpurple are more than 75% similar.
# Now you can merge these two modules, and others like them using mergeCloseModules().
# Specify the desired cutHeight threshold for module merging (lower values = less stringent merging)
cutHeight <- 0.2
merge <- mergeCloseModules(expression.data, ModuleColors, cutHeight = cutHeight)
# The merged module colors, assigning one color to each module
mergedColors = merge$colors
# Eigengenes of the new merged modules
mergedMEs = merge$newMEs
# The similar modules are now merged! Let's compare them with the original modules by creating another dendrogram.
plotDendroAndColors(geneTree, cbind(ModuleColors, mergedColors),
                    c("Original Module", "Merged Module"),
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05,
                    main = "Gene dendrogram and module colors for original and merged modules")

# External Trait Matching -------------------------------------------------
# Once you have constructed the network (the adjacency matrix) and divided it
# into meaningful modules, you can begin to relate the network to external traits.
# The only trait I have information for is binary: Planktotrophic or Lecithotrophic.
allTraits <- data.meta.trim[, c(14,5,8)]
Samples <- rownames(expression.data)
traitRows <- match(Samples, allTraits$sampleID)
datTraits <- allTraits[traitRows, -1]
rownames(datTraits) <- allTraits[traitRows, 1]
# Need to convert these non-numeric factor levels to numeric data
datTraits$Genotype <- ifelse(datTraits$Genotype == "PP", 0, 1)
datTraits <- datTraits[,1, drop=FALSE]

# Module-Trait associations -----------------------------------------------
# First, you will quantify the association between the expression profile and
# a particular trait of interest by calculating the correlation of the trait
# with previously identified module eigengenes. This pairwise correlation is
# known as the eigengene gene significance.
# Define numbers of genes and samples
nGenes = ncol(expression.data)
nSamples = nrow(expression.data)
module.trait.correlation = cor(mergedMEs, datTraits, use = "p") #p for pearson correlation coefficient
module.trait.Pvalue = corPvalueStudent(module.trait.correlation, nSamples) #calculate the p-value associated with the correlation
# Once you have the gene signficance and the corresponding p-value for all
# modules and traits, you can create a graphical representation (module-trait
# heatmap) that will be helpful to neatly visualize the module-trait relationships.
# Will display correlations and their p-values
textMatrix = signif(module.trait.Pvalue, 1)
dim(textMatrix) = dim(module.trait.correlation)
par(mar = c(5, 11, 3, 1))
# Display the correlation values within a heatmap plot
labeledHeatmap(Matrix = module.trait.correlation,
               xLabels = names(datTraits), yLabels = names(mergedMEs),
               colorLabels = FALSE,
               colors = blueWhiteRed(50),
               textMatrix = textMatrix,
               setStdMargins = FALSE,
               cex.text = 0.5,
               zlim = c(-1,1),
               main = paste("Module-trait relationships"))
# Each row corresponds to a module eigengene, and the columns correspond to
# a trait. Each cell contains a p-value and correlation. Those with strong
# positive correlations are shaded a darker red while those with stronger
# negative correlations become more blue.

# Target Gene Identification ----------------------------------------------
# You can use the gene significance along with the genes intramodular
# connectivity to identify potential target genes associated with a particular
# trait of interest. For this analysis weight will be the clinical trait.
# The module membership/intramodular connectivity is calculated as the
# correlation of the eigengene and the gene expression profile. This quantifies
# the similarity of all genes on the array to every module.
# Define variable Genotype containing the Genotype column of datTrait
Genotype = as.data.frame(datTraits$Genotype)
names(Genotype) = "Genotype"
modNames = substring(names(mergedMEs), 3) #extract module names
#Calculate the module membership and the associated p-values
geneModuleMembership = as.data.frame(cor(expression.data, mergedMEs, use = "p"))
MMPvalue = as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), nSamples))
names(geneModuleMembership) = paste("MM", modNames, sep="")
names(MMPvalue) = paste("p.MM", modNames, sep="")
#Calculate the gene significance and associated p-values
geneTraitSignificance = as.data.frame(cor(expression.data, Genotype, use = "p"))
GSPvalue = as.data.frame(corPvalueStudent(as.matrix(geneTraitSignificance), nSamples))
names(geneTraitSignificance) = paste("GS.", names(Genotype), sep="")
names(GSPvalue) = paste("p.GS.", names(Genotype), sep="")
GSPvalue$GeneID <- rownames(GSPvalue)
GSPvalue <- GSPvalue[order(GSPvalue$p.GS.Genotype, decreasing = FALSE),c(2,1)]
# Adding annotations
GSPvalue$Annotation <- ""
for(i in 1:nrow(GSPvalue)){
  GSPvalue$Annotation[i] <- annotations.df$gene[grepl(GSPvalue$GeneID[i], annotations.df$ID)]
}
write.table(GSPvalue, file = "Genes_associated_Genotype_WGCNA.txt", quote = F, sep = "\t", row.names = F, col.names = T)
write.table(MMPvalue, file = "Genes_associated_Modules_WGCNA.txt", quote = F, sep = "\t", row.names = T, col.names = T)

# Three chitin synthase genes have been identified.
chs_genes <- c("chsT2B" = "Sbene_G12848", "chsT2C" = "Sbene_G00279", "cshT1" = "Sbene_G21331")
chs_summary <- data.frame("GeneID" = chs_genes, "Name" = names(chs_genes), "p_correlation" = 0, "gene_correlation" = 0, "ModuleColor" = NA, "Module_correlation" = 0, "Module_p" = 0)
for(i in 1:3){
  chs_summary$p_correlation[i] <- GSPvalue$p.GS.Genotype[grepl(pattern = chs_summary$GeneID[i], GSPvalue$GeneID)]
  chs_summary$gene_correlation[i] <- round(geneTraitSignificance$GS.Genotype[grepl(pattern = chs_summary$GeneID[i], rownames(geneTraitSignificance))], digits = 3)
  index <- grepl(pattern = chs_summary$GeneID[i], rownames(geneModuleMembership))
  chs_summary$ModuleColor[i] <- mergedColors[index]
  chs_summary$Module_correlation[i] <- round(module.trait.correlation[grepl(pattern = paste0("ME",chs_summary$ModuleColor[i], "E"), paste0(rownames(module.trait.correlation), "E"))], digits = 3)
  chs_summary$Module_p[i] <- round(module.trait.Pvalue[grepl(pattern = paste0("ME",chs_summary$ModuleColor[i], "E"), paste0(rownames(module.trait.Pvalue), "E"))], digits = 3)
}
print(chs_summary)

all_genes <- rownames(geneModuleMembership)
genes_summary <- data.frame("GeneID" = all_genes, "ModuleColor" = NA, "Membership_p" = NA)
for(i in 1:length(all_genes)){
  gene.index <- grepl(pattern = genes_summary$GeneID[i], rownames(geneModuleMembership))
  genes_summary$ModuleColor[i] <- mergedColors[gene.index]
  module.index <- grepl(pattern = paste0("^", genes_summary$ModuleColor[i], "$"), sub("^p.MM", "", colnames(MMPvalue)))
  if(sum(module.index) > 1){
    stop("Error: More than 1 module matched.")
  }
  genes_summary$Membership_p[i] <- MMPvalue[gene.index, module.index]
}
genes_summary$Membership_p <- round(genes_summary$Membership_p, digits = 5)
# Import Specific Expression results from TC project
x <- read.table(file = file.choose(), header = TRUE, sep = "\t")
genes_summary$SpecificExpression <- FALSE
for(i in 1:nrow(genes_summary)){
  id <- genes_summary$GeneID[i]
  if(any(x$GeneID == id)){
    genes_summary$SpecificExpression[i] <- x$Expressed[x$GeneID == id]
  } else {
    next()
  }
}
genes_summary_sorted <- genes_summary %>% arrange(desc(SpecificExpression), ModuleColor)
print(genes_summary)
write.table(file = "Module_genes_m-specific_status.txt", x = genes_summary_sorted, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)

# Using the gene significance you can identify genes that have a high significance for Genotype.
# Using the module membership measures you can identify genes with high module membership in interesting modules.
# As an example, you can look at the darkolivegreen module as it has the
# highest significant association with Genotype (developmental mode).
# Plot a scatter plot of gene significance vs. module membership in the darkolivegreen module.
ModuleInf.df <- data.frame("p" = module.trait.Pvalue[,1], "cor" = module.trait.correlation[,1])
rownames(ModuleInf.df) <- gsub(rownames(ModuleInf.df), pattern = "ME", replacement = "")
ModuleInf_neg.df <- ModuleInf.df[ModuleInf.df$cor < 0,]
ModuleInf_neg.df <- ModuleInf_neg.df[order(ModuleInf_neg.df$p, decreasing = F),]
ModuleInf_neg.df <- ModuleInf_neg.df[ModuleInf_neg.df$p <= 0.05, ]
module <- chs_summary$ModuleColor[1]
par(mar=c(1,1,3,1))
column = match(module, modNames)
moduleGenes = mergedColors==module
verboseScatterplot(abs(geneModuleMembership[moduleGenes,column]),
                   abs(geneTraitSignificance[moduleGenes,1]),
                   xlab = paste("Module Membership in", module, "module"),
                   ylab = "Gene significance for Genotype",
                   main = paste("Module membership vs. gene significance\n"),
                   cex.main = 1.2, cex.lab = 1.2, cex.axis = 1.2, col = module)
moduleGenes <- rownames(geneModuleMembership)[mergedColors==module]
moduleEGene <- moduleGenes[which.max(geneModuleMembership[moduleGenes,column])]
moduleGenes_annotations <- data.frame("Gene" = moduleGenes, annotation = "")
for(i in 1:nrow(moduleGenes_annotations)){
  moduleGenes_annotations$annotation[i] <- annotations.df$gene[grepl(moduleGenes_annotations$Gene[i], annotations.df$ID)]
}
write.table(moduleGenes_annotations, file = paste0("Genes_mod", module, "_WGCNA.txt"), quote = F, sep = "\t", row.names = F, col.names = F)
# The darkolivegreen gene significance and module membership have a positive
# correlation of .49 with a very significant p-value. This indicates that the
# genes that are highly significantly associated with the trait (high gene
# significance) are also the genes that are the most connected within their
# module (high module membership). Therefore genes in the darkolivegreen
# module could be potential target genes when looking at Genotype.

# Gene expression over time -----------------------------------------------
# Function to plot individual genes over time in P and L samples
plot.geneTC <- function(gene_ID, ds.object=expression.data, metadata=data.meta.trim){
  time_points <- c(1, 2, 3, 4, 5, 6)
  names(time_points) <- levels(metadata$TissueType)
  tc_gene.df <- data.frame("norm_counts" = expression.data[, gene_ID])
  tc_gene.df$TissueType <- time_points[metadata$TissueType[grepl("^LL$|^PP$", metadata$Genotype, perl=T)]]
  tc_gene.df$Genotype <- metadata$Genotype[grepl("^LL$|^PP$", metadata$Genotype, perl=T)]
  colors.streb <- c("PP" = "forestgreen", "LL" = "darkorange1")
  d <- ggplot(data = tc_gene.df, mapping = aes(x = TissueType, y = norm_counts, col = Genotype)) +
    #geom_point() +
    geom_smooth(method = "loess", formula = y ~ x) +
    scale_x_continuous(name = "Time Point",
                       breaks = time_points,
                       labels = levels(metadata$TissueType),
                       limits = c(0.9, 6.1)) +
    scale_y_continuous(name = paste0("Normalized Counts [", gene_ID, "]")) +
    scale_color_manual(values = colors.streb[1:2])+
    theme(legend.position = "none")
  return(d)
}

# Check Genes Expression over time ----------------------------------------
for(i in seq_along(moduleGenes)) {
  name <- paste0(module, "_", moduleGenes[i], "_geneTC_plot.png")
  png(filename = paste0("GeneTC_plots/", name), res = 250, width = 4, height = 3, units = "in")
  plot(plot.geneTC(gene_ID = moduleGenes[i]))
  dev.off()
}
x<-plot.geneTC(gene_ID = "Sbene_G00279")
x2<-plot.geneTC(gene_ID = "Sbene_G12848")
x3<-plot.geneTC(gene_ID = "Sbene_G21331")
# for CZ
x4<-plot.geneTC(gene_ID = "Sbene_G06578")
x5<-plot.geneTC(gene_ID = "Sbene_G06639")
ggsave(filename = "Sbene_G06639_expr.png",plot = x5, device = "png", dpi = 1000)
annotations.gene[annotations.gene$ID %in% moduleGenes,c("ID", "gene.id")]

# topGO prep --------------------------------------------------------------
# GO id mappings to genes
annotation_results <- read.table(file = "Project_Data/all_genes_functional_annotations_filtered.txt", header = T, sep = "\t", fill = NA)
annotation_results$gene_id <- paste0(annotation_results$gene_id, "E")
annotation_results <- annotation_results[!is.na(annotation_results$GO_IDs), c("gene_id", "GO_IDs")]
gene_2_GO <- str_split(annotation_results$GO_IDs, pattern = "; ")
names(gene_2_GO) <- annotation_results$gene_id
# Gene 'universe'
geneList <- paste0(rownames(Count.Matrix.raw)[paste0(rownames(Count.Matrix.raw), "E") %in% names(gene_2_GO)], "E")
names(geneList) <- geneList
geneList[geneList] <- FALSE
geneList <- as.factor(geneList)

# topGO application -------------------------------------------------------
library("topGO")
for(i in seq_along(chs_summary$ModuleColor)){
  module <- chs_summary$ModuleColor[i]
  moduleGenes <- rownames(geneModuleMembership)[mergedColors==chs_summary$ModuleColor[i]]
  module_geneList <- geneList
  module_geneList <- names(geneList) %in% paste0(moduleGenes, "E")
  names(module_geneList) <- names(geneList)
  module_geneList <- module_geneList*1
  module_geneList <- factor(module_geneList, levels = c(0,1))
  GOdata_module <- new('topGOdata', ontology='BP', allGenes = module_geneList, annot = annFUN.gene2GO, gene2GO = gene_2_GO)
  module_weighted_fisher_results <- runTest(GOdata_module, algorithm = 'weight01', statistic = 'fisher')
  module_GO <- usedGO(GOdata_module)
  module_GO_results <- GenTable(GOdata_module, weightFisher = module_weighted_fisher_results, orderBy = 'weightFisher', topNodes = length(module_GO), numChar = 9999)
  write.table(x = module_GO_results[module_GO_results$weightFisher < 0.5,], file = paste0("CHS_gene_", chs_summary$GeneID[i], "_module_", module, "_bioProcess_GO_enrichment_table.txt"), quote = F, col.names = T, row.names = F, sep = "\t")
  module_GOids <- module_GO_results[module_GO_results$weightFisher < 0.5, c("GO.ID")]
  write.table(x = module_GOids, file = paste0("CHS_gene_", chs_summary$GeneID[i], "_module_", module, "_bioProcess_GO_IDs.txt"), row.names = F, col.names = F, quote = F)
}

# Differential expression contrasts --------------------------------------
print(chs_summary)
data.meta.trim$multiFactor <- factor(paste(data.meta.trim$Genotype, data.meta.trim$TissueType, sep = "_"))
DataSet <- DESeqDataSetFromMatrix(countData = t(expression.data), colData = data.meta.trim, design = ~ multiFactor)
dds <- DESeq(DataSet)
res <- list()
# Individual time-point contrast between PP and LL
res$sixteencell_PPvLL <- results(dds, contrast = c("multiFactor", "LL_16cell", "PP_16cell"), alpha = 0.05)
res$blastula_PPvLL <- results(dds, contrast = c("multiFactor", "LL_blastula", "PP_blastula"), alpha = 0.05)
res$gastrula_PPvLL <- results(dds, contrast = c("multiFactor", "LL_gastrula", "PP_gastrula"), alpha = 0.05)
res$prototroch_PPvLL <- results(dds, contrast = c("multiFactor", "LL_prototroch", "PP_prototroch"), alpha = 0.05)
res$swimming_PPvLL <- results(dds, contrast = c("multiFactor", "LL_swimming", "PP_swimming"), alpha = 0.05)
res$oneweek_PPvLL <- results(dds, contrast = c("multiFactor", "LL_1week", "PP_1week"), alpha = 0.05)
res.filtered <- list()
for (i in seq_along(res)) {
  temp <- res[[i]]
  temp$use <- temp$baseMean > metadata(temp)$filterThreshold
  temp$filter <- ifelse(is.na(temp$padj), "ind_filtered", "Considered")
  temp$filter <- ifelse(temp$baseMean == 0, "zero_filtered", temp$filter)
  temp$significant <- (temp$padj < 0.05 & abs(temp$log2FoldChange) > log2(2))
  temp$GeneID <- rownames(temp)
  res.filtered[[names(res)[i]]] <- temp[grepl("Considered", temp$filter) & temp$use, ]
}
for(i in 1:6){
  print(res.filtered[[i]]$padj[grepl(pattern = "Sbene_G21331", rownames(res.filtered[[i]]))])
}
prototroch_p <- res.filtered[[4]]$padj[grepl(pattern = "Sbene_G21331", rownames(res.filtered[[4]]))]
swim_p <- res.filtered[[5]]$padj[grepl(pattern = "Sbene_G21331", rownames(res.filtered[[5]]))]
week_p <- res.filtered[[6]]$padj[grepl(pattern = "Sbene_G21331", rownames(res.filtered[[6]]))]
sprintf("%.7f", prototroch_p)
sprintf("%.7f", swim_p)
sprintf("%.7f", week_p)

# Network Visualization of Eigengenes -------------------------------------
# It is also possible to study the relationship among found modules. One way
# to do this is to quantify module similarity (adjacency) by calculating the
# pairwise correlation of representative eigengenes.
# You are able to generate a summary plot of the eigengene correlations using
# plotEigengeneNetworks(). To visualize how the trait fits into the eigengene
# network you can bind the trait data to the module eigengenes and argue the
# data frame to plotEigengeneNetworks() which will display the relationship on a heatmap.
# Add the weight to existing module eigengenes
MET = orderMEs(cbind(MEs, Genotype))
# Plot the relationships among the eigengenes and the trait
par(cex = 0.9)
plotEigengeneNetworks(MET, "", marDendro = c(0,4,1,2), marHeatmap = c(5,5,1,2), cex.lab = 0.8, xLabelsAngle = 90)
# With this heatmap you can identify groups of correlated eigengenes called
# meta modules. Modules with mutual correlations stronger than their
# correlation with the specified clinical trait would be grouped into a meta module.
# The plotEigengeneNetworks() function produces a dendrogram of eigengenes and
# the specified trait, as well as the corresponding eigengene heat map.
# You can separate the two using the following code:
# Plot the dendrogram
par(cex = 0.8)
plotEigengeneNetworks(MET, "Eigengene dendrogram", marDendro = c(0,3,2,0),
                      plotHeatmaps = FALSE)
# Plot the heatmap matrix (note: this plot will overwrite the dendrogram plot)
par(cex = 0.8, mar = c(1,1,1,1))
plotEigengeneNetworks(MET, "Eigengene adjacency heatmap", marHeatmap = c(6,6,2,2),
                      plotDendrograms = FALSE, xLabelsAngle = 90)
