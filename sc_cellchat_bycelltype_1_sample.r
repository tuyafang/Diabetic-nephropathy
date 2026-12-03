#!/usr/bin/env Rscript

### Set VERSION
VERSION <- "1.0.0"

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 1 && (args[1] == "-v" | args[1] == "--version")) {
  message("Version: \n\t", VERSION, "\n")
  quit(status = 0)
}

####################################################################################
### Copyright (C) 2019-2022 by ABLIFE
####################################################################################
# Name: single-cell pipeline
# Description: Single-cell analysis workflow using CellChat for cell-cell communication analysis
# Author: JUN LI
# Created: 2024-05-21
# Contact: junli@rxbio.cc
####################################################################################
### Change log
####################################################################################
# Date           Version       Author            ChangeLog

#####################################################################################
#####################################################################################
##### References
# https://htmlpreview.github.io/?https://github.com/jinworks/CellChat/blob/master/tutorial/CellChat-vignette.html
# https://htmlpreview.github.io/?https://github.com/sqjin/CellChat/blob/master/tutorial/Comparison_analysis_of_multiple_datasets.html
#####################################################################################




#####################################################################################
##### Parameter parsing
#####################################################################################
# Check the current script path on Windows
# script.dir <- dirname(sys.frame(1)$ofile)

library(tidyverse)
get_this_file <- function() {
  commandArgs() %>%
    tibble::enframe(name = NULL) %>%
    tidyr::separate(col = value, into = c("key", "value"), sep = "=", fill = "right") %>%
    dplyr::filter(key == "--file") %>%
    dplyr::pull(value)
}
script.dir <- get_this_file()

setwd("./")

suppressPackageStartupMessages(library(optparse)) ## Options
suppressPackageStartupMessages(library(futile.logger)) ## logger
suppressPackageStartupMessages(library("stats"))
suppressPackageStartupMessages(library(dplyr))
`%ni%` <- Negate(`%in%`)

library("ggplot2")
options(stringsAsFactors = FALSE)
library(grDevices)
library(gplots)
library(pheatmap)
library(Seurat)
library(patchwork)
library(SeuratWrappers)
library(cowplot)
library("future.apply")
suppressPackageStartupMessages(library(doParallel))
library(dplyr)
library(CellChat)
library(NMF)
library(ggalluvial)
library(ComplexHeatmap)

## Read parameters
option_list <- list(
  make_option(
    c("-n", "--ncpus"),
    action = "store",
    type = "integer",
    default = 5,
    help = "parallel run number of cores"
  ),
  make_option(
    c("--MaxMemMega"),
    action = "store",
    type = "integer",
    default = 80000,
    help = "Parallel Max Memory size megabytes"
  ),
  make_option(
    c("-i", "--infile"),
    action = "store",
    type = "character",
    help = "The cell analysis rds file"
  ),
  make_option(
    c("-g", "--groupname"),
    action = "store",
    type = "character",
    help = "The groupname name"
  ),
  make_option(
    c("-s", "--species"),
    action = "store",
    type = "character",
    default = "human",
    help = "human or mouse"
  ),
  make_option(
    c("-k", "--keep"),
    action = "store",
    type = "character",
    default = "",
    help = "ex: 3,5,7 clusters need to keep, default is all. "
  )
)
opt <- parse_args(OptionParser(option_list = option_list))

registerDoParallel(cores = opt$ncpus)
plan("multicore", workers = opt$ncpus)
options(future.globals.maxSize = opt$MaxMemMega * 1024^2)
gname = opt$groupname

#####################################################################################

# Read the Seurat RDS file directly
sc.combined <- readRDS(file = opt$infile)

# Remove any cell group containing fewer than 10 cells
sc.combined$celltype <- paste0(sc.combined$group,"_",sc.combined$customclassif)
celltype_counts <- table(sc.combined$celltype)
celltypes_to_remove <- names(celltype_counts[celltype_counts < 10])
sc.combined <- subset(sc.combined, cells = colnames(sc.combined)[!sc.combined$celltype %in% celltypes_to_remove])

#
sc.combined$cellcluster <- sc.combined$customclassif

CellTalk_dir <- paste("./", "", sep = "")
if (!file.exists(CellTalk_dir)) {
  dir.create(CellTalk_dir)
}
setwd(CellTalk_dir)

# Read expression data from the Seurat object
data <- sc.combined@assays$RNA@data
head(data)

# Assign a copy of the cell labels
original = as.matrix(sc.combined$cellcluster)
# Constructing a CellChat object requires the cell type and group assignment for each cell
meta <- data.frame(cell_type = as.character(original), cell_group = sc.combined@meta.data$group)
rownames(meta) <- rownames(sc.combined@meta.data)
head(meta)
# Extract cells from the specified group for downstream analysis
cell.use <- rownames(meta)[meta$cell_group == gname] 
data.input <- data[, cell.use]
meta.input <- meta[cell.use, ]
unique(meta.input$cell_group) 
unique(meta.input$cell_type) 
# Create the CellChat object
cellchat.gname <- createCellChat(object = data.input, meta = meta.input, group.by = "cell_type")
table(cellchat.gname@idents) 

unique(cellchat.gname@idents) # Confirm the cell type order; this must be checked here if plots for specific targets are needed
# Create a directory for the results
setwd(CellTalk_dir)
tmpdir <- paste("", "sample_",gname, sep = "")
if (!file.exists(tmpdir)) {
  dir.create(tmpdir)
}
setwd(tmpdir)

#### Generate plots

# Specify the species; CellChat v2 currently supports only human and mouse
CellChatDB <- CellChatDB.human 
if(opt$species == "mouse"){
  CellChatDB <- CellChatDB.mouse
}

CellChatDB.use <- subsetDB(CellChatDB) # Use signaling data other than Non-protein Signaling
cellchat.gname@DB <- CellChatDB.use


cellchat.gname <- subsetData(cellchat.gname) # Extract expression data
future::plan("multicore", workers = opt$ncpus) # The default is 5 and can be increased as needed

cellchat.gname <- identifyOverExpressedGenes(cellchat.gname)
cellchat.gname <- identifyOverExpressedInteractions(cellchat.gname) # The two official default parameters are sufficient; custom options are available

#if(opt$species == "human"){
#  cellchat.gname <- projectData(cellchat.gname, PPI.human)
#}
#if(opt$species == "mouse"){
#  cellchat.gname <- projectData(cellchat.gname, PPI.mouse)
#}
# Projection is likely unnecessary here, and the original script did not adjust any projection parameters afterward

cellchat.gname <- computeCommunProb(cellchat.gname) # If the data contain many zeros, uncomment the projection code above and add raw.use = FALSE here
cellchat.gname <- filterCommunication(cellchat.gname, min.cells = 10) # The default value is sufficient

df.net <- subsetCommunication(cellchat.gname) # returns a data frame consisting of all the inferred cell-cell communications at the level of ligands/receptors. Set slot.name = "netP" to access the the inferred communications at the level of signaling pathways
write.table(df.net, file = "net_LR.txt", quote = F, sep = '\t', col.names = T,row.names = F)

cellchat.gname <- computeCommunProbPathway(cellchat.gname) # Calculate pathway-level signaling strength using the default trimean method

df.netp <- subsetCommunication(cellchat.gname, slot.name = "netP")
write.table(df.netp, file = "net_pathway.txt", quote = F, sep = '\t', col.names = T,row.names = F)


cellchat.gname <- aggregateNet(cellchat.gname)# Calculate the communication network; source and target can be customized
cellchat.gname <- netAnalysis_computeCentrality(cellchat.gname, slot.name = "netP") # Calculate scores for the four network roles
groupSize <- as.numeric(table(cellchat.gname@idents)) # Numeric vector used for downstream plotting

# df.net <- subsetCommunication(cellchat.gname) # Extract the interaction table
setwd(CellTalk_dir)
# write.table(df.net,file = paste0("cellchat.",gname,".xls"),quote = FALSE,sep = "\t",row.names = FALSE,col.names = TRUE) # Save the overall interaction table
saveRDS(cellchat.gname, file = paste0("cellchat.",gname,".rds"))# Save the data for subsequent comparative analyses

# heatmap
gg1 <- netVisual_heatmap(cellchat.gname)
gg2 <- netVisual_heatmap(cellchat.gname, measure = "weight")
pdf(file = paste("netVisual_heatmap", "pdf", sep = "."), width = 10, height = 5)
print(gg1 + gg2)
dev.off()
png(file = paste("netVisual_heatmap", ".png", sep = ""), width = 250, height = 125, units = "mm", res = 300, pointsize = 10)
par(mar = c(5, 5, 2, 2), cex.axis = 2, cex.lab = 2)
print(gg1 + gg2)
dev.off()

# Circle plots summarizing cell-cell communication across all ligand-receptor pairs
pdf(file = paste("cell_cell_commu_network", "pdf", sep = "."), width = 8, height = 6)
netVisual_circle(cellchat.gname@net$count, vertex.weight = groupSize, weight.scale = T, label.edge = F, title.name = "Number of interactions")
netVisual_circle(cellchat.gname@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge = F, title.name = "Interaction weights/strength")
dev.off()

png(file = paste("cell_cell_commu_network-1", ".png", sep = ""), width = 200, height = 150, units = "mm", res = 300, pointsize = 10)
par(mar = c(5, 5, 2, 2), cex.axis = 2, cex.lab = 2)
netVisual_circle(cellchat.gname@net$count, vertex.weight = groupSize, weight.scale = T, label.edge = F, title.name = "Number of interactions")
dev.off()
# Number of interactions
png(file = paste("cell_cell_commu_network-2", ".png", sep = ""), width = 200, height = 150, units = "mm", res = 300, pointsize = 10)
par(mar = c(5, 5, 2, 2), cex.axis = 2, cex.lab = 2)
netVisual_circle(cellchat.gname@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge = F, title.name = "Interaction weights/strength")
dev.off()
# Interaction strength

# Signaling strength originating from each cell type
mat <- cellchat.gname@net$weight
pdf(file = paste("network_strength_from_each_celltype", "pdf", sep = "."), width = 8, height = 8)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
}
dev.off()
png(file = paste("network_strength_from_each_celltype", ".png", sep = ""), width = 200, height = 200, units = "mm", res = 300, pointsize = 10)
par(mar = c(5, 5, 2, 2), cex.axis = 2, cex.lab = 2)
par(mfrow = c(3, 4), xpd = TRUE)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
}
dev.off()

# Number of signals originating from each cell type
mat <- cellchat.gname@net$count
pdf(file = paste("network_count_from_each_celltype", "pdf", sep = "."), width = 8, height = 8)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
}
dev.off()
png(file = paste("network_count_from_each_celltype", ".png", sep = ""), width = 200, height = 200, units = "mm", res = 300, pointsize = 10)
par(mar = c(5, 5, 2, 2), cex.axis = 2, cex.lab = 2)
par(mfrow = c(3, 4), xpd = TRUE)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
}
dev.off()

## Visualizations for each signaling pathway
tmpdir2 <- paste("", "all_signaling_pathways", sep = "")
if (!file.exists(tmpdir2)) {
  dir.create(tmpdir2)
}
setwd(tmpdir2)

pathways.show.all <- cellchat.gname@netP$pathways # All signaling pathways
levels(cellchat.gname@idents)
# vertex.receiver <- seq(1, 4) 
# Remove this difficult-to-control variable; users can load the RDS file and create custom plots if needed
for (i in 1:length(pathways.show.all)) {
#  netVisual(cellchat.gname, signaling = pathways.show.all[i], vertex.receiver = vertex.receiver, layout = "hierarchy", out.format = c("pdf"))
#  netVisual(cellchat.gname, signaling = pathways.show.all[i], vertex.receiver = vertex.receiver, out.format = c("pdf"), layout = "circle")
  m <- subset.data.frame(df.net,df.net$pathway_name == pathways.show.all[i])
  num1 <- length(unique(m$receptor)) +length(unique(m$ligand))
  num2 <- length(unique(m$interaction_name))

  tryCatch(
    {
      pdf(file = paste0(pathways.show.all[i], "_heatmap.pdf"), width = 5, height = 4)
      ht <- list()
      par(mfrow=c(1,1))
      ht[[1]] <- netVisual_heatmap(cellchat.gname, signaling = pathways.show.all[i], color.heatmap = c('#2166ac','#b2182b'))
      ComplexHeatmap::draw(ht[[1]])
      dev.off()         
    },
  error = function(e){message("heatmap error")}
  )

  gg <- netAnalysis_contribution(cellchat.gname, signaling = pathways.show.all[i])
  ggsave(filename = paste0(pathways.show.all[i], "_L-R_contribution.pdf"), plot = gg, width = 200, height = 30*num2, units = "mm", dpi = 300,limitsize = FALSE)

  gg <- plotGeneExpression(cellchat.gname, signaling = pathways.show.all[i])
  ggsave(filename = paste0(pathways.show.all[i], "_GeneExpression.pdf"), plot = gg, width = 300, height = 30*num1, units = "mm", dpi = 300,limitsize = FALSE)
}
setwd("../")
# Additional plots can be added to this loop




## Bubble plot; dimensions are difficult to set adaptively, so this can be adjusted later, restricted to specific sources and targets, or omitted
gg <- netVisual_bubble(cellchat.gname, remove.isolate = TRUE)
ggsave(filename = paste0("", "netVisual_bubble.pdf"), plot = gg, width = 500, height = 800, units = "mm", dpi = 300, limitsize = FALSE)
# Heatmap showing the importance of each cell type across the four signaling roles
pdf(file = paste0("", "signalingRole.pdf"), width = 10, height = 6)
for (i in 1:length(pathways.show.all)) {
  netAnalysis_signalingRole_network(cellchat.gname, signaling = pathways.show.all[i], width = 10, height = 2.5, font.size = 10)
}
dev.off()
# Scatter plot showing the input and output signaling strength of each cell type, with point size representing the number of signals
pdf(file = paste0("", "signalingRole_scatter.pdf"), width = 8, height = 8)
netAnalysis_signalingRole_scatter(cellchat.gname)
dev.off()
# Heatmap showing incoming and outgoing pathway strength by cell type
ht1 <- netAnalysis_signalingRole_heatmap(cellchat.gname, pattern = "outgoing", height = 22)
ht2 <- netAnalysis_signalingRole_heatmap(cellchat.gname, pattern = "incoming", height = 22)
pdf(file = paste0("", "netAnalysis_signalingRole_heatmap.pdf"), width = 10, height = 12)
print(ht1 + ht2)
dev.off()

# Assess the appropriate number of communication patterns for the alluvial plots
pdf(file = paste0("", "outgoing_selectK.pdf"), width = 6, height = 4)
selectK(cellchat.gname, pattern = "outgoing")
dev.off()
# The following plots can be moved to another script for custom analysis
#nPatterns <- 3 # This value should be selected from the selectK plot and can therefore be moved to another script in the new version
#pdf(file = paste0("", "outgoing_heatmap.pdf"), width = 10, height = 20)
#cellchat.gname <- identifyCommunicationPatterns(cellchat.gname, pattern = "outgoing", k = nPatterns, height = 22)
#dev.off()

#pdf(file = paste0("", "outgoing_river.pdf"), width = 10, height = 12)
#netAnalysis_river(cellchat.gname, pattern = "outgoing")
#dev.off()

#pdf(file = paste0("", "outgoing_dot.pdf"), width = 12, height = 12)
#netAnalysis_dot(cellchat.gname, pattern = "outgoing")
#dev.off()
# These three plots show similar results; the alluvial plot is generally the easiest to interpret

#pdf(file = paste0("", "incoming_selectK.pdf"), width = 6, height = 4)
#selectK(cellchat.gname, pattern = "incoming")
#dev.off()

#nPatterns <- 6
#pdf(file = paste0("", "incoming_heatmap.pdf"), width = 10, height = 20)
#cellchat.gname <- identifyCommunicationPatterns(cellchat.gname, pattern = "incoming", k = nPatterns, height = 22)
#dev.off()

#pdf(file = paste0("", "incoming_river.pdf"), width = 10, height = 12)
#netAnalysis_river(cellchat.gname, pattern = "incoming")
#dev.off()

#pdf(file = paste0("", "incoming_dot.pdf"), width = 12, height = 12)
#netAnalysis_dot(cellchat.gname, pattern = "incoming")
#dev.off()
