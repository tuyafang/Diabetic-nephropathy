#!/usr/bin/env Rscript
.libPaths()

# Clear the workspace
rm(list = ls())

# ---- Limit the number of BLAS/OpenMP threads (must occur before plan() or any BLAS call) ----
# Note: Sys.setenv(OPENBLAS_NUM_THREADS=...) has no effect after R starts,
#       so RhpcBLASctl must directly modify the loaded OpenBLAS runtime.
if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
  RhpcBLASctl::blas_set_num_threads(1L)
  RhpcBLASctl::omp_set_num_threads(1L)
  message("BLAS threads: ", RhpcBLASctl::blas_get_num_procs())
} else {
  warning("RhpcBLASctl is not installed: BLAS threads are not limited, and future::multicore may oversubscribe resources")
}

# Set the working directory
# setwd("/public/home/wuyf/project/dev/scRNA/basic/scRNA_v4_EEC/result/singlecell/2_cells_analysis")

# Parse parameters
suppressPackageStartupMessages(library(optparse))
option_list <- list(
  make_option(c("-n","--ncpus"),action = "store",type = "integer",default = 12,
              help = "parallel run number of cores"),
  make_option(c("--MaxMemMega"),action = "store",type = "integer",default = 800000,
              help = "Parallel Max Memory size megabytes"),
  make_option(c("-i","--inputfile"),action = "store",type = "character",default = "",
              help = "The input rds"),
  make_option(c("-r","--rdsfile"),action = "store",type = "character",default = "",
              help = "The data object rds file"),
  make_option(c("--nmethod"),action = "store",type = "character",default = "log",
              help = "normalize methods, log or sct, default is log"),
  make_option(c("--imethod"),action = "store",type = "character",default = "harmony",
              help = "integrate methods, cca , harmony or false, default is cca"),
  make_option(c("--dims"),action = "store",type = "numeric",default = 30,
              help = "the dims"),
  make_option(c("--resolution"),action = "store",type = "numeric",default = 0.4,
              help = "the resolution"),
  make_option(c("--sctypedb"),action = "store",type = "character",default = "",
              help = "sctypedb"),
  make_option(c("--tissue"),action = "store",type = "character",default = "",
              help = "tissue"),
  make_option(c("--skipanno"),action = "store",type = "character",default = "false",
              help = "skipanno"),
  make_option(c("--annofile"),action = "store",type = "character",default = "",
              help = "anno file"),
  make_option(c("--rmclusters"),action = "store",type = "character",default = "",
              help = "remove cluster"),
  make_option(c("--color"),action = "store",type = "character",default = "color1",
              help = "color")             
)
opt <- parse_args(OptionParser(option_list = option_list))

# Testing
# opt$inputfile <- "/public/home/wuyf/project/dev/scRNA/basic/scRNA_v4_EEC/result/singlecell/1_preprocessing/sc_integrated_log_harmony.rds"
# # opt$rdsfile <- "/public/home/wuyf/project/dev/scRNA/basic/scRNA_v4_EEC/result/singlecell/2_cells_analysis/cells_analysis.rds"
# opt$nmethod <- "log"
# opt$imethod <- "harmony"
# opt$dims <- 30
# opt$resolution <- 0.4
# opt$sctypedb <- "/public/home/wuyf/project/dev/scRNA/basic/scRNA_v4_EEC/marker/ScTypeDB_human_endometrium.xls"
# opt$tissue <- "human_endometrium"
# # opt$annofile <- "/public/home/wuyf/project/dev/scRNA/basic/scRNA_v4_EEC/result/singlecell/2_cells_analysis/sctype_scores.xls"
# opt$skipanno <- "false"
# # opt$rmclusters <- "13"

# Load packages
options(stringsAsFactors = FALSE)
`%ni%` <- Negate(`%in%`)
library(tidyverse)
library(Seurat)
library(harmony)
library(future.apply)
library(scCustomize)
library(presto)
library(clustree)
library(SeuratDisk)
library(gtools)
# library(openxlsx)
# library(HGNChelper)

# Configure parallel processing
plan("multicore", workers = opt$ncpus)
options(future.globals.maxSize = opt$MaxMemMega * 1024^2)

# Define a palette with 60 colors
color1 <- c(
  "#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#8DD3C7",
  "#F29403", "#F781BF", "#BC9DCC", "#A65628", "#54B0E4", 
  "#1B9E77", "#B2DF8A", "#E3BE00", "#FB9A99", "#999999",
  "#E7298A", "#910241", "#00CDD1", "#A6CEE3", "#CE1261", 
  "#5E4FA2", "#8CA77B", "#00441B", "#DEDC00", "#DCF0B9",
  "#6394ce", "#2a4c87", "#eed500", "#ed5858", "#f6cbc2",
  "#f5a2a2", "#3ca676", "#6cc9d8", "#ef4db0", "#992269",
  "#bcb34a", "#74acf3", "#3e275b", "#fbec7e", "#ec4d3d",
  "#ee807e", "#f7bdb5", "#dbdde6", "#f591e1", "#51678c",
  "#2fbcd3", "#80cfc3", "#fbefd1", "#edb8b5", "#5678a8",
  "#2fb290", "#a6b5cd", "#90d1c1", "#a4e0ea", "#837fd3",
  "#5dce8b", "#c5cdd9", "#f9e2d6", "#c64ea4", "#b2dfd6"
)
if(opt$color == "NULL"){mycolor <- NULL}else{mycolor <- get(opt$color)}

# Set a global theme
mytheme <- theme(
  axis.text.x = element_text(angle = 45, hjust = 1,color = "black"),
  axis.text.y = element_text(color = "black"),
  axis.title.x = element_text(color = "black"),  # Set x-axis title color
  axis.title.y = element_text(color = "black")   # Set y-axis title color
)

# Set the working path
workdir <- getwd()

#####################################################################################
## Data loading
#####################################################################################
if(opt$rdsfile == ""){
  myobj <- readRDS(file = opt$inputfile)
}else{
  myobj <- readRDS(file = opt$rdsfile)
  Idents(myobj) <- "seurat_clusters"
  if(opt$rmcluster != ""){
    rmcluster <- strsplit(opt$rmcluster,",") |> unlist()
    keeps <- setdiff(unique(factor(Idents(myobj))), rmcluster)
    myobj <- subset(myobj, idents= keeps)
    myobj@meta.data <- droplevels(myobj@meta.data)
  }
}

# Configuration
ncell <- ncol(myobj)
raster_flag <- ncell > 40000 # Rasterize DimPlots automatically when the cell count exceeds this threshold
nsample <- length(unique(myobj$replicate))
ngroup <- length(unique(myobj$group))
# Set plot ncol and nrow according to the number of samples
if (nsample <= 3) {
  mycol <- nsample
  myrow <- 1
} else {
  # When nsample > 3, use the square root to determine the closest grid dimensions
  mycol <- ceiling(sqrt(nsample))      # Round the square root up to determine the number of columns
  myrow <- ceiling(nsample / mycol)     # Round up to determine the number of rows
} 

#####################################################################################
## Dimensionality reduction and clustering
#####################################################################################
sc_cluster_dir = paste(workdir,"/","sc_cluster", sep="")
if(!file.exists(sc_cluster_dir)){
  dir.create(sc_cluster_dir)
}
setwd(sc_cluster_dir)

# Dimensionality reduction and clustering function
clustering <- function(d,res,ass="RNA",red="pca"){
  # Argument d specifies dims
  # Argument res specifies resolution
  # Argument ass specifies assay
  # Argument red specifies reduction
  DefaultAssay(myobj) <- ass
  myobj <- FindNeighbors(myobj, reduction = red, dims = 1:d)
  myobj <- FindClusters(myobj, resolution = seq(0.1,1.5,by=0.1))
  p1 <- clustree(myobj)
  ggsave("resolution_clustree.png",p1,width = 15,height = 15)
  ggsave("resolution_clustree.pdf",p1,width = 15,height = 15)
  myobj <- FindClusters(myobj, resolution = res)
  myobj <- RunTSNE(myobj, dims = 1:d, reduction = red, num_threads = 16, max_iter = 1000)
  myobj <- RunUMAP(myobj, dims = 1:d, reduction = red)
  return(myobj)
}

## Dimensionality reduction and clustering
if(opt$rdsfile == ""){
  
  if(length(unique(myobj$replicate))==1 & opt$nmethod=="log"){
    myobj <- clustering(opt$dims,opt$resolution,"RNA","pca")
  }else if(length(unique(myobj$replicate))==1 & opt$nmethod=="sct"){
    myobj <- clustering(opt$dims,opt$resolution,"SCT","pca")
  }else{
    if(opt$nmethod=="log" & opt$imethod=="harmony" & opt$rdsfile==""){
      myobj <- clustering(opt$dims,opt$resolution,"RNA","harmony")
    }
    if(opt$nmethod=="log" & opt$imethod=="cca" & opt$rdsfile==""){
      myobj <- clustering(opt$dims,opt$resolution,"RNA","rna.cca")
    }
    if(opt$nmethod=="log" & opt$imethod=="rpca" & opt$rdsfile==""){
      myobj <- clustering(opt$dims,opt$resolution,"RNA","rna.rpca")
    }
    if(opt$nmethod=="sct" & opt$imethod=="harmony" & opt$rdsfile==""){
      myobj <- clustering(opt$dims,opt$resolution,"SCT","harmony")
    }
    if(opt$nmethod=="sct" & opt$imethod=="cca" & opt$rdsfile==""){
      myobj <- clustering(opt$dims,opt$resolution,"SCT","sct.cca")
    }
    if(opt$nmethod=="sct" & opt$imethod=="rpca" & opt$rdsfile==""){
      myobj <- clustering(opt$dims,opt$resolution,"SCT","sct.rpca")
    } 
  }
  
}

# Generate DimPlots
#umap
p1 <- DimPlot(myobj,reduction = "umap",group.by = c("group","seurat_clusters"),label = T,repel = T,raster = raster_flag,cols = mycolor) & coord_fixed() & theme(aspect.ratio = 1)
ggsave("umap_cluster.png",p1,width = 10,height = 5)
ggsave("umap_cluster.pdf",p1,width = 10,height = 5)
p1 <- DimPlot(myobj,reduction = "umap",group.by = c("seurat_clusters"),split.by = "group",label = T,repel = T,raster = raster_flag,cols = mycolor) & coord_fixed() & theme(aspect.ratio = 1)
ggsave("umap_bycluster_bygroup.png",p1,width = 5*ngroup,height = 5)
ggsave("umap_bycluster_bygroup.pdf",p1,width = 5*ngroup,height = 5)
p1 <- DimPlot(myobj,reduction = "umap",group.by = c("seurat_clusters"),split.by = "replicate",label = T,repel = T,raster = raster_flag,cols = mycolor,ncol = mycol) & coord_fixed() & theme(aspect.ratio = 1)
ggsave("umap_bycluster_byreplicate.png",p1,width = 5*mycol,height = 5*myrow)
ggsave("umap_bycluster_byreplicate.pdf",p1,width = 5*mycol,height = 5*myrow)
tryCatch(
  {
    p1 <- DimPlot(myobj,reduction = "umap",group.by = c("seurat_clusters","Phase"),label = T,repel = T,raster = raster_flag,cols = mycolor) & coord_fixed() & theme(aspect.ratio = 1)
    ggsave("umap_Phase.png",p1,width = 10,height = 5)
    ggsave("umap_Phase.pdf",p1,width = 10,height = 5)
  },
  error = function(e){message("dimplot error")}
)
#tsne
p1 <- DimPlot(myobj,reduction = "tsne",group.by = c("group","seurat_clusters"),label = T,repel = T,raster = raster_flag,cols = mycolor) & coord_fixed() & theme(aspect.ratio = 1)
ggsave("tsne_cluster.png",p1,width = 10,height = 5)
ggsave("tsne_cluster.pdf",p1,width = 10,height = 5)
p1 <- DimPlot(myobj,reduction = "tsne",group.by = c("seurat_clusters"),split.by = "group",label = T,repel = T,raster = raster_flag,cols = mycolor) & coord_fixed() & theme(aspect.ratio = 1)
ggsave("tsne_bycluster_bygroup.png",p1,width = 5*ngroup,height = 5)
ggsave("tsne_bycluster_bygroup.pdf",p1,width = 5*ngroup,height = 5)
p1 <- DimPlot(myobj,reduction = "tsne",group.by = c("seurat_clusters"),split.by = "replicate",label = T,repel = T,raster = raster_flag,cols = mycolor,ncol = mycol) & coord_fixed() & theme(aspect.ratio = 1)
ggsave("tsne_bycluster_byreplicate.png",p1,width = 5*mycol,height = 5*myrow)
ggsave("tsne_bycluster_byreplicate.pdf",p1,width = 5*mycol,height = 5*myrow)
tryCatch(
  {
    p1 <- DimPlot(myobj,reduction = "tsne",group.by = c("seurat_clusters","Phase"),label = T,repel = T,raster = raster_flag,cols = mycolor) & coord_fixed() & theme(aspect.ratio = 1)
    ggsave("tsne_Phase.png",p1,width = 10,height = 5)
    ggsave("tsne_Phase.pdf",p1,width = 10,height = 5)
  },
  error = function(e){message("dimplot error")}
)

#####################################################################################
## Cell type annotation
#####################################################################################
sctype_dir = paste(workdir,"/","sctype", sep="")
if(!file.exists(sctype_dir)){
  dir.create(sctype_dir)
}
setwd(sctype_dir)

if(opt$annofile == "" & opt$skipanno == "false"){
  
  scRNAseqData <- myobj
  DefaultAssay(scRNAseqData) <- "RNA"
  
  # load gene set preparation function
  # source("D:/workspace/R/stRNA/Visium/script/sctype_source/gene_sets_prepare.R")
  source("/public/pipeline/ablifepipe/latest/src/Spatial/stRNA/sctype_source/gene_sets_prepare.R")
  
  # load cell type annotation function
  # source("D:/workspace/R/stRNA/Visium/script/sctype_source/sctype_score_.R")
  source("/public/pipeline/ablifepipe/latest/src/Spatial/stRNA/sctype_source/sctype_score_.R")
  
  # DB file
  db_ <- opt$sctypedb
  tissue <- opt$tissue # e.g. Immune system,Pancreas,Liver,Eye,Kidney,Brain,Lung,Adrenal,Heart,Intestine,Muscle,Placenta,Spleen,Stomach,Thymus 
  
  # prepare gene sets
  # gs_list <- gene_sets_prepare(db_, tissue)
  generate_gs_list <- function(file_path, target_string) {
    # 1. Load data
    data <- read.table(file_path,header = T,sep = "\t",check.names = F,quote = "") # Automatically skip comment lines beginning with #
    # 2. Filter data
    # Extract rows whose first-column value equals target_string
    filtered_data <- data[data[, 1] == target_string, ]
    # Check whether filtering produced no rows; if so, warn and return early
    if (nrow(filtered_data) == 0) {
      warning(sprintf("No rows matching '%s' were found in the first column of the file; returning NULL.", target_string))
      return(NULL)
    }
    # 3. Define a helper function that converts comma-separated strings to character vectors and handles empty values
    split_to_vector <- function(gene_string) {
      gene_string[is.na(gene_string)] <- ""
      splitted <- strsplit(gene_string, ",")
      lapply(splitted, function(x) {
        x <- trimws(x) # Remove leading and trailing whitespace
        x[x != ""]     # Convert empty strings to character(0)
      })
    }
    # 4. Extract the target columns from filtered_data
    genes_pos <- filtered_data[, 3] |> toupper()
    genes_neg <- filtered_data[, 4] |> toupper()
    list_names <- filtered_data[, 5] 
    # 5. Generate gs_positive and gs_negative and assign names
    gs_positive <- split_to_vector(genes_pos)
    names(gs_positive) <- list_names
    gs_negative <- split_to_vector(genes_neg)
    names(gs_negative) <- list_names
    # 6. Assemble and return the final list object
    gs_list <- list(
      gs_positive = gs_positive,
      gs_negative = gs_negative
    )
    return(gs_list)
  }
  gs_list <- generate_gs_list(db_,tissue)

  # check Seurat object version (scRNA-seq matrix extracted differently in Seurat v4/v5)
  seurat_package_v5 <- isFALSE('counts' %in% names(attributes(scRNAseqData[["RNA"]])))
  print(sprintf("Seurat object %s is used", ifelse(seurat_package_v5, "v5", "v4")))
  
  # extract scaled scRNA-seq matrix
  scRNAseqData <- ScaleData(scRNAseqData,features = rownames(scRNAseqData))
  scRNAseqData_scaled <- if (seurat_package_v5) as.matrix(scRNAseqData[["RNA"]]$scale.data) else as.matrix(scRNAseqData[["RNA"]]@scale.data)
  
  # run ScType
  es.max <- sctype_score(scRNAseqData = scRNAseqData_scaled, scaled = TRUE, gs = gs_list$gs_positive, gs2 = gs_list$gs_negative)
  
  # NOTE: scRNAseqData parameter should correspond to your input scRNA-seq matrix. For raw (unscaled) count matrix set scaled = FALSE
  # When using Seurat, we use "RNA" slot with 'scale.data' by default. Please change "RNA" to "SCT" for sctransform-normalized data,
  # or to "integrated" for joint dataset analysis. To apply sctype with unscaled data, use e.g. pbmc[["RNA"]]$counts or pbmc[["RNA"]]@counts, with scaled set to FALSE.
  
  # merge by cluster
  cL_resutls <- do.call("rbind", lapply(unique(myobj@meta.data$seurat_clusters), function(cl){
    es.max.cl = sort(rowSums(es.max[ ,rownames(myobj@meta.data[myobj@meta.data$seurat_clusters==cl, ])]), decreasing = !0)
    head(data.frame(cluster = cl, type = names(es.max.cl), scores = es.max.cl, ncells = sum(myobj@meta.data$seurat_clusters==cl)), 10)
  }))
  sctype_scores <- cL_resutls %>% group_by(cluster) %>% top_n(n = 1, wt = scores)  %>% arrange(cluster)
  
  # set low-confident (low ScType score) clusters to "unknown"
  sctype_scores$type[as.numeric(as.character(sctype_scores$scores)) < sctype_scores$ncells/4] <- "Unknown"
  
  #
  write.table(sctype_scores, file = "sctype_scores.xls", quote = F, sep = '\t', col.names = T,row.names = F)
  
  myobj@meta.data$customclassif = ""
  for(j in unique(sctype_scores$cluster)){
    cl_type = sctype_scores[sctype_scores$cluster==j,]; 
    myobj@meta.data$customclassif[myobj@meta.data$seurat_clusters == j] = as.character(cl_type$type[1])
  }
}else if(opt$annofile == "" & opt$skipanno == "true"){
  myobj@meta.data$customclassif = "None"
  setwd(workdir)
  unlink(sctype_dir,recursive = T)
}else{
  sctype_scores <- read.table(opt$annofile,header = T,sep = "\t",check.names = F,quote = "")
  
  myobj$customclassif = ""
  
  for(i in unique(sctype_scores$cluster)){
    
    myobj$customclassif[myobj$seurat_clusters == i] = sctype_scores$type[sctype_scores$cluster == i]
    
  }
}

# Generate plots
if(opt$skipanno != "true"){

  myobj$customclassif <- factor(myobj$customclassif,levels=mixedsort(unique(myobj$customclassif)))
  
  p1 <- DimPlot(myobj,reduction = "umap",group.by = c("group","seurat_clusters","customclassif"),label = T,repel = T,raster = raster_flag,cols = mycolor) & coord_fixed() & theme(aspect.ratio = 1)
  ggsave("umap_cluster_sctype.png",p1,width = 16,height = 5)
  ggsave("umap_cluster_sctype.pdf",p1,width = 16,height = 5)
  p1 <- DimPlot(myobj,reduction = "tsne",group.by = c("group","seurat_clusters","customclassif"),label = T,repel = T,raster = raster_flag,cols = mycolor) & coord_fixed() & theme(aspect.ratio = 1)
  ggsave("tsne_cluster_sctype.png",p1,width = 16,height = 5)
  ggsave("tsne_cluster_sctype.pdf",p1,width = 16,height = 5)

}

#####################################################################################
## Marker gene identification
#####################################################################################
DefaultAssay(myobj) <- "RNA"
# Use the presto package for fast Wilcoxon tests
#by seurat_clusters
combined_markers_dir = paste(workdir,"/","combined_markers", sep="")
if(!file.exists(combined_markers_dir)){
  dir.create(combined_markers_dir)
}
setwd(combined_markers_dir)
# Run
all_markers <- wilcoxauc(
  myobj,
  group_by = "seurat_clusters",
  assay = "data",
  groups_use = NULL,
  seurat_assay = "RNA",
) %>% 
  dplyr::mutate(avg_log2FC = log(exp(logFC),base = 2), pct.1 = round(pct_in/100,3), pct.2 = round(pct_out/100,3)) %>%
  dplyr::select(group,feature,avg_log2FC,pct.1,pct.2,pval,padj) 
colnames(all_markers) <- c("cluster","gene","avg_log2FC","pct.1","pct.2","p_val","p_val_adj") 
all_markers <- dplyr::filter(all_markers, avg_log2FC > 0 & p_val_adj < 0.05) %>% dplyr::arrange(cluster,-avg_log2FC,-pct.1,p_val)
all_markers <- all_markers[mixedorder(all_markers$cluster),] # Natural sorting
write.table(all_markers,file = "combined_markers_export.xls",sep = "\t",quote = F,row.names = F,col.names = T)   
# Differentially expressed markers
filter_markers <- dplyr::filter(all_markers,avg_log2FC > 0.5 & p_val_adj < 0.05 & pct.1 >= 0.2)
write.table(filter_markers,file = "deg_combined_markers_export.xls",sep = "\t",quote = F,row.names = F,col.names = T)
# Extract the top markers for each cluster
top3_markers <- all_markers %>% group_by(cluster) %>% top_n(n = 3, wt = avg_log2FC)
write.table(top3_markers,file = "top3_combined_markers_export.xls",sep = "\t",quote = F,row.names = F,col.names = T)
top10_markers <- all_markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
write.table(top10_markers,file = "top10_combined_markers_export.xls",sep = "\t",quote = F,row.names = F,col.names = T)
top50_markers <- all_markers %>% group_by(cluster) %>% top_n(n = 50, wt = avg_log2FC)
write.table(top50_markers,file = "top50_combined_markers_export.xls",sep = "\t",quote = F,row.names = F,col.names = T)  
top100_markers <- all_markers %>% group_by(cluster) %>% top_n(n = 100, wt = avg_log2FC)
write.table(top100_markers,file = "top100_combined_markers_export.xls",sep = "\t",quote = F,row.names = F,col.names = T)
# Generate plots
Idents(myobj) <- "seurat_clusters"
tryCatch(
  {
    # Plot the top 3 markers
    #heatmap
    myobj_sub <- ScaleData(myobj, features = top3_markers$gene)
    p1 <- DoHeatmap(myobj_sub, features = top3_markers$gene, size = 5) + 
      theme(axis.text.y = element_text(size = 10,color = "black")) + NoLegend()
    ggsave("top3_makrer_Heatmap.png", p1, width = 15, height = 15)
    ggsave("top3_makrer_Heatmap.pdf", p1, width = 15, height = 15)
    
    #VlnPlot
    p1 <- VlnPlot(
      object = myobj,
      features = top3_markers$gene,
      pt.size = 0.1,
      stack = T,
      flip = T
    ) + NoLegend()
    ggsave("top3_makrer_VlnPlot.png",p1,width = 15,height = 15,dpi = 300)
    ggsave("top3_makrer_VlnPlot.pdf",p1,width = 15,height = 15)
    
    #DotPlot
    p1 <- DotPlot(
      object = myobj,
      features = unique(top3_markers$gene)
    ) + RotatedAxis()
    ggsave("top3_makrer_DotPlot.png",p1,width = 15,height = 12,dpi = 300)
    ggsave("top3_makrer_DotPlot.pdf",p1,width = 15,height = 12)
    
  },
  error = function(e){message("Markers are not available")}
)

#by customclassif
if(opt$skipanno == "false"){
  combined_markers_dir = paste(workdir,"/","combined_markers_bycelltype", sep="")
  if(!file.exists(combined_markers_dir)){
    dir.create(combined_markers_dir)
  }
  setwd(combined_markers_dir)
  # Run
  all_markers <- wilcoxauc(
    myobj,
    group_by = "customclassif",
    assay = "data",
    groups_use = NULL,
    seurat_assay = "RNA",
  ) %>% 
    dplyr::mutate(avg_log2FC = log(exp(logFC),base = 2), pct.1 = round(pct_in/100,3), pct.2 = round(pct_out/100,3)) %>%
    dplyr::select(group,feature,avg_log2FC,pct.1,pct.2,pval,padj) 
  colnames(all_markers) <- c("cluster","gene","avg_log2FC","pct.1","pct.2","p_val","p_val_adj") 
  all_markers <- dplyr::filter(all_markers, avg_log2FC > 0 & p_val_adj < 0.05) %>% dplyr::arrange(cluster,-avg_log2FC,-pct.1,p_val)
  all_markers <- all_markers[mixedorder(all_markers$cluster),] # Natural sorting
  write.table(all_markers,file = "combined_markers_export.xls",sep = "\t",quote = F,row.names = F,col.names = T)   
  # Differentially expressed markers
  filter_markers <- dplyr::filter(all_markers,avg_log2FC > 0.5 & p_val_adj < 0.05 & pct.1 >= 0.2)
  write.table(filter_markers,file = "deg_combined_markers_export.xls",sep = "\t",quote = F,row.names = F,col.names = T)
  # Extract the top markers for each cluster
  top3_markers <- all_markers %>% group_by(cluster) %>% top_n(n = 3, wt = avg_log2FC)
  write.table(top3_markers,file = "top3_combined_markers_export.xls",sep = "\t",quote = F,row.names = F,col.names = T)
  top10_markers <- all_markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
  write.table(top10_markers,file = "top10_combined_markers_export.xls",sep = "\t",quote = F,row.names = F,col.names = T)
  top50_markers <- all_markers %>% group_by(cluster) %>% top_n(n = 50, wt = avg_log2FC)
  write.table(top50_markers,file = "top50_combined_markers_export.xls",sep = "\t",quote = F,row.names = F,col.names = T)
  top100_markers <- all_markers %>% group_by(cluster) %>% top_n(n = 100, wt = avg_log2FC)
  write.table(top100_markers,file = "top100_combined_markers_export.xls",sep = "\t",quote = F,row.names = F,col.names = T)
  
  # Generate plots
  Idents(myobj) <- "customclassif"
  tryCatch(
    {
      # Plot the top 3 markers
      #heatmap
      myobj_sub <- ScaleData(myobj, features = top3_markers$gene)
      p1 <- DoHeatmap(myobj_sub, features = top3_markers$gene, size = 5) + 
        theme(axis.text.y = element_text(size = 10,color = "black")) + NoLegend()
      ggsave("top3_makrer_Heatmap.png", p1, width = 15, height = 15)
      ggsave("top3_makrer_Heatmap.pdf", p1, width = 15, height = 15)
      
      #VlnPlot
      p1 <- VlnPlot(
        object = myobj,
        features = top3_markers$gene,
        pt.size = 0.1,
        stack = T,
        flip = T
      ) + NoLegend()
      ggsave("top3_makrer_VlnPlot.png",p1,width = 15,height = 15,dpi = 300)
      ggsave("top3_makrer_VlnPlot.pdf",p1,width = 15,height = 15)
      
      #DotPlot
      p1 <- DotPlot(
        object = myobj,
        features = unique(top3_markers$gene),
      ) + RotatedAxis()
      ggsave("top3_makrer_DotPlot.png",p1,width = 15,height = 12,dpi = 300)
      ggsave("top3_makrer_DotPlot.pdf",p1,width = 15,height = 12)
      
    },
    error = function(e){message("Markers are not available")}
  ) 
  
}

#####################################################################################
## Statistics and output
#####################################################################################
setwd(workdir)
# Output a table of average gene expression calculated by Seurat
myobj$cellcluster <- paste0("C",myobj$seurat_clusters)
myobj$cellcluster <- factor(myobj$cellcluster,levels = mixedsort(unique(myobj$cellcluster)))
ave_exp <- AverageExpression(myobj, group.by=c("cellcluster"))[['RNA']] |> as.data.frame()
ave_exp <- rownames_to_column(ave_exp,var = "Gene")
write.table(ave_exp,file = "ave_exp_bycluster.xls",quote = F,sep = "\t",col.names = T,row.names = F)
# Save
saveRDS(myobj, file = "cells_analysis.rds")
# Convert to a Seurat v4 object
if(opt$nmethod == "log"){
  myobj_v4 <- Convert_Assay(myobj,convert_to = "v3",assay = "RNA")
  saveRDS(myobj_v4, file = "cells_analysis_v4.rds")
}else if(opt$nmethod == "sct"){
  DefaultAssay(myobj) <- "RNA"
  myobj <- myobj |> FindVariableFeatures(nfeatures = 2000) |> ScaleData()
  myobj_v4 <- Convert_Assay(myobj,convert_to = "v3",assay = "RNA")
  saveRDS(myobj_v4, file = "cells_analysis_v4.rds")
}
