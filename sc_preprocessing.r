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
# setwd("/public/home/wuyf/project/dev/scRNA/basic/scRNA_v4_EEC/result/singlecell/1_preprocessing")
work_dir <- getwd()

# Parse parameters
suppressPackageStartupMessages(library(optparse))
option_list <- list(
  make_option(c("-n","--ncpus"),action = "store",type = "integer",default = 12,
              help = "parallel run number of cores"),
  make_option(c("--MaxMemMega"),action = "store",type = "integer",default = 800000,
              help = "Parallel Max Memory size megabytes"),
  make_option(c("--MinTotalUMI"),action = "store",type = "integer",default = 1000,
              help = "minimal total UMI count"),
  make_option(c("--MinGenes"),action = "store",type = "integer",default = 500,
              help = "minimal genes"),
  make_option(c("--MaxMT"),action = "store",type = "integer",default = 15,
              help = "maximal percentage of mitochondria"),
  make_option(c("--MaxRB"),action = "store",type = "integer",default = 100,
              help = "maximal percentage of ribo"),  
  make_option(c("--MaxHB"),action = "store",type = "integer",default = 100,
              help = "maximal percentage of HB"),
  make_option(c("--MinCellsInGene"),action = "store",type = "integer",default = 5,
              help = "minimal cells with UMI>0 in one gene"),
  make_option(c("-s","--samplelist"),action = "store",type = "character",default = "",
              help = "samplename1,samplename2,samplename3"),
  make_option(c("-g","--grouplist"),action = "store",type = "character",default = "",
              help = "listname1,listname2,listname3"),
  make_option(c("-f","--formatlist"),action = "store",type = "character",default = "",
              help = "The count matrix file format, 10x or count or h5"),
  make_option(c("-i","--inputlist"),action = "store",type = "character",default = "",
              help = "The count matrix file of sample"),
  make_option(c("--sgenelist"),action = "store",type = "character",default = "",
              help = "The keep cluster"),
  make_option(c("--g2mgenelist"),action = "store",type = "character",default = "",
              help = "The keep cluster"), 
  make_option(c("--rmMT"),action = "store",type = "character",default = "false",
              help = "remove mitochondrial genes, default false"),
  make_option(c("--rmRP"),action = "store",type = "character",default = "false",
              help = "remove ribosome genes, default false"), 
  make_option(c("--rmHB"),action = "store",type = "character",default = "false",
              help = "remove erythrocyte genes, default false"),
  make_option(c("--rmbgRNA"),action = "store",type = "character",default = "false",
              help = "remove background RNA, default false")
)
opt <- parse_args(OptionParser(option_list = option_list))

# Load packages
options(stringsAsFactors = FALSE)
`%ni%` <- Negate(`%in%`)
library(tidyverse)
library(Seurat)
library(patchwork)
library(reshape2)
library(future.apply)
# library(SCNT)
library(DoubletFinder)
library(SoupX)
library(celda)

# Testing
# opt$ncpus <- 8
# opt$MaxMemMega <- 800000
# opt$MinTotalUMI <- 1000
# opt$MinGenes <- 500
# opt$MaxMT <- 15
# opt$MaxRB <- 100
# opt$MaxHB <- 100
# opt$MinCellsInGene <- 3
# opt$samplelist <- "Normal_1,Normal_2,AEH_1,AEH_2,EEC_1,EEC_2"
# opt$grouplist <- "Normal,Normal,AEH,AEH,EEC,EEC"
# opt$formatlist <- "count,count,count,count,count,count"
# opt$inputlist <- "/public/home/wuyf/project/dev/scRNA/basic/upstream/EEC/Normal_1.tsv.gz,/public/home/wuyf/project/dev/scRNA/basic/upstream/EEC/Normal_2.tsv.gz,/public/home/wuyf/project/dev/scRNA/basic/upstream/EEC/AEH_1.tsv.gz,/public/home/wuyf/project/dev/scRNA/basic/upstream/EEC/AEH_2.tsv.gz,/public/home/wuyf/project/dev/scRNA/basic/upstream/EEC/EEC_1.tsv.gz,/public/home/wuyf/project/dev/scRNA/basic/upstream/EEC/EEC_2.tsv.gz"
# opt$sgenelist <- ""
# opt$g2mgenelist <- ""
# opt$rmHB <- "false"
# opt$rmHB <- "false"
# opt$rmRP <- "false"
# opt$rmbgRNA <- "decontx"

# Configure parallel processing
plan("multicore", workers = opt$ncpus)
options(future.globals.maxSize = opt$MaxMemMega * 1024^2)

# Set a global theme
mytheme <- theme(
  axis.text.x = element_text(angle = 45, hjust = 1,color = "black"),
  axis.text.y = element_text(color = "black"),
  axis.title.x = element_text(color = "black"),  # Set x-axis title color
  axis.title.y = element_text(color = "black")   # Set y-axis title color
)

# Configure parameters
MinTotalUMI = opt$MinTotalUMI
MinGenes = opt$MinGenes
MaxMT = opt$MaxMT
MaxRB = opt$MaxRB
MaxHB = opt$MaxHB
MinCellsInGene = opt$MinCellsInGene

samplelist <- strsplit(opt$samplelist,",") |> unlist()
grouplist <- strsplit(opt$grouplist,",") |> unlist() 
formatlist <- strsplit(opt$formatlist,",") |> unlist()
inputlist <- strsplit(opt$inputlist,",") |> unlist()
samplenum <- length(unique(samplelist))
groupnum <- length(unique(grouplist))

############ Data quality control
sc.list <- list()

# Create a directory for quality-control plots
QC_Dir <- paste0(work_dir,"/qc") 
if(!file.exists(QC_Dir)){
  dir.create(QC_Dir)
}

# Cell filtering function
cell_filter <- function(i){
  
  rho_val <- NA # Initialize a variable to store the contamination rate for the current sample
  
  if(opt$rmbgRNA == "false"){
    if(formatlist[i] == "10x"){
      count <- Read10X(data.dir = inputlist[i])
    }
    if(formatlist[i] == "BGI"){
      count <- Read10X(data.dir = inputlist[i],gene.column = 1)
    }         
    if(formatlist[i] == "count"){
      # Rows are genes and columns are cells
      count <- read.table(file = inputlist[i],header = T,com = "",sep = "\t",quote = NULL,check.names = F,row.names = 1)
      count <- as.matrix(count)
    }
    if(formatlist[i] == "h5"){
      count <- Read10X_h5(inputlist[i])
    }  
    if(formatlist[i] == "rds"){
      seu_tmp <- readRDS(inputlist[i])
      count <- GetAssayData(seu_tmp,assay = "RNA", layer = "counts")
    }
  }
  
  if(opt$rmbgRNA == "soupx"){
    
    # Ambient RNA correction function
    soupx_fix <- function(raw_count,filt_count){
      # Find genes shared by the raw and filtered matrices
      common_genes <- intersect(rownames(raw_count), rownames(filt_count))
      # Filter both matrices to the same shared gene set in the same order
      raw_count <- raw_count[common_genes, ]
      filt_count <- filt_count[common_genes, ]
      # Create a SoupChannel object
      sc <- SoupChannel(raw_count, filt_count)
      # Create a temporary Seurat object to obtain clusters
      seu_tmp <- CreateSeuratObject(counts = filt_count)
      seu_tmp <- NormalizeData(seu_tmp, verbose = FALSE)
      seu_tmp <- FindVariableFeatures(seu_tmp, verbose = FALSE)
      seu_tmp <- ScaleData(seu_tmp, verbose = FALSE)
      seu_tmp <- RunPCA(seu_tmp, verbose = FALSE)
      seu_tmp <- RunUMAP(seu_tmp, dims = 1:20, verbose = FALSE)
      seu_tmp <- FindNeighbors(seu_tmp, dims = 1:20, verbose = FALSE)
      seu_tmp <- FindClusters(seu_tmp, resolution = 0.5, verbose = FALSE)
      # Pass cluster assignments to SoupX
      meta <- seu_tmp@meta.data
      umap <- seu_tmp@reductions$umap@cell.embeddings
      sc <- setClusters(sc, setNames(meta$seurat_clusters, rownames(meta)))
      sc <- setDR(sc, umap)
      # Estimate contamination and correct the counts
      sc <- autoEstCont(sc,forceAccept = T)
      # rho[[samplelist[i]]] <- sc[["metaData"]][["rho"]][1]
      rho_val <<- sc[["metaData"]][["rho"]][1]
      count <- adjustCounts(sc, roundToInt = T)
      return(count)
    }
    
    # Run
    if(formatlist[i] == "10x"){
      raw_dir <- file.path(inputlist[i], "raw_feature_bc_matrix") 
      filt_dir <- file.path(inputlist[i], "filtered_feature_bc_matrix") 
      raw_count <- Read10X(data.dir = raw_dir)
      filt_count <- Read10X(data.dir = filt_dir)
      count <- soupx_fix(raw_count,filt_count)
    }
    if(formatlist[i] == "BGI"){
      raw_dir <- file.path(inputlist[i], "raw_matrix") 
      filt_dir <- file.path(inputlist[i], "filter_matrix") 
      raw_count <- Read10X(data.dir = raw_dir,gene.column = 1)
      filt_count <- Read10X(data.dir = filt_dir,gene.column = 1)
      count <- soupx_fix(raw_count,filt_count)
    }
  }
  
  if(opt$rmbgRNA == "decontx"){
    
    # Ambient RNA correction function
    decontx_fix <- function(count){
      seu_tmp <- CreateSeuratObject(counts = count)
      seu_tmp <- NormalizeData(seu_tmp, verbose = FALSE)
      seu_tmp <- FindVariableFeatures(seu_tmp, verbose = FALSE)
      seu_tmp <- ScaleData(seu_tmp, verbose = FALSE)
      seu_tmp <- RunPCA(seu_tmp, verbose = FALSE)
      seu_tmp <- FindNeighbors(seu_tmp, dims = 1:20, verbose = FALSE)
      seu_tmp <- FindClusters(seu_tmp, resolution = 0.3, verbose = FALSE)
      # Pass the raw matrix and the temporary cluster labels (z) to the algorithm
      decontx_res <- decontX(count, z = seu_tmp$seurat_clusters)
      # Calculate the mean contamination rate for the sample
      # rho[[samplelist[i]]] <- mean(decontx_res$contamination)
      rho_val <<- mean(decontx_res$contamination)
      # Extract the corrected matrix and round it to integers
      count <- round(decontx_res$decontXcounts)
      return(count)
    }
    
    # Run
    if(formatlist[i] == "10x"){
      count <- Read10X(data.dir = inputlist[i])
      count <- decontx_fix(count)
    }
    if(formatlist[i] == "BGI"){
      count <- Read10X(data.dir = inputlist[i],gene.column = 1)
      count <- decontx_fix(count)
    }         
    if(formatlist[i] == "count"){
      # Rows are genes and columns are cells
      count <- read.table(file = inputlist[i],header = T,com = "",sep = "\t",quote = NULL,check.names = F,row.names = 1)
      count <- as.matrix(count)
      count <- decontx_fix(count)
    }
    if(formatlist[i] == "h5"){
      count <- Read10X_h5(inputlist[i])
      count <- decontx_fix(count)
    }  
    if(formatlist[i] == "rds"){
      seu_tmp <- readRDS(inputlist[i])
      count <- GetAssayData(seu_tmp,assay = "RNA", layer = "counts")
      count <- decontx_fix(count)
    }
  }

  # Create the Seurat object
  myobj <- CreateSeuratObject(counts = count, project = samplelist[i],min.cells = 1, min.features = 1)
  
  ############ Add sample and group names
  myobj$replicate <- samplelist[i]
  myobj$group <- grouplist[i]
  myobj <- RenameCells(myobj,add.cell.id = samplelist[i])
  myobj <- NormalizeData(myobj,normalization.method = "LogNormalize",scale.factor = 10000)
  
  ############ Calculate mitochondrial gene percentage
  # Human, mouse, and rat are supported by default; other species require modification
  # Mitochondrial genes in the rat NCBI RefSeq annotation are |^ATP6$|^ATP8$|^COX1$|^COX2$|^COX3$|^CYTB$|^ND1$|^ND2$|^ND3$|^ND4$|^ND4L$|^ND5$|^ND6$
  myobj[["percent.mt"]] <- PercentageFeatureSet(myobj, pattern = "^MT-|^mt-|^Mt-|^ATP6$|^ATP8$|^COX1$|^COX2$|^COX3$|^CYTB$|^ND1$|^ND2$|^ND3$|^ND4$|^ND4L$|^ND5$|^ND6$")
  # Ribosomal genes
  myobj[["percent.ribo"]] <- PercentageFeatureSet(myobj, "^RP[SL]|^Rp[sl]")
  # Hemoglobin genes
  # Percentage hemoglobin genes - includes all genes starting with HB except HBP.
  # And finally, with the same method we will calculate proportion hemoglobin genes, which can give an indication of red blood cell contamination.
  myobj[["percent.hb"]] <- PercentageFeatureSet(myobj, "^HB[^(P)]|^Hb[^(p)]")
  
  ############ Violin plots before filtering
  p1 <- VlnPlot(myobj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo", "percent.hb"), ncol = 5, pt.size = 0.1) & theme(axis.title.x = element_blank())
  ggsave(paste0(QC_Dir,"/QC_VlnPlot_before_filter_",samplelist[i],".png"),p1,width = 10,height = 4)
  ggsave(paste0(QC_Dir,"/QC_VlnPlot_before_filter_",samplelist[i],".pdf"),p1,width = 10,height = 4)
  
  ############ Gene filtering
  # Remove genes expressed in fewer than 3 cells
  # Count the number of cells in which each gene is expressed (count > 0)
  gene_cell_counts <- rowSums(myobj[["RNA"]]$counts > 0) # v5
  # Identify genes expressed in at least 5 cells
  genes_to_keep <- names(gene_cell_counts[gene_cell_counts >= MinCellsInGene])
  # Identify genes expressed in fewer than 5 cells
  genes_to_remove <- names(gene_cell_counts[gene_cell_counts < MinCellsInGene])
  # Update the Seurat object to retain only qualifying genes
  myobj <- subset(myobj, features = genes_to_keep)
  
  ############ Cell filtering
  totalcell <- sum(myobj$nCount_RNA > 0)
  lowcell_by_Count <- sum(myobj$nCount_RNA < MinTotalUMI)
  lowcell_by_Feature <- sum(myobj$nFeature_RNA < MinGenes)
  lowcell_by_MT <- sum(myobj$percent.mt > MaxMT)
  lowcell_by_RB <- sum(myobj$percent.ribo > MaxRB)
  lowcell_by_HB <- sum(myobj$percent.hb > MaxHB)
  
  myobj <- subset(
    x = myobj,
    subset = nCount_RNA > MinTotalUMI &
      nFeature_RNA > MinGenes &
      percent.mt < MaxMT &
      percent.ribo < MaxRB &
      percent.hb < MaxHB
  )

  ############ Doublet filtering v5
  # Versions of DoubletFinder after v2.0.3 require Seurat v5
  myobj <- myobj |> FindVariableFeatures(nfeatures = 2000) |> ScaleData()
  myobj <- RunPCA(myobj, assay = "RNA", npcs = 20)
  pc.num <- 1:15
  myobj <- RunUMAP(myobj, dims = pc.num, verbose = F)
  myobj <- FindNeighbors(myobj, dims = pc.num) |> FindClusters(resolution = 0.3)
  # Find the optimal pK value
  sweep.res.list <- paramSweep(myobj, PCs = pc.num, sct = F, num.cores = 1)
  sweep.stats <- summarizeSweep(sweep.res.list, GT = F)  
  bcmvn <- find.pK(sweep.stats)
  pK_bcmvn <- bcmvn$pK[which.max(bcmvn$BCmetric)] %>% as.character() %>% as.numeric()
  cat("pK_bcmvn:",pK_bcmvn)
  # Exclude homotypic doublets that cannot be detected and optimize the expected number of doublets
  DoubletRate = ncol(myobj)*8*1e-6 # The expected doublet rate is 3.9% for 5,000 cells
  homotypic.prop <- modelHomotypic(myobj$seurat_clusters)
  nExp_poi <- round(DoubletRate*ncol(myobj)) 
  nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))
  # Identify doublets using the selected parameters
  myobj <- doubletFinder(myobj, PCs = pc.num, pN = 0.25, pK = pK_bcmvn, 
                           nExp = nExp_poi.adj, sct = F) 
  # Count and filter doublets
  DF.name <- colnames(myobj@meta.data)[grepl("DF.classification", colnames(myobj@meta.data))]
  lowcell_by_Doublet <- sum(myobj@meta.data[,DF.name] == "Doublet")
  myobj <- subset(myobj,cells = colnames(myobj)[myobj@meta.data[,DF.name] == "Singlet"])
  
  ############ Gene removal
  all_genes <- rownames(myobj)
  # Remove mitochondrial genes
  if(opt$rmMT == "true"){
    remove_gene1 <- grepl("^mt-", all_genes, ignore.case = TRUE)
    remove_gene2 <- all_genes %in% c("ATP6", "ATP8", "COX1", "COX2", "COX3", "CYTB", "ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6") # For the rat NCBI RefSeq reference genome; human genes will not be removed incorrectly
    remove_final <- remove_gene1 | remove_gene2 
    cat("Mitochondrial genes removed: ",all_genes[remove_final])
    myobj <- subset(myobj,features = all_genes[!remove_final])
  }
  # Remove ribosomal genes
  if(opt$rmRP == "true"){
    remove_gene1 <- grepl("^rp[sl]", all_genes, ignore.case = TRUE)
    remove_final <- remove_gene1
    cat("Ribosomal genes removed: ",all_genes[remove_final])
    myobj <- subset(myobj,features = all_genes[!remove_final])
  }  
  # Remove hemoglobin genes
  if(opt$rmHB == "true"){
    remove_gene1 <- grepl("^hb[^(p)]", all_genes, ignore.case = TRUE)
    remove_final <- remove_gene1
    cat("Hemoglobin genes removed: ",all_genes[remove_final])
    myobj <- subset(myobj,features = all_genes[!remove_final])
  }    
  
  ############ Median nCount and nFeature values per sample after filtering
  median_count <- myobj$nCount_RNA %>% median()  
  median_feature <- myobj$nFeature_RNA %>% median()
  
  ############ Post-filtering statistics
  remove_gene_num <- length(gene_cell_counts) - length(rownames(myobj))
  remove_cell_num <- totalcell - ncol(myobj)
  qc_table <- data.frame(samplelist[i],totalcell,lowcell_by_Count,lowcell_by_Feature,lowcell_by_MT,lowcell_by_RB,lowcell_by_HB,lowcell_by_Doublet,remove_cell_num,ncol(myobj),remove_gene_num,nrow(myobj),median_count,median_feature)
  cat(paste('Sample\tRaw cell count\tFiltered by detected molecules','(<',MinTotalUMI,')','\tFiltered by detected genes','(<',MinGenes,')','\tFiltered by mitochondrial gene percentage','(>',MaxMT,'%)','\tFiltered by ribosomal gene percentage','(>',MaxRB,'%)','\tFiltered by hemoglobin gene percentage','(>',MaxHB,'%)','\tFiltered as doublets','\tTotal filtered cells\tFinal retained cells\tGenes removed','(<',MinCellsInGene,')','\tFinal retained genes\tMedian molecules after filtering\tMedian genes after filtering\n',sep=''),file = paste0(QC_Dir,"/",samplelist[i],"_discard_stat.xls"))
  write.table(qc_table,file = paste0(QC_Dir,"/",samplelist[i],"_discard_stat.xls"),sep = "\t",append = T,col.names = F,row.names = F,quote = F )
  
  ############ Post-filtering plots
  Idents(myobj) <- "replicate"
  myobj <- NormalizeData(myobj,normalization.method = "LogNormalize",scale.factor = 10000) |> FindVariableFeatures(nfeatures = 2000)
  
  # Violin plots after filtering
  p1 <- VlnPlot(myobj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo", "percent.hb"), ncol = 5, pt.size = 0.1) & theme(axis.title.x = element_blank())
  ggsave(paste0(QC_Dir,"/QC_VlnPlot_after_filter_",samplelist[i],".png"),p1,width = 10,height = 4)
  ggsave(paste0(QC_Dir,"/QC_VlnPlot_after_filter_",samplelist[i],".pdf"),p1,width = 10,height = 4)
  
  # Correlation scatter plots
  p1 <- FeatureScatter(myobj, feature1 = "nCount_RNA", feature2 = "percent.mt", pt.size = 0.1) + coord_fixed() + theme(aspect.ratio = 1) # Keep equal x- and y-axis lengths
  p2 <- FeatureScatter(myobj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", pt.size = 0.1) + coord_fixed() + theme(aspect.ratio = 1)
  ggsave(paste0(QC_Dir,"/QC_FeatureScatter_after_filter_",samplelist[i],".png"),p1|p2,width = 9,height = 4)
  ggsave(paste0(QC_Dir,"/QC_FeatureScatter_after_filter_",samplelist[i],".pdf"),p1|p2,width = 9,height = 4)
  
  # Plot the top 10 highly variable genes
  top10 <- head(VariableFeatures(myobj), 10)
  p1 <- VariableFeaturePlot(myobj) + coord_fixed() + theme(aspect.ratio = 1,legend.position = "top")
  p2 <- LabelPoints(plot = p1, points = top10, repel = TRUE) 
  ggsave(paste0(QC_Dir,"/QC_VariableFeature_after_filter_",samplelist[i],".png"),p2,width = 6,height = 6)
  ggsave(paste0(QC_Dir,"/QC_VariableFeature_after_filter_",samplelist[i],".pdf"),p2,width = 6,height = 6)
  
  # Plot the 30 most highly expressed genes
  coum <- myobj@assays$RNA$counts
  coum <- Matrix::t(Matrix::t(coum)/Matrix::colSums(coum)) * 100
  most_expressed <- order(apply(coum, 1, median), decreasing = T)[30:1]
  print(most_expressed)
  gg <- as.data.frame(t(coum[most_expressed, ]))
  dfs <- melt(gg)
  print(head(dfs))
  p1 <- ggplot(dfs,aes(x=variable,y=value))+geom_boxplot()+coord_flip()+labs(title="Top30 most expressed genes",y="% total count per cell", x = "")+theme_bw()
  ggsave(paste0(QC_Dir,"/QC_Most_Expressed_Genes_after_filter_",samplelist[i],".png"),p1,width = 4,height = 5)
  ggsave(paste0(QC_Dir,"/QC_Most_Expressed_Genes_after_filter_",samplelist[i],".pdf"),p1,width = 4,height = 5)
  
  ############ Calculate cell-cycle scores
  # Human and mouse (including rat) gene lists are provided by default; other species require custom input files
  tryCatch(
    {
      if(opt$g2mgenelist != ""){
        g2m_genes <- read.table(opt$g2mgenelist,header = F,check.names = F,com = "",quote = "")
        g2m_genes <- g2m_genes[,1]
      }else{
        g2m_genes <- c("HMGB2","CDK1","NUSAP1","UBE2C","BIRC5","TPX2","TOP2A","NDC80","CKS2","NUF2","CKS1B","MKI67","TMPO","CENPF","TACC3","FAM64A","SMC4","CCNB2","CKAP2L","CKAP2","AURKB","BUB1","KIF11","ANP32E","TUBB4B","GTSE1","KIF20B","HJURP","CDCA3","HN1","CDC20","TTK","CDC25C","KIF2C","RANGAP1","NCAPD2","DLGAP5","CDCA2","CDCA8","ECT2","KIF23","HMMR","AURKA","PSRC1","ANLN","LBR","CKAP5","CENPE","CTCF","NEK2","G2E3","GAS2L3","CBX5","CENPA","Gtse1","Ccnb2","Ckap2","Tpx2","Ube2c","Ndc80","Aurka","Ttk","Tubb4b","Top2a","Gas2l3","Kif11","Hmgb2","G2e3","Aurkb","Kif23","Rangap1","Nusap1","Dlgap5","Nuf2","Nek2","Tmpo","Hjurp","Cdc25c","Birc5","Tacc3","Cdk1","Cks2","Cenpe","Kif2c","Ect2","Cbx5","Ncapd2","Hmmr","Cdca3","Mki67","Ctcf","Cdca2","Bub1","Kif20b","Cdc20","Anln","Lbr","Cks1b","Ckap5","Psrc1","Ckap2l","Smc4","Anp32e","Cenpa","Cenpf","Cdca8")
      }
      if(opt$sgenelist != ""){
        s_genes <- read.table(opt$sgenelist,header = F,check.names = F,com = "",quote = "")
        s_genes <- s_genes[,1]
      }else{
        s_genes <- c("MCM5","PCNA","TYMS","FEN1","MCM2","MCM4","RRM1","UNG","GINS2","MCM6","CDCA7","DTL","PRIM1","UHRF1","MLF1IP","HELLS","RFC2","RPA2","NASP","RAD51AP1","GMNN","WDR76","SLBP","CCNE2","UBR7","POLD3","MSH2","ATAD2","RAD51","RRM2","CDC45","CDC6","EXO1","TIPIN","DSCC1","BLM","CASP8AP2","USP1","CLSPN","POLA1","CHAF1B","BRIP1","E2F8","Chaf1b","Rad51","Cdc45","Mcm5","Pcna","Gins2","Dscc1","Cdc6","Ubr7","E2f8","Tyms","Wdr76","Clspn","Usp1","Casp8ap2","Pola1","Slbp","Fen1","Blm","Dtl","Ccne2","Gmnn","Rfc2","Tipin","Hells","Rrm1","Mcm4","Rpa2","Rrm2","Brip1","Nasp","Mcm2","Uhrf1","Exo1","Rad51ap1","Ung","Prim1","Cdca7","Mcm6","Msh2")
      }
      g2m_genes <- g2m_genes[g2m_genes %in% rownames(myobj)] # Extract G2/M marker genes present in the matrix
      s_genes <- s_genes[s_genes %in% rownames(myobj)] # Extract S-phase marker genes present in the matrix
      myobj <- CellCycleScoring(myobj, g2m.features = g2m_genes, s.features = s_genes) # Cell-cycle scoring uses the log-normalized data
    },
    error = function(e){message("Cell-cycle scoring error")}
  )
  
  # Remove doublet-related metadata columns
  # grepl("^pANN|^DF.classifications", colnames(myobj@meta.data))
  myobj@meta.data <- myobj@meta.data[,!grepl("^pANN|^DF.classifications|^RNA_snn|^seurat_clusters", colnames(myobj@meta.data))]
  
  #
  if(opt$rmbgRNA != "false"){myobj$rho <- rho_val}

  # Clean up
  Meta <- myobj@meta.data
  myobj <- CreateSeuratObject(counts = myobj@assays$RNA$counts,meta.data = Meta,project = samplelist[i],min.cells = 1,min.features = 1)
  
  return(myobj)
}

############ Run cell_filter
sc.list <- future_lapply(1:length(inputlist), cell_filter)
myobj <- merge(sc.list[[1]], sc.list[2:length(sc.list)])
# myobj <- JoinLayers(myobj)
########### Convert replicate and group to factors
myobj$replicate <- factor(myobj$replicate,levels = unique(samplelist))
myobj$group <- factor(myobj$group,levels = unique(grouplist))
saveRDS(myobj,"sc_qc.rds")

# Output the overall contamination-rate table
if(opt$rmbgRNA != "false"){
  rho_tab <- unique(myobj@meta.data[, c("replicate", "rho")]) 
  colnames(rho_tab) <- c("sample", "rho")
  write.table(rho_tab,"rho_bysample.xls",sep = "\t",quote = F,row.names = F,col.names = T)
}
