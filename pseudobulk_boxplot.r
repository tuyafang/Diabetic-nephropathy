#!/usr/bin/env Rscript
# ==============================================================================
# Pseudobulk TPM boxplot of key genes across cell types (4 datasets)
# - pseudobulk by customclassif x replicate (sum raw counts)
# - TPM via union-exon gene length (GTF), log2(TPM+1)
# - pairwise Wilcoxon within each cell type, BH-FDR across all tests per dataset
# - 8-gene facet boxplot, one figure per dataset
# - cached intermediates allow replot without re-loading Seurat objects
#
# Usage:
#   Rscript pseudobulk_boxplot.R            # compute everything
#   Rscript pseudobulk_boxplot.R --replot   # reuse cache, only redraw figures
# ==============================================================================
rm(list = ls())
options(stringsAsFactors = FALSE, warn = 1)

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(data.table)
  library(GenomicRanges)
  library(IRanges)
  library(S4Vectors)
})

args <- commandArgs(trailingOnly = TRUE)
replot_only <- "--replot" %in% args

out_root <- "/public/home/wuyf/project/singlecell/ABL2020-08035/analysis/review_2612/pseudobulk"
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

min_cells <- 10

gtf_map <- c(
  mouse = "/public/genome_new/mouse/gencode_GRCm39_M34/annotation/GTF_GFF3/gencode.vM34.chr_patch_hapl_scaff.annotation.corrected.gtf",
  human = "/public/genome_new/human/gencode_GRCh38_v45/annotation/GTF_GFF3/gencode.v45.chr_patch_hapl_scaff.annotation_corrected.gtf"
)
gene_map <- list(
  mouse = c("Vegfd", "Erg", "Ptprb", "Mertk", "Pros1", "Spp1", "Cebpb", "Foxo1"),
  human = c("VEGFD", "ERG", "PTPRB", "MERTK", "PROS1", "SPP1", "CEBPB", "FOXO1")
)
col_map <- list(
  mouse = c(Vegfd = "Vegfd", Erg = "Erg", Ptprb = "Ptprb", Mertk = "Mertk",
            Pros1 = "Pros1", Spp1 = "Spp1", Cebpb = "Cebpb", Foxo1 = "Foxo1"),
  human = c(VEGFD = "VEGFD", ERG = "ERG", PTPRB = "PTPRB", MERTK = "MERTK",
            PROS1 = "PROS1", SPP1 = "SPP1", CEBPB = "CEBPB", FOXO1 = "FOXO1")
)

datasets <- list(
  list(id = "scRNA_GSE146912_mouse", species = "mouse",
       group_order = c("ob", "ob_ob_wk12", "ob_ob_wk21"),
       rds = "/public/home/wuyf/project/singlecell/ABL2020-08035/basic/scRNA_GSE146912_mouse/result/singlecell/2_cells_analysis/cells_analysis.rds"),
  list(id = "scRNA_GSE209781_human", species = "human",
       group_order = c("NM", "DKD"),
       rds = "/public/home/wuyf/project/singlecell/ABL2020-08035/basic/scRNA_GSE209781_human/result/singlecell/2_cells_analysis/cells_analysis.rds"),
  list(id = "snRNA_GSE131882_human", species = "human",
       group_order = c("Ctrl", "DM"),
       rds = "/public/home/wuyf/project/singlecell/ABL2020-08035/basic/snRNA_GSE131882_human/result/singlecell/2_cells_analysis/cells_analysis.rds"),
  list(id = "snRNA_GSE184652_mouse", species = "mouse",
       group_order = c("db_m", "db_db"),
       rds = "/public/home/wuyf/project/singlecell/ABL2020-08035/basic/snRNA_GSE184652_mouse/result/singlecell/2_cells_analysis/cells_analysis.rds")
)

# ==============================================================================
# Utility functions
# ==============================================================================
write_tsv <- function(x, file) {
  x <- as.data.frame(x, check.names = FALSE)
  write.table(x, file = file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
}

save_plot <- function(p, file, width, height) {
  ggsave(paste0(file, ".pdf"), p, width = width, height = height)
  ggsave(paste0(file, ".png"), p, width = width, height = height, dpi = 300)
}

get_gene_lengths <- function(species) {
  cache <- file.path(out_root, paste0("gene_length_", species, ".rds"))
  if (file.exists(cache)) {
    message("  [lengths] load cache: ", cache)
    return(readRDS(cache))
  }
  message("  [lengths] parse GTF: ", gtf_map[[species]])
  dt <- data.table::fread(gtf_map[[species]], sep = "\t", header = FALSE,
                          select = c(1, 3, 4, 5, 9), quote = "",
                          showProgress = FALSE, data.table = FALSE,
                          col.names = c("chr", "type", "start", "end", "attr"))
  ex <- dt[dt$type == "exon", , drop = FALSE]; ge <- dt[dt$type == "gene", , drop = FALSE]
  rm(dt); gc(verbose = FALSE)
  get_attr <- function(x, key) {
    m <- regexec(sprintf('%s "([^"]*)"', key), x)
    out <- regmatches(x, m)
    vapply(out, function(z) if (length(z) >= 2) z[2] else NA_character_, character(1))
  }
  ex$gene_id <- get_attr(ex$attr, "gene_id"); ex$gene_name <- get_attr(ex$attr, "gene_name")
  if (all(is.na(ex$gene_name))) ex$gene_name <- get_attr(ex$attr, "gene")
  ge$gene_id <- get_attr(ge$attr, "gene_id"); ge$gene_name <- get_attr(ge$attr, "gene_name")
  if (length(ge$gene_name) == 0 || all(is.na(ge$gene_name))) ge$gene_name <- get_attr(ge$attr, "gene")
  sym <- ge$gene_name[match(ex$gene_id, ge$gene_id)]
  sym[is.na(sym)] <- ex$gene_name[is.na(sym)]
  ex$symbol <- sym
  keep <- !is.na(ex$gene_id) & !is.na(ex$symbol) & ex$symbol != "" &
          is.finite(ex$start) & is.finite(ex$end) & ex$end >= ex$start
  ex <- ex[keep, , drop = FALSE]
  gr <- GenomicRanges::GRanges(seqnames = ex$chr, ranges = IRanges::IRanges(ex$start, ex$end), gene_id = ex$gene_id)
  red <- GenomicRanges::reduce(S4Vectors::split(gr, gr$gene_id))
  len_by_gene <- sum(IRanges::width(red))
  ex_sym <- unique(ex[, c("gene_id", "symbol")])
  df <- data.frame(gene_id = names(len_by_gene), length = as.numeric(len_by_gene), stringsAsFactors = FALSE)
  df$symbol <- ex_sym$symbol[match(df$gene_id, ex_sym$gene_id)]
  df <- df[!is.na(df$symbol) & df$symbol != "", , drop = FALSE]
  sym_len <- tapply(df$length, df$symbol, sum)
  sym_len <- sym_len[is.finite(sym_len) & sym_len > 0]
  out <- as.numeric(sym_len); names(out) <- names(sym_len)
  saveRDS(out, cache)
  out
}

compute_tpm <- function(count_mat, gene_len) {
  common <- base::intersect(rownames(count_mat), names(gene_len))
  if (length(common) < 100) return(NULL)
  rate <- count_mat[common, , drop = FALSE] / as.numeric(gene_len[common])
  lib <- colSums(rate)
  lib[!is.finite(lib) | lib <= 0] <- NA_real_
  tpm <- sweep(rate, 2, lib, "/") * 1e6
  log2(tpm + 1)
}

# ==============================================================================
# Pseudobulk calculation
# ==============================================================================
run_pseudobulk <- function(ds) {
  ds_dir <- file.path(out_root, ds$id)
  dir.create(ds_dir, recursive = TRUE, showWarnings = FALSE)
  cache <- file.path(ds_dir, "plot_cache.rds")

  if (replot_only && file.exists(cache)) {
    message("== [", ds$id, "] replot from cache")
    return(readRDS(cache))
  }

  message("== [", ds$id, "] reading: ", ds$rds)
  obj <- readRDS(ds$rds)
  DefaultAssay(obj) <- "RNA"

  if (inherits(obj[["RNA"]], "Assay5")) {
    cl <- SeuratObject::Layers(obj[["RNA"]], search = "^counts")
    if (length(cl) > 1) obj[["RNA"]] <- SeuratObject::JoinLayers(obj[["RNA"]])
  }

  meta <- obj@meta.data
  meta$celltype <- as.character(meta$customclassif)
  meta$replicate <- as.character(meta$replicate)
  meta$group <- as.character(meta$group)
  good <- !is.na(meta$celltype) & meta$celltype != "" & !is.na(meta$replicate) & meta$replicate != ""
  obj <- subset(obj, cells = rownames(meta)[good])

  # Use numeric pb_id values without underscores to prevent Seurat from replacing "_" with "-"
  key <- paste(obj$customclassif, obj$replicate, sep = "\034")
  lev <- unique(key)
  code <- sprintf("PB%05d", match(key, lev))
  obj$pb_id <- code

  first <- !duplicated(key)
  sm <- data.frame(
    pb_id = code[first],
    celltype = as.character(obj$customclassif)[first],
    replicate = as.character(obj$replicate)[first],
    group = as.character(obj$group)[first],
    stringsAsFactors = FALSE
  )
  sm$ncell <- as.integer(table(key)[key[first]])
  sm <- sm[sm$ncell >= min_cells, , drop = FALSE]
  rownames(sm) <- NULL

  message("  aggregating raw counts (", ncol(obj), " cells)...")
  pb <- AggregateExpression(obj, assays = "RNA", group.by = "pb_id",
                            return.seurat = FALSE, verbose = FALSE)
  pb_counts <- if (is.list(pb) && "RNA" %in% names(pb)) pb[["RNA"]] else pb
  rm(pb); gc(verbose = FALSE)
  pb_counts <- round(as.matrix(pb_counts[, sm$pb_id, drop = FALSE]))

  write_tsv(data.frame(gene = rownames(pb_counts), pb_counts, check.names = FALSE),
            file.path(ds_dir, "pseudobulk_raw_counts.xls"))
  write_tsv(sm, file.path(ds_dir, "sample_map.xls"))

  gene_len <- get_gene_lengths(ds$species)
  log2tpm <- compute_tpm(pb_counts, gene_len)
  if (is.null(log2tpm)) stop("TPM failed (too few genes with length) for ", ds$id)

  write_tsv(data.frame(gene = rownames(log2tpm), log2tpm, check.names = FALSE),
            file.path(ds_dir, "pseudobulk_log2_tpm1.xls"))

  gene_set <- gene_map[[ds$species]]
  present <- base::intersect(gene_set, rownames(log2tpm))
  missing <- base::setdiff(gene_set, present)
  if (length(missing) > 0) message("  WARNING missing genes: ", paste(missing, collapse = ", "))

  # long table
  df <- as.data.frame(t(log2tpm[present, , drop = FALSE]), check.names = FALSE)
  df$pb_id <- rownames(df)
  long <- merge(df, sm, by = "pb_id", all.x = TRUE)
  long <- pivot_longer(long, cols = all_of(present), names_to = "gene", values_to = "log2tpm")
  long$gene <- factor(long$gene, levels = present)
  write_tsv(long, file.path(ds_dir, "plot_data_long.xls"))

  # pairwise Wilcoxon within each cell type, BH across all tests in this dataset
  groups <- unique(sm$group)
  pairs <- if (length(groups) >= 2) combn(groups, 2, simplify = FALSE) else list()
  res <- list()
  cts <- unique(long$celltype)
  for (ct in cts) {
    sub_ct <- long[long$celltype == ct, , drop = FALSE]
    for (g in present) {
      sub_g <- sub_ct[sub_ct$gene == g, , drop = FALSE]
      for (pr in pairs) {
        x <- sub_g$log2tpm[sub_g$group == pr[1] & !is.na(sub_g$log2tpm)]
        y <- sub_g$log2tpm[sub_g$group == pr[2] & !is.na(sub_g$log2tpm)]
        pval <- NA_real_
        if (length(x) >= 2 && length(y) >= 2) {
          pval <- tryCatch(suppressWarnings(wilcox.test(x, y)$p.value),
                           error = function(e) NA_real_)
        }
        res[[length(res) + 1]] <- data.frame(
          dataset = ds$id, celltype = ct, gene = g,
          group1 = pr[1], group2 = pr[2], n1 = length(x), n2 = length(y),
          pvalue = pval, stringsAsFactors = FALSE
        )
      }
    }
  }
  sig <- bind_rows(res)
  sig$padj <- NA_real_
  ok <- !is.na(sig$pvalue)
  if (any(ok)) sig$padj[ok] <- p.adjust(sig$pvalue[ok], method = "BH")
  sig$stars <- ifelse(is.na(sig$padj), "",
               ifelse(sig$padj < 0.001, "***",
               ifelse(sig$padj < 0.01, "**",
               ifelse(sig$padj < 0.05, "*", ""))))
  write_tsv(sig, file.path(ds_dir, "significance_pairwise.xls"))

  cache_data <- list(id = ds$id, long = long, sig = sig,
                     genes = present, groups = groups)
  saveRDS(cache_data, cache)
  cache_data
}

# ==============================================================================
# Plotting
# ==============================================================================
draw_boxplot <- function(cd) {
  ds_dir <- file.path(out_root, cd$id)
  long <- cd$long; sig <- cd$sig; present <- cd$genes; groups <- cd$groups

  long$group <- factor(long$group, levels = groups)

  pal <- c("#4E79A7", "#F28E2B", "#59A14F", "#E15759", "#B07AA1")[seq_along(groups)]
  names(pal) <- groups

  # Y position: above each cell type box within each gene facet
  ypos <- long %>%
    group_by(gene, celltype) %>%
    summarise(ymax = max(log2tpm, na.rm = TRUE), .groups = "drop") %>%
    group_by(gene) %>%
    mutate(yrange = max(ymax) - min(ymax),
           ypos = ymax + 0.08 * ifelse(yrange > 0, yrange, 1)) %>%
    ungroup()

  ann <- sig %>% filter(!is.na(padj), padj < 0.05, stars != "") %>%
    group_by(celltype, gene) %>% slice_min(padj, n = 1) %>% ungroup() %>%
    select(celltype, gene, stars)
  if (nrow(ann) > 0) {
    ann <- merge(ann, ypos[, c("gene", "celltype", "ypos")], by = c("gene", "celltype"))
    ann$gene <- factor(ann$gene, levels = present)
  }

  p <- ggplot(long, aes(x = celltype, y = log2tpm, fill = group)) +
    geom_boxplot(outlier.shape = NA, linewidth = 0.25, width = 0.72,
                 position = position_dodge(width = 0.78)) +
    geom_point(size = 0.5, alpha = 0.65, stroke = 0,
               position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.78)) +
    facet_wrap(~gene, scales = "free_y", ncol = 4) +
    scale_fill_manual(values = pal, name = NULL) +
    labs(x = NULL, y = "log2(TPM+1)") +
    theme_bw(base_size = 9) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 7, colour = "black"),
      axis.text.y = element_text(size = 7, colour = "black"),
      axis.title.y = element_text(size = 9),
      strip.text = element_text(size = 9, face = "bold"),
      strip.background = element_rect(fill = "grey92", colour = NA),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(linewidth = 0.4, colour = "grey40"),
      legend.position = "top",
      legend.key.size = grid::unit(0.32, "cm"),
      legend.text = element_text(size = 8),
      plot.margin = margin(4, 6, 4, 4)
    )

  if (nrow(ann) > 0) {
    p <- p + geom_text(data = ann, aes(x = celltype, y = ypos, label = stars),
                       inherit.aes = FALSE, size = 2.9, vjust = 0)
  }

  n_ct <- length(unique(long$celltype))
  w <- max(11, 2.2 + n_ct * 0.42)
  h <- (2.4 + ceiling(length(present) / 4) * 2.0) * 2 / 3
  save_plot(p, file.path(ds_dir, paste0("Boxplot_", cd$id)), w, h)
  message("  figure saved: Boxplot_", cd$id)
}

# ==============================================================================
# Main loop
# ==============================================================================
for (ds in datasets) {
  cd <- run_pseudobulk(ds)
  if (!is.null(ds$group_order)) cd$groups <- ds$group_order
  draw_boxplot(cd)
}
message("\nAll done. Output: ", out_root)
