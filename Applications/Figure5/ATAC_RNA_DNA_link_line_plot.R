library(copykit)
library(SummarizedExperiment)
library(magrittr)
library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
library(rhdf5)
library(Matrix)
library(sctransform)
library(plyr)
library(gridExtra)
library(magrittr)
library(tidyr)
library(raster)
#library(OpenImageR)
library(ggpubr)
library(grid)
#library(wesanderson)
library(cowplot)
#library(dittoSeq)
library(GenomicRanges)
library(BiocParallel)
library(aCGH)

setwd("/gpfs/ycga/work/liu_yang/xd97/Four_Omics_analysis/3_Human/5_downstream_analysis/6_CNV_ATACgenescore_RNAgeneexpression_dosage_line_plot/merged_copykit_ownRNA_ownATAC/1_BRT01")
load("/gpfs/gibbs/project/liu_yang/xd97/CNV_ref_genome/copykit_environment_human.RData")

#prepare DNA data
load("/gpfs/ycga/work/liu_yang/xd97/Four_Omics_analysis/3_Human/5_downstream_analysis/Spatial_copykit_261108/copykit_Primary01.rdata")
copykit = copykit_Primary01
#save(copykit, file = "copykit_runCluster_for_genedosageV1_only.rdata")
rm(copykit_Primary01)

#prepare RNA data
load("/gpfs/ycga/work/liu_yang/xd97/Four_Omics_analysis/3_Human/1_BRT01/3_RNA/2_visualization/BRT01_RNA_object_261111.rdata")
pbmc_rna=pbmc
rm(pbmc)

load("/gpfs/ycga/work/liu_yang/xd97/Four_Omics_analysis/3_Human/5_downstream_analysis/Spatial_copykit_261108/pbmc_RNA_BRT01.rdata")
pbmc_BRT01
head(pbmc_rna@meta.data)
head(pbmc_BRT01@meta.data)

subclone_df <- data.frame(
  spot = sub("^BRT01_", "", rownames(pbmc_BRT01@meta.data)),
  subclones = pbmc_BRT01@meta.data$subclones
)

pbmc_rna$subclones <- subclone_df$subclones[
  match(colnames(pbmc_rna), subclone_df$spot)
]

table(pbmc_rna$subclones, useNA = "ifany")

sum(is.na(pbmc_rna$subclones))

head(pbmc_rna@meta.data)



#prepareATAC data
load("/gpfs/ycga/work/liu_yang/xd97/Four_Omics_analysis/3_Human/1_BRT01/4_ATAC/visualization/BRT01_pbmc_ATAC.rdata")
obj_atac=brain
rm(brain)


load("/gpfs/ycga/work/liu_yang/xd97/Four_Omics_analysis/3_Human/5_downstream_analysis/Spatial_copykit_261108/atac_BRT01.rdata")
head(atac_BRT01@meta.data)
head(obj_atac@meta.data)

subclone_df <- data.frame(
  barcode = sub("^BRT01_", "", rownames(atac_BRT01@meta.data)),
  subclones = atac_BRT01@meta.data$subclones
)

obj_atac$subclones <- subclone_df$subclones[
  match(colnames(obj_atac), subclone_df$barcode)
]

table(obj_atac$subclones, useNA = "ifany")

sum(!colnames(obj_atac) %in% subclone_df$barcode)

head(obj_atac@meta.data)


##############################
head(pbmc_rna@meta.data)
head(obj_atac@meta.data)



Assays(obj_atac)

#gene.activities <- GeneActivity(obj_atac)
# add the gene activity matrix to the Seurat object as a new assay and normalize it
#obj_atac[['RNA']] <- CreateAssayObject(counts = gene.activities)
#obj_atac <- NormalizeData(
#  object = obj_atac,
#  assay = 'RNA',
#  normalization.method = 'LogNormalize',
#  scale.factor = median(obj_atac$nCount_RNA)
#)
DefaultAssay(obj_atac) <- 'RNA'
DefaultAssay(obj_atac)


table(obj_atac$subclones)
table(pbmc_rna$subclones)

# ============================================================
# ============================================================

library(Seurat)
library(Signac)
library(copykit)
library(Matrix)
library(ggplot2)
library(dplyr)
library(tidyr)
library(cowplot)
library(SummarizedExperiment)

# ============================================================
# 1. Settings
# ============================================================

clone_names <- c("C1", "C2", "C3", "C4")
all_groups <- c("Diploid", clone_names)

rna_assay <- "RNA"
atac_assay <- "RNA"  # ATAC-derived GeneActivity assay

# Output directory
outdir <- "DNA_RNA_ATAC_GeneDosage"

dir.create(outdir, showWarnings = FALSE)

# ============================================================
# 2. Check clone information
# ============================================================

print(table(pbmc_rna$subclones))
print(table(obj_atac$subclones))

stopifnot(
  all(all_groups %in% pbmc_rna$subclones),
  all(all_groups %in% obj_atac$subclones)
)

# Check assays
print(Assays(pbmc_rna))
print(Assays(obj_atac))

# Check gene activity features
head(rownames(obj_atac[[atac_assay]]))

# ============================================================
# 3. Gene-bin mapping file
# ============================================================

gene_bin_file <- paste0(
  "/gpfs/ycga/work/liu_yang/xd97/",
  "FFPE_triomics_analysis/1_FFPE_CNV_final/",
  "14_BRX50_PBRD_BM01_BM02_integration/",
  "step3_mRNA_genedosage_7clones/",
  "build_hg38_gene_bin_map/",
  "hg38_bin_gene_map_geneStart.tsv"
)

gene_bin <- read.table(
  gene_bin_file,
  header = TRUE,
  stringsAsFactors = FALSE
)

head(gene_bin)

# ============================================================
# 4. RNA expression normalization
# ============================================================

pbmc_rna <- NormalizeData(
  pbmc_rna,
  assay = rna_assay,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)

rna_mat <- GetAssayData(
  pbmc_rna,
  assay = rna_assay,
  layer = "data"
)

# ============================================================
# 5. ATAC gene activity normalization
# ============================================================

# Run only if this assay contains GeneActivity counts
obj_atac <- NormalizeData(
  obj_atac,
  assay = atac_assay,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)

atac_mat <- GetAssayData(
  obj_atac,
  assay = atac_assay,
  layer = "data"
)

# ============================================================
# 6 Function: Calculate clone-level mean expression
# ============================================================

calc_clone_mean <- function(mat, meta, groups) {
  
  # Ensure metadata matches matrix columns
  meta <- meta[colnames(mat), , drop = FALSE]
  
  # Check
  if (any(is.na(meta$subclones))) {
    stop("Some cells have missing subclone annotations.")
  }
  
  result <- lapply(groups, function(cl) {
    
    # Extract cells belonging to each clone
    cells <- rownames(meta)[
      as.character(meta$subclones) == cl
    ]
    
    cat(cl, ":", length(cells), "spots\n")
    
    if (length(cells) == 0) {
      stop(paste("No cells found for:", cl))
    }
    
    # Mean expression for each gene
    Matrix::rowMeans(
      mat[, cells, drop = FALSE]
    )
  })
  
  result <- as.data.frame(
    do.call(cbind, result)
  )
  
  colnames(result) <- groups
  
  result$gene <- rownames(result)
  
  return(result)
}
# ============================================================
# 7. Clone information
# ============================================================

rna_clone <- pbmc_rna$subclones
names(rna_clone) <- colnames(pbmc_rna)

atac_clone <- obj_atac$subclones
names(atac_clone) <- colnames(obj_atac)

# ============================================================
# 8. Calculate mean expression / activity
# ============================================================

# ============================================================
# RNA clone-level mean
# ============================================================

rna_mean <- calc_clone_mean(
  mat = rna_mat,
  meta = pbmc_rna@meta.data,
  groups = all_groups
)

# ============================================================
# ATAC clone-level mean
# ============================================================

atac_mean <- calc_clone_mean(
  mat = atac_mat,
  meta = obj_atac@meta.data,
  groups = all_groups
)
# ============================================================
# 9. Clone vs Diploid differences
# ============================================================

for (cl in clone_names) {
  
  rna_mean[[paste0("sub_", cl, "_exp")]] <-
    rna_mean[[cl]] - rna_mean$Diploid
  
  atac_mean[[paste0("sub_", cl, "_atac")]] <-
    atac_mean[[cl]] - atac_mean$Diploid
}

# ============================================================
# 10. Extract differences
# ============================================================

rna_diff <- rna_mean %>%
  dplyr::select(
    gene,
    dplyr::all_of(
      paste0("sub_", clone_names, "_exp")
    )
  )

atac_diff <- atac_mean %>%
  dplyr::select(
    gene,
    dplyr::all_of(
      paste0("sub_", clone_names, "_atac")
    )
  )

head(rna_diff)
head(atac_diff)

# Save results
write.csv(
  rna_diff,
  file.path(outdir, "RNA_clone_vs_Diploid.csv"),
  row.names = FALSE
)

write.csv(
  atac_diff,
  file.path(outdir, "ATAC_clone_vs_Diploid.csv"),
  row.names = FALSE
)

# ============================================================
# 11. CopyKit consensus CNV
# ============================================================

copykit_consensus <- calcConsensus(copykit)

copykit_consensus <- runConsensusPhylo(
  copykit_consensus
)

# Extract consensus matrix
raw_mtx_cnv <- as.data.frame(
  copykit_consensus@consensus
)

# Check clone columns
print(colnames(raw_mtx_cnv))

clone_names <- c("C1", "C2", "C3", "C4")
required_cols <- c("Diploid", clone_names)

stopifnot(
  all(required_cols %in% colnames(raw_mtx_cnv))
)

# ============================================================
# 12. Add genomic information
# ============================================================

chr_ranges <- as.data.frame(
  SummarizedExperiment::rowRanges(copykit_consensus)
)

stopifnot(
  nrow(raw_mtx_cnv) == nrow(chr_ranges),
  all(c("seqnames", "abspos") %in% colnames(chr_ranges))
)

raw_mtx_cnv$chr <- as.character(
  chr_ranges$seqnames
)

raw_mtx_cnv$abspos <- as.numeric(
  chr_ranges$abspos
)

# ============================================================
# 12.1 Correct chromosome order
# ============================================================

chr_order <- paste0("chr", 1:22)

raw_mtx_cnv <- raw_mtx_cnv %>%
  dplyr::filter(
    chr %in% chr_order
  ) %>%
  dplyr::mutate(
    chr = factor(
      chr,
      levels = chr_order
    )
  ) %>%
  dplyr::arrange(
    chr,
    abspos
  ) %>%
  dplyr::mutate(
    bins = dplyr::row_number()
  )

# ============================================================
# 12.2 Check chromosome order
# ============================================================

chr_check <- raw_mtx_cnv %>%
  dplyr::group_by(chr) %>%
  dplyr::summarise(
    start_bin = min(bins),
    end_bin = max(bins),
    n_bins = dplyr::n(),
    .groups = "drop"
  )

print(chr_check)

# ============================================================
# 13. CNV clone vs Diploid
# ============================================================

cnv_changes_diploid <- raw_mtx_cnv

for (cl in clone_names) {
  
  cnv_changes_diploid[[
    paste0("cnv_", cl, "_vsDiploid")
  ]] <-
    cnv_changes_diploid[[cl]] -
    cnv_changes_diploid$Diploid
}

head(cnv_changes_diploid)

# Save
write.csv(
  cnv_changes_diploid,
  file.path(
    outdir,
    "DNA_CNV_clone_vs_Diploid.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 14. Prepare gene-bin mapping
# ============================================================

gene_bin_sel <- gene_bin %>%
  dplyr::select(
    gene,
    bins = pos
  ) %>%
  dplyr::mutate(
    gene = as.character(gene),
    bins = as.integer(bins)
  ) %>%
  dplyr::filter(
    gene %in% intersect(
      rna_diff$gene,
      atac_diff$gene
    )
  ) %>%
  dplyr::distinct(gene, bins)

head(gene_bin_sel)

# ============================================================
# 15. Check genomic bin numbers
# ============================================================

range(gene_bin_sel$bins, na.rm = TRUE)
range(cnv_changes_diploid$bins, na.rm = TRUE)

# Check mapping
sum(gene_bin_sel$bins %in% cnv_changes_diploid$bins)

# ============================================================
# 16. Merge DNA, RNA and ATAC
# ============================================================

multiomics_df <- cnv_changes_diploid %>%
  dplyr::inner_join(
    gene_bin_sel,
    by = "bins"
  ) %>%
  dplyr::left_join(
    rna_diff,
    by = "gene"
  ) %>%
  dplyr::left_join(
    atac_diff,
    by = "gene"
  )

head(multiomics_df)

# Check matched genes and bins
cat(
  "Matched genes:",
  dplyr::n_distinct(multiomics_df$gene),
  "\n"
)

cat(
  "Matched bins:",
  dplyr::n_distinct(multiomics_df$bins),
  "\n"
)

# Save
write.csv(
  multiomics_df,
  file.path(
    outdir,
    "DNA_RNA_ATAC_gene_bin_merged.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 16. Segment-level RNA and ATAC differences
# ============================================================

segment_results <- list()

safe_median <- function(x) {
  if (all(is.na(x))) {
    return(NA_real_)
  }
  median(x, na.rm = TRUE)
}

for (cl in clone_names) {
  
  cat("Processing:", cl, "\n")
  
  cnv_col <- paste0(
    "cnv_", cl, "_vsDiploid"
  )
  
  rna_col <- paste0(
    "sub_", cl, "_exp"
  )
  
  atac_col <- paste0(
    "sub_", cl, "_atac"
  )
  
  # ----------------------------------------------------------
  # A. One row per CNV bin
  # ----------------------------------------------------------
  
  bin_df <- cnv_changes_diploid %>%
    dplyr::select(
      bins,
      chr,
      CNV = dplyr::all_of(cnv_col)
    ) %>%
    dplyr::arrange(bins) %>%
    dplyr::distinct(
      bins,
      .keep_all = TRUE
    )
  
  # ----------------------------------------------------------
  # B. Define contiguous CNV segments
  # ----------------------------------------------------------
  
  # Keep 3 decimal places to avoid tiny numerical differences
  bin_df <- bin_df %>%
    dplyr::mutate(
      CNV_round = round(CNV, 3),
      new_segment = dplyr::row_number() == 1L |
        chr != dplyr::lag(chr) |
        CNV_round != dplyr::lag(CNV_round)
    )
  
  bin_df$new_segment[is.na(bin_df$new_segment)] <- TRUE
  
  bin_df$segment <- cumsum(
    bin_df$new_segment
  )
  
  # ----------------------------------------------------------
  # C. Extract RNA and ATAC for each gene
  # ----------------------------------------------------------
  
  gene_df <- multiomics_df %>%
    dplyr::select(
      bins,
      gene,
      RNA = dplyr::all_of(rna_col),
      ATAC = dplyr::all_of(atac_col)
    ) %>%
    dplyr::left_join(
      bin_df %>%
        dplyr::select(bins, segment),
      by = "bins"
    )
  
  # ----------------------------------------------------------
  # D. Segment-level median
  # ----------------------------------------------------------
  
  segment_df <- gene_df %>%
    dplyr::group_by(segment) %>%
    dplyr::summarise(
      RNA_segment_median = safe_median(RNA),
      ATAC_segment_median = safe_median(ATAC),
      n_genes = dplyr::n_distinct(gene),
      .groups = "drop"
    )
  
  # ----------------------------------------------------------
  # E. Merge back to genomic bins
  # ----------------------------------------------------------
  
  result <- bin_df %>%
    dplyr::left_join(
      segment_df,
      by = "segment"
    ) %>%
    dplyr::mutate(
      Clone = cl
    )
  
  segment_results[[cl]] <- result
  
  write.csv(
    result,
    file.path(
      outdir,
      paste0(
        cl,
        "_DNA_RNA_ATAC_segments.csv"
      )
    ),
    row.names = FALSE
  )
}

# Check C3 result
head(segment_results[["C3"]])

# ============================================================
# 17. Define chromosome coordinates
# ============================================================

# Derive chromosome boundaries from current CNV data
chr_coords <- cnv_changes_diploid %>%
  dplyr::group_by(chr) %>%
  dplyr::summarise(
    chr_start = min(bins),
    chr_end = max(bins),
    .groups = "drop"
  ) %>%
  dplyr::arrange(chr_start) %>%
  dplyr::mutate(
    chr_mid = (chr_start + chr_end) / 2
  )

chr_breaks <- head(
  chr_coords$chr_end,
  -1
)

chr_labels <- chr_coords$chr

chr_mid <- chr_coords$chr_mid

# ============================================================
# 18. Z-score function
# ============================================================

zscore <- function(x) {
  
  valid <- is.finite(x)
  
  if (sum(valid) < 2) {
    return(rep(NA_real_, length(x)))
  }
  
  s <- sd(x[valid])
  
  if (!is.finite(s) || s == 0) {
    return(rep(NA_real_, length(x)))
  }
  
  result <- rep(NA_real_, length(x))
  
  result[valid] <- (
    x[valid] - mean(x[valid])
  ) / s
  
  result
}

# ============================================================
# 19. Plot DNA + RNA + ATAC
# ============================================================

plot_list <- list()

for (cl in clone_names) {
  
  df_plot <- segment_results[[cl]] %>%
    dplyr::select(
      bins,
      CNV,
      RNA = RNA_segment_median,
      ATAC = ATAC_segment_median
    ) %>%
    tidyr::pivot_longer(
      cols = c(CNV, RNA, ATAC),
      names_to = "Modality",
      values_to = "Value"
    ) %>%
    dplyr::group_by(Modality) %>%
    dplyr::mutate(
      Zscore = zscore(Value)
    ) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      Modality = factor(
        Modality,
        levels = c("CNV", "RNA", "ATAC")
      )
    )
  
  p <- ggplot(
    df_plot,
    aes(
      x = bins,
      y = Zscore,
      color = Modality,
      group = Modality
    )
  ) +
    
    geom_hline(
      yintercept = 0,
      linetype = "dotted",
      color = "grey60"
    ) +
    
    geom_vline(
      xintercept = chr_breaks,
      linetype = "dashed",
      color = "grey80",
      linewidth = 0.3
    ) +
    
    geom_line(
      linewidth = 0.7,
      na.rm = TRUE
    ) +
    
    scale_color_manual(
      values = c(
        "CNV" = "#5085C4",
        "RNA" = "#D88FA7",
        "ATAC" = "#79AD8B"
      )
    ) +
    
    scale_x_continuous(
      breaks = chr_mid,
      labels = chr_labels,
      expand = expansion(mult = c(0, 0))
    ) +
    
    labs(
      title = paste0(
        cl,
        " vs Diploid"
      ),
      x = "Genomic coordinates",
      y = "Standardized relative change (Z-score)",
      color = NULL
    ) +
    
    theme_classic(base_size = 12) +
    
    theme(
      legend.position = "top",
      plot.title = element_text(
        hjust = 0.5,
        size = 14,
        face = "bold"
      ),
      axis.text.x = element_text(
        angle = 90,
        hjust = 1,
        vjust = 0.5,
        size = 9,
        color = "black"
      ),
      axis.text.y = element_text(
        size = 10,
        color = "black"
      ),
      axis.title = element_text(
        size = 12,
        color = "black"
      )
    )
  
  plot_list[[cl]] <- p
  
  print(p)
  
  ggsave(
    filename = file.path(
      outdir,
      paste0(
        cl,
        "_DNA_RNA_ATAC_ThreeLines.pdf"
      )
    ),
    plot = p,
    width = 12,
    height = 5,
    useDingbats = FALSE
  )
}

# ============================================================
# 20. Combine C1-C4 into multipage PDF
# ============================================================

pdf(
  file.path(
    outdir,
    "C1_C4_DNA_RNA_ATAC_ThreeLines.pdf"
  ),
  width = 12,
  height = 5
)

for (cl in clone_names) {
  print(plot_list[[cl]])
}

dev.off()

# ============================================================
# 21. Three aligned tracks (C3 example)
# ============================================================

df_c3 <- segment_results[["C3"]]

plot_track <- function(df, y_col, color, ylabel) {
  
  ggplot(
    df,
    aes(
      x = bins,
      y = .data[[y_col]]
    )
  ) +
    geom_hline(
      yintercept = 0,
      color = "grey70",
      linetype = "dotted"
    ) +
    geom_line(
      color = color,
      linewidth = 0.7,
      na.rm = TRUE
    ) +
    geom_vline(
      xintercept = chr_breaks,
      linetype = "dashed",
      color = "grey85"
    ) +
    scale_x_continuous(
      breaks = chr_mid,
      labels = chr_labels,
      expand = expansion(mult = c(0, 0))
    ) +
    labs(
      x = NULL,
      y = ylabel
    ) +
    theme_classic(base_size = 11) +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank()
    )
}

# DNA
p_dna <- plot_track(
  df_c3,
  "CNV",
  "#5085C4",
  "DNA CNV difference"
)

# RNA
p_rna <- plot_track(
  df_c3,
  "RNA_segment_median",
  "#D88FA7",
  "RNA expression difference"
)

# ATAC
p_atac <- plot_track(
  df_c3,
  "ATAC_segment_median",
  "#79AD8B",
  "ATAC gene activity difference"
) +
  theme(
    axis.text.x = element_text(
      angle = 90,
      hjust = 1,
      vjust = 0.5
    ),
    axis.ticks.x = element_line()
  ) +
  labs(x = "Genomic coordinates")

p_combined <- cowplot::plot_grid(
  p_dna,
  p_rna,
  p_atac,
  ncol = 1,
  align = "v",
  axis = "lr",
  rel_heights = c(1, 1, 1.2)
)

p_combined

ggsave(
  file.path(
    outdir,
    "C3_DNA_RNA_ATAC_ThreeTracks.pdf"
  ),
  plot = p_combined,
  width = 12,
  height = 9,
  useDingbats = FALSE
)



