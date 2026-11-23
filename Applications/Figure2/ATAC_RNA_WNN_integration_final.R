suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(Matrix)
  library(ggplot2)
})


# ============================================================
# 0) Paths and sample name
# ============================================================

rna_base_dir <- paste0(
  "/gpfs/ycga/work/liu_yang/xd97/",
  "Four_Omics_analysis/1_mouse_embryo/WNN/",
  "RNA_expression_matrix/"
)

atac_base_dir <- paste0(
  "/gpfs/ycga/work/liu_yang/xd97/",
  "Four_Omics_analysis/1_mouse_embryo/WNN/",
  "ATAC_object/"
)

out_dir <- paste0(
  "/gpfs/ycga/work/liu_yang/xd97/",
  "Four_Omics_analysis/1_mouse_embryo/WNN/",
  "WNN_out/Final_260831/"
)

sample_name <- "Embryo"


if (!dir.exists(out_dir)) {
  dir.create(
    out_dir,
    recursive = TRUE
  )
}


set.seed(1234)



# ============================================================
# 1) Read RNA matrix
# ============================================================

rna_path <- file.path(
  rna_base_dir,
  paste0(
    sample_name,
    "_Filtered_matrix_correct.tsv"
  )
)


if (!file.exists(rna_path)) {
  stop(
    "RNA file not found: ",
    rna_path
  )
}


message("\n>>> Reading RNA file:")
message(rna_path)


temp_df <- read.table(
  rna_path,
  header = TRUE,
  row.names = 1,
  sep = "\t",
  check.names = FALSE
)


message(
  ">>> Raw RNA matrix dimension: ",
  nrow(temp_df),
  " x ",
  ncol(temp_df)
)



# ============================================================
# 2) Determine RNA matrix orientation
# ============================================================

if (!grepl(
  "^[0-9]+x[0-9]+$",
  colnames(temp_df)[1]
)) {
  
  message(
    ">>> Transposing RNA matrix..."
  )
  
  rna_counts <- t(
    as.matrix(temp_df)
  )
  
} else {
  
  message(
    ">>> RNA matrix orientation looks correct."
  )
  
  rna_counts <- as.matrix(
    temp_df
  )
}


rna_counts <- as(
  rna_counts,
  "dgCMatrix"
)


message(
  ">>> Final RNA counts dimension:"
)

message(
  "Genes: ",
  nrow(rna_counts)
)

message(
  "Cells/spots: ",
  ncol(rna_counts)
)



# ============================================================
# 3) Create RNA Seurat object
# ============================================================

rna_obj <- CreateSeuratObject(
  counts = rna_counts,
  min.cells = 1,
  min.features = 10,
  project = sample_name,
  assay = "RNA"
)


message(
  ">>> RNA Seurat object created."
)

message(
  "RNA cells/spots: ",
  ncol(rna_obj)
)

message(
  "RNA genes: ",
  nrow(rna_obj)
)


rm(
  temp_df,
  rna_counts
)

gc()



# ============================================================
# 4) Read ATAC object
# ============================================================

atac_path <- file.path(
  atac_base_dir,
  paste0(
    sample_name,
    "_pbmc_ATAC.rds"
  )
)


if (!file.exists(atac_path)) {
  stop(
    "ATAC object not found: ",
    atac_path
  )
}


message("\n>>> Reading ATAC object:")
message(atac_path)


atac_obj <- readRDS(
  atac_path
)


message(
  ">>> ATAC object class:"
)

print(
  class(atac_obj)
)


message(
  ">>> ATAC assays:"
)

print(
  Assays(atac_obj)
)


if (!("peaks" %in% Assays(atac_obj))) {
  
  stop(
    "ATAC object does not contain a 'peaks' assay."
  )
}


message(
  "ATAC cells/spots: ",
  ncol(atac_obj)
)

message(
  "ATAC peaks: ",
  nrow(atac_obj[["peaks"]])
)



# ============================================================
# 5) Match RNA and ATAC barcodes
# ============================================================

message(
  "\n>>> RNA barcode examples:"
)

print(
  head(
    colnames(rna_obj)
  )
)


message(
  "\n>>> ATAC barcode examples:"
)

print(
  head(
    colnames(atac_obj)
  )
)


common_cells <- intersect(
  colnames(rna_obj),
  colnames(atac_obj)
)


message(
  "\n>>> ====================================="
)

message(
  "RNA cells/spots:       ",
  ncol(rna_obj)
)

message(
  "ATAC cells/spots:      ",
  ncol(atac_obj)
)

message(
  "Common RNA + ATAC:     ",
  length(common_cells)
)

message(
  ">>> ====================================="
)


if (length(common_cells) == 0) {
  
  stop(
    "No common RNA/ATAC barcodes found. ",
    "Please check barcode names."
  )
}


if (length(common_cells) < 50) {
  
  stop(
    "Only ",
    length(common_cells),
    " common RNA/ATAC barcodes found. ",
    "Check barcode naming before WNN."
  )
}



# ============================================================
# 6) Keep paired RNA + ATAC spots
# ============================================================

rna_obj <- subset(
  rna_obj,
  cells = common_cells
)


atac_obj <- subset(
  atac_obj,
  cells = common_cells
)


message(
  ">>> Paired spots retained: ",
  length(common_cells)
)



# ============================================================
# 7) Add ATAC ChromatinAssay to RNA object
# ============================================================

rna_obj[["peaks"]] <- atac_obj[["peaks"]]

combined_obj <- rna_obj


message(
  "\n>>> Multimodal object created."
)


message(
  ">>> Assays:"
)

print(
  Assays(combined_obj)
)


message(
  "Cells/spots: ",
  ncol(combined_obj)
)

message(
  "RNA genes: ",
  nrow(combined_obj[["RNA"]])
)

message(
  "ATAC peaks: ",
  nrow(combined_obj[["peaks"]])
)


rm(
  rna_obj,
  atac_obj
)

gc()



# ============================================================
# 8) Add spatial coordinates
# ============================================================

coords_str <- colnames(
  combined_obj
)


if (all(
  grepl(
    "^[0-9]+x[0-9]+$",
    coords_str
  )
)) {
  
  combined_obj$spatial_X <- as.numeric(
    sub(
      "x.*",
      "",
      coords_str
    )
  )
  
  combined_obj$spatial_Y <- as.numeric(
    sub(
      ".*x",
      "",
      coords_str
    )
  )
  
  
  message(
    ">>> Spatial coordinates added."
  )
  
  message(
    ">>> X range: ",
    paste(
      range(
        combined_obj$spatial_X,
        na.rm = TRUE
      ),
      collapse = " - "
    )
  )
  
  message(
    ">>> Y range: ",
    paste(
      range(
        combined_obj$spatial_Y,
        na.rm = TRUE
      ),
      collapse = " - "
    )
  )
  
} else {
  
  warning(
    "Barcode format is not uniformly XxY. ",
    "Spatial coordinates were not added."
  )
}



# ============================================================
# 9) Detect mitochondrial gene pattern
# ============================================================

DefaultAssay(
  combined_obj
) <- "RNA"


mt_upper <- grep(
  "^MT-",
  rownames(
    combined_obj[["RNA"]]
  ),
  value = TRUE
)


mt_lower <- grep(
  "^mt-",
  rownames(
    combined_obj[["RNA"]]
  ),
  value = TRUE
)


if (length(mt_lower) > length(mt_upper)) {
  
  mt_pattern <- "^mt-"
  
} else if (length(mt_upper) > 0) {
  
  mt_pattern <- "^MT-"
  
} else {
  
  mt_pattern <- NULL
}


message(
  "\n>>> Mitochondrial gene check:"
)


if (!is.null(mt_pattern)) {
  
  message(
    ">>> Using mitochondrial pattern: ",
    mt_pattern
  )
  
  print(
    head(
      grep(
        mt_pattern,
        rownames(
          combined_obj[["RNA"]]
        ),
        value = TRUE
      ),
      10
    )
  )
  
} else {
  
  message(
    ">>> No mitochondrial genes detected."
  )
}



# ============================================================
# 10) RNA preprocessing: SCTransform
# ============================================================

message(
  "\n>>> ====================================="
)

message(
  ">>> RNA preprocessing: SCTransform"
)

message(
  ">>> ====================================="
)


DefaultAssay(
  combined_obj
) <- "RNA"


if (!is.null(mt_pattern)) {
  
  combined_obj <- PercentageFeatureSet(
    combined_obj,
    pattern = mt_pattern,
    col.name = "percent.mt"
  )
  
  
  message(
    ">>> percent.mt summary:"
  )
  
  print(
    summary(
      combined_obj$percent.mt
    )
  )
  
  
  combined_obj <- SCTransform(
    combined_obj,
    assay = "RNA",
    new.assay.name = "SCT",
    vars.to.regress = "percent.mt",
    verbose = FALSE
  )
  
} else {
  
  combined_obj <- SCTransform(
    combined_obj,
    assay = "RNA",
    new.assay.name = "SCT",
    verbose = FALSE
  )
}


message(
  ">>> SCTransform completed."
)



# ============================================================
# 11) RNA PCA
# ============================================================

DefaultAssay(
  combined_obj
) <- "SCT"


combined_obj <- RunPCA(
  combined_obj,
  assay = "SCT",
  npcs = 40,
  reduction.name = "pca",
  reduction.key = "PC_",
  verbose = FALSE
)


message(
  ">>> RNA PCA completed."
)



# ============================================================
# 12) RNA-only UMAP
# ============================================================

combined_obj <- FindNeighbors(
  combined_obj,
  reduction = "pca",
  dims = 1:30,
  graph.name = c(
    "RNA_nn",
    "RNA_snn"
  ),
  verbose = FALSE
)


combined_obj <- RunUMAP(
  combined_obj,
  reduction = "pca",
  dims = 1:30,
  reduction.name = "rna.umap",
  reduction.key = "rnaUMAP_",
  n.neighbors = 30,
  min.dist = 0.3,
  seed.use = 1234,
  verbose = FALSE
)


message(
  ">>> RNA-only UMAP completed."
)



# ============================================================
# 13) ATAC preprocessing
# ============================================================

message(
  "\n>>> ====================================="
)

message(
  ">>> ATAC preprocessing"
)

message(
  ">>> ====================================="
)


DefaultAssay(
  combined_obj
) <- "peaks"



# ------------------------------------------------------------
# ATAC QC metadata
# ------------------------------------------------------------

peaks_counts <- GetAssayData(
  combined_obj,
  assay = "peaks",
  layer = "counts"
)


combined_obj$nCount_peaks <- Matrix::colSums(
  peaks_counts
)


combined_obj$nFeature_peaks <- Matrix::colSums(
  peaks_counts > 0
)


message(
  "\n>>> nCount_peaks summary:"
)

print(
  summary(
    combined_obj$nCount_peaks
  )
)


message(
  "\n>>> nFeature_peaks summary:"
)

print(
  summary(
    combined_obj$nFeature_peaks
  )
)



# ------------------------------------------------------------
# TF-IDF normalization
# ------------------------------------------------------------

combined_obj <- RunTFIDF(
  combined_obj
)



# ------------------------------------------------------------
# Select ATAC peaks
# ------------------------------------------------------------

combined_obj <- FindTopFeatures(
  combined_obj,
  min.cutoff = "q0"
)


message(
  ">>> Number of ATAC top features: ",
  length(
    VariableFeatures(
      combined_obj[["peaks"]]
    )
  )
)



# ------------------------------------------------------------
# SVD / LSI
# ------------------------------------------------------------

combined_obj <- RunSVD(
  combined_obj,
  assay = "peaks",
  reduction.name = "lsi",
  reduction.key = "LSI_",
  n = 30
)


message(
  ">>> ATAC LSI completed."
)



# ============================================================
# 14) ATAC depth correlation
# ============================================================

message(
  "\n>>> ====================================="
)

message(
  ">>> ATAC DepthCor"
)

message(
  ">>> ====================================="
)


p_depth <- DepthCor(
  combined_obj,
  assay = "peaks",
  reduction = "lsi",
  n = 30
)


print(
  p_depth
)


lsi_embeddings <- Embeddings(
  combined_obj,
  reduction = "lsi"
)


lsi_depth_cor <- apply(
  lsi_embeddings,
  2,
  function(x) {
    
    cor(
      x,
      combined_obj$nCount_peaks,
      method = "spearman"
    )
    
  }
)


message(
  "\n>>> Spearman correlation: ",
  "each LSI dimension vs ATAC depth"
)


print(
  round(
    lsi_depth_cor,
    3
  )
)


message(
  "\n>>> LSI1 vs ATAC depth correlation: ",
  round(
    lsi_depth_cor[1],
    3
  )
)


ggsave(
  filename = file.path(
    out_dir,
    paste0(
      sample_name,
      "_ATAC_DepthCor.pdf"
    )
  ),
  plot = p_depth,
  width = 7,
  height = 5,
  bg = "white"
)


rm(
  peaks_counts
)

gc()



# ============================================================
# 15) ATAC-only UMAP
# ============================================================

message(
  "\n>>> ====================================="
)

message(
  ">>> ATAC-only UMAP"
)

message(
  ">>> Using LSI dimensions 2:10"
)

message(
  ">>> ====================================="
)


combined_obj <- FindNeighbors(
  combined_obj,
  reduction = "lsi",
  dims = 2:10,
  graph.name = c(
    "ATAC_nn",
    "ATAC_snn"
  ),
  verbose = FALSE
)


combined_obj <- RunUMAP(
  combined_obj,
  reduction = "lsi",
  dims = 2:10,
  reduction.name = "atac.umap",
  reduction.key = "atacUMAP_",
  n.neighbors = 30,
  min.dist = 0.3,
  seed.use = 1234,
  verbose = FALSE
)


message(
  ">>> ATAC-only UMAP completed."
)



# ============================================================
# 16) WNN integration
# ============================================================

message(
  "\n>>> ====================================="
)

message(
  ">>> Running RNA + ATAC WNN"
)

message(
  ">>> RNA PCA dims: 1:30"
)

message(
  ">>> ATAC LSI dims: 2:10"
)

message(
  ">>> ====================================="
)


combined_obj <- FindMultiModalNeighbors(
  combined_obj,
  reduction.list = list(
    "pca",
    "lsi"
  ),
  dims.list = list(
    1:30,
    2:10
  ),
  modality.weight.name = "RNA.weight",
  knn.graph.name = "wknn",
  snn.graph.name = "wsnn",
  weighted.nn.name = "weighted.nn",
  verbose = TRUE
)


message(
  ">>> WNN graph completed."
)



# ============================================================
# 16B) Detect modality weight immediately after WNN
# ============================================================

weight_columns_after_wnn <- grep(
  "\\.weight$",
  colnames(
    combined_obj@meta.data
  ),
  value = TRUE
)


message(
  "\n>>> Modality-weight columns created by WNN:"
)


print(
  weight_columns_after_wnn
)


if ("RNA.weight" %in% weight_columns_after_wnn) {
  
  message(
    ">>> RNA.weight detected."
  )
  
} else if ("SCT.weight" %in% weight_columns_after_wnn) {
  
  message(
    ">>> SCT.weight detected. ",
    "Copying SCT.weight to RNA.weight."
  )
  
  combined_obj$RNA.weight <-
    combined_obj$SCT.weight
  
} else {
  
  stop(
    "WNN completed, but neither RNA.weight ",
    "nor SCT.weight was found. ",
    "Available weight columns: ",
    paste(
      weight_columns_after_wnn,
      collapse = ", "
    )
  )
}



# ============================================================
# 17) WNN UMAP
# ============================================================

combined_obj <- RunUMAP(
  combined_obj,
  nn.name = "weighted.nn",
  reduction.name = "wnn.umap",
  reduction.key = "wnnUMAP_",
  min.dist = 0.3,
  seed.use = 1234,
  verbose = TRUE
)


message(
  ">>> WNN UMAP completed."
)



# ============================================================
# 18) WNN clustering
# ============================================================

# Final choice:
# resolution = 1.5

resolutions <- c(
  1.5
)


combined_obj <- FindClusters(
  combined_obj,
  graph.name = "wsnn",
  algorithm = 3,
  resolution = resolutions,
  random.seed = 1234,
  verbose = FALSE
)


message(
  ">>> WNN clustering completed."
)



# ============================================================
# 19) Color palette
# ============================================================

# 28 colors
# Designed for a softer publication-style appearance.

alphabet <- c(
  "#6E8FB3",
  "#9BB7D4",
  "#4F6D8A",
  "#79A87A",
  "#A8CFA8",
  "#5E8C61",
  "#E3A35D",
  "#F1C38A",
  "#C9873E",
  "#D97C6C",
  "#E8A39A",
  "#B45F52",
  "#9C86C8",
  "#C2B3E2",
  "#7E6AA8",
  "#6FB1A8",
  "#9FD0C9",
  "#4D8F87",
  "#567C73",
  "#C7A76C",
  "#E0C792",
  "#A8874F",
  "#C38D9E",
  "#DDB7C3",
  "#9F6F80",
  "#8C8C8C",
  "#B3B3B3",
  "#6F6F6F"
)


message(
  "\n>>> Number of colors in palette: ",
  length(alphabet)
)


if (length(alphabet) != 28) {
  
  stop(
    "Expected 28 colors, but found ",
    length(alphabet),
    "."
  )
}



# ============================================================
# 20) Identify clustering columns
# ============================================================

cluster_columns <- grep(
  "^wsnn_res\\.",
  colnames(
    combined_obj@meta.data
  ),
  value = TRUE
)


message(
  "\n>>> Available WNN clustering columns:"
)


print(
  cluster_columns
)


if (length(cluster_columns) == 0) {
  
  stop(
    "No wsnn_res.* clustering columns found."
  )
}



# ============================================================
# 21) Output WNN UMAP + spatial plots
# ============================================================

for (cc in cluster_columns) {
  
  
  # ----------------------------------------------------------
  # Resolution label
  # ----------------------------------------------------------
  
  res_label <- sub(
    "^wsnn_res\\.",
    "",
    cc
  )
  
  
  message(
    "\n>>> Plotting resolution = ",
    res_label
  )
  
  
  
  # ----------------------------------------------------------
  # Read cluster vector
  # IMPORTANT: [[cc]] must stay together.
  # ----------------------------------------------------------
  
  cluster_raw <- combined_obj[[cc]][, 1]
  
  
  cluster_numeric <- as.numeric(
    as.character(
      cluster_raw
    )
  )
  
  
  if (any(is.na(cluster_numeric))) {
    
    stop(
      "Cluster labels in ",
      cc,
      " could not be converted to numeric values."
    )
  }
  
  
  cluster_levels <- sort(
    unique(
      cluster_numeric
    )
  )
  
  
  cluster_vec <- factor(
    as.character(
      cluster_raw
    ),
    levels = as.character(
      cluster_levels
    )
  )
  
  
  n_cluster <- length(
    cluster_levels
  )
  
  
  message(
    ">>> Number of clusters = ",
    n_cluster
  )
  
  
  print(
    table(
      cluster_vec
    )
  )
  
  
  
  # ----------------------------------------------------------
  # Palette check
  # ----------------------------------------------------------
  
  if (n_cluster > length(alphabet)) {
    
    stop(
      "Resolution ",
      res_label,
      " has ",
      n_cluster,
      " clusters, but palette contains only ",
      length(alphabet),
      " colors."
    )
  }
  
  
  
  # ----------------------------------------------------------
  # Named cluster-color mapping
  # cluster 0 -> color 1
  # cluster 1 -> color 2
  # ...
  # ----------------------------------------------------------
  
  cluster_colors <- setNames(
    alphabet[
      seq_len(
        n_cluster
      )
    ],
    as.character(
      cluster_levels
    )
  )
  
  
  message(
    ">>> Cluster-color mapping:"
  )
  
  print(
    cluster_colors
  )
  
  
  
  # ----------------------------------------------------------
  # Temporary metadata
  # ----------------------------------------------------------
  
  combined_obj$temp_cluster <- cluster_vec
  
  
  
  # ==========================================================
  # 21A) WNN UMAP
  # ==========================================================
  
  p_umap <- DimPlot(
    combined_obj,
    reduction = "wnn.umap",
    group.by = "temp_cluster",
    cols = cluster_colors,
    label = TRUE,
    repel = TRUE,
    raster = FALSE
  ) +
    
    ggtitle(
      paste0(
        "WNN UMAP - resolution ",
        res_label
      )
    ) +
    
    theme_classic() +
    
    theme(
      plot.title = element_text(
        hjust = 0.5,
        size = 18,
        face = "bold"
      ),
      legend.title = element_blank(),
      legend.text = element_text(
        size = 10
      )
    )
  
  
  ggsave(
    filename = file.path(
      out_dir,
      paste0(
        sample_name,
        "_WNN_UMAP_res_",
        res_label,
        ".pdf"
      )
    ),
    plot = p_umap,
    width = 10,
    height = 8,
    bg = "white"
  )
  
  
  
  # ==========================================================
  # 21B) Spatial cluster map
  # ==========================================================
  
  if (
    !("spatial_X" %in%
      colnames(combined_obj@meta.data)) ||
    !("spatial_Y" %in%
      colnames(combined_obj@meta.data))
  ) {
    
    warning(
      "Spatial coordinates are missing. ",
      "Skipping spatial plot for resolution ",
      res_label
    )
    
  } else {
    
    
    spatial_df <- data.frame(
      barcode = colnames(
        combined_obj
      ),
      X = combined_obj$spatial_X,
      Y = combined_obj$spatial_Y,
      cluster = cluster_vec,
      stringsAsFactors = FALSE
    )
    
    
    spatial_df <- spatial_df[
      !is.na(spatial_df$X) &
        !is.na(spatial_df$Y),
    ]
    
    
    spatial_df$cluster <- factor(
      as.character(
        spatial_df$cluster
      ),
      levels = as.character(
        cluster_levels
      )
    )
    
    
    
    p_spatial <- ggplot(
      spatial_df,
      aes(
        x = X,
        y = Y,
        color = cluster
      )
    ) +
      
      geom_point(
        shape = 16,
        size = 4.5
      ) +
      
      scale_color_manual(
        values = cluster_colors,
        drop = FALSE
      ) +
      
      ggtitle(
        paste0(
          "WNN Spatial Clusters - resolution ",
          res_label
        )
      ) +
      
      scale_x_continuous(
        expand = expansion(
          mult = c(
            0.013,
            0.013
          )
        )
      ) +
      
      scale_y_reverse(
        expand = expansion(
          mult = c(
            0.013,
            0.013
          )
        )
      ) +
      
      coord_equal() +
      
      theme(
        plot.title = element_text(
          hjust = 0.5,
          size = 18,
          face = "bold",
          color = "black"
        ),
        
        legend.text = element_text(
          size = 12,
          color = "black"
        ),
        
        legend.title = element_blank(),
        
        legend.key = element_rect(
          fill = "white",
          color = NA
        ),
        
        axis.title = element_blank(),
        
        axis.text = element_blank(),
        
        axis.ticks = element_blank(),
        
        panel.grid.major = element_blank(),
        
        panel.grid.minor = element_blank(),
        
        panel.background = element_rect(
          fill = "white",
          color = NA
        ),
        
        plot.background = element_rect(
          fill = "white",
          color = NA
        ),
        
        legend.background = element_rect(
          fill = "white",
          color = NA
        )
      )
    
    
    ggsave(
      filename = file.path(
        out_dir,
        paste0(
          sample_name,
          "_WNN_Spatial_res_",
          res_label,
          ".pdf"
        )
      ),
      plot = p_spatial,
      width = 11.6,
      height = 11.6,
      bg = "white"
    )
    
  }
  
  
  message(
    ">>> Saved plots for resolution ",
    res_label
  )
  
}



# ============================================================
# Remove temporary clustering column
# ============================================================

combined_obj$temp_cluster <- NULL



# ============================================================
# 22) Select final resolution
# ============================================================

selected_resolution <- "wsnn_res.1.5"


if (!(selected_resolution %in%
      colnames(combined_obj@meta.data))) {
  
  stop(
    "Selected clustering column not found: ",
    selected_resolution
  )
}



# ------------------------------------------------------------
# Explicit numeric cluster ordering
#
# IMPORTANT:
# [[selected_resolution]] must stay together.
# ------------------------------------------------------------

final_cluster_raw <-
  combined_obj[[selected_resolution]][, 1]


final_cluster_numeric <- as.numeric(
  as.character(
    final_cluster_raw
  )
)


if (any(is.na(final_cluster_numeric))) {
  
  stop(
    "Final cluster labels could not ",
    "be converted to numeric values."
  )
}


final_cluster_levels <- sort(
  unique(
    final_cluster_numeric
  )
)


combined_obj$refined_clusters <- factor(
  as.character(
    final_cluster_raw
  ),
  levels = as.character(
    final_cluster_levels
  )
)


Idents(
  combined_obj
) <- "refined_clusters"


message(
  "\n>>> Selected final clustering = ",
  selected_resolution
)


message(
  ">>> Final number of clusters = ",
  length(
    final_cluster_levels
  )
)


message(
  ">>> Final cluster sizes:"
)


print(
  table(
    combined_obj$refined_clusters
  )
)



# ============================================================
# 23) Modality weights
# ============================================================

message(
  "\n>>> ====================================="
)

message(
  ">>> Checking WNN modality weights"
)

message(
  ">>> ====================================="
)


weight_columns <- grep(
  "\\.weight$",
  colnames(
    combined_obj@meta.data
  ),
  value = TRUE
)


message(
  "\n>>> Available modality weight columns:"
)


print(
  weight_columns
)



# ------------------------------------------------------------
# RNA modality weight
# ------------------------------------------------------------

if ("RNA.weight" %in%
    colnames(combined_obj@meta.data)) {
  
  message(
    ">>> Using RNA.weight"
  )
  
} else if ("SCT.weight" %in%
           colnames(combined_obj@meta.data)) {
  
  message(
    ">>> SCT.weight detected. ",
    "Using SCT.weight as RNA modality weight."
  )
  
  combined_obj$RNA.weight <-
    combined_obj$SCT.weight
  
} else {
  
  stop(
    "Cannot find RNA modality weight. ",
    "Available weight columns: ",
    paste(
      weight_columns,
      collapse = ", "
    )
  )
}



# ------------------------------------------------------------
# ATAC modality weight
# ------------------------------------------------------------

combined_obj$ATAC.weight <-
  1 - combined_obj$RNA.weight



# ------------------------------------------------------------
# Weight sanity checks
# ------------------------------------------------------------

if (
  any(
    combined_obj$RNA.weight < 0,
    na.rm = TRUE
  ) ||
  any(
    combined_obj$RNA.weight > 1,
    na.rm = TRUE
  )
) {
  
  warning(
    "RNA modality weights contain values ",
    "outside the expected 0-1 range."
  )
}


if (
  any(
    combined_obj$ATAC.weight < 0,
    na.rm = TRUE
  ) ||
  any(
    combined_obj$ATAC.weight > 1,
    na.rm = TRUE
  )
) {
  
  warning(
    "ATAC modality weights contain values ",
    "outside the expected 0-1 range."
  )
}


message(
  "\n>>> RNA modality weight:"
)


print(
  summary(
    combined_obj$RNA.weight
  )
)


message(
  "\n>>> ATAC modality weight:"
)


print(
  summary(
    combined_obj$ATAC.weight
  )
)


message(
  "\n>>> Mean RNA weight = ",
  round(
    mean(
      combined_obj$RNA.weight,
      na.rm = TRUE
    ),
    3
  )
)


message(
  ">>> Mean ATAC weight = ",
  round(
    mean(
      combined_obj$ATAC.weight,
      na.rm = TRUE
    ),
    3
  )
)



# ============================================================
# 24) Final color mapping
# ============================================================

final_levels <- as.character(
  final_cluster_levels
)


if (length(final_levels) > length(alphabet)) {
  
  stop(
    "Selected resolution has ",
    length(final_levels),
    " clusters, but palette contains only ",
    length(alphabet),
    " colors."
  )
}


final_colors <- setNames(
  alphabet[
    seq_along(
      final_levels
    )
  ],
  final_levels
)


message(
  "\n>>> Final cluster-color mapping:"
)


print(
  final_colors
)



# ============================================================
# 25) Final WNN UMAP
# ============================================================

p_wnn_final <- DimPlot(
  combined_obj,
  reduction = "wnn.umap",
  group.by = "refined_clusters",
  cols = final_colors,
  label = TRUE,
  repel = TRUE,
  raster = FALSE
) +
  
  ggtitle(
    "WNN"
  ) +
  
  theme_classic() +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      size = 18,
      face = "bold"
    ),
    legend.title = element_blank(),
    legend.text = element_text(
      size = 10
    )
  )


ggsave(
  filename = file.path(
    out_dir,
    paste0(
      sample_name,
      "_WNN_clusters_selected.pdf"
    )
  ),
  plot = p_wnn_final,
  width = 10,
  height = 8,
  bg = "white"
)



# ============================================================
# 26) RNA-only UMAP with final WNN clusters
# ============================================================

p_rna <- DimPlot(
  combined_obj,
  reduction = "rna.umap",
  group.by = "refined_clusters",
  cols = final_colors,
  label = TRUE,
  repel = TRUE,
  raster = FALSE
) +
  
  ggtitle(
    "RNA"
  ) +
  
  theme_classic() +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      size = 18,
      face = "bold"
    ),
    legend.title = element_blank(),
    legend.text = element_text(
      size = 10
    )
  )


ggsave(
  filename = file.path(
    out_dir,
    paste0(
      sample_name,
      "_RNA_UMAP_WNNclusters.pdf"
    )
  ),
  plot = p_rna,
  width = 10,
  height = 8,
  bg = "white"
)



# ============================================================
# 27) ATAC-only UMAP with final WNN clusters
# ============================================================

p_atac <- DimPlot(
  combined_obj,
  reduction = "atac.umap",
  group.by = "refined_clusters",
  cols = final_colors,
  label = TRUE,
  repel = TRUE,
  raster = FALSE
) +
  
  ggtitle(
    "ATAC"
  ) +
  
  theme_classic() +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      size = 18,
      face = "bold"
    ),
    legend.title = element_blank(),
    legend.text = element_text(
      size = 10
    )
  )


ggsave(
  filename = file.path(
    out_dir,
    paste0(
      sample_name,
      "_ATAC_UMAP_WNNclusters.pdf"
    )
  ),
  plot = p_atac,
  width = 10,
  height = 8,
  bg = "white"
)



# ============================================================
# 28) RNA modality weight
# ============================================================

p_rna_weight <- FeaturePlot(
  combined_obj,
  reduction = "wnn.umap",
  features = "RNA.weight",
  raster = FALSE
) +
  
  ggtitle(
    "RNA modality weight"
  ) +
  
  theme_classic() +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      size = 18,
      face = "bold"
    )
  )


ggsave(
  filename = file.path(
    out_dir,
    paste0(
      sample_name,
      "_RNA_weight.pdf"
    )
  ),
  plot = p_rna_weight,
  width = 10,
  height = 8,
  bg = "white"
)



# ============================================================
# 29) ATAC modality weight
# ============================================================

p_atac_weight <- FeaturePlot(
  combined_obj,
  reduction = "wnn.umap",
  features = "ATAC.weight",
  raster = FALSE
) +
  
  ggtitle(
    "ATAC modality weight"
  ) +
  
  theme_classic() +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      size = 18,
      face = "bold"
    )
  )


ggsave(
  filename = file.path(
    out_dir,
    paste0(
      sample_name,
      "_ATAC_weight.pdf"
    )
  ),
  plot = p_atac_weight,
  width = 10,
  height = 8,
  bg = "white"
)



# ============================================================
# 30) Save cluster-color table
# ============================================================

cluster_color_table <- data.frame(
  cluster = names(
    final_colors
  ),
  color = unname(
    final_colors
  ),
  stringsAsFactors = FALSE
)


write.table(
  cluster_color_table,
  file = file.path(
    out_dir,
    paste0(
      sample_name,
      "_WNN_cluster_colors.tsv"
    )
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


message(
  ">>> Cluster-color table saved."
)



# ============================================================
# 31) Save cluster assignments
# ============================================================

cluster_assignment_table <- data.frame(
  barcode = colnames(
    combined_obj
  ),
  cluster = as.character(
    combined_obj$refined_clusters
  ),
  RNA_weight = combined_obj$RNA.weight,
  ATAC_weight = combined_obj$ATAC.weight,
  stringsAsFactors = FALSE
)


if (
  "spatial_X" %in%
  colnames(combined_obj@meta.data) &&
  "spatial_Y" %in%
  colnames(combined_obj@meta.data)
) {
  
  cluster_assignment_table$spatial_X <-
    combined_obj$spatial_X
  
  cluster_assignment_table$spatial_Y <-
    combined_obj$spatial_Y
}


write.table(
  cluster_assignment_table,
  file = file.path(
    out_dir,
    paste0(
      sample_name,
      "_WNN_cluster_assignments.tsv"
    )
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


message(
  ">>> Cluster assignment table saved."
)



# ============================================================
# 32) Save final Seurat object
# ============================================================

output_rds <- file.path(
  out_dir,
  paste0(
    sample_name,
    "_RNA_ATAC_WNN_final.rds"
  )
)


saveRDS(
  combined_obj,
  file = output_rds
)



# ============================================================
# 33) Final summary
# ============================================================

message(
  "\n>>> ====================================="
)

message(
  ">>> WNN analysis completed."
)

message(
  ">>> Final object:"
)

message(
  output_rds
)

message(
  ">>> ====================================="
)


message(
  "\n>>> Final assays:"
)

print(
  Assays(
    combined_obj
  )
)


message(
  "\n>>> Final reductions:"
)

print(
  Reductions(
    combined_obj
  )
)


message(
  "\n>>> Final graphs:"
)

print(
  Graphs(
    combined_obj
  )
)


message(
  "\n>>> Final dimensions:"
)


message(
  "Cells/spots = ",
  ncol(
    combined_obj
  )
)


message(
  "RNA genes = ",
  nrow(
    combined_obj[["RNA"]]
  )
)


message(
  "ATAC peaks = ",
  nrow(
    combined_obj[["peaks"]]
  )
)


message(
  "\n>>> Selected clustering:"
)

message(
  selected_resolution
)


message(
  ">>> Final number of clusters: ",
  length(
    final_cluster_levels
  )
)


message(
  "\n>>> Cluster sizes:"
)

print(
  table(
    combined_obj$refined_clusters
  )
)


message(
  "\n>>> RNA weight summary:"
)

print(
  summary(
    combined_obj$RNA.weight
  )
)


message(
  "\n>>> ATAC weight summary:"
)

print(
  summary(
    combined_obj$ATAC.weight
  )
)


message(
  "\n>>> Done."
)