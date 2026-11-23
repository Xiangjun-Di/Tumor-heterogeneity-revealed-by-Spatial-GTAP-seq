library(dplyr)
library(ggplot2)
library(patchwork)

# =========================================================
# 1. Read data
# =========================================================

data_dir <- "/gpfs/ycga/work/liu_yang/xd97/Four_Omics_analysis/3_Human/5_downstream_analysis/5_sanky_plot/DNA_ATAC_RNA_annotations"

rna <- read.csv(
  file.path(data_dir, "RNA_ident.csv"),
  check.names = FALSE
)

atac <- read.csv(
  file.path(data_dir, "ATAC_ident.csv"),
  check.names = FALSE
)

dna <- read.csv(
  file.path(data_dir, "DNA_ident.csv"),
  check.names = FALSE
)

out_dir <- file.path(data_dir, "Linked_UMAP_C3_Diploid")

dir.create(
  out_dir,
  showWarnings = FALSE,
  recursive = TRUE
)


# =========================================================
# 2. Prepare matched data
# =========================================================

df_dna <- dna %>%
  dplyr::transmute(
    cell = as.character(cell),
    DNA = as.character(ident),
    DNA_UMAP1 = as.numeric(UMAP1),
    DNA_UMAP2 = as.numeric(UMAP2)
  )

df_atac <- atac %>%
  dplyr::transmute(
    cell = as.character(cell),
    ATAC = as.character(ident),
    ATAC_UMAP1 = as.numeric(UMAP1),
    ATAC_UMAP2 = as.numeric(UMAP2)
  )

df_rna <- rna %>%
  dplyr::transmute(
    cell = as.character(cell),
    RNA = as.character(ident),
    RNA_UMAP1 = as.numeric(UMAP1),
    RNA_UMAP2 = as.numeric(UMAP2)
  )

# Check duplicate IDs before matching
stopifnot(
  !anyDuplicated(df_dna$cell),
  !anyDuplicated(df_atac$cell),
  !anyDuplicated(df_rna$cell)
)

# Match the same spatial spots
df_all <- df_dna %>%
  dplyr::inner_join(df_atac, by = "cell") %>%
  dplyr::inner_join(df_rna, by = "cell") %>%
  dplyr::filter(
    !is.na(DNA),
    !is.na(ATAC),
    !is.na(RNA),
    DNA != "",
    ATAC != "",
    RNA != ""
  )

df_all$sample <- sub("_.*$", "", df_all$cell)

cat("Matched spots across DNA/ATAC/RNA:", nrow(df_all), "\n")

print(table(df_all$DNA))
print(table(df_all$ATAC))
print(table(df_all$RNA))

if (nrow(df_all) == 0) {
  stop("No matched spots across the three modalities.")
}


# =========================================================
# 3. Rescale each modality into plotting windows
#
# DNA:  0-1
# ATAC: 2-3
# RNA:  4-5
# =========================================================

rescale_to_window <- function(x, to = c(0, 1)) {
  
  rng <- range(x, na.rm = TRUE)
  
  if (diff(rng) == 0) {
    return(rep(mean(to), length(x)))
  }
  
  (x - rng[1]) / diff(rng) * diff(to) + to[1]
}

df_plot <- df_all %>%
  dplyr::mutate(
    DNA_x_plot = rescale_to_window(
      DNA_UMAP1, c(0, 1)
    ),
    DNA_y_plot = rescale_to_window(
      DNA_UMAP2, c(0, 1)
    ),
    
    ATAC_x_plot = rescale_to_window(
      ATAC_UMAP1, c(2, 3)
    ),
    ATAC_y_plot = rescale_to_window(
      ATAC_UMAP2, c(0, 1)
    ),
    
    RNA_x_plot = rescale_to_window(
      RNA_UMAP1, c(4, 5)
    ),
    RNA_y_plot = rescale_to_window(
      RNA_UMAP2, c(0, 1)
    )
  )


# =========================================================
# 4. Colors
# =========================================================

# DNA colors
clone_colors <- c(
  "Diploid" = "#76B7B2",
  "C1" = "#EDC948",
  "C2" = "#E15759",
  "C3" = "#7B6FD0",
  "C4" = "#D37295",
  "C5" = "#F28E2B",
  "C6" = "#c75dab"
)

# ATAC colors (updated)
atac_cols <- c(
  "A1" = "#B487B7",
  "A2" = "#85C17E",
  "A3" = "#E6C229"
)

# RNA colors
rna_cols <- c(
  "R1" = "#81B29A",
  "R2" = "#E07A5F",
  "R3" = "#A6A0C4",
  "R4" = "#6FA8DC",
  "R5" = "#5F9EA0",
  "R6" = "#F2CC8F"
)

# Check additional levels
dna_levels <- sort(unique(df_plot$DNA))
atac_levels <- sort(unique(df_plot$ATAC))
rna_levels <- sort(unique(df_plot$RNA))

missing_dna <- setdiff(dna_levels, names(clone_colors))

if (length(missing_dna) > 0) {
  
  extra <- setNames(
    grDevices::hcl.colors(
      length(missing_dna),
      palette = "Dark 3"
    ),
    missing_dna
  )
  
  clone_colors <- c(clone_colors, extra)
}

missing_atac <- setdiff(atac_levels, names(atac_cols))

if (length(missing_atac) > 0) {
  
  extra <- setNames(
    grDevices::hcl.colors(
      length(missing_atac),
      palette = "Set 2"
    ),
    missing_atac
  )
  
  atac_cols <- c(atac_cols, extra)
}

missing_rna <- setdiff(rna_levels, names(rna_cols))

if (length(missing_rna) > 0) {
  
  extra <- setNames(
    grDevices::hcl.colors(
      length(missing_rna),
      palette = "Set 3"
    ),
    missing_rna
  )
  
  rna_cols <- c(rna_cols, extra)
}

# One combined scale for all modalities
all_colors <- c(
  clone_colors,
  atac_cols,
  rna_cols
)


# =========================================================
# 5. Overview row: DNA / ATAC / RNA
# =========================================================

p_dna <- ggplot(
  df_plot,
  aes(
    x = DNA_x_plot,
    y = DNA_y_plot,
    color = DNA
  )
) +
  geom_point(
    size = 0.8,
    alpha = 0.85
  ) +
  scale_color_manual(
    values = clone_colors
  ) +
  labs(title = "DNA") +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 18
    ),
    axis.title = element_blank(),
    legend.position = "none"
  )


p_atac <- ggplot(
  df_plot,
  aes(
    x = ATAC_x_plot,
    y = ATAC_y_plot,
    color = ATAC
  )
) +
  geom_point(
    size = 0.8,
    alpha = 0.85
  ) +
  scale_color_manual(
    values = atac_cols
  ) +
  labs(title = "ATAC") +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 18
    ),
    axis.title = element_blank(),
    legend.position = "none"
  )


p_rna <- ggplot(
  df_plot,
  aes(
    x = RNA_x_plot,
    y = RNA_y_plot,
    color = RNA
  )
) +
  geom_point(
    size = 0.8,
    alpha = 0.85
  ) +
  scale_color_manual(
    values = rna_cols
  ) +
  labs(title = "RNA") +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 18
    ),
    axis.title = element_blank(),
    legend.position = "none"
  )

p_top <- p_dna | p_atac | p_rna


# =========================================================
# 6. Function: linked UMAP for one DNA clone
#
# DNA points: DNA colors
# ATAC points: ATAC cluster colors
# RNA points: RNA cluster colors
# Lines: DNA clone color
# =========================================================

plot_clone_link <- function(
    df_plot,
    clone_name,
    max_cells = 1200,
    line_alpha = 0.15,
    line_width = 0.28,
    bg_point_size = 0.45,
    hi_point_size = 0.85
) {
  
  # -------------------------------------------------------
  # 6.1 Select the clone
  # -------------------------------------------------------
  
  df_clone <- df_plot %>%
    dplyr::filter(DNA == clone_name)
  
  if (nrow(df_clone) == 0) {
    stop(paste("No matched spots found for", clone_name))
  }
  
  # Downsample for drawing lines
  # Preserve all clone spots for highlighted UMAP points
  
  df_lines <- df_clone
  
  if (nrow(df_lines) > max_cells) {
    
    set.seed(123)
    
    df_lines <- df_lines %>%
      dplyr::slice_sample(n = max_cells)
  }
  
  hi_col <- unname(clone_colors[clone_name])
  
  
  # -------------------------------------------------------
  # 6.2 Background points
  # -------------------------------------------------------
  
  bg_dna <- df_plot %>%
    dplyr::transmute(
      x = DNA_x_plot,
      y = DNA_y_plot
    )
  
  bg_atac <- df_plot %>%
    dplyr::transmute(
      x = ATAC_x_plot,
      y = ATAC_y_plot
    )
  
  bg_rna <- df_plot %>%
    dplyr::transmute(
      x = RNA_x_plot,
      y = RNA_y_plot
    )
  
  
  # -------------------------------------------------------
  # 6.3 Highlighted points
  # Keep their original modality cluster annotations
  # -------------------------------------------------------
  
  hi_dna <- df_clone %>%
    dplyr::transmute(
      x = DNA_x_plot,
      y = DNA_y_plot,
      group = DNA
    )
  
  hi_atac <- df_clone %>%
    dplyr::transmute(
      x = ATAC_x_plot,
      y = ATAC_y_plot,
      group = ATAC
    )
  
  hi_rna <- df_clone %>%
    dplyr::transmute(
      x = RNA_x_plot,
      y = RNA_y_plot,
      group = RNA
    )
  
  
  # -------------------------------------------------------
  # 6.4 Connections between matched spots
  # -------------------------------------------------------
  
  seg1 <- df_lines %>%
    dplyr::transmute(
      x = DNA_x_plot,
      y = DNA_y_plot,
      xend = ATAC_x_plot,
      yend = ATAC_y_plot
    )
  
  seg2 <- df_lines %>%
    dplyr::transmute(
      x = ATAC_x_plot,
      y = ATAC_y_plot,
      xend = RNA_x_plot,
      yend = RNA_y_plot
    )
  
  
  # -------------------------------------------------------
  # 6.5 Cluster labels
  # -------------------------------------------------------
  
  dna_lab <- df_clone %>%
    dplyr::summarise(
      x = median(DNA_x_plot, na.rm = TRUE),
      y = median(DNA_y_plot, na.rm = TRUE)
    ) %>%
    dplyr::mutate(
      label = clone_name
    )
  
  
  atac_lab <- df_clone %>%
    dplyr::count(ATAC, sort = TRUE) %>%
    dplyr::slice_head(n = 2) %>%
    dplyr::left_join(
      df_clone %>%
        dplyr::group_by(ATAC) %>%
        dplyr::summarise(
          x = median(ATAC_x_plot, na.rm = TRUE),
          y = median(ATAC_y_plot, na.rm = TRUE),
          .groups = "drop"
        ),
      by = "ATAC"
    ) %>%
    dplyr::rename(
      label = ATAC
    )
  
  
  rna_lab <- df_clone %>%
    dplyr::count(RNA, sort = TRUE) %>%
    dplyr::slice_head(n = 2) %>%
    dplyr::left_join(
      df_clone %>%
        dplyr::group_by(RNA) %>%
        dplyr::summarise(
          x = median(RNA_x_plot, na.rm = TRUE),
          y = median(RNA_y_plot, na.rm = TRUE),
          .groups = "drop"
        ),
      by = "RNA"
    ) %>%
    dplyr::rename(
      label = RNA
    )
  
  
  # -------------------------------------------------------
  # 6.6 Draw linked UMAP
  # -------------------------------------------------------
  
  p <- ggplot() +
    
    # Grey background: DNA
    geom_point(
      data = bg_dna,
      aes(x = x, y = y),
      color = "grey75",
      size = bg_point_size,
      alpha = 0.6
    ) +
    
    # Grey background: ATAC
    geom_point(
      data = bg_atac,
      aes(x = x, y = y),
      color = "grey75",
      size = bg_point_size,
      alpha = 0.6
    ) +
    
    # Grey background: RNA
    geom_point(
      data = bg_rna,
      aes(x = x, y = y),
      color = "grey75",
      size = bg_point_size,
      alpha = 0.6
    ) +
    
    
    # -----------------------------------------------------
  # DNA -> ATAC lines
  # Same matched spot, DNA clone color
  # -----------------------------------------------------
  
  geom_segment(
    data = seg1,
    aes(
      x = x,
      y = y,
      xend = xend,
      yend = yend
    ),
    color = hi_col,
    alpha = line_alpha,
    linewidth = line_width
  ) +
    
    
    # -----------------------------------------------------
  # ATAC -> RNA lines
  # Same matched spot, DNA clone color
  # -----------------------------------------------------
  
  geom_segment(
    data = seg2,
    aes(
      x = x,
      y = y,
      xend = xend,
      yend = yend
    ),
    color = hi_col,
    alpha = line_alpha,
    linewidth = line_width
  ) +
    
    
    # -----------------------------------------------------
  # DNA highlighted points
  # DNA clone colors
  # -----------------------------------------------------
  
  geom_point(
    data = hi_dna,
    aes(
      x = x,
      y = y,
      color = group
    ),
    size = hi_point_size,
    alpha = 0.95
  ) +
    
    
    # -----------------------------------------------------
  # ATAC highlighted points
  # Original ATAC cluster colors
  # -----------------------------------------------------
  
  geom_point(
    data = hi_atac,
    aes(
      x = x,
      y = y,
      color = group
    ),
    size = hi_point_size,
    alpha = 0.95
  ) +
    
    
    # -----------------------------------------------------
  # RNA highlighted points
  # Original RNA cluster colors
  # -----------------------------------------------------
  
  geom_point(
    data = hi_rna,
    aes(
      x = x,
      y = y,
      color = group
    ),
    size = hi_point_size,
    alpha = 0.95
  ) +
    
    
    # -----------------------------------------------------
  # Shared color scale for all modalities
  # -----------------------------------------------------
  
  scale_color_manual(
    values = all_colors,
    drop = FALSE
  ) +
    
    
    # -----------------------------------------------------
  # DNA cluster label
  # -----------------------------------------------------
  
  geom_text(
    data = dna_lab,
    aes(
      x = x,
      y = y,
      label = label
    ),
    color = hi_col,
    fontface = "bold",
    size = 6
  ) +
    
    
    # -----------------------------------------------------
  # ATAC cluster labels
  # Use original ATAC colors
  # -----------------------------------------------------
  
  geom_text(
    data = atac_lab,
    aes(
      x = x,
      y = y,
      label = label,
      color = label
    ),
    fontface = "bold",
    size = 5
  ) +
    
    
    # -----------------------------------------------------
  # RNA cluster labels
  # Use original RNA colors
  # -----------------------------------------------------
  
  geom_text(
    data = rna_lab,
    aes(
      x = x,
      y = y,
      label = label,
      color = label
    ),
    fontface = "bold",
    size = 5
  ) +
    
    
    # Modality headings
    annotate(
      "text",
      x = 0.5,
      y = 1.06,
      label = "DNA",
      fontface = "bold",
      size = 6
    ) +
    
    annotate(
      "text",
      x = 2.5,
      y = 1.06,
      label = "ATAC",
      fontface = "bold",
      size = 6
    ) +
    
    annotate(
      "text",
      x = 4.5,
      y = 1.06,
      label = "RNA",
      fontface = "bold",
      size = 6
    ) +
    
    
    coord_cartesian(
      xlim = c(-0.1, 5.1),
      ylim = c(-0.05, 1.1),
      clip = "off"
    ) +
    
    labs(
      title = clone_name
    ) +
    
    theme_void(base_size = 14) +
    
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 18,
        color = hi_col
      ),
      legend.position = "none",
      plot.margin = margin(10, 10, 10, 10)
    )
  
  return(p)
}


# =========================================================
# 7. Draw Diploid and C3
# =========================================================

stopifnot(
  all(c("Diploid", "C3") %in% unique(df_plot$DNA))
)

# Diploid
p_diploid <- plot_clone_link(
  df_plot = df_plot,
  clone_name = "Diploid",
  max_cells = 1200,
  line_alpha = 0.15,
  line_width = 0.28
)

print(p_diploid)


# C3
p_c3 <- plot_clone_link(
  df_plot = df_plot,
  clone_name = "C3",
  max_cells = 1200,
  line_alpha = 0.15,
  line_width = 0.28
)

print(p_c3)


# =========================================================
# 8. Final combined figure
# =========================================================

final_plot <- p_top / p_diploid / p_c3 +
  patchwork::plot_annotation(
    title = "DNA → ATAC → RNA linked UMAP",
    theme = theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 22
      )
    )
  )

print(final_plot)


# =========================================================
# 9. Save figures
# =========================================================

ggsave(
  file.path(
    out_dir,
    "DNA_ATAC_RNA_linked_UMAP_Diploid_C3.pdf"
  ),
  final_plot,
  width = 12,
  height = 12
)

ggsave(
  file.path(
    out_dir,
    "DNA_ATAC_RNA_linked_UMAP_Diploid_C3.png"
  ),
  final_plot,
  width = 12,
  height = 12,
  dpi = 600,
  bg = "white"
)

# Save individual panels
ggsave(
  file.path(out_dir, "Linked_UMAP_Diploid.pdf"),
  p_diploid,
  width = 12,
  height = 4.5
)

ggsave(
  file.path(out_dir, "Linked_UMAP_C3.pdf"),
  p_c3,
  width = 12,
  height = 4.5
)