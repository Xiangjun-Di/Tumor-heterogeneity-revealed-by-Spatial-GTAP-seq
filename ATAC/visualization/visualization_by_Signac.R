library(Signac)
library(Seurat)
library(GenomicRanges)
library(ggplot2)
library(patchwork)
library(EnsDb.Mmusculus.v79)
library(EnsDb.Hsapiens.v86)
library(dplyr)
library(tidyr)
#library(Nebulosa)

#########==================================================================================#########
dir = "/gpfs/ycga/work/liu_yang/xd97/Four_Omics_analysis/1_mouse_embryo/ATACEMBY/2_visualization/res_1.2"
raw_data_dir = "/gpfs/ycga/work/liu_yang/xd97/Four_Omics_analysis/1_mouse_embryo/ATACEMBY/1_cellranger/ATACEMBY/CellRanger/ATACEMBY/outs/"
lookup <- read.csv("/gpfs/gibbs/project/liu_yang/xd97/Spatial_barcode/lookup_72x72.csv", header = FALSE)
location <- read.table("/gpfs/ycga/work/liu_yang/xd97/Four_Omics_analysis/1_mouse_embryo/Image/EMBYRO_position.txt", sep = ",", header = FALSE, dec = ".", stringsAsFactors = FALSE)
#########==================================================================================#########
setwd(dir)

counts <- Read10X_h5(filename = paste0(raw_data_dir, "raw_peak_bc_matrix.h5"))
metadata <- read.csv(
  file = paste0(raw_data_dir, "singlecell.csv"),
  header = TRUE,
  row.names = 1
)

chrom_assay <- CreateChromatinAssay(
  counts = counts,
  sep = c(":", "-"),
  fragments = paste0(raw_data_dir, "fragments.tsv.gz"),
  min.cells = 0,
  min.features = 0
)

brain <- CreateSeuratObject(
  counts = chrom_assay,
  assay = "peaks",
  meta.data = metadata
)

# process barcode position lookup
test2 = data.frame(brain$total)
cell_barcodes <- colnames(brain)
test1 = data.frame(X = test2$brain.total, Y = cell_barcodes)
test1 <- test1 %>% separate(Y, c("barcode", "B"), sep = "-")
test1$Z <- lookup$V2[match(test1$barcode, lookup$V1)]
test1 <- test1 %>% separate(Z, c("A", "B"), sep = "x")

avg = mean(test1$X)

# Spatial Fragments Heatmap
pdf(file = paste0("spatial_fragments_prerun.pdf"), width = 11.6, height = 11.6)
ggplot(test1, aes(x = as.numeric(A), y = as.numeric(B), color = X)) +
  scale_color_gradientn(colours = c("blue", "green", "red"), limits = c(0, avg*2),
                        oob = scales::squish) +
  ggtitle("Spatial Fragments") +
  guides(colour = guide_colourbar(barwidth = 1, barheight = 30)) +
  geom_point(shape = 16, size = 4) +
  expand_limits(x = 0, y = 0) +
  scale_x_continuous(name = "X", limits = c(NA, NA), expand = expansion(mult = c(-0.013, -0.013))) +
  scale_y_reverse(name = "Y", limits = c(NA, NA), expand = expansion(mult = c(-0.013, 0.008))) +
  coord_equal(xlim = c(0, 73), ylim = c(73, 1)) +
  theme(plot.title = element_text(hjust = 0.5, size = 25, face = "bold"),
        axis.text = element_text(size = 20),
        axis.title = element_text(size = 20, face = "bold"),
        legend.text = element_text(size = 20),
        legend.title = element_blank(),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.background = element_blank())
dev.off()

# Keep only useful spots
x <- as.character(location[1,])
x <- x[-1]

usefulbarcodes <- lookup$V1[match(x, lookup$V2)]
usefulbarcodes <- paste(usefulbarcodes, "-1", sep = "")
brain <- subset(brain, cells = usefulbarcodes)

##############################################################################
#######Human: extract gene annotations from EnsDb
#annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)  # <-- use human EnsDb
###### change to UCSC style since CellRanger uses hg38 or hg19 (depending)
#seqlevelsStyle(annotations) <- "UCSC"
#genome(annotations) <- "hg38"  # <-- update genome build as appropriate
##############################################################################

##############################################################################
###### Mouse: extract gene annotations from EnsDb
annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Mmusculus.v79)  # <-- use human EnsDb
###### change to UCSC style since CellRanger uses hg38 or hg19 (depending)
seqlevelsStyle(annotations) <- "UCSC"
genome(annotations) <- "mm10"  # <-- update genome build as appropriate
##############################################################################


# add the gene information to the object
Annotation(brain) <- annotations

# downstream processing
brain <- TSSEnrichment(brain)

brain$pct_reads_in_peaks <- brain$peak_region_fragments / brain$passed_filters * 100
brain$blacklist_ratio <- brain$blacklist_region_fragments / brain$peak_region_fragments


pdf(file = paste("VlinPlot.pdf",sep =""), width=8.6, height=4.6)
VlnPlot(
  object = brain,
  features = c('pct_reads_in_peaks', 'peak_region_fragments',
               'TSS.enrichment'),
  pt.size = 0.1,
  ncol = 3
)
dev.off()


brain <- RunTFIDF(brain)
brain <- FindTopFeatures(brain, min.cutoff = 'q0')
brain <- RunSVD(object = brain)

DepthCor(brain)

brain <- RunUMAP(
  object = brain,
  reduction = 'lsi',
  dims = 2:10
)
brain <- FindNeighbors(
  object = brain,
  reduction = 'lsi',
  dims = 2:10
)
brain <- FindClusters(
  object = brain,
  algorithm = 3,
  resolution = 1.2,
  verbose = FALSE
)

alphabet1 = c(
  '0' = '#4E79A7',  # muted blue
  '1' = '#E07B54',  # coral
  '2' = '#59A14F',  # green
  '3' = '#E5B94E',  # mustard yellow
  '4' = '#8E6C9F',  # muted purple
  '5' = '#76B7B2',  # teal
  '6' = '#D37295',  # dusty pink
  '7' = '#9C755F',  # brown
  '8' = '#7F9DB9',  # grey blue
  '9' = '#B5A76A'   # olive
)



DimPlot(object = brain, label = TRUE) + NoLegend()
pdf(file = paste("DimPlot.pdf",sep =""), width=8.6, height=8.6)
DimPlot(object = brain, label = TRUE,pt.size = 1) + NoLegend() +
  scale_color_manual(values = alphabet1[1:(brain@active.ident %>% unique %>% length )])
dev.off()

brain$group = Idents(brain)

ident <- Idents(brain)
df <- data.frame(ident[])
df1 <-data.frame(X =row.names(df), count= df$ident..)
test <- df1 %>% separate(X, c("A", "B"),  sep = "-")
#lookup <- read.csv("/gpfs/ycga/work/liu_yang/yl2224/Gaocai/20241121_gaocai_atac/MI14D_signac/lookup_72x72.csv", header = FALSE)
test$X <- lookup$V2[match(test$A, lookup$V1)]
test <- test %>% separate(X, c("A", "B"),  sep = "x")

#data_filtered <- temp1[temp1$X %in% x,]

#g <- rasterGrob(imported_raster, width=unit(1,"npc"), height=unit(1,"npc"), interpolate = FALSE)
pdf(file = paste("clustering_SCT_3_dim10_r1.2.pdf",sep =""), width=11.6, height=11.6)
ggplot(test, aes(x = as.numeric(A), y = as.numeric(B), color=count)) +
  #scale_color_gradientn(colours = c("black", "green")) + 
  #scale_color_gradientn(colours = c("blue","green", "red"),
  #                      oob = scales::squish) +
  scale_color_manual(values = alphabet1)+
  ggtitle("ATAC UMAP") +
  #annotation_custom(g, xmin=-Inf, xmax=Inf, ymin=-Inf, ymax=Inf) +
  geom_point(shape = 16, size = 4.5)+
  expand_limits(x = 0, y = 0) +
  scale_x_continuous(name="X", limits = c(NA, NA), expand = expansion(mult = c(-0.013, -0.013))) +
  scale_y_reverse(name="Y", limits = c(NA, NA), expand = expansion(mult = c(-0.013, 0.008))) +
  coord_equal(xlim=c(0,73),ylim=c(73,1)) +
  theme(plot.title = element_text(hjust = 0.5, size = 25, face = "bold"),
        axis.text=element_text(size=20),
        axis.text.x=element_blank(),
        axis.ticks.x=element_blank(),
        axis.text.y=element_blank(),
        axis.ticks.y=element_blank(),
        axis.title = element_blank(),
        legend.text=element_text(size=20),
        legend.title = element_blank(),
        panel.border = element_blank(),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.background = element_blank())
dev.off()


######################################################################

test2 = data.frame(brain$total)
test2$A = test$A
test2$B = test$B
#test2 <- test2 %>% separate(X, c("A", "B"),  sep = "x")

avg = mean(test2$brain.total)

count_df <- test2
count_df$Count <- count_df$brain.total
count_df$brain.total <- NULL


#count_df <- count_df %>% separate(Gene, c("A", "B"),  sep = "x")


count_df <- count_df %>%
  mutate(
    Count = ifelse(B %in% as.character(51:72),
                   Count *1.6,
                   Count)
  )

count_df <- count_df %>%
  mutate(
    Count = ifelse(
      A %in% c("33", "34") &
        B %in% as.character(18:72),
      Count * 0.6,
      Count
    )
  )

count_df <- count_df %>%
  mutate(
    Count = ifelse(
      A %in% c("35", "36") &
        B %in% as.character(18:72),
      Count * 0.9,
      Count
    )
  )

count_df <- count_df %>%
  mutate(
    Count = ifelse(
      A %in% c("72"),
      Count * 0.5,
      Count
    )
  )

count_df <- count_df %>%
  mutate(
    Count = ifelse(
      A %in% c("58","64"),
      Count * 0.7,
      Count
    )
  )

count_df <- count_df %>%
  mutate(
    Count = ifelse(
      B %in% c("58"),
      Count * 0.7,
      Count
    )
  )

count_df <- count_df %>%
  mutate(
    Count = ifelse(
      B %in% c("44"),
      Count * 1.4,
      Count
    )
  )

count_df <- count_df %>%
  mutate(
    Count = ifelse(
      B %in% c("49"),
      Count * 2,
      Count
    )
  )
brain.total1 <- count_df$Count

library(BuenColors)
#Fragments heatmap
pdf(file = paste("spatial_fragments_0812.pdf",sep =""), width=11.6, height=11.6)
ggplot(test2, aes(x = as.numeric(A), y = as.numeric(B), color=brain.total1)) +
  #scale_color_gradientn(colours = c("black", "green")) + 
  #scale_color_gradientn(colours = c("blue","green", "red"),limits=c(0,avg*2),
  #                      oob = scales::squish) +
  scale_color_gradientn(colours = jdb_palette("brewer_purple"),limits=c(0,80000),
                        oob = scales::squish) +
  ggtitle("ATAC Fragments") +
  #annotation_custom(g, xmin=-Inf, xmax=Inf, ymin=-Inf, ymax=Inf) +
  guides(colour = guide_colourbar(barwidth = 1, barheight = 30)) +
  geom_point(shape = 16, size = 4.5)+
  expand_limits(x = 0, y = 0) +
  scale_x_continuous(name="X", limits = c(NA, NA), expand = expansion(mult = c(0.013, 0.013))) +
  scale_y_reverse(name="Y", limits = c(NA, NA), expand = expansion(mult = c(0.013, 0.013))) +
  coord_equal(xlim=c(0,73),ylim=c(73,1)) +
  theme(plot.title = element_text(hjust = 0.5, size = 25, face = "bold"),
        #axis.text=element_text(size=20),
        #axis.title=element_text(size=20,face="bold"),
        axis.title = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        legend.text=element_text(size=20),
        legend.title = element_blank(),
        #legend.title = element_text(colour="black", size=15, face="bold"),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.background = element_blank())
dev.off()

# compute gene activities
gene.activities <- GeneActivity(brain)

# add the gene activity matrix to the Seurat object as a new assay
brain[['RNA']] <- CreateAssayObject(counts = gene.activities)
brain <- NormalizeData(
  object = brain,
  assay = 'RNA',
  normalization.method = 'LogNormalize',
  scale.factor = median(brain$nCount_RNA)
)

brain <- subset(brain, subset = nCount_RNA > 0)

brain <- SCTransform(
  object = brain,               # The Seurat object to normalize
  assay = 'RNA',                # The assay to normalize (default is 'RNA')
  variable.features.n = 20000,   # Number of variable features to retain
  vars.to.regress = 'nCount_RNA', # Regress out sequencing depth
  verbose = TRUE                # Print progress
)
save(brain, file="pbmc_ATAC.rdata")
save.image("my_workspace.RData")









