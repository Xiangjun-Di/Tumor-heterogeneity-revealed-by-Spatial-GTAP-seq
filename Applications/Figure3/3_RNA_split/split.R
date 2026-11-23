library(Seurat)
library(ggplot2)
library(plyr)
library(gridExtra)
library(magrittr)
library(tidyr)
library(raster)
library(OpenImageR)
library(ggpubr)
library(grid)
library(wesanderson)
library(dplyr)
library(Matrix)
library(BuenColors)
#library(tidyverse)


#dir <- "/gpfs/ycga/work/liu_yang/xd97/FFPE_triomics_analysis/2_FFPE_RNA_final/1_mousebrain_merged3_direct_enriched_kit/visualization/protein_coding/original"  
#setwd(dir) 
setwd("/gpfs/ycga/work/liu_yang/xd97/Four_Omics_analysis/2_CERE/1_RNA/ST_pipeline/split")

my_data <- read.table(file = 'RNACERE_stdata_gene_symbol_names.tsv', sep = '\t', header = TRUE, stringsAsFactors=FALSE) 
head(my_data)

# Human
human.genes <- grep("^GRCh38_", colnames(my_data), value = TRUE)

# Mouse（根据你的数据修改前缀）
mouse.genes <- grep("^mm10___", colnames(my_data), value = TRUE)

human.mat <- my_data[, c("X", human.genes), drop = FALSE]
mouse.mat <- my_data[, c("X", mouse.genes), drop = FALSE]

write.table(human.mat, file = 'CERE_ST_Human_expression_matrix.tsv', sep = '\t',col.names=TRUE, row.names = FALSE, quote = FALSE)
write.table(mouse.mat, file = 'CERE_ST_Mouse_expression_matrix.tsv', sep = '\t',col.names=TRUE, row.names = FALSE, quote = FALSE)


