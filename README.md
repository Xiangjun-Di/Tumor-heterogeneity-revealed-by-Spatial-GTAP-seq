# Spatial GTAP-seq

### Tumor heterogeneity revealed by spatial four-omics sequencing

Spatial GTAP-seq is a spatial four-omics platform that jointly profiles genome-wide genomic DNA, chromatin accessibility (ATAC), gene expression (RNA), and a targeted panel of proteins (ADT) in the **same tissue section**. The approach links clonal genomic architecture with regulatory states, transcriptional programs, protein abundance and spatial tissue organization.

![Spatial GTAP-seq experimental workflow](images/spatial_gtap_workflow.png)

*Spatial GTAP-seq experimental overview. Tissue sections undergo Tn5 tagmentation, reverse transcription and spatial barcoding. DNA and cDNA are separated following lysis, and amplified genomic material is size-fractionated to obtain distinct DNA and ATAC measurements alongside RNA and ADT profiles.*

## Overview

Spatial multi-omics is essential for investigating cellular diversity and molecular interactions in the tumor microenvironment. Spatial GTAP-seq addresses the challenge of directly linking genome-wide DNA variation to chromatin accessibility, transcriptomes and selected proteins in situ. In the study's comparisons, direct DNA profiling provided more accurate and sequencing-depth-robust copy-number profiles than CNV estimates derived from ATAC or RNA.

## Key features

- **Four matched modalities:** genome-wide DNA, ATAC, RNA and a **targeted protein panel**, rather than whole-proteome profiling.
- **Spatially resolved molecular measurements:** preservation of tissue architecture through in situ barcoding.
- **Direct CNV analysis:** identification of genome-defined tumor clones from genomic DNA data.
- **Cross-modality analyses:** mapping clone-associated chromatin, expression and protein states.
- **Research workflows:** upstream read processing, quality assessment, visualization, benchmarking and figure-specific analyses.

## Applications in the study

| Biological system | Main analysis focus |
| --- | --- |
| Mouse brain | Spatially organized molecular states and quality assessment |
| Mouse embryo | Spatial ATAC and RNA annotations and integration |
| Human–mouse brain metastasis model | Tumor/host discrimination and DNA-, ATAC- and RNA-derived CNV comparisons |
| Matched primary breast cancers and lymph-node metastases | Four shared CNV clones, common LumHR identity and site-associated regulatory/transcriptional remodeling |

The dominant breast-cancer clone, C3, exhibited distinct regulatory and transcriptional states across sites, demonstrating molecular heterogeneity not fully explained by genomic clone identity alone.

## Analysis workflow

```text
Sequencing reads (FASTQ) + reference genomes + barcode resources
                   |
            Upstream processing
                   |
       +-----------+-----------+-----------+
       |           |           |           |
      DNA         ATAC        RNA         ADT
       |           |           |           |
  BWA / tags   Snakemake    ST pipeline  CITE-seq-Count
  UMI dedup    / mapping    / mapping    / count matrix
       |           |           |           |
    CNV &       peaks &     expression 
    clones      motifs      & clusters   protein maps
       +-----------+-----------+-----------+
                   |
          Cross-modality comparison
                   |
          Biological applications
```
## Repository structure

```text
.
├── README.md
├── images/                 
├── workflow/                
├── DNA/
│   ├── Upstream/{Spatial,Bulk}/
│   └── visualization/
├── ATAC/
│   ├── Upstream/
│   └── visualization/
├── RNA/
│   ├── Upstream/
│   └── visualization/
├── Protein/
│   ├── Upstream/
│   └── visualization/
├── Applications/                               
```

## System requirements

### Operating system

The computational workflows for Spatial GTAP-seq were run in a 
Linux-based high-performance computing (HPC) environment at Yale 
University. Upstream sequencing data processing was performed using 
separate Conda environments for genomic DNA, ATAC, RNA, and protein 
(ADT) data. Downstream analyses were performed in R using the RStudio 
Server interactive application.

The recorded computing environment is:

- Operating system: AlmaLinux 8.10 (64-bit)
- Architecture: x86_64
- R: 4.4.1
- RStudio Server: 2024.12.1+563

### Software dependencies and recorded versions

No standalone software package was developed in this study. The 
computational workflows consist of custom scripts and established 
bioinformatics tools. The principal software dependencies and their 
versions recorded from the analysis environments are listed below.

Once the required software dependencies have been installed,
the scripts can be executed directly.

The total setup time depends on the existing software environment,
hardware configuration, and internet connection.

#### Genomic DNA data processing

| Software | Version |
| --- | --- |
| Python | 3.11.4 |
| BWA | 0.7.19 |
| SAMtools | 1.21 |
| BEDTools | 2.31.1 |
| Sambamba | 1.0.1 |
| UMI-tools | 1.1.6 |
| pysam | 0.23.0 |
| Biopython | 1.85 |
| NumPy | 1.25.2 |
| pandas | 2.3.2 |
| SciPy | 1.16.2 |
| GNU Parallel | 20170422 |
| natsort | 8.4.0 |
| pybktree | 1.1 |

#### ATAC data processing

| Software | Version |
| --- | --- |
| Python | 3.8.20 |
| Snakemake | 6.15.5 |
| SAMtools | 1.22.1 |
| BBMap | 39.33 |
| UMI-tools | 1.0.0 |
| pysam | 0.23.3 |
| Biopython | 1.83 |
| NumPy | 1.24.4 |
| pandas | 2.0.3 |
| SciPy | 1.10.1 |
| CITE-seq-Count | 1.4.5 |
| pybktree | 1.1 |

#### RNA data processing

| Software | Version |
| --- | --- |
| Python | 3.7.1 |
| STAR | 2.7.10b |
| SAMtools | 1.9 |
| ST Pipeline | 1.8.1 |
| UMI-tools | 1.0.0 |
| HTSeq | 2.0.4 |
| Taggd | 0.3.6 |
| pysam | 0.21.0 |
| Biopython | 1.81 |
| NumPy | 1.21.6 |
| pandas | 1.3.5 |
| SciPy | 1.7.3 |
| CITE-seq-Count | 1.4.3 |

#### Protein (ADT) data processing

| Software | Version |
| --- | --- |
| Python | 3.8.20 |
| Snakemake | 6.15.5 |
| SAMtools | 1.22.1 |
| BBMap | 39.33 |
| Biopython | 1.83 |
| NumPy | 1.24.4 |
| pandas | 2.0.3 |
| HTSlib | 1.22.1 |
| PyYAML | 6.0.2 |

#### Downstream analysis in R

| R package | Version |
| --- | --- |
| Seurat | 5.1.0 |
| SeuratObject | 5.0.2 |
| Signac | 1.13.0 |
| copykit | 0.1.3 |
| harmony | 1.2.0 |
| chromVAR | 1.26.0 |
| DNAcopy | 1.78.0 |
| ggplot2 | 3.5.1 |
| dplyr | 1.1.4 |
| tidyr | 1.3.1 |
| Matrix | 1.7.0 |
| data.table | 1.15.4 |
| ComplexHeatmap | 2.20.0 |
| pheatmap | 1.0.12 |
| GenomicRanges | 1.56.1 |
| rtracklayer | 1.64.0 |
| Rsamtools | 2.20.0 |
| Biostrings | 2.72.1 |
| clusterProfiler | 4.12.0 |
| enrichplot | 1.24.0 |
| fgsea | 1.30.0 |
| msigdbr | 7.5.1 |
| UCell | 2.8.0 |
| ape | 5.8 |
| ggtree | 3.12.0 |
| patchwork | 1.2.0 |
| future | 1.33.2 |
| BiocManager | 1.30.23 |


## Data availability

Sequencing data associated with this study are deposited under GEO accession **[GSE352237](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE352237)**. Availability is subject to the accession's release status. Large FASTQ, BAM and R object files are not included in this code repository.

## License

The custom scripts developed for this study are released under the MIT License. Third-party software packages are subject to their respective licenses. See the [LICENSE](LICENSE) file for details.



