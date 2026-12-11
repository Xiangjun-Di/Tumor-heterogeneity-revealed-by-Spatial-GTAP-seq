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

## Data availability

Sequencing data associated with this study are deposited under GEO accession **[GSE352237](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE352237)**. Availability is subject to the accession's release status. Large FASTQ, BAM and R object files are not included in this code repository.

## License

The custom scripts developed for this study are released under the MIT License. Third-party software packages are subject to their respective licenses. See the [LICENSE](LICENSE) file for details.



