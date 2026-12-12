# Spatial GTAP-seq Demo Dataset

## 1. Overview

To demonstrate the computational workflows of Spatial GTAP-seq, we provide a representative subset of the dataset for genomic DNA.

This lightweight dataset is intended to facilitate the testing and evaluation of the upstream data processing workflows without requiring users to download and process the full-scale sequencing datasets.

## 2. Demo dataset preparation

100,000 paired-end reads were randomly sampled from the original FASTQ files using Seqtk (v1.3) with a fixed random seed of 42. 

The same random seed was applied to the corresponding R1 and R2 FASTQ files to preserve read pairing. The resulting FASTQ files were checked for gzip integrity, read counts, and consistency of paired-end read identifiers. 

## 3. Input files

All sequencing data are provided as gzip-compressed paired-end FASTQ files.

| Modality | Read 1 | Read 2 |
| --- | --- | --- |
| DNA | GENOEMBY_1.fq.gz | GENOEMBY_2.fq.gz |

### 4. Expected output

Representative outputs generated from the demo dataset
are available in the [GitHub Releases](../../releases/tag/demo-v1.0).

The demo FASTQ files can be downloaded from the 
[GitHub Releases](../../releases/tag/demo-v1.0).

