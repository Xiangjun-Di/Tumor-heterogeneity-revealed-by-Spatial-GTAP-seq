# Spatial GTAP-seq Demo Dataset

## 1. Overview

To demonstrate the computational workflows of Spatial GTAP-seq, we provide a representative subset of the dataset comprising four molecular modalities: genomic DNA, chromatin accessibility (ATAC), RNA, and antibody-derived tags (ADT).

This lightweight dataset is intended to facilitate the testing and evaluation of the upstream data processing workflows without requiring users to download and process the full-scale sequencing datasets.

## 2. Demo dataset preparation

For each modality, 100,000 paired-end reads were randomly sampled from the original FASTQ files using Seqtk (v1.3) with a fixed random seed of 42. 

The same random seed was applied to the corresponding R1 and R2 FASTQ files to preserve read pairing. The resulting FASTQ files were checked for gzip integrity, read counts, and consistency of paired-end read identifiers. 

## 3. Dataset composition

| Sample ID | Modality | Read pairs | Random seed |
| --- | --- | ---: | ---: |
| GENOEMBY | Genomic DNA | 100,000 | 42 |
| ATACEMBY | Chromatin accessibility | 100,000 | 42 |
| RNAEMBY | Transcriptome | 100,000 | 42 |
| ADTEMBY | Antibody-derived tags | 100,000 | 42 |

## 4. Input files

All sequencing data are provided as gzip-compressed paired-end FASTQ files.

| Modality | Read 1 | Read 2 |
| --- | --- | --- |
| DNA | GENOEMBY_1.fq.gz | GENOEMBY_2.fq.gz |
| ATAC | ATACEMBY_1.fq.gz | ATACEMBY_2.fq.gz |
| RNA | RNAEMBY_1.fq.gz | RNAEMBY_2.fq.gz |
| ADT | ADTEMBY_1.fq.gz | ADTEMBY_2.fq.gz |

Each sample directory also contains an `MD5.txt` file for checksum verification.

## 5. Intended use

The demo dataset is designed to demonstrate the upstream computational workflows, including:

- Spatial barcode extraction and assignment.
- Sequencing read preprocessing.
- Reference genome alignment, where applicable.
- Genomic DNA and ATAC fragment processing.
- RNA gene expression matrix generation.
- ADT count matrix generation.
