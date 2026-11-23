############################################
# Bulk DNA / ATAC Snakemake pipeline
############################################

############################################
# Paths
############################################

#change the path
FASTQ_DIR = "/gpfs/ycga/work/liu_yang/yl2224/rawdata/20260831/01.RawData/BUBRT01"
bowtie2_index = "/gpfs/gibbs/project/liu_yang/xd97/Bulk_CNV_pipeline/human_hg38/hg38_bowtie2_index/GRCh38_noalt_decoy_as"



bowtie2_path = "/gpfs/gibbs/project/liu_yang/xd97/envs/snakemake/bin/bowtie2"
samtools_path = "/gpfs/gibbs/project/liu_yang/xd97/envs/snakemake/bin/samtools"
sambamba_path = "/gpfs/gibbs/project/liu_yang/xd97/envs/snakemake/bin/sambamba"

############################################
# Samples
############################################

(samples,) = glob_wildcards(
    f"{FASTQ_DIR}/{{sample}}_1.fq.gz"
)

samples = sorted(samples)

print("Samples:")
print(samples)

############################################
# Rules
############################################

rule all:
    input:
        expand("marked/{sample}.bam", sample=samples)


############################################
# Mapping
############################################

rule bowtie2:
    input:
        r1 = f"{FASTQ_DIR}/{{sample}}_1.fq.gz",
        r2 = f"{FASTQ_DIR}/{{sample}}_2.fq.gz"
    output:
        temp("mapped/{sample}.bam")
    log:
        "logs/bowtie2/{sample}.log"
    threads: 8
    shell:
        """
        ({bowtie2_path} \
            -x {bowtie2_index} \
            -p {threads} \
            -1 {input.r1} \
            -2 {input.r2} | \
         {samtools_path} view -Sb -@ {threads} > {output}) \
         2> {log}
        """


############################################
# Sort BAM
############################################

rule sort:
    input:
        "mapped/{sample}.bam"
    output:
        temp("sort/{sample}.bam")
    threads: 4
    shell:
        """
        {samtools_path} sort {input} -@ {threads} -o {output}
        """


############################################
# Index BAM
############################################

rule index:
    input:
        "sort/{sample}.bam"
    output:
        temp("sort/{sample}.bam.bai")
    shell:
        """
        {samtools_path} index {input}
        """


############################################
# Mark duplicates
############################################

rule sambamba_markdup:
    input:
        "sort/{sample}.bam"
    output:
        "marked/{sample}.bam"
    threads: 4
    shell:
        """
        {sambamba_path} markdup -t {threads} {input} {output}
        """
