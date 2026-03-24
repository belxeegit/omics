#!/usr/bin/env nextflow

nextflow.enable.dsl=2

// ============================================================
// Pipeline RNA-Seq: análisis de expresión diferencial
// TNBC vs tejido mamario normal — GSE58135
// Análisis de Datos Ómicos, Máster en Bioinformática (UMU)
// ============================================================

params.reads        = "$projectDir/data/*_{1,2}.fastq.gz"
params.gtf          = "$projectDir/ref/gencode.v19.annotation.gtf"
params.hisat2_index = "$projectDir/ref/hisat2_index/genome"
params.outdir       = "$projectDir/results"
params.adapters     = "$projectDir/ref/TruSeq3-PE.fa"

// ============================================================
process FALCO {
    tag "$sample_id"
    publishDir "${params.outdir}/01_falco/${sample_id}", mode: 'copy'

    container 'quay.io/biocontainers/falco:1.2.4--h867801b_1'

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id), path("*.html"), emit: html
    tuple val(sample_id), path("*.txt"),  emit: txt

    script:
    """
    falco ${reads[0]} ${reads[1]} --outdir .
    """
}

// ============================================================
process TRIMMOMATIC {
    tag "$sample_id"
    publishDir "${params.outdir}/02_trimmomatic/${sample_id}", mode: 'copy'

    container 'quay.io/biocontainers/trimmomatic:0.39--hdfd78af_2'

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id),
          path("${sample_id}_R1_paired.fastq.gz"),
          path("${sample_id}_R2_paired.fastq.gz"), emit: paired
    path "${sample_id}_trimmomatic.log",            emit: log

    script:
    """
    trimmomatic PE \\
        -threads ${task.cpus} \\
        -phred33 \\
        ${reads[0]} ${reads[1]} \\
        ${sample_id}_R1_paired.fastq.gz  ${sample_id}_R1_unpaired.fastq.gz \\
        ${sample_id}_R2_paired.fastq.gz  ${sample_id}_R2_unpaired.fastq.gz \\
        ILLUMINACLIP:${params.adapters}:2:30:10 \\
        LEADING:3 TRAILING:3 \\
        SLIDINGWINDOW:4:20 \\
        MINLEN:36 \\
        2> ${sample_id}_trimmomatic.log
    """
}

// ============================================================
process FALCO_TRIMMED {
    tag "$sample_id"
    publishDir "${params.outdir}/03_falco_trimmed/${sample_id}", mode: 'copy'

    container 'quay.io/biocontainers/falco:1.2.4--h867801b_1'

    input:
    tuple val(sample_id), path(r1), path(r2)

    output:
    tuple val(sample_id), path("*.html")

    script:
    """
    falco ${r1} ${r2} --outdir .
    """
}

// ============================================================
process HISAT2_ALIGN {
    tag "$sample_id"
    publishDir "${params.outdir}/04_hisat2/${sample_id}", mode: 'copy'

    container 'quay.io/biocontainers/hisat2:2.2.1--h87f3376_4'

    input:
    tuple val(sample_id), path(r1), path(r2)

    output:
    tuple val(sample_id), path("${sample_id}.bam"), emit: bam
    path "${sample_id}_hisat2.log",                  emit: log

    script:
    """
    hisat2 \\
        -x ${params.hisat2_index} \\
        -1 ${r1} -2 ${r2} \\
        --dta \\
        -p ${task.cpus} \\
        --no-unal \\
        2> ${sample_id}_hisat2.log | \\
    samtools view -bS - > ${sample_id}.bam
    """
}

// ============================================================
process SAMTOOLS_SORT_INDEX {
    tag "$sample_id"
    publishDir "${params.outdir}/05_bam/${sample_id}", mode: 'copy'

    container 'quay.io/biocontainers/samtools:1.15.1--h1170115_0'

    input:
    tuple val(sample_id), path(bam)

    output:
    tuple val(sample_id),
          path("${sample_id}.sorted.bam"),
          path("${sample_id}.sorted.bam.bai"), emit: bam_bai

    script:
    """
    samtools sort -@ ${task.cpus} -o ${sample_id}.sorted.bam ${bam}
    samtools index ${sample_id}.sorted.bam
    """
}

// ============================================================
process FEATURECOUNTS {
    publishDir "${params.outdir}/06_featurecounts", mode: 'copy'

    container 'quay.io/biocontainers/subread:2.0.3--h9a82719_0'

    input:
    path bam_files
    path gtf

    output:
    path "counts.txt",          emit: counts
    path "counts.txt.summary",  emit: summary

    script:
    def bams = bam_files.join(' ')
    """
    featureCounts \\
        -T ${task.cpus} \\
        -p \\
        -s 0 \\
        -a ${gtf} \\
        -t exon \\
        -g gene_id \\
        -o counts.txt \\
        ${bams}
    """
}

// ============================================================
process DESEQ2 {
    publishDir "${params.outdir}/07_deseq2", mode: 'copy'

    container 'quay.io/biocontainers/bioconductor-deseq2:1.42.0--r43hf17093f_0'

    input:
    path counts
    path coldata

    output:
    path "DESeq2_results.txt", emit: results
    path "*.pdf",              emit: plots

    script:
    """
    Rscript ${projectDir}/bin/deseq2_analysis.R \\
        --counts ${counts} \\
        --coldata ${coldata} \\
        --condition tumor \\
        --reference normal \\
        --fdr 0.05 \\
        --lfc 1 \\
        --outdir .
    """
}

// ============================================================
workflow {

    reads_ch = Channel
        .fromFilePairs(params.reads, checkIfExists: true)

    // 1. QC inicial
    FALCO(reads_ch)

    // 2. Trimming
    TRIMMOMATIC(reads_ch)

    // 3. QC post-trimming
    FALCO_TRIMMED(TRIMMOMATIC.out.paired)

    // 4. Alineamiento
    HISAT2_ALIGN(TRIMMOMATIC.out.paired)

    // 5. Ordenar e indexar BAM
    SAMTOOLS_SORT_INDEX(HISAT2_ALIGN.out.bam)

    // 6. Cuantificación — recoger todos los BAM juntos
    bam_files_ch = SAMTOOLS_SORT_INDEX.out.bam_bai
        .map { sample_id, bam, bai -> bam }
        .collect()

    FEATURECOUNTS(
        bam_files_ch,
        file(params.gtf)
    )

    // 7. Expresión diferencial
    DESEQ2(
        FEATURECOUNTS.out.counts,
        file("$projectDir/data/coldata.csv")
    )
}
