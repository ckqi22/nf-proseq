#!/usr/bin/env nextflow
//
// SUBWORKFLOW: quantification
// 逐样本 featureCounts 对 genebody-union 注释计数（单一区域类型），
// 再把每样本计数文件合并成一张干净计数矩阵。
//
// featureCounts 每样本跑一次；signal BAM 已单端化、无 paired flag，故不加 -p。
// SE 一条 read 计一次；PE 只保留一条 signal read，每个 fragment 计一次。
//
// signal read 单端化已上移到 align_bowtie2（EXTRACT_SIGNAL_READ 每样本只抽一次），
// 此处直接吃现成的 signal_bam，不再自行抽 read1/R2。
//

include { FEATURECOUNTS      } from '../modules/featurecounts.nf'
include { FEATURECOUNTS_MERGE } from '../modules/featurecounts_merge.nf'

workflow quantification {
    take:
    signal_bam         // channel: tuple val(meta), path(signal.bam) — signal read 单端化 BAM（align_bowtie2 产出）
    genebody_union_saf // channel: tuple val(name), path(genebody_union.saf) — 区域名随文件走

    main:
    // PRO-seq 定量只取 signal read（由 signal_read 决定 R1/R2；SE 即原 read）：
    // 已在 align_bowtie2 抽好并剥 paired flag，直接喂 featureCounts，避免 -p 把 mate 也计入。
    FEATURECOUNTS(signal_bam, genebody_union_saf)

    // Collect per-sample count files -> merge into one matrix。
    FEATURECOUNTS_MERGE(FEATURECOUNTS.out.counts.collect(), 'genebody')

    emit:
    genebody_counts = FEATURECOUNTS.out.counts     // per-sample raw counts
    genebody_matrix = FEATURECOUNTS_MERGE.out.matrix   // merged matrix (gene_id, length, samples)
}
