#!/usr/bin/env nextflow
//
// SUBWORKFLOW: align_bowtie2
// Chains: alignment -> signal read 单端化
// Purpose: 产出全量 bam(+bai)、未比对 bam(unmapped_bam)、signal read 单端 bam(+bai) + 计数
//

include { ALIGN as BOWTIE2_ALIGN} from '../modules/bowtie2/align.nf'
include { UMI_DEDUP             } from '../modules/umi_tools/dedup.nf'
include { EXTRACT_SIGNAL_READ   } from '../modules/extract_signal_read.nf'

workflow align_bowtie2{
    take:
    reads_ch          // channel: [ val(meta), [ reads ] ]
    index_ch          // tuple(val(meta), path(index_dir)) — bowtie2 索引目录，从 *.1.bt2 反推前缀
    spike_chroms_ch   // List<Path>；空 List = 不剔 spike（无 spike-in）
    umi               // val: Map(enabled, location, length)

    main:
    // ------------------------------------------------------------------
    // Step 1: alignment
    // ------------------------------------------------------------------
    BOWTIE2_ALIGN(reads_ch, index_ch)

    raw_bam_bai_ch = BOWTIE2_ALIGN.out.bam
        .join(BOWTIE2_ALIGN.out.bai, by: [0], remainder: true)

    // ------------------------------------------------------------------
    // Step 2: UMI dedup（可选）
    //   必须在 EXTRACT_SIGNAL_READ 之前：PE 去重依赖双 mate。
    //   原始 BAM/BAI 保留交付；analysis_bam 开启时用去重结果。
    // ------------------------------------------------------------------
    UMI_DEDUP(umi.enabled ? raw_bam_bai_ch : channel.empty())

    analysis_bam_ch = umi.enabled ? UMI_DEDUP.out.bam : BOWTIE2_ALIGN.out.bam

    // ------------------------------------------------------------------
    // Step 3: signal read 单端化（PE reverse→R1 / PE forward→R2 / SE→原 bam）
    //   signal_bam 供下游 quantification(featureCounts) 与 pol2_count(BAMCOVERAGE) 共享，
    //   每样本只抽一次，避免两处各自 inline 抽信号 read。
    //   同一趟扫描写出 total/main/spike mapped 计数（signal_counts.tsv）。
    // ------------------------------------------------------------------
    EXTRACT_SIGNAL_READ(analysis_bam_ch, spike_chroms_ch)

    emit:
    bam               = BOWTIE2_ALIGN.out.bam              // 原始比对 BAM（始终交付）
    bai               = BOWTIE2_ALIGN.out.bai              // 原始 BAM index
    dedup_bam         = UMI_DEDUP.out.bam                  // UMI 关闭时为空
    dedup_bai         = UMI_DEDUP.out.bai                  // UMI 关闭时为空
    dedup_log         = UMI_DEDUP.out.log                  // UMI 关闭时为空
    unmapped_bam      = BOWTIE2_ALIGN.out.unmapped_bam     // tuple(meta, unmapped.bam) — 未比对 reads（SE=整条 / PE=仅 signal read），供排查/重比对
    signal_bam_bai    = EXTRACT_SIGNAL_READ.out.signal_bam_bai    // tuple(meta, signal.bam, signal.bam.bai) — signal read 单端化 BAM + 索引
    signal_counts     = EXTRACT_SIGNAL_READ.out.signal_counts     // tuple(meta, signal_counts.tsv) — 单行三列 mapped 计数
    main_mapped       = EXTRACT_SIGNAL_READ.out.main_mapped // tuple(meta, sample.main_mapped.txt) — signal read mapped（纯主，剔 spike 后）；NORMALIZE 的深度分母
    alignRate         = BOWTIE2_ALIGN.out.alignRate
}
