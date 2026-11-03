#!/usr/bin/env nextflow
//
// SUBWORKFLOW: preprocess
// Chains: fastqc -> fastp -> process_fastp -> (optional rrna_align)
// Purpose: 读段质控 + 接头修剪 + 可选 rRNA 比对/去除
//

include { FASTQC as FASTQC_RAW     } from '../modules/fastqc.nf'
include { FASTP                    } from '../modules/fastp.nf'
include { FASTQC as FASTQC_TRIMMED } from '../modules/fastqc.nf'
include { PROCESS_FASTP            } from '../modules/process_fastp.nf'
include { RRNA_ALIGN               } from '../modules/bowtie2/rrna_align.nf'

workflow preprocess {
    take:
    read_ch                          // channel: tuple val(meta), path(reads)
    trimming                         // val: Map(r1_orientation, adapter_r1, adapter_r2)
    umi                              // val: Map(enabled, location, length)
    rrna_index_ch                    // channel: tuple val(meta), path(index_dir)
    align_rrna                       // val: 是否执行 rRNA 比对
    remove_rrna                      // val: 是否丢弃命中 rRNA 的 reads

    main:
    // ------------------------------------------------------------------
    // Step 1: (fastqc wrapper)
    // ------------------------------------------------------------------
    FASTQC_RAW(read_ch)

    // ------------------------------------------------------------------
    // Step 2: Adapter trimming and read QC with fastp (fastp wrapper)
    // ------------------------------------------------------------------
    FASTP(read_ch, trimming, umi)

    // ------------------------------------------------------------------
    // Step 3: (fastqc wrapper)
    // ------------------------------------------------------------------
    FASTQC_TRIMMED(FASTP.out.trimmed_reads)

    // ------------------------------------------------------------------
    // Step 4: Process fastp output (base quality plots, read statistics)
    // ------------------------------------------------------------------
    PROCESS_FASTP(FASTP.out.json.map { _meta, json -> json }.collect())

    // ------------------------------------------------------------------
    // Step 5: rRNA 比对/去除（opt-in）
    //   align_rrna=false 完全跳过；true 时比对 rRNA，
    //   remove_rrna=true 才用过滤后的 reads 进入比对。
    // ------------------------------------------------------------------
    if (align_rrna) {
        RRNA_ALIGN(FASTP.out.trimmed_reads, rrna_index_ch, remove_rrna, umi)
        reads_for_align = remove_rrna ? RRNA_ALIGN.out.clean_reads : FASTP.out.trimmed_reads
        rrna_rate_ch    = RRNA_ALIGN.out.rrna_rate
        rrna_summary_ch = RRNA_ALIGN.out.rrna_summary
    } else {
        reads_for_align = FASTP.out.trimmed_reads
        rrna_rate_ch    = channel.empty()
        rrna_summary_ch = channel.empty()
    }

    emit:
    // Cutadapt / QC outputs
    fastqc_raw_zip      = FASTQC_RAW.out.zip
    fastqc_raw_html     = FASTQC_RAW.out.html
    fastp_json          = FASTP.out.json
    fastp_html          = FASTP.out.html
    fastqc_trimmed_zip  = FASTQC_TRIMMED.out.zip
    fastqc_trimmed_html = FASTQC_TRIMMED.out.html
    fastp_log           = FASTP.out.log
    trimmed_reads       = FASTP.out.trimmed_reads
    alignment_reads     = reads_for_align
    rrna_rate           = rrna_rate_ch       // signal read 口径的 rRNA 比例 TSV
    rrna_summary        = rrna_summary_ch    // bowtie2 原始 stderr（全部输入 reads/pairs）
    base_quality_plot   = PROCESS_FASTP.out.base_quality_plot
    statistics          = PROCESS_FASTP.out.statistics
}
