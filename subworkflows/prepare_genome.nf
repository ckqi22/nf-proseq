#!/usr/bin/env nextflow
//
// SUBWORKFLOW: prepare_genome
// 解析参考基因组（fasta + bowtie2 index），并从参考 GTF 生成
// BED（tss/promoter/genebody）+ tx2gene 映射 + genebody-union SAF 注释。
//

include { GTF2ANNO } from '../modules/gtf2anno.nf'
include { BOWTIE2_BUILD } from '../modules/bowtie2/build.nf'
include { SPIKEIN_CONCAT } from '../modules/spikein/spikein_concat.nf'

workflow prepare_genome {
    take:
    config_ch         // channel: val(map) — genome_fasta / bowtie2_index / gtf / build / spike_fasta

    main:
    // ------------------------------------------------------------------
    // annotation：一次解析 GTF，产出 TSS/promoter/genebody BED + tx2gene + genebody-union SAF
    // ------------------------------------------------------------------
    GTF2ANNO(config_ch.map { it -> it.gtf })

    // ------------------------------------------------------------------
    // reference: fasta + bowtie2 index
    // ------------------------------------------------------------------
    // `index` 统一为「索引所在目录」（path，stage 后 align 从 *.1.bt2 反推前缀）。
    //   - 无 spike：直接用 DB 预建索引的父目录（bowtie2_index 是无后缀前缀）
    //   - 有 spike + spike_index：用预构建合并索引的父目录（跳过 concat+build）
    //   - 有 spike 无 spike_index：SPIKEIN_CONCAT 合并主+spike fasta → BOWTIE2_BUILD 现建合并索引
    // 注释（BED/SAF/GTF）只用主 GTF，spike 染色体不进 SAF/BED，不污染计数。

    // chrom.sizes（主基因组，无 spike）：从参考 FASTA 的 .fai 索引现取（samtools faidx 产物，
    // 染色体集 = 实际比对基因组，不含 DB genomesizefile 里的 non-m6a/m6a 等额外 contig）。
    // 5 列 .fai 由下游 BIGWIGAVERAGE cut -f1,2 转成 2 列 chrom.sizes。
    chrom_sizes = config_ch.map { it -> file("${it.genome_fasta}.fai") }

    def spike_split = config_ch.branch { cfg ->
        has_spike: (cfg.spike_fasta ?: '').trim() || (cfg.spike_index ?: '').trim()
        no_spike:  !((cfg.spike_fasta ?: '').trim() || (cfg.spike_index ?: '').trim())
    }

    // has_spike 再分：给了 spike_index → 用预构建合并索引（跳过 concat+build）；否则 concat+build 现建
    def spike_mode = spike_split.has_spike.branch { cfg ->
        prebuilt: (cfg.spike_index ?: '').trim()
        build:    !((cfg.spike_index ?: '').trim())
    }

    concat_ch = SPIKEIN_CONCAT(
        spike_mode.build.map { it -> file(it.genome_fasta) },
        spike_mode.build.map { it -> file(it.spike_fasta) })
    built = BOWTIE2_BUILD(concat_ch.combined_fasta.map { f -> [ [id: 'combined'], f ] }).index

    // 三条互斥来源：无 spike 用 DB 索引 / 有 spike 且有 spike_index 用预建合并索引 / 否则现建索引
    index = spike_split.no_spike.map { cfg -> [ [id: cfg.build], file(cfg.bowtie2_index).parent ] }
        .mix(spike_mode.prebuilt.map { cfg -> [ [id: cfg.build], file(cfg.spike_index).parent ] })
        .mix(built)
        .first()

    // spike 染色体名单：预构建时用现成文件；现建时用 CONCAT 产出。加 .first() 保持广播（同 index）
    spike_chroms = spike_mode.prebuilt.map { it -> file(it.spike_chroms) }
                     .mix(concat_ch.spike_chroms).first()

    emit:
    index               = index
    spike_chroms        = spike_chroms
    chrom_sizes         = chrom_sizes
    tx2gene             = GTF2ANNO.out.tx2gene               // transcript_id → gene_id 映射 → merge 加 gene_id 列
    tss_bed             = GTF2ANNO.out.tss_bed               // transcript TSS BED6 → TSS metagene
    promoter_bed        = GTF2ANNO.out.promoter_bed          // transcript promoter → pol2_count 单碱基 promoter 计数
    genebody_bed        = GTF2ANNO.out.genebody_bed          // transcript genebody → pol2_count 单碱基 genebody 计数
    genebody_union_saf  = GTF2ANNO.out.genebody_union_saf    // protein_coding gene 的 transcript genebody union → quantification(featureCounts)
}
