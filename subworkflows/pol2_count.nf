#!/usr/bin/env nextflow
//
// SUBWORKFLOW: pol2_count
// Pol II 活性位点覆盖(gene-strand 约定)：
//     mode=single → 只跑单碱基活性位点端(_single；末端/链向由 read_ch 派生到 meta)；
//     mode=full → 只跑全长覆盖度(_full)；
//     mode=both → 两个 alias 都跑(开发者对比 full-read vs 单碱基)。
//   复用同一份 BAMCOVERAGE bedGraph：
//     - 逐碱基信号(bedGraph + bigWig) → 交付 / tss_meta
//     - promoter.bed / genebody.bed 单碱基区域计数 → PI
//

include { BAMCOVERAGE                                   } from '../modules/deeptools/bamCoverage.nf'
include { BAMCOVERAGE as BAMCOVERAGE_FULL               } from '../modules/deeptools/bamCoverage.nf'
include { SINGLEBASE_COUNT as SINGLEBASE_COUNT_PROMOTER } from '../modules/singlebase_count.nf'
include { SINGLEBASE_COUNT as SINGLEBASE_COUNT_GENEBODY } from '../modules/singlebase_count.nf'
include { SINGLEBASE_COUNT_MERGE as MERGE_PROMOTER      } from '../modules/singlebase_count_merge.nf'
include { SINGLEBASE_COUNT_MERGE as MERGE_GENEBODY      } from '../modules/singlebase_count_merge.nf'

workflow pol2_count {
    take:
    signal_bam_bai // channel: tuple(meta, signal.bam, signal.bam.bai) — signal read 单端化 BAM + 索引（align_bowtie2 产出）
    promoter_bed  // channel: tuple val(name), path(promoter.bed) — transcript TSS 窗口
    genebody_bed  // channel: tuple val(name), path(genebody.bed) — transcript gene body
    tx2gene       // channel: path(tx2gene.tsv) — transcript_id → gene_id 映射
    mode          // val: single|full|both — 由 main.nf 统一解析后传入

    main:
    // signal_type 门控：use_full 决定 PI/下游取哪套。
    def use_full = (mode == 'full')

    // 归一化 scale（对齐 normalize.R 的深度项）：cpm 恒 = 1e6/main_mapped（signal read，剔 spike 后）；spike = 1e6/spike_mapped（仅 spike 开时）。
    //   逐碱基轨道无 length 项：FPKM/RPKM 只在基因级 featureCounts 矩阵上定义，单碱基路径保持 raw/CPM/spike。
    signal_bam_scaled = signal_bam_bai.map { meta, bam, bai ->
        def mm = meta.main_mapped
        if (mm == null || mm <= 0) { error "main_mapped <= 0 for ${meta.sample}" }
        def scale_cpm   = String.format('%.12g', 1e6d / mm)
        def scale_spike = (meta.spike_mapped != null && meta.spike_mapped > 0)
            ? String.format('%.12g', 1e6d / meta.spike_mapped)
            : null
        [meta + [scale_cpm: scale_cpm, scale_spike: scale_spike], bam, bai]
    }

    // 按 mode 门控：不需要的信号喂空通道 → 进程仍被调用（.out 恒有定义、不报 "not been invoked"），
    // 空输入不产生 task（零成本）；emit / PI 直接引用 .out，未调信号即空通道。
    BAMCOVERAGE(     (mode != 'full')   ? signal_bam_scaled : channel.empty(), 'single')
    BAMCOVERAGE_FULL((mode != 'single') ? signal_bam_scaled : channel.empty(), 'full')

    // PI 计数用 raw bigWig（singlebase_count 里 bigWigAverageOverBed 求和 + int 取整，
    // 需整数计数，不能用 CPM/spike 浮点版）
    SINGLEBASE_COUNT_PROMOTER(use_full ? BAMCOVERAGE_FULL.out.bigwig : BAMCOVERAGE.out.bigwig, promoter_bed)
    SINGLEBASE_COUNT_GENEBODY(use_full ? BAMCOVERAGE_FULL.out.bigwig : BAMCOVERAGE.out.bigwig, genebody_bed)

    promoter_counts_ch = SINGLEBASE_COUNT_PROMOTER.out.counts
    genebody_counts_ch = SINGLEBASE_COUNT_GENEBODY.out.counts

    MERGE_PROMOTER(promoter_counts_ch.map { _meta, f -> f }.collect(),
                   promoter_counts_ch.map { meta, _f -> meta.sample }.collect(),
                   'pol2_promoter',
                   tx2gene)
    MERGE_GENEBODY(genebody_counts_ch.map { _meta, f -> f }.collect(),
                   genebody_counts_ch.map { meta, _f -> meta.sample }.collect(),
                   'pol2_genebody',
                   tx2gene)

    // 归一化 bigWig 的 meta 写 signal_track（signal mode + 归一化），供 metagene/plot 命名与 y 轴标签；
    // 不再从 bigWig 文件名反解。raw 通道不带（signal_track 只描述归一化轨道）。
    single_cpm   = BAMCOVERAGE.out.bigwig_cpm.map      { meta, plus, minus -> [meta + [signal_track: 'single_cpm'],   plus, minus] }
    single_spike = BAMCOVERAGE.out.bigwig_spike.map    { meta, plus, minus -> [meta + [signal_track: 'single_spike'], plus, minus] }
    full_cpm     = BAMCOVERAGE_FULL.out.bigwig_cpm.map { meta, plus, minus -> [meta + [signal_track: 'full_cpm'],     plus, minus] }
    full_spike   = BAMCOVERAGE_FULL.out.bigwig_spike.map { meta, plus, minus -> [meta + [signal_track: 'full_spike'], plus, minus] }

    emit:
    bedGraph            = BAMCOVERAGE.out.bedgraph                // tuple(meta, _single_plus.bedgraph, _single_minus.bedgraph)
    bigwig              = BAMCOVERAGE.out.bigwig                  // 单碱基 raw
    bedgraph_cpm        = BAMCOVERAGE.out.bedgraph_cpm            // 单碱基 cpm bedgraph
    bigwig_cpm          = single_cpm                            // 单碱基 cpm（meta.signal_track=single_cpm）
    bigwig_spike        = single_spike                          // 单碱基 spike（开 spike 才有；meta.signal_track=single_spike）
    bigwig_full         = BAMCOVERAGE_FULL.out.bigwig             // 全长 raw
    bigwig_full_cpm     = full_cpm                              // 全长 cpm（meta.signal_track=full_cpm）
    bigwig_full_spike   = full_spike                            // 全长 spike（开 spike 才有；meta.signal_track=full_spike）
    promoter_counts     = SINGLEBASE_COUNT_PROMOTER.out.counts  // per-sample single-base promoter counts
    promoter_matrix     = MERGE_PROMOTER.out.matrix             // single-base promoter matrix
    genebody_counts     = SINGLEBASE_COUNT_GENEBODY.out.counts  // per-sample single-base genebody counts
    genebody_matrix     = MERGE_GENEBODY.out.matrix             // single-base genebody matrix
}
