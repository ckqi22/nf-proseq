#!/usr/bin/env nextflow
//
// SUBWORKFLOW: metagene
// deepTools 版 TSS metagene（替代 R 版 metagene.nf）：
//   - PLOTPROFILE: 全基因平均 TSS metagene 曲线（仅 sense，单条线）
//   - PLOTHEATMAP: 逐基因 TSS 热图（每行一个基因，按信号升序）
//
// 与 R 版输入完全相同（bigwig_cpm 信号端 CPM bigWig 对 + tss.bed），
// meta 已由 pol2_count 写入 signal_track（single_cpm / full_cpm / ...）与 signal_end。
// COMPUTEMATRIX 内部：正/负链基因分开 computeMatrix（minus 传 --scale -1
// 翻正负值），再 computeMatrixOperations rbind 合并为单 group 矩阵。
// 叠加图直接 cbind 逐样本矩阵（行序一致，只拼列），不再对全部 bigWig 重跑 computeMatrix。
//

// DSL2 同一 process 不能在单个 workflow 中调用两次 → 用别名各调一次
include { COMPUTEMATRIX as COMPUTEMATRIX_PROFILE  } from '../modules/deeptools/computeMatrix'
include { COMPUTEMATRIX as COMPUTEMATRIX_HEATMAP  } from '../modules/deeptools/computeMatrix'
include { CBINDMATRIX                             } from '../modules/deeptools/cbindMatrix'
include { PLOTPROFILE                             } from '../modules/deeptools/plotProfile'
include { PLOTPROFILE as PLOTPROFILE_COMBINED     } from '../modules/deeptools/plotProfile'
include { PLOTHEATMAP                             } from '../modules/deeptools/plotHeatmap'

workflow metagene {
    take:
    bigwig_cpm   // channel: tuple(meta, plus_bw, minus_bw) — 分析 bigWig 对（_single/_full × _cpm/_spike）
    tss_bed      // channel: path(tss.bed)（BED6，第 6 列 strand）

    main:
    def pu = params.metagene.profile_upstream   // profile TSS 上游（bp）
    def pd = params.metagene.profile_downstream // profile TSS 下游（bp）
    def hu = params.metagene.heatmap_upstream   // heatmap 上游
    def hd = params.metagene.heatmap_downstream // heatmap 下游
    def bs = params.metagene.bin_size           // bin 大小（bp）

    // ---- profile 矩阵（上游 pu / 下游 pd）----
    profile_matrix = COMPUTEMATRIX_PROFILE(bigwig_cpm, tss_bed, pu, pd, bs, 'profile')

    // ---- heatmap 矩阵（上游 hu / 下游 hd）----
    heatmap_matrix = COMPUTEMATRIX_HEATMAP(bigwig_cpm, tss_bed, hu, hd, bs, 'heatmap')

    // COMPUTEMATRIX 只有一个 emit → 调用结果即输出通道本身（单输出进程无 .out）
    PLOTPROFILE(profile_matrix)
    PLOTHEATMAP(heatmap_matrix)

    // ---- 叠加图：所有样本一张 profile（逐样本矩阵 cbind → 一图多线）----
    // 按样本名排序后 cbind；sample_names 与矩阵列表同序，供 plotProfile 显式标签。
    combined_input = profile_matrix
        .map { meta, matrix -> [meta.sample, meta, matrix] }
        .toList()
        .filter { rows -> rows.size() > 0 }     // 空输入跳过（与 metagene_group 一致）
        .map { rows ->
            def sorted = rows.sort { row -> row[0] }   // 按样本名稳定排序 → 列序确定 → -resume 可缓存
            def first  = sorted[0][1]
            [[sample: 'all_samples', per_group: true,
              signal_track: first.signal_track, signal_end: first.signal_end,
              sample_names: sorted.collect { row -> row[0] }],
             sorted.collect { row -> row[2] }]
        }
    CBINDMATRIX(combined_input)
    PLOTPROFILE_COMBINED(CBINDMATRIX.out.matrix)

    emit:
    // 裸 path（无 meta 包装），与 R 版 metagene.nf 的 emit 契约一致 → main.nf
    // 输出块（09.TSS_Metagene/）直接消费。rbind 原始矩阵（2 条
    // *_TSS_${signal_track}_matrix.gz）与 heatmap sorted_regions.bed 并入 matrix 一并交付。
    plot   = PLOTPROFILE.out.profile.mix(PLOTHEATMAP.out.plot)
                  .map { _meta, f -> f }
    matrix = PLOTPROFILE.out.matrix
                  .mix(PLOTHEATMAP.out.matrix,
                       PLOTHEATMAP.out.sorted_regions,
                       profile_matrix,
                       heatmap_matrix)
                  .map { _meta, f -> f }
    combined_plot   = PLOTPROFILE_COMBINED.out.profile.map { _meta, f -> f }
    combined_matrix = PLOTPROFILE_COMBINED.out.matrix.map  { _meta, f -> f }
    // 报告只收 profile 图；{pdf,tiff} 输出是 List<Path>，flatten 成逐文件通道。
    profile_plot    = PLOTPROFILE.out.profile.map { _meta, files -> files }.flatten()
}
