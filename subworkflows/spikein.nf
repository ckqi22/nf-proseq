#!/usr/bin/env nextflow
//
// SUBWORKFLOW: spikein
// spike-in 缩放因子：
//   EXTRACT_SIGNAL_READ 已在同一趟扫描里数出 spike_mapped / total_mapped；
//   SPIKEIN_SCALE  汇总全样本计数 → factor = 1e6/spike_count 的因子表（bin/spikein_scale.R）。
//
// 因子表下游用途：
//   - bigWig：pol2_count.nf 用 meta.spike_mapped 算 scale_spike → bamCoverage 出 _spike bigWig（与 _cpm 并列，不覆盖）
//   - 矩阵：bin/normalize.R --spike_factors 追加 .Spike 列（= count × factor），与 .Cpm/.Fpkm/.Rpkm 并列（不换分母）
//
//   spike_mapped=0 直接报错（防止误开 spike 校正）。
//

include { SPIKEIN_SCALE } from '../modules/spikein/spikein_scale.nf'

workflow spikein {
    take:
    spike_counts  // channel: tuple val(sample), val(spike_mapped), val(total_mapped)

    main:
    // 按样本名排序 → 因子表行序确定，-resume 可缓存。
    sorted = spike_counts
        .map { sample, spike_mapped, total_mapped ->
            if (spike_mapped <= 0) {
                error "sample '${sample}' has 0 spike reads — check spike config or disable spike-in"
            }
            [sample, spike_mapped, total_mapped]
        }
        .toSortedList()

    emit:
    // 单 emit → 调用结果即该通道（path(spikein_scale_factors.tsv)）
    SPIKEIN_SCALE(sorted)
}
