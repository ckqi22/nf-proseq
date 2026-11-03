#!/usr/bin/env nextflow
//
// SUBWORKFLOW: profile
// 把一张 gene-level count 矩阵（gene_id, length, samples）归一化（CPM + FPKM/RPKM）
// 并拼上本地基因注释，输出 profile 表：
//   Gene_id  .Count  .Fpkm|.Rpkm  .Cpm  <annotation cols...>
// SE 用 .Rpkm、PE 用 .Fpkm（两者数值等价，仅列名随文库类型）。
// 当前只用于 featureCounts genebody 矩阵；Pol II 单碱基区域矩阵保持 raw counts，
// 不经过本 workflow（PI/signal_table 在各自脚本内做长度校正）。
//

include { NORMALIZE } from '../modules/normalize.nf'
include { ANNOTATE  } from '../modules/annotate.nf'

workflow profile {
    take:
    matrix        // channel: path(raw count matrix)
    annotation    // channel: val(string) — gene_annotation 路径（同 diff 的 annotation_ch）
    methods       // channel: val ("cpm,fpkm" for PE | "cpm,rpkm" for SE)
    name          // channel: val ("genebody" | "promoter" | "pol2")
    spike_factors // channel: path(spikein_scale_factors.tsv) — 空 list 表示无 spike
    main_mapped   // channel: path list — collected *.main_mapped.txt（signal-read mapped count，剔 spike 后）

    main:
    NORMALIZE(matrix, methods, name, spike_factors, main_mapped)
    ANNOTATE(matrix, NORMALIZE.out.normalized, annotation, name)

    emit:
    annotated = ANNOTATE.out.annotated   // 每矩阵一张表
}
