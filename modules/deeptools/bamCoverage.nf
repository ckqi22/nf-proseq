process BAMCOVERAGE {
    tag "${meta.sample}_${signal}"

    input:
    tuple val(meta), path(bam), path(bai)
    val signal   // 'single'（活性位点端单碱基，末端由 meta.signal_end 决定）| 'full'（全长覆盖度）——文件名前缀直接取该值

    output:
    tuple val(meta), path("${meta.sample}_${signal}_plus.bedgraph"),      path("${meta.sample}_${signal}_minus.bedgraph"),      emit: bedgraph
    tuple val(meta), path("${meta.sample}_${signal}_plus.bigWig"),        path("${meta.sample}_${signal}_minus.bigWig"),        emit: bigwig
    tuple val(meta), path("${meta.sample}_${signal}_plus_cpm.bedgraph"),  path("${meta.sample}_${signal}_minus_cpm.bedgraph"),  emit: bedgraph_cpm
    tuple val(meta), path("${meta.sample}_${signal}_plus_cpm.bigWig"),    path("${meta.sample}_${signal}_minus_cpm.bigWig"),    emit: bigwig_cpm
    tuple val(meta), path("${meta.sample}_${signal}_plus_spike.bigWig"),  path("${meta.sample}_${signal}_minus_spike.bigWig"),  emit: bigwig_spike, optional: true

    script:
    // 链向/端向（gene-strand 约定）：
    //   signal_end='5'（reverse，或 forward+PE 的 R2）→ + 基因取反向 read 5' 端：--Offset 1 + --filterRNAstrand forward
    //   signal_end='3'（仅 forward+SE 的 R1）→ + 基因取正向 read 3' 端：--Offset -1 + --filterRNAstrand reverse
    //   full 不传 --Offset；deeptools 负 Offset 按 read 方向取末端（reverse read 先反转坐标再取末位），故 -1 即 read 3' 端。
    // 归一化 scale 由 pol2_count 写入 meta：meta.scale_cpm = 1e6/main_mapped；meta.scale_spike = 1e6/spike_count（未开 spike 为 null）。
    // chrom.sizes 由 signal BAM 全部 @SQ 生成；bedGraph 须 byte 序排序（bedGraphToBigWig v2.8），故统一 LC_COLLATE=C sort。
    def sense        = meta.signal_end == '3'
    def offset_opt   = signal == 'single' ? (sense ? '--Offset -1' : '--Offset 1') : ''
    def plus_filter  = sense ? 'reverse' : 'forward'
    def minus_filter = sense ? 'forward' : 'reverse'
    """
    set -euo pipefail

    samtools view -H ${bam} | awk '/^@SQ/ {sub(/SN:/, "", \$2); sub(/LN:/, "", \$3); print \$2, \$3}' | LC_COLLATE=C sort -k1,1 > chrom.sizes

    # plus（+ 链基因信号）
    bamCoverage \\
        --bam ${bam} \\
        --outFileName ${meta.sample}_${signal}_plus.bedgraph \\
        --outFileFormat bedgraph \\
        --scaleFactor 1 ${offset_opt} \\
        --filterRNAstrand ${plus_filter} \\
        --binSize 1 \\
        --numberOfProcessors ${task.cpus} \\
        --normalizeUsing None \\
        --skipNAs
    LC_COLLATE=C sort -k1,1 -k2,2n -o ${meta.sample}_${signal}_plus.bedgraph ${meta.sample}_${signal}_plus.bedgraph

    # minus（- 链基因信号，取负）
    bamCoverage \\
        --bam ${bam} \\
        --outFileName ${meta.sample}_${signal}_minus.bedgraph \\
        --outFileFormat bedgraph \\
        --scaleFactor -1 ${offset_opt} \\
        --filterRNAstrand ${minus_filter} \\
        --binSize 1 \\
        --numberOfProcessors ${task.cpus} \\
        --normalizeUsing None \\
        --skipNAs
    LC_COLLATE=C sort -k1,1 -k2,2n -o ${meta.sample}_${signal}_minus.bedgraph ${meta.sample}_${signal}_minus.bedgraph

    # CPM：raw bedGraph x (1e6/main_mapped)
    awk -v s="${meta.scale_cpm}" 'BEGIN{OFS="\\t"}{\$4=\$4*s; print}' ${meta.sample}_${signal}_plus.bedgraph  > ${meta.sample}_${signal}_plus_cpm.bedgraph
    awk -v s="${meta.scale_cpm}" 'BEGIN{OFS="\\t"}{\$4=\$4*s; print}' ${meta.sample}_${signal}_minus.bedgraph > ${meta.sample}_${signal}_minus_cpm.bedgraph

    bedGraphToBigWig ${meta.sample}_${signal}_plus.bedgraph       chrom.sizes ${meta.sample}_${signal}_plus.bigWig
    bedGraphToBigWig ${meta.sample}_${signal}_minus.bedgraph      chrom.sizes ${meta.sample}_${signal}_minus.bigWig
    bedGraphToBigWig ${meta.sample}_${signal}_plus_cpm.bedgraph   chrom.sizes ${meta.sample}_${signal}_plus_cpm.bigWig
    bedGraphToBigWig ${meta.sample}_${signal}_minus_cpm.bedgraph  chrom.sizes ${meta.sample}_${signal}_minus_cpm.bigWig

    # spike 版（仅开 spike 时生成）
    ${meta.scale_spike != null ? """
    awk -v s="${meta.scale_spike}" 'BEGIN{OFS="\\t"}{\$4=\$4*s; print}' ${meta.sample}_${signal}_plus.bedgraph  > ${meta.sample}_${signal}_plus_spike.bedgraph
    awk -v s="${meta.scale_spike}" 'BEGIN{OFS="\\t"}{\$4=\$4*s; print}' ${meta.sample}_${signal}_minus.bedgraph > ${meta.sample}_${signal}_minus_spike.bedgraph
    bedGraphToBigWig ${meta.sample}_${signal}_plus_spike.bedgraph  chrom.sizes ${meta.sample}_${signal}_plus_spike.bigWig
    bedGraphToBigWig ${meta.sample}_${signal}_minus_spike.bedgraph chrom.sizes ${meta.sample}_${signal}_minus_spike.bigWig
    """ : ''}
    """
}


// bamCoverage \
//  -b HS0_rep2.bam \
//  -o HS0_rep2_plus_deeptools.bedgraph \
//  --binSize 1 \
//  --filterRNAstrand forward \
//  --Offset 1 \
//  --outFileFormat bedgraph \
// 	--numberOfProcessors 10 \
//  --skipNAs
// 与 bedtools genomecov -ibam ${bam} -5 -strand - -bg 一致（bamCoverage --filterRNAstrand forward = FLAG16 反向比对 = -strand -，实测正确）