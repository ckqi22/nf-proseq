process PLOTPROFILE {
    tag "${meta.sample}"

    input:
    tuple val(meta), path(matrix)

    output:
    tuple val(meta), path("${meta.sample}_metagene_profile_${meta.signal_track}.{pdf,tiff}"), emit: profile
    tuple val(meta), path("${meta.sample}_metagene_profile_${meta.signal_track}_matrix.tsv"), emit: matrix

    script:
    // --perGroup：叠加图必加（metagene.nf / metagene_group.nf 在 meta 写 per_group:true）。
    // 不加时 plotProfile 默认 numplots=样本数 → 每个样本各占一个 panel；加了之后
    // numplots=region group 数（rbind 已合并为单 group=1）、numlines=样本数 → 一 panel 多线。
    def pg = meta.per_group ? '--perGroup' : ''
    // y 轴标签随信号轨描述符 signal_track（single_cpm / single_spike / full_cpm / full_spike）；
    // 单碱基信号的末端由 meta.signal_end 决定（forward+SE 为 3'，其余 5'）。
    def end = meta.signal_end
    def ylabel = [
        single_cpm:   "${end}' end CPM",
        single_spike: "${end}' end RPM (spike)",
        full_cpm:     "full-read CPM",
        full_spike:   "full-read RPM (spike)"
    ].get(meta.signal_track, "CPM")
    // 叠加图显式给样本标签，不依赖 cbind 是否保留 @sample_labels；逐样本图无 sample_names，不加。
    def label_arg = (meta.sample_names instanceof List)
        ? "--samplesLabel ${meta.sample_names.join(' ')}" : ''
    """
    plotProfile \\
        --matrixFile ${matrix} \\
        --plotType lines \\
        ${pg} \\
        --dpi 300 \\
        --yAxisLabel "${ylabel}" \\
        --regionsLabel transcripts \\
        ${label_arg} \\
        --outFileName ${meta.sample}_metagene_profile_${meta.signal_track}.pdf \\
        --outFileNameData ${meta.sample}_metagene_profile_${meta.signal_track}_matrix.tsv

    magick \\
        -density 300 -quality 100 \\
        ${meta.sample}_metagene_profile_${meta.signal_track}.pdf \\
        ${meta.sample}_metagene_profile_${meta.signal_track}.tiff
    """
}
