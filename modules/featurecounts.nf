process FEATURECOUNTS {
    tag "${meta.sample}"

    input:
    tuple val(meta), path(bams)
    tuple val(type), path(annotation)

    output:
    path "*.featureCounts.txt", emit: counts

    script:
    // PRO-seq 定量吃 signal read 单端 BAM（PE 只保留 R1/R2 之一，SE 即原 read）；
    // paired/mate flag 已在 EXTRACT_SIGNAL_READ 清除，故不加 -p，
    // 每个 fragment 只由一条 signal read 计一次。
    def is_gtf = annotation.name.endsWith("gtf")
    def anno_fmt_args = is_gtf ? "-F GTF" : "-F SAF"
    def type_args = is_gtf ? "-t gene" : ""
    def attr_args = is_gtf ? "-g gene_id" : "-g GeneID"

    // 链向由 read_ch 派生的 signal_end 决定（与 bamCoverage 信号轨同一约定）：
    //   signal_end='5'（antisense 信号 read）→ -s 2（反链计数）
    //   signal_end='3'（sense 信号 read，仅 forward+SE 的 R1）→ -s 1（正链计数）
    // 不支持 unstranded（PRO-seq 信号必须有链向）。
    def strandedness = meta.signal_end == '3' ? 1 : 2
    """
    featureCounts \\
        -T ${task.cpus} \\
        ${anno_fmt_args} \\
        -a ${annotation} \\
        ${type_args} \\
        ${attr_args} \\
        -s ${strandedness} \\
        -O \\
        -o ${meta.sample}_${type}.featureCounts.txt \\
        ${bams.join(' ')}
    """
}
