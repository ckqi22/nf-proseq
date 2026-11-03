process CBINDMATRIX {
    tag "${meta.sample}"

    input:
    tuple val(meta), path(matrix_files)

    output:
    tuple val(meta), path("${meta.sample}_profile_TSS_${meta.signal_track}_matrix.gz"), emit: matrix

    script:
    // 逐样本 profile 矩阵来自同一 tss.bed、同一 plus/minus 拆分与 rbind，行序一致，
    // cbind 只按 -m 给出的顺序（metagene 侧已按样本名排序）拼接列。
    // 单样本/单组直接 cp，避免工具边界情况。
    def list = matrix_files instanceof List ? matrix_files : [matrix_files]
    def out  = "${meta.sample}_profile_TSS_${meta.signal_track}_matrix.gz"
    def cmd  = list.size() > 1
        ? "computeMatrixOperations cbind -m ${list.join(' ')} -o ${out}"
        : "cp ${list[0]} ${out}"
    """
    ${cmd}
    """
}
