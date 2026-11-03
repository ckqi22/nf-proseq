process EXTRACT_SIGNAL_READ {
    tag "${meta.sample}"

    input:
    tuple val(meta), path(bam)
    path spike_chroms, arity: '0..*', stageAs: 'spike.chroms.list'   // 0 或 1 个；空 List = 不剔 spike

    output:
    tuple val(meta), path("${meta.sample}.signal.bam"), path("${meta.sample}.signal.bam.bai"), emit: signal_bam_bai
    tuple val(meta), path("${meta.sample}.signal_counts.tsv"), emit: signal_counts
    tuple val(meta), path("${meta.sample}.main_mapped.txt"), emit: main_mapped

    script:
    // signal_counts.tsv 单行三列：total_mapped \t main_mapped \t spike_mapped
    //   total_mapped = 剔 spike 前（含 spike，供 spike-in 占比质控分母）；
    //   main_mapped  = 剔 spike 后（纯主，供 CPM 分母）；
    //   spike_mapped = total_mapped - main_mapped。
    // signal read：SE→整条 BAM；PE→只取 R1(-f 64) / R2(-f 128)，并把 flag 重写为 0/16 单端化。
    // 剔 spike 用名单精确匹配（@SQ 头 + body $3），不依赖 spike_ 前缀；
    // 无 spike 时名单文件为空，同一套 awk 逻辑自然不过滤。
    def view_args = meta.single_end
        ? '-F 4'
        : "${meta.signal_read == 'R2' ? '-f 128' : '-f 64'} -F 4"
    """
    set -euo pipefail
    # 无 spike 时不会 stage 名单文件，建个空文件走同一套逻辑（有文件时不要覆盖）
    [ -f spike.chroms.list ] || : > spike.chroms.list

    samtools view -@ ${task.cpus} ${view_args} -h ${bam} \\
        | awk -v counts_file=${meta.sample}.signal_counts.tsv -v main_file=${meta.sample}.main_mapped.txt '
            BEGIN { FS = OFS = "\\t" }
            FILENAME != "-" { sp[\$1] = 1; next }
            /^@SQ/ { split(\$2, a, ":"); if (a[2] in sp) next }
            /^@/ { print; next }
            {
                \$2 = (int(\$2 / 16) % 2) ? 16 : 0
                total_mapped++
                if (\$3 in sp) next
                main_mapped++
                print
            }
            END {
                print total_mapped, main_mapped, total_mapped - main_mapped > counts_file
                print main_mapped > main_file
            }' spike.chroms.list - \\
        | samtools view -@ ${task.cpus} -b -o ${meta.sample}.signal.bam -
    samtools index -@ ${task.cpus} ${meta.sample}.signal.bam
    """
}
