process RRNA_ALIGN {
    tag "${meta.sample}"

    stageInMode 'symlink'   // 索引目录符号链接 stage（同 align.nf）

    input:
    tuple val(meta), path(reads)       // trimmed reads（SE: [r1]；PE: [r1, r2]）
    tuple val(meta2), path(index_dir)  // rRNA bowtie2 索引父目录（从 *.1.bt2 反推前缀）
    val remove_rrna                    // true=去除命中 rRNA 的 reads；false=只比对、保留原 trimmed reads
    val umi                            // UMI 开启时回写 FASTQ 用 -n，避免给 mates 追加 /1 /2

    output:
    tuple val(meta), path("*_R{1,2}_rrna_removed.fastq.gz"), emit: clean_reads, optional: true
    tuple val(meta), path("${meta.sample}_summary_rrna.txt"), emit: rrna_summary
    tuple val(meta), path("${meta.sample}_rrna_rate.tsv"), emit: rrna_rate

    script:
    // 口径：
    //   summary_rrna.txt = bowtie2 stderr（对全部输入 reads/pairs 的原始日志，原样保留）；
    //   rrna_rate.tsv    = signal read 口径：signal_read / total_signal / mapped_signal / rrna_rate。
    //   SE：每条 read 都是 signal read；PE：每对只算 signal read（R1→0x40 / R2→0x80）一条，
    //       另一条 mate 不计入分子，但「signal read 未比对」按整对保留/丢弃。
    //   mapped = signal read 自身未置 0x4。
    // 不使用 --no-unal：统计需要 SAM 里的未比对记录；去 rRNA 时由 awk 过滤后回写 FASTQ
    //   （SE: samtools fastq -0；PE: sort -n 后 -1/-2，保证 mates 成对）。
    def se        = meta.single_end
    def sig_bit   = meta.signal_read == 'R2' ? 128 : 64
    def mate_bit  = meta.signal_read == 'R2' ? 64 : 128
    def reads_arg = se ? "-U ${reads[0]}" : "-1 ${reads[0]} -2 ${reads[1]}"
    // -n = 不追加 /1 /2（SE 保持原名；UMI 名以 :UMI_XXX 结尾，追加会破坏 umi_tools 的 read_id 解析）
    def suffix    = (!se && !umi.enabled) ? '-N' : '-n'
    def fastq_arg = se
        ? "-0 ${meta.sample}_R1_rrna_removed.fastq.gz -s /dev/null"
        : "-1 ${meta.sample}_R1_rrna_removed.fastq.gz -2 ${meta.sample}_R2_rrna_removed.fastq.gz -0 /dev/null -s /dev/null"
    // 去 rRNA 才回写 FASTQ；SE 无配对，不需要 sort -n
    def fastq_pipe = remove_rrna
        ? "| samtools view -bS - ${se ? '' : '| samtools sort -n -'} | samtools fastq ${fastq_arg} ${suffix} -"
        : ''
    // 同一段 awk 处理 SE/PE 与去/不去 rRNA：se/rm 控制判定与输出，sig/mate 定位 signal read
    def count_awk = '''/^@/ { if (rm) print; next }
        {
            f = $2 + 0
            unmapped = int(f / 4) % 2
            if (se) {
                total++
                if (!unmapped) mapped++
                keep = unmapped
            } else {
                is_signal = int(f / sig) % 2
                if (is_signal) { total++; if (!unmapped) mapped++ }
                keep = (is_signal && unmapped) || (int(f / mate) % 2 && int(f / 8) % 2)
            }
            if (rm && keep) print
        }
        END {
            rate = (total > 0) ? mapped / total : 0
            printf "signal_read\\ttotal_signal\\tmapped_signal\\trrna_rate\\nR%d\\t%d\\t%d\\t%.6f\\n", (sig == 128 ? 2 : 1), total, mapped, rate > out
        }'''
    """
    set -euo pipefail
    first=\$(ls ${index_dir}/*.1.bt2 | head -1)
    prefix=\${first%.1.bt2}

    bowtie2 \\
        --end-to-end \\
        --very-sensitive \\
        -x \${prefix} \\
        ${reads_arg} \\
        --threads ${task.cpus} \\
        2> ${meta.sample}_summary_rrna.txt \\
        | awk -v se=${se ? 1 : 0} -v sig=${sig_bit} -v mate=${mate_bit} -v rm=${remove_rrna ? 1 : 0} -v out=${meta.sample}_rrna_rate.tsv '${count_awk}' ${fastq_pipe}
    """
}
