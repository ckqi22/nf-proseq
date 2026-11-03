process FASTP {
    tag "${meta.sample}"

    input:
    tuple val(meta), path(reads)
    val trimming
    val umi

    output:
    tuple val(meta), path("*_R{1,2}_trimmed.fastq.gz"), emit: trimmed_reads
    tuple val(meta), path("*.fastp.json"), emit: json
    path("*.fastp.html"), emit: html
    path("*.log"), emit: log

    script:
    // PRO-seq 标准 3' 接头 (Illumina TruSeq small RNA RA3: TGGAATTCTCGGGTGCCAAGG)。
    // --trim_poly_g 去除NovaSeq 2-color 化学产生的 poly-G 尾巴
    // --trim_poly_x 去掉末端单碱基 poly 尾巴；
    // 接头序列留空时由 fastp 自动检测（PE 已开启 --detect_adapter_for_pe）。
    def adapter_r1 = trimming.adapter_r1?.trim() ?: ""
    def adapter_r2 = trimming.adapter_r2?.trim() ?: ""

    def args = ["--trim_poly_g", "--trim_poly_x"]
    if (adapter_r1) args << "--adapter_sequence ${adapter_r1}"
    if (adapter_r2) args << "--adapter_sequence_r2 ${adapter_r2}"
    def adapter_args = args.join(" ")

    def umi_args = ""
    if (umi.enabled) {
        umi_args = "-U --umi_loc=${umi.location} --umi_len=${umi.length} --umi_prefix=UMI --umi_delim=:"
    }

    if (meta.single_end) {
        reads_args          = "--in1 ${reads}"
        trimmed_reads_args  = "--out1 ${meta.sample}_R1_trimmed.fastq.gz"
        detect_adapter_args = ""
    } else {
        reads_args          = "--in1 ${reads[0]} --in2 ${reads[1]}"
        trimmed_reads_args  = "--out1 ${meta.sample}_R1_trimmed.fastq.gz --out2 ${meta.sample}_R2_trimmed.fastq.gz"
        detect_adapter_args = "--detect_adapter_for_pe"
    }
    """
    fastp \\
    ${reads_args} \\
    ${trimmed_reads_args} \\
    --json ${meta.sample}.fastp.json \\
    --html ${meta.sample}.fastp.html \\
    --report_title ${meta.sample} \\
    --thread ${task.cpus} \\
    ${detect_adapter_args} \\
    ${adapter_args} \\
    ${umi_args} > ${meta.sample}.log 2>&1
    """
}