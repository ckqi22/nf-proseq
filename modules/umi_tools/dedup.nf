process UMI_DEDUP {
    tag "${meta.sample}"

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.sample}.dedup.bam"),     emit: bam
    tuple val(meta), path("${meta.sample}.dedup.bam.bai"), emit: bai
    tuple val(meta), path("${meta.sample}.dedup.log"),     emit: log

    script:
    def paired = meta.single_end ? '' : '--paired'
    """
    set -euo pipefail
    export TMPDIR="\${PWD}"

    /workplace/hanguojun/mambaforge/envs/snakemake/bin/umi_tools dedup \\
        --stdin="${bam}" \\
        --stdout="${meta.sample}.dedup.bam" \\
        --log="${meta.sample}.dedup.log" \\
        --extract-umi-method=read_id \\
        --umi-separator=":UMI_" \\
        --method=directional \\
        --temp-dir=. \\
        ${paired}

    /workplace/hanguojun/mambaforge/envs/snakemake/bin/samtools index \\
        -@ ${task.cpus} "${meta.sample}.dedup.bam"
    """
}
