process SPIKEIN_SCALE {
    tag "spikein_scale"

    // 输入已是每样本 [sample, spike_mapped, total_mapped]（spikein.nf 按样本名排序），
    // 直接写成 bin/spikein_scale.R 要求的三列 TSV，再计算因子表。

    input:
    val spike_counts    // List<[sample, spike_mapped, total_mapped]>，按样本名排序

    output:
    path "spikein_scale_factors.tsv", emit: factors
    // sample  spike_count  total_mapped  spike_fraction  factor  size_factor

    script:
    def counts_tsv = spike_counts.collect { row -> row.join('\t') }.join('\n')
    """
    set -euo pipefail

    printf '%s\\n' '${counts_tsv}' > spike_total.tsv

    Rscript ${projectDir}/bin/spikein_scale.R \\
        --counts spike_total.tsv \\
        --output_dir ./
    """
}
