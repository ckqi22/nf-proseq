process SIGNAL_TABLE {
    tag "signal_table"

    input:
    val manifest          // 6 列 TSV（无表头）：group \t sample \t plus_raw \t minus_raw \t plus_cpm \t minus_cpm（bigWig basename）
    path bigwig_files     // 全部 raw/cpm 正负链 bigWig 扁平列表（staged，供 R 按 basename 读取）
    path promoter_bed     // pause 窗口 BED6（gtf2bed.R promoter.bed，0-based 半开）
    path promoter_count   // pol2_promoter.matrix.txt（transcript_id, gene_id, Length, samples...）
    path genebody_count   // pol2_genebody.matrix.txt
    path annotation       // gene 注释表（首列 gene_id，其余列透传）
    val active_end        // "5'-end" | "3'-end"（由 read_ch 的 signal_end 派生）

    output:
    path "pol2_signal_table.tsv", emit: signal_table
    path "pol2_signal_table.note.txt", emit: note

    script:
    def st             = params.signal_table
    def active_frac    = st.active_frac
    def min_genebody   = params.tss.min_genebody_length
    def peak_frac      = st.peak_frac
    def noise_quantile = st.noise_quantile
    def min_reps       = st.min_reps
    """
    printf '%s\n' '${manifest}' > manifest.tsv

    Rscript ${projectDir}/bin/signal_table.R \\
        --manifest manifest.tsv \\
        --promoter_bed ${promoter_bed} \\
        --promoter_count ${promoter_count} \\
        --genebody_count ${genebody_count} \\
        --annotation ${annotation} \\
        --active_frac ${active_frac} \\
        --min_genebody_len ${min_genebody} \\
        --peak_frac ${peak_frac} \\
        --noise_quantile ${noise_quantile} \\
        --min_reps ${min_reps} \\
        --active_end "${active_end}" \\
        --note_template ${projectDir}/templates/pol2_signal_table.note.txt \\
        --output .
    """
}
