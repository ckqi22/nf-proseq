process PAUSING_XLSX {
    tag "pausing_xlsx"

    input:
    path pi_table          // Pausing_Index.tsv（pausing_index.R 产物）
    path promoter_bed      // promoter.bed（BED6 无表头，代表 transcript TSS 窗口）
    path genebody_bed      // genebody.bed（BED6 无表头，代表 transcript gene body）
    path annotation        // gene_annotation 表

    output:
    path "PROSeq_pausing.xlsx", emit: xlsx

    script:
    def upstream        = params.tss.upstream
    def downstream      = params.tss.downstream
    def genebody_offset = params.tss.genebody_offset
    """
    Rscript ${projectDir}/bin/report/pausing_xlsx.R \\
        --pi ${pi_table} \\
        --promoter_bed ${promoter_bed} \\
        --genebody_bed ${genebody_bed} \\
        --annotation ${annotation} \\
        --tss_upstream ${upstream} \\
        --tss_downstream ${downstream} \\
        --genebody_offset ${genebody_offset} \\
        --title "PRO-seq Pausing Index" \\
        --note_file ${projectDir}/templates/pausing_index.txt \\
        --output PROSeq_pausing.xlsx
    """
}
