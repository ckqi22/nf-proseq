process PAUSING_INDEX {
    tag "PAUSING_INDEX"

    input:
    path promoter_count     // promoter count matrix (gene_id, length, <samples>...)
    path genebody_count     // genebody count matrix

    output:
    path "Pausing_Index.tsv", emit: pi

    script:
    def min_genebody_length = params.tss.min_genebody_length
    def pseudocount     = params.tss.pi_pseudocount
    """
    Rscript ${projectDir}/bin/pausing_index.R \\
        --promoter_count ${promoter_count} \\
        --genebody_count ${genebody_count} \\
        --min_genebody_len ${min_genebody_length} \\
        --pseudocount ${pseudocount} \\
        --output Pausing_Index.tsv
    """
}
