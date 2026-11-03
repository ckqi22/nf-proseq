process PAUSING_BOXPLOT {
    tag "PAUSING_BOXPLOT"

    input:
    path pi_table          // PI table from pausing_index.R
    val  groups_yaml       // YAML text (group_name -> [samples])

    output:
    path "Pausing_Index_Boxplot.pdf", emit: pdf

    script:
    """
    cat > pause_groups.yml << 'EOF'
${groups_yaml}
EOF

    Rscript ${projectDir}/bin/pausing_boxplot.R \\
        --pi ${pi_table} \\
        --groups pause_groups.yml \\
        --output Pausing_Index_Boxplot.pdf
    """
}
