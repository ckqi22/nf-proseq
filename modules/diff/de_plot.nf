process DE_PLOT {

    input:
    path diff_dir

    output:
    path "de_plot/*", emit: plot

    script:
    """
    mkdir -p de_plot plot_input

    # 外部 volcano_plot.R 的标题由文件名推导，且只剥离 _mRNA/_lncRNA/_circRNA 等标签
    # 不认 _GeneBody_。只给火山图单独复制一份输入并把 "_GeneBody_" 换成 "_mRNA_"
    # 火山图标题即可只剩 A_vs_B
    for f in ${diff_dir}/volcano.*.txt; do
        [ -e "\$f" ] || continue
        b=\$(basename "\$f")
        cp "\$f" "plot_input/\${b/_GeneBody_/_mRNA_}"
    done

    Rscript /workplace/pipeline/code/scatter_plot.R \\
        --input_dir ${diff_dir} \\
        --output_dir de_plot \\
        --width 7 \\
        --height 7 \\
        --dpi 600

    Rscript /workplace/pipeline/code/volcano_plot.R \\
        --input_dir plot_input \\
        --output_dir de_plot \\
        --width 7 \\
        --height 5 \\
        --dpi 600

    Rscript /workplace/pipeline/code/heatmap_plot.R \\
        --input_dir ${diff_dir} \\
        --output_dir de_plot \\
        --width 6 \\
        --height 8 \\
        --dpi 600
    """
}
