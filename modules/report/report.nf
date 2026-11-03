process REPORT {

    input:
    // 可能为 0 的类别用 0..*；必有类别用 1..*（空通道直接报错）。stageAs 直接把文件放进 Report.R 要的子目录。
    path enrich_files,        arity: '0..*', stageAs: 'stage/enrich/*'
    path metagene_files,      arity: '1..*', stageAs: 'stage/metagene/*'
    path pausing_files,       arity: '1..*', stageAs: 'stage/pausing/*'
    path plot_files,          arity: '0..*', stageAs: 'stage/plot/*'
    path base_quality_files,  arity: '1..*', stageAs: 'stage/base_quality/*'
    path group_heatmap_files, arity: '0..*', stageAs: 'stage/group_heatmaps/*'
    path pol2_signal_xlsx,    arity: '0..*', stageAs: 'stage/pol2/PROSeq_pol2_signal.xlsx'   // 0 或 1 个（full 模式无）
    path xlsx_dir            // report_xlsx/（TXT2XLSX 产物目录）
    path config_yml          // params.yml
    path samplesheet_csv     // samplesheet.csv
    path resolved_config     // config.txt（parse_config 产物，补 params.yml 的 build/gtf）
    path resources_dir       // report 资源目录（Report.R 读 pdf/docx/说明文本）

    output:
    path "*_PRO-seq_Sequencing_Report_*", emit: report   // {name}_{projectNo}_{Species}_PRO-seq_Sequencing_Report_{date}/

    script:
    """
    Rscript ${projectDir}/bin/report/Report.R \\
      --output_dir . \\
      --config ${config_yml} \\
      --samplesheet ${samplesheet_csv} \\
      --xlsx_dir ${xlsx_dir} \\
      --base_quality_plot stage/base_quality \\
      --enrich_dir stage/enrich \\
      --metagene_dir stage/metagene \\
      --pausing_dir stage/pausing \\
      --pol2_signal_xlsx stage/pol2/PROSeq_pol2_signal.xlsx \\
      --plot_dir stage/plot \\
      --group_heatmaps stage/group_heatmaps \\
      --resolved_config ${resolved_config} \\
      --resources_dir ${resources_dir}
    """
}
