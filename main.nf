#!/usr/bin/env nextflow
//
// ============================================================
// nf_PROseq — Nextflow DSL2 PRO-seq Analysis Pipeline
// ============================================================
//
// Workflow:
//   1. QC: Fastp QC + adapter trimming
//   2. Alignment: Bowtie2 / ...
//   3. Quantification: promoter / genebody
//   4. Differential expression (DESeq2 on gene body counts)
//   5. Enrichment analysis (GO/KEGG/GSEA)
//   6. Pol II active-site single-base distribution
//   7. Metagene TSS profiles
//   8. Pausing index
//   9. Report packaging（Report.R 打包交付；params.project.report 开关，独立于差异分析）
//
// ============================================================

include { validateParameters          } from 'plugin/nf-schema'
include { samplesheetToList           } from 'plugin/nf-schema'
include { parse_config                } from './modules/parse_config.nf'
include { prepare_genome              } from './subworkflows/prepare_genome.nf'
include { preprocess                  } from './subworkflows/preprocess.nf'
include { align_bowtie2               } from './subworkflows/align_bowtie2.nf'
include { spikein                     } from './subworkflows/spikein.nf'
include { quantification              } from './subworkflows/quantification.nf'
include { diff                        } from './subworkflows/diff.nf'
include { enrich                      } from './subworkflows/enrich.nf'
include { pol2_count                  } from './subworkflows/pol2_count.nf'
include { pause_analysis              } from './subworkflows/pause_analysis.nf'
include { metagene                    } from './subworkflows/metagene.nf'
include { metagene_group              } from './subworkflows/metagene_group.nf'
include { profile as profile_genebody } from './subworkflows/profile.nf'
include { SIGNAL_TABLE                } from './modules/signal_table.nf'
include { report as report_package    } from './subworkflows/report.nf'

workflow {

    main:
    // nf-schema 启动期校验（nextflow_schema.json）；未识别参数直接报错
    validateParameters()

    // ========================================================================
    // 参数归一化与启动校验
    // ========================================================================
    def trimming_cfg = params.trimming
    def umi_cfg = [
        enabled : params.umi.enabled,
        location: params.umi.location,
        length  : params.umi.length
    ]
    // spike 开关：spike.enabled 是唯一开关；关闭时忽略其余 spike.* 配置（warning）。
    // 开启时 build / fasta / index 至少给一个；给 index 必须同时给 chroms。
    def spike_sources = [params.spike.build, params.spike.fasta, params.spike.index]
        .findAll { s -> s?.trim() }
    if (!params.spike.enabled && spike_sources) {
        log.warn "params.spike.enabled=false — ignoring spike.build / spike.fasta / spike.index / spike.chroms"
    }

    // ========================================================================
    // Step 0: Parse genome configuration -> Read samplesheet
    // ========================================================================
    config_ch = parse_config(file(params.species_config), file(params.information_config)).map { cfg_file ->
        def lines  = cfg_file.readLines().findAll { line -> line.contains(':') }
        def config = lines.collectEntries { line ->
            def kv = line.split(':', 2)
            [kv[0].trim(), kv[1].trim()]
        }
        if (params.rrna.align && !config.rRNA_index) {
            error "params.rrna.align=true requires 'rRNA_index' in information_config section '${config.build}' (got: '${config.rRNA_index ?: ''}')"
        }
        // ANNOTATE / profile_genebody 恒运行，gene_annotation 必传（与 diff 开关无关）。
        if (!config.gene_annotation) {
            error "'gene_annotation' is missing in information_config section '${config.build}'"
        }
        // chrom_sizes 直接取参考 FASTA 的 .fai（samtools faidx 产物，流程不生成），缺失时尽早报错
        if (!file("${config.genome_fasta}.fai").exists()) {
            error "reference FASTA index not found: ${config.genome_fasta}.fai — run 'samtools faidx ${config.genome_fasta}' first"
        }
        // spike.build 指向的 section 可能缺 genome_fasta；解析后必须能拿到 fasta 或预构建 index。
        if (params.spike.enabled && !config.spike_fasta && !config.spike_index) {
            error "params.spike.enabled=true but no spike fasta/index resolved (check spike.build / spike.fasta / spike.index)"
        }
        def kw = config.keySet().collect { k -> k.length() }.max()
        log.info "============================================\n" +
                 " PRO-seq pipeline — config parsed\n" +
                 config.collect { k, v -> " ${k.padRight(kw)} : ${v}" }.join('\n') +
                 "\n============================================"
        return config
    }

    // Resolve reference genome (fasta + bowtie2 index) and prepare
    // promoter + genebody SAF annotations from the reference GTF
    prepare_genome(config_ch)

    // ========================================================================
    // Read samplesheet
    // ========================================================================
    samples_list_ch = channel.fromList(
            samplesheetToList(params.project.sample_sheet, "${projectDir}/assets/samplesheet_schema.json")
        )
        .map { row ->
            def meta_in = row[0]
            // 有 r2 列但单元格为空 -> ""；整列缺失 -> []；PE -> Path
            def r2 = row.size() > 2 ? row[2] : null
            def is_single_end = r2 == null ||
                                (r2 instanceof List && r2.isEmpty()) ||
                                r2.toString().trim() == ''
            def meta = [
                sample    : meta_in.sample,
                group     : meta_in.group ?: 'unknown',
                single_end: is_single_end
            ]
            def reads = is_single_end ? [row[1]] : [row[1], r2]
            if (is_single_end && trimming_cfg.adapter_r2?.trim()) {
                error "params.trimming.adapter_r2 is only valid for paired-end data (sample '${meta.sample}')"
            }
            if (umi_cfg.enabled && is_single_end && umi_cfg.location in ['read2', 'per_read']) {
                error "params.umi.location='${umi_cfg.location}' requires paired-end data (sample '${meta.sample}')"
            }
            [meta, reads]
        }
        .toList()

    read_ch = samples_list_ch
        .map { rows ->
            def se_samples = rows.findAll { r -> r[0].single_end }.collect { r -> r[0].sample }
            def pe_samples = rows.findAll { r -> !r[0].single_end }.collect { r -> r[0].sample }
            if (se_samples && pe_samples) {
                error "samplesheet 不允许混合 SE/PE：SE=[${se_samples.join(', ')}]，PE=[${pe_samples.join(', ')}]"
            }
            rows
        }
        .flatMap { rows -> rows }
        .combine(config_ch)
        .map { meta, reads, config ->
            def r1_orientation = config.r1_orientation
            def sense          = meta.single_end && r1_orientation == 'forward'
            if (sense) {
                log.warn "sample '${meta.sample}': r1_orientation=forward + single-end → 信号取 R1 3' 端，精度依赖 3' 接头修剪。"
            }
            [meta + [
                signal_read: meta.single_end ? 'R1' : (r1_orientation == 'forward' ? 'R2' : 'R1'),
                signal_end:  sense ? '3' : '5'
            ], reads]
        }

    // 信号表 note 用的活性位点端标签；混合 SE/PE 时排序去重，避免顺序漂移。
    active_end_ch = read_ch
        .map { meta, _reads -> meta.signal_end == '3' ? "3'-end" : "5'-end" }
        .toSortedList()
        .map { labels -> labels.unique().join(' / ') }

    // 复用同一份 samplesheet 解析结果（不再二次读 CSV），按 group 收集样本名。
    groups_config_ch = samples_list_ch
        .map { rows ->
            def groups = [:]
            rows.each { meta, _reads ->
                if (!groups.containsKey(meta.group)) groups[meta.group] = []
                groups[meta.group] << meta.sample
            }
            return groups
        }

    // ========================================================================
    // Step 1: preprocess（fastp + 可选 rRNA 比对/去除）
    //   rrna.align=false：完全跳过 rRNA；
    //   rrna.align=true, rrna.remove=false：只比对 rRNA，输出 summary/占比，reads 原样保留；
    //   rrna.align=true, rrna.remove=true：比对后按 signal read（trimming.r1_orientation 派生）
    //   丢弃命中 rRNA 的 reads；rrna.align=true 但该 build 未配 rRNA_index 时启动即报错。
    // ========================================================================
    rrna_index_ch = config_ch.map { it -> it.rRNA_index ?: '' }
                             .filter { s -> s.trim() }
                             .map { idx -> [[id: 'rrna'], file(idx).parent] }

    preprocess(read_ch, trimming_cfg, umi_cfg, rrna_index_ch,
               params.rrna.align, params.rrna.remove)
    rrna_rate_ch    = preprocess.out.rrna_rate
    rrna_summary_ch = preprocess.out.rrna_summary

    // ========================================================================
    // Step 2: alignment
    // ========================================================================
    // spike_chroms 名单透传给 EXTRACT_SIGNAL_READ：开 spike 时按名单剔 spike 染色体出纯主 signal_bam；
    // 关 spike 时空 List 占位（EXTRACT_SIGNAL_READ 不剔）。
    spike_chroms_for_align = params.spike.enabled
        ? prepare_genome.out.spike_chroms.map { f -> [f] }
        : channel.value([])

    align_bowtie2(preprocess.out.alignment_reads, prepare_genome.out.index, spike_chroms_for_align, umi_cfg)

    // ========================================================================
    // Spike-in / signal read 计数：EXTRACT_SIGNAL_READ 一次流式扫描产出 signal.bam + .bai + 三列计数
    //   total_mapped（含 spike）、main_mapped（纯主，CPM 分母）、spike_mapped（= total - main，仅开 spike 时并入）。
    // 计数写入 meta 后，signal_bam_bai_ch 同时供 quantification、pol2_count、spikein 使用；
    // 只有 pol2_count（bamCoverage）需要 .bai，quantification/spikein 用派生的 (meta, bam)。
    // ========================================================================
    signal_bam_bai_ch = align_bowtie2.out.signal_bam_bai
        .join(align_bowtie2.out.signal_counts, by: [0])
        .map { meta, signal_bam, bai, counts ->
            def counts_columns = counts.text.trim().split(/\t/)
            def extra = [total_mapped: counts_columns[0].toInteger(),
                         main_mapped:  counts_columns[1].toInteger()]
            if (params.spike.enabled) extra.spike_mapped = counts_columns[2].toInteger()
            [meta + extra, signal_bam, bai]
        }

    if (params.spike.enabled) {
        spike_factors_ch = spikein(signal_bam_bai_ch.map { meta, _bam, _bai ->
            [meta.sample, meta.spike_mapped, meta.total_mapped]
        })   // path(spikein_scale_factors.tsv)；单 emit → 调用结果即该通道
    } else {
        spike_factors_ch = channel.value([])   // 空 list → NORMALIZE 判空（不加 --spike_factors）；publish 侧 filter 掉
    }

    // ========================================================================
    // Step 3: quantification (per-sample featureCounts -> merged gene body matrix)
    // ========================================================================
    quantification(signal_bam_bai_ch.map { meta, signal_bam, _bai -> [meta, signal_bam] },
                   prepare_genome.out.genebody_union_saf)
    
    // ========================================================================
    // Step 4: Differential expression (DESeq2 on gene body counts)
    // ========================================================================
    annotation_ch = config_ch.map { cfg -> cfg.gene_annotation }

    if (params.diff.compared_groups) {
        diff(quantification.out.genebody_matrix, groups_config_ch, annotation_ch)
        diff_result_ch    = diff.out.result
        checkde_result_ch = diff.out.checkde_result
        de_plot_ch        = diff.out.de_plot
        pca_plot_ch       = diff.out.pca_plot
    } else {
        diff_result_ch    = channel.empty()
        checkde_result_ch = channel.empty()
        de_plot_ch        = channel.empty()
        pca_plot_ch       = channel.empty()
    }

    // ========================================================================
    // Step 5: Enrichment analysis
    // ========================================================================
    if (params.diff.compared_groups) {
        enrich(diff.out.passed)
        enrich_result_ch = enrich.out.gokegg_result.mix(enrich.out.gsea_result)
    } else {
        enrich_result_ch = channel.empty()
    }

    // ========================================================================
    // Step 6: Pol II active-site single-base distribution
    //   (produces per-base bedGraph/bigWig + single-base promoter/genebody matrices for PI)
    // ========================================================================
    pol2_count(signal_bam_bai_ch, prepare_genome.out.promoter_bed, prepare_genome.out.genebody_bed,
               prepare_genome.out.tx2gene, params.pol2.signal_mode)

    // Step 6b: 生成带注释 + 原始 count + 标准化值的 profile 表
    // samplesheet 不混合 SE/PE → 取首个样本即可：SE 用 RPKM，PE 用 FPKM。
    // 两者公式相同、数值相同，仅列名/报告文字随建库类型变化。
    methods = read_ch
        .map { meta, _reads -> meta.single_end ? 'cpm,rpkm' : 'cpm,fpkm' }
        .first()
    profile_genebody(quantification.out.genebody_matrix, annotation_ch, methods, 'genebody', spike_factors_ch,
                     align_bowtie2.out.main_mapped.map { _m, f -> f }.collect())

    // ========================================================================
    // Step 7: TSS Metagene profiles（deepTools：每样本 profile + heatmap；
    //   组图按 samplesheet 的 group 列，仅 ≥2 样本的显式分组；'unknown'/单样本组不出组图）
    // ========================================================================
    // signal_mode：single=单碱基活性位点端（末端由 trimming.r1_orientation + single_end 派生，见 read_ch）
    //              full=full read 全长覆盖度
    //              both=两者都算(对比用)

    // 下游 metagene/metagene_group 的分析 bigWig：归一化优先 spike（开 spike 用 _spike，否则 _cpm），
    // signal_type 取 full/single（both 落单碱基）。
    metagene_bw = (params.pol2.signal_mode == 'full')
        ? (params.spike.enabled ? pol2_count.out.bigwig_full_spike : pol2_count.out.bigwig_full_cpm)
        : (params.spike.enabled ? pol2_count.out.bigwig_spike      : pol2_count.out.bigwig_cpm)
    metagene(metagene_bw, prepare_genome.out.tss_bed)
    metagene_group(metagene_bw, prepare_genome.out.tss_bed, prepare_genome.out.chrom_sizes)

    // 报告用混合通道：publish 块原先在此处 mix 会独占两个源通道，
    // 上移到这里定义一次，publish 直接引用、报告侧再 mix（各通道保持单一算子消费者）
    tss_metagene_plot_all   = metagene.out.plot.mix(metagene_group.out.plot)
    tss_metagene_matrix_all = metagene.out.matrix.mix(metagene_group.out.matrix)

    // ========================================================================
    // Step 8: Pause index (single-base promoter / gene body)
    // ========================================================================
    pause_analysis(pol2_count.out.promoter_matrix, pol2_count.out.genebody_matrix, groups_config_ch)


    // ========================================================================
    // Step 9: 逐碱基 Pol II 活性位点信号表（活跃基因 pause 窗口，raw + 归一化双轨）
    //   manifest 6 列：group \t sample \t plus_raw \t minus_raw \t plus_norm \t minus_norm（bigWig basename）
    //   归一化轨：开 spike 用 spike 版，否则 CPM（与 metagene_bw 同口径）；raw 轨恒为单碱基原始计数。
    //   需单碱基活性位点端信号（signal_mode=single/both；末端由 trimming.r1_orientation + single_end 派生：
    //   reverse→5'端；forward+PE→R2 5'端；forward+SE→R1 3'端）；full 模式无单碱基 bigWig，跳过。
    // ========================================================================
    if (params.pol2.signal_mode != 'full') {
        norm_bigwig   = params.spike.enabled ? pol2_count.out.bigwig_spike : pol2_count.out.bigwig_cpm
        // raw bigWig 不带 signal_track、归一化 bigWig 带，meta 不同 → 按样本名 join。
        raw_norm_bigwig = pol2_count.out.bigwig
            .map { meta, plus, minus -> [meta.sample, meta, plus, minus] }
            .join(norm_bigwig.map { meta, plus, minus -> [meta.sample, plus, minus] }, by: [0])
            .map { _sample, meta, plus_raw, minus_raw, plus_norm, minus_norm ->
                [meta, plus_raw, minus_raw, plus_norm, minus_norm]
            }

        manifest = raw_norm_bigwig
            .map { meta, plus_raw, minus_raw, plus_norm, minus_norm -> [meta.group, meta.sample, plus_raw.name, minus_raw.name, plus_norm.name, minus_norm.name].join('\t') }
            .collect()
            .map { lines -> lines.sort().join('\n') }

        raw_norm_bws = raw_norm_bigwig
            .map { _meta, plus_raw, minus_raw, plus_norm, minus_norm -> [plus_raw, minus_raw, plus_norm, minus_norm] }
            .flatten()
            .collect()
            .map { paths -> paths.sort { a, b -> a.toString() <=> b.toString() } }

        SIGNAL_TABLE(
            manifest,
            raw_norm_bws,
            prepare_genome.out.promoter_bed.map { _name, f -> f },
            pol2_count.out.promoter_matrix,
            pol2_count.out.genebody_matrix,
            annotation_ch,
            active_end_ch
        )
        signal_table_ch = SIGNAL_TABLE.out.signal_table
        signal_table_note_ch = SIGNAL_TABLE.out.note
    } else {
        signal_table_ch = channel.empty()      // full 模式无单碱基 bigWig，跳过
        signal_table_note_ch = channel.empty()
    }


    // ========================================================================
    // Step 10: 报告打包（params.project.report 独立开关；与 compared_groups 无关，
    //         无差异分析也打包，diff/enrich/plot 相关章节由 Report.R [skip]）
    // ========================================================================
    if (params.project.report) {
        report_package(
            preprocess.out.statistics,
            align_bowtie2.out.alignRate,
            preprocess.out.base_quality_plot,
            diff_result_ch,
            profile_genebody.out.annotated,
            enrich_result_ch,
            de_plot_ch,
            // Report.R 只读 profile 图（逐样本 + 组级）与组级 heatmap，不 stage 矩阵/逐样本热图
            metagene.out.profile_plot.mix(metagene_group.out.profile_plot),
            metagene_group.out.heatmap_plot,
            signal_table_ch,
            signal_table_note_ch,
            pause_analysis.out.pi_all,
            prepare_genome.out.promoter_bed.map { _name, file -> file },
            prepare_genome.out.genebody_bed.map { _name, file -> file },
            annotation_ch,
            file(params.report_config),
            file(params.project.sample_sheet),
            parse_config.out.info
        )
        report_ch = report_package.out.report
    } else {
        report_ch = channel.empty()
    }



    // ========================================================================
    // Publish results to output directories
    // ========================================================================
    publish:
    // 按交付目录合并通道：11 个目录各一个通道，来源与旧 publish 逐字一致（空通道照旧不产文件）。
    info_out = parse_config.out.info
        .mix(prepare_genome.out.promoter_bed.map { _name, file -> file },
             prepare_genome.out.genebody_bed.map { _name, file -> file },
             prepare_genome.out.genebody_union_saf.map { _name, file -> file },
             prepare_genome.out.tss_bed,
             prepare_genome.out.chrom_sizes,
             prepare_genome.out.spike_chroms)

    fastqc_out = preprocess.out.fastqc_raw_zip.map { _meta, file -> file }
        .mix(preprocess.out.fastqc_raw_html.map { _meta, file -> file },
             preprocess.out.fastqc_trimmed_zip.map { _meta, file -> file },
             preprocess.out.fastqc_trimmed_html.map { _meta, file -> file })

    data_qc_out = preprocess.out.fastp_json.map { _meta, file -> file }
        .mix(preprocess.out.fastp_html,
             preprocess.out.fastp_log,
             preprocess.out.trimmed_reads.map { _meta, file -> file },
             preprocess.out.base_quality_plot,
             preprocess.out.statistics)

    alignment_out = align_bowtie2.out.bam.map { _meta, file -> file }
        .mix(align_bowtie2.out.bai.map { _meta, file -> file },
             align_bowtie2.out.dedup_bam.map { _meta, file -> file },
             align_bowtie2.out.dedup_bai.map { _meta, file -> file },
             align_bowtie2.out.dedup_log.map { _meta, file -> file },
             align_bowtie2.out.unmapped_bam.map { _meta, file -> file },
             align_bowtie2.out.alignRate.map { _meta, file -> file },
             rrna_rate_ch.map { _meta, file -> file },
             rrna_summary_ch.map { _meta, file -> file })

    quantification_out = pol2_count.out.promoter_counts.map { _meta, file -> file }
        .mix(pol2_count.out.genebody_counts.map { _meta, file -> file },
             quantification.out.genebody_counts,
             pol2_count.out.promoter_matrix,
             pol2_count.out.genebody_matrix,
             quantification.out.genebody_matrix,
             profile_genebody.out.annotated,
             spike_factors_ch.filter { files -> files })   // 关 spike 时通道值是空 list，过滤后不 publish

    diff_out   = diff_result_ch.mix(checkde_result_ch, de_plot_ch, pca_plot_ch)
    enrich_out = enrich_result_ch

    pol2_coverage_out = pol2_count.out.bigwig.map { _meta, plus, minus -> [plus, minus] }
        .mix(pol2_count.out.bigwig_cpm.map        { _meta, plus, minus -> [plus, minus] },
             pol2_count.out.bigwig_spike.map      { _meta, plus, minus -> [plus, minus] },
             pol2_count.out.bigwig_full.map       { _meta, plus, minus -> [plus, minus] },
             pol2_count.out.bigwig_full_cpm.map   { _meta, plus, minus -> [plus, minus] },
             pol2_count.out.bigwig_full_spike.map { _meta, plus, minus -> [plus, minus] },
             metagene_group.out.avg_bigwig.map    { _meta, plus, minus -> [plus, minus] },
             signal_table_ch)

    tss_metagene_out = tss_metagene_plot_all
        .mix(tss_metagene_matrix_all,
             metagene.out.combined_plot.mix(metagene_group.out.combined_plot),
             metagene.out.combined_matrix.mix(metagene_group.out.combined_matrix))

    pausing_out = pause_analysis.out.pi_all.mix(pause_analysis.out.pi_boxplot)
    report_out  = report_ch
}

// ------------------------------------------------------------------
// Output directive
// ------------------------------------------------------------------
output {
    info_out           { path "01.Info/" }
    fastqc_out         { path "02.Fastqc/" }
    data_qc_out        { path "03.Data_QC/" }
    alignment_out      { path "04.Alignment/" }
    quantification_out { path "05.Quantification/" }
    diff_out           { path "06.Differential_Expression/" }
    enrich_out         { path "07.Enrich/" }
    pol2_coverage_out  { path "08.Pol2_coverage/" }
    tss_metagene_out   { path "09.TSS_Metagene/" }
    pausing_out        { path "10.Pausing_Index/" }
    report_out         { path "11.Report/" }
}
