# nf-proseq — PRO-seq 分析流程（Nextflow DSL2）

PRO-seq 全流程自动化：从 fastq 出发，完成质控、比对、spike-in 归一化、基因体定量、
差异表达、Pol II 活性位点（单碱基信号端 / full-read 覆盖度）分布、TSS metagene、
暂停指数（Pausing Index）与报告打包。

---

## 1. 环境要求

| 依赖 | 说明 |
|---|---|
| Nextflow | DSL2，需 v25.x（`into/tap/multiMap/-log` 已移除的算子不再使用） |
| 软件 | bowtie2、samtools、deeptools、featureCounts、UCSC `bedGraphToBigWig`、`umi_tools`、Rscript、python3、fastp |
| 参数校验 | Nextflow 插件 `nf-schema@2.8.0`（离线节点需预装到 `$NXF_HOME/plugins`） |

---

## 2. 快速开始

```bash
# 1) 填写配置文件
cp /workplace/chenkai/nf-proseq/params.yml /path/to/project_dir/

# 2) 激活nextflow环境
mamba activate nextflow

# 3) 运行
nextflow run /workplace/chenkai/nf-proseq -params-file params.yml

# 4) 断点续跑（nextflow.config 已默认 resume = true）
nextflow run /workplace/chenkai/nf-proseq -params-file params.yml -resume

# 5) 参数校验（nf-schema）：未在 nextflow_schema.json 声明的键、
#    类型/枚举/必填项不符都会在启动时直接报错
nextflow run /workplace/chenkai/nf-proseq --help
```

---

## 3. 输入文件说明

### 3.1 samplesheet.csv

CSV 表头 `id,sample,group,r1,r2`。`r2` 为空即单端；`id`只是标识，无实际作用；`sample`为展示在图/表/报告的样本名；`group` 缺失默认 `unknown`；`id` 列可省略。

```csv
id,sample,group,r1,r2
SRR28785827,Ints11_R2,Ints11,/path/to/SRR28785827.fastq.gz
SRR28785828,Ints11_R1,Ints11,/path/to/SRR28785828.fastq.gz
SRR28785829,WT_R2,WT,/path/to/SRR28785829.fastq.gz
SRR28785830,WT_R1,WT,/path/to/SRR28785830.fastq.gz
```

- 必填列：`sample`、`r1`（缺则报错）。
- `r2`：双端填 read2 路径；单端留空。
- `group`：分组列，驱动 metagene 组图、差异分析、暂停指数分组。
- `r1` 是信号 read 的候选：`trimming.r1_orientation` 描述的是 **`r1` 列**相对新生 RNA 的方向。
  实际取哪条 mate、取哪一端由 `trimming.r1_orientation` + `r2` 是否为空共同派生（见 §4 四组合表）。
- 同一 samplesheet 不允许混合 SE/PE；混合时启动即报错，并列出 SE/PE 样本名。

### 3.2 参考基因组与注释（数据库）

流程通过 [bin/parse_config.py](bin/parse_config.py) 解析两个 INI 数据库文件（路径在 `nextflow.config`）：

- `species_config`：`/workplace/database/database_species_taxid_config.txt` —— species → 构建名映射。
- `information_config`：`/workplace/database/database_information_config.txt` —— 每个构建名 section 下给出
  `gtf`、`bowtie2_index`、`genome_fasta`、`gene_annotation`、`rRNA_index`。

`params.yml` 里 `reference.species` + `reference.build` 指定用哪套参考；`reference.gtf`/`reference.fasta` 可直接给路径覆盖数据库。

### 3.3 spike-in（可选）

`spike.enabled` 是唯一开关：`false` 完全跳过 spike-in（库大小 CPM 归一化），此时其余 `spike.*` 键被忽略并打印 warning；`true` 时 `spike.build` / `spike.fasta` / `spike.index` 至少给一个。

| 参数 | 作用 |
|---|---|
| `spike.enabled` | 唯一开关；`true` 才启用 spike-in |
| `spike.build` | `information_config` 里的 section 名（如 `dm6`），自动查 spike fasta |
| `spike.fasta` | 直接给 spike fasta 路径，覆盖 `spike.build` 查找 |
| `spike.index` | 预构建的「主+spike 合并」bowtie2 索引前缀，给则跳过 concat+build |
| `spike.chroms` | spike 染色体名单文件（配合 `spike.index` 必填） |


> `spike_count` / `total_mapped` / CPM 分母使用同一条 signal read（PE 为 R1 或 R2，由 `trimming.r1_orientation` 决定；SE 为 R1）。
> `total_mapped` 是 signal read mapped 总数（含 spike），只作 spike 比例分母；`main_mapped` 是剔除 spike 后的 mapped 数，作 CPM 分母。
> 开 spike 时若某样本 `spike_count=0` 会直接 fail 退出；`spike_fraction = spike_count / total_mapped` 只报告、不设阈值。
> `spike.index` 必须同时给 `spike.chroms`；只给 `spike.chroms` 不给 `spike.index` 也会报错。

---

## 4. 关键参数（params.yml）

| 参数 | 默认 | 说明 |
|---|---|---|
| `project.name` / `project.project_no` / `project.institute` | PRO-seq / projectNo / institute | 项目名称、编号、单位（写入报告） |
| `project.sample_type` / `project.sample_number` | cell / 2 | 样本类型、样本数（写入报告） |
| `project.sample_sheet` | samplesheet.csv | 样本表（相对启动目录） |
| `project.report` | true | 是否打包报告 |
| `reference.species` / `reference.build` | mouse / null | 参考基因组；`build` 覆盖 species 映射 |
| `reference.gtf` / `reference.fasta` | null | 可选：直接给路径覆盖数据库 |
| `spike.enabled` | `false` | spike-in 唯一开关；`false` 时其余 `spike.*` 被忽略 |
| `trimming.r1_orientation` | `reverse` | samplesheet `r1` 列相对新生 RNA 的方向：`reverse`=R1 antisense（标准 PRO-seq）/ `forward`=R1 sense。必填且只能是这两个值；旧参数 `strandedness` 已移除。 |
| `trimming.adapter_r1` | — | 可选：R1/SE 3′ 接头序列；留空 = fastp 自动检测（PE 固定开启 `--detect_adapter_for_pe`） |
| `trimming.adapter_r2` | — | 可选：R2 3′ 接头序列；留空 = fastp 沿用 R1 序列；仅 PE 可用 |
| `umi.enabled` | `false` | 是否启用 UMI 提取 + 比对后去重 |
| `umi.location` | `read1` | UMI 位置：`read1` / `read2` / `per_read`；后两者仅 PE |
| `umi.length` | `8` | UMI 长度（bp），必须为 1–15 的整数 |
| `rrna.align` | `false` | 是否比对 rRNA（bowtie2 vs `rRNA_index`）；`false` 完全跳过，`true` 时该 build 必须配 `rRNA_index` |
| `rrna.remove` | `false` | 是否丢弃比对上 rRNA 的 reads；需同时 `rrna.align=true`，否则启动即报错 |
| `pol2.signal_mode` | single | 分析信号：`single`=单碱基信号端（末端由 `trimming.r1_orientation` + `single_end` 派生，见下表） / `full`=full-read 覆盖度 / `both`=都算 |
| `diff.tool` | `deseq2` | 差异分析方法：`deseq2`（默认）/ `edger` |
| `diff.compared_groups` | — | 差异比较组列表（嵌套在 `diff:` 下）：`A, B, FC, P, paired/unpaired` |

**派生表**（`trimming.r1_orientation` + samplesheet `r2` 是否为空 → 信号 read / 信号端 / featureCounts 链向）：

| 库型 | single_end | signal_read | signal_end | featureCounts | read 提取 flag |
|---|---|---|---|---|---|
| reverse | 否 | R1 | 5′ (`-5`) | `-s 2` | `-f 64` |
| forward | 否 | R2 | 5′ (`-5`) | `-s 2` | `-f 128` |
| reverse | 是 | R1 | 5′ (`-5`) | `-s 2` | — |
| forward | 是 | R1 | 3′ (`-3`) | `-s 1` | — |

> PE 的 bowtie2 配对方向恒为 `--fr`（内向配对），不随 `trimming.r1_orientation` 变化；不要改成 `--rf`。
> SE + `forward` 用 R1 3′ 端，精度依赖 3′ 接头修剪，启动时会打印 warning。

QC 阈值、TSS/暂停指数、metagene 窗口、差异阈值、信号表阈值等分别在 `threshold:`、`tss:`、`metagene:`、`diff:`、`signal_table:` 段配置。

`pol2.signal_mode` 决定覆盖度轨道（`single`/`full`/`both`）。`signal_table:` 段只放逐碱基信号表阈值：`active_frac`（活跃转录本 genebody 密度下限）、`peak_frac`（位点阈值，叠加在局部峰之上）、`noise_quantile`（噪声分位，0=关）、`min_reps`（组内重复数下限）；`min_genebody_length` 复用 `tss.min_genebody_length`。

> **信号与归一化命名约定**（bigWig/bedGraph）：`{sample}_[single|full]_[plus|minus]_[cpm|spike].{bedgraph|bigWig}`
> - `plus`/`minus` = 基因链方向信号（按 `trimming.r1_orientation` + `single_end` 派生链向，已处理）。
> - `single` = 单碱基覆盖度（信号 read 的信号端）；`full` = full-read 覆盖度。
> - `cpm` = 1e6/main_mapped（main_mapped = signal read mapped 数，已剔 spike 染色体）；`spike` = 1e6/spike_count（开 spike 时并行多出一轨，不覆盖 cpm）。raw 无后缀（整数，供 PI 计数）。
> - 逐碱基轨道只有 raw/CPM/spike，不做 FPKM/RPKM；`.Fpkm`/`.Rpkm` 是基因级 profile 列，见 `05.Quantification/`。

### UMI 去重（可选）

`umi.enabled: true` 时，fastp 从 read 5′ 端切除 UMI 并写入 read 名，Bowtie2 比对后由 `umi_tools dedup` 去重：

- 仅支持 UMI 位于 read 序列 5′ 端（`read1` / `read2` / `per_read`），不支持 index read 或“UMI 已在 read 名”的模式。
- fastp 固定 `--umi_prefix=UMI --umi_delim=:`，read 名为 `<qname>:UMI_<UMI>`；`per_read` 为 `<qname>:UMI_<UMI1>_<UMI2>`。
- 去重在 Bowtie2 之后、signal read 抽取之前完成；PE 使用 `umi_tools dedup --paired`，SE 不加 `--paired`。
- 去重后 BAM 进入所有下游分析（signal read、featureCounts、差异、bigWig/coverage、metagene、暂停指数、spike-in 计数）；原始比对 BAM/BAI 仍保留在 `04.Alignment/`。
- UMI 会从 read 中切除，信号 5′ 坐标相应前移 `length` bp，这是 UMI 不参与基因组的预期行为。

> `nf-proseq:1.0.0` 镜像不含 `umi_tools`，`UMI_DEDUP` 通过 `container=null` 调用宿主绝对路径的 `umi_tools` / `samtools`。并发 `maxForks` 在 `nextflow.config` 配置（默认 2），内存紧张时改为 1。

---

## 5. 工作流步骤

> **口径说明**：定量、差异、富集为**基因级**（featureCounts 按 `gene_id` 合并）；Pol II 覆盖度、暂停指数、信号表为**转录本级**（promoter/genebody 计数矩阵含 `transcript_id, gene_id, Length` 三键列）。

0. **配置解析 / 基因组准备**：`parse_config` → `prepare_genome`（promoter/genebody/tss BED（转录本口径）+ tx2gene + genebody-union SAF + bowtie2 索引）。
1. **质控**：Fastp 去接头（+ 可选 UMI 提取/切除）+ FastQC（raw/trimmed）。
   - `rrna.align=true` 时比对 `rRNA_index`：`rrna.remove=false` 只输出 `*_summary_rrna.txt`（bowtie2 原始日志）与 `*_rrna_rate.tsv`（signal read 口径占比），reads 原样保留；`rrna.remove=true` 再按 signal read 丢弃命中 rRNA 的 reads。
   - `rrna.align=false` 完全跳过 rRNA 比对/过滤。

   > 去 rRNA **按 signal read 判定**：下游（覆盖度/暂停指数/信号表）只取 signal read 的信号端（比对后单端化），另一条 mate 不进入下游分析。故只要 signal read 未比对到 rRNA 就保留该 read 对，signal read 命中 rRNA 才整对丢弃——既保证进入下游的 signal read 均非 rRNA，也不因另一条 mate 误判而丢掉有效信号。signal read 为 R1（reverse，或任意 SE）或 R2（forward + PE），由 `trimming.r1_orientation` 派生。
   > `*_rrna_rate.tsv` 的分子/分母都只按 signal read 统计（SE=全部 reads 与未置 0x4 的 reads；PE=每个 pair 只取 signal read）；`*_summary_rrna.txt` 仍是 bowtie2 对全部输入 reads/pairs 的原始日志，两者口径不同。
2. **比对**：Bowtie2（signal read 单端化供覆盖度分析）；`umi.enabled=true` 时比对后追加 `umi_tools dedup`，去重 BAM 供全部下游分析，原始 BAM 保留交付。
3. **spike-in**（条件）：统计每样本 spike reads，生成归一化因子。
4. **定量**：featureCounts 基因体计数（genebody union，仅 raw counts）；随后由 `bin/normalize.R` 计算 CPM 与 FPKM/RPKM（SE 输出 `.Rpkm`，PE 输出 `.Fpkm`）。
5. **差异表达**（条件）：deseq2（默认）/ edger（依赖 `diff.compared_groups`）。
6. **富集**（条件）：GO/KEGG/GSEA。
7. **Pol II 覆盖度**：deeptools bamCoverage → bedGraph/bigWig（按 `pol2.signal_mode` 门控：single=单碱基信号端（`--Offset 1`，SE+forward 为 `--Offset -1`；`--filterRNAstrand` 分链）/ full=full-read（不传 Offset）/ both=两者都算；各出 raw + cpm，开 spike 时再并行出 spike 轨）。signal BAM 的 `.bai` 在 signal read 抽取阶段一并生成。逐碱基轨道没有长度分母，不做 FPKM/RPKM；长度归一化只在基因级 featureCounts 矩阵上做。
8. **TSS metagene**：deeptools computeMatrix + plotProfile/plotHeatmap（每样本 + 组平均；开 spike 用 spike 轨、否则 CPM，命名随信号）。
9. **暂停指数**：promoter / genebody 单碱基计数比值。
10. **信号表**（`pol2.signal_mode != full`）：逐碱基 Pol II 活性位点（活跃转录本 pause 窗口内局部峰，`Count`=组内 raw 末端数求和、`Signal`=组内归一化均值，归一化轨随 spike/CPM 切换）→ `pol2_signal_table.tsv`。
11. **报告打包**（条件）：Report.R 汇总（信号表落入报告 `14.Pol_II_active_site/14.1.PROSeq_profiling/`）。

---

## 6. 输出目录

| 目录 | 内容 |
|---|---|
| `01.Info/` | 参考基因组信息、promoter/genebody/tss BED（转录本口径）、genebody-union SAF、chrom.sizes、spike 染色体名单 |
| `02.Fastqc/` | FastQC raw/trimmed（zip + html） |
| `03.Data_QC/` | Fastp 报告、trimmed reads、碱基质量图、统计 |
| `04.Alignment/` | 原始 BAM/BAI、比对率、rRNA summary（bowtie2 原始日志）与 `*_rrna_rate.tsv`（signal read 口径）；UMI 开启时另有 `*.dedup.bam` / `.dedup.bam.bai` / `.dedup.log` |
| `05.Quantification/` | 基因体计数矩阵、profile 表（SE：`.Rpkm/.Cpm/.Spike`；PE：`.Fpkm/.Cpm/.Spike`）、spike 因子表（`spike_count / total_mapped / spike_fraction / factor / size_factor`） |
| `06.Differential_Expression/` | DESeq2/edger 结果、CheckDE、火山图、PCA |
| `07.Enrich/` | GO/KEGG/GSEA 富集结果 |
| `08.Pol2_coverage/` | 覆盖度 bedGraph/bigWig（raw/cpm/spike × single/full）、组平均 bigWig、`pol2_signal_table.tsv`（逐碱基信号表） |
| `09.TSS_Metagene/` | metagene profile/heatmap 图与矩阵 |
| `10.Pausing_Index/` | 暂停指数表、boxplot |
| `11.Report/` | 打包报告 |

---

## 7. 常见问题

- **开了 UMI，但 dedup 前后 reads 数几乎不变？** 检查 fastp 输出的 read 名是否含 `:UMI_`。`UMI_DEDUP` 会用首条 qname 预检，缺失时直接报错；若名字正常但仍不去重，确认建库 UMI 确实在 read 5′ 端且长度配置正确。
- **PE 去重报配对失败 / dedup 结果缺 mate？** `umi_tools --paired` 按 qname 精确配对。`samtools fastq` 默认的 `-N` 会给 mates 追加 `/1`、`/2`，流程在 UMI 开启时已改用 `-n`；若原始 FASTQ 自带 `/1`、`/2` 后缀，需在上游先去掉，否则 UMI 会包含后缀且 mates 名字不一致。
- **UMI_DEDUP 内存过高？** PE 去重峰值内存较高，默认 `maxForks=2`、`memory=40.GB`；内存紧张时在 `nextflow.config` 将 `maxForks` 改为 1。
- **SE 能用哪些 UMI 位置？** 仅 `read1`；`read2` / `per_read` 以及 `trimming.adapter_r2` 只适用于 PE，SE 设置会启动报错。

