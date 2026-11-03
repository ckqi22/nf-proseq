#!/usr/bin/env Rscript
# =============================================================================
# spikein_scale.R — 由 spike-in read 数计算每样本缩放因子与 spike 比例
#
# 公式：
#   spike_fraction_i = spike_count_i / total_mapped_i   # spike reads 占 signal read 比例（QC，不设阈值）
#   factor_i         = 1e6 / spike_count_i              # RPM-spike：乘到 bigWig / 矩阵
#   size_factor_i    = geomean(spike_count) / spike_count_i   # 相对因子（geomean=1，仅报告）
#
# 输入：
#   --counts      三列（无表头）：sample \t spike_count \t total_mapped
#                 total_mapped = signal read mapped 数（含 spike）
#
# 输出：
#   spikein_scale_factors.tsv
#       sample spike_count total_mapped spike_fraction factor size_factor
#
# Usage:
#   Rscript spikein_scale.R --counts spike_total.tsv --output_dir ./
# =============================================================================
suppressWarnings(suppressMessages({
    library(argparser)
}))

argv <- arg_parser("Spike-in scale factors + spike fraction")
argv <- add_argument(argv, "--counts",     help = "Three columns (no header): sample \\t spike_count \\t total_mapped")
argv <- add_argument(argv, "--output_dir", help = "Output directory", default = "./")
argv <- parse_args(argv)

main <- function(argv) {
    if (!file.exists(argv$counts))
        stop("[spikein_scale] --counts is required")

    ct <- read.delim(argv$counts, header = FALSE, sep = "\t", stringsAsFactors = FALSE,
                     col.names = c("sample", "spike_count", "total_mapped"))
    dir.create(argv$output_dir, showWarnings = FALSE, recursive = TRUE)

    # spike_count / total_mapped 必须为正，且 spike_count 不能超过 total_mapped
    bad_sc <- is.na(ct$spike_count) | ct$spike_count <= 0
    if (any(bad_sc))
        stop("[spikein_scale] spike_count <= 0 or NA for sample(s): ",
             paste(ct$sample[bad_sc], collapse = ", "))

    bad_tm <- is.na(ct$total_mapped) | ct$total_mapped <= 0
    if (any(bad_tm))
        stop("[spikein_scale] total_mapped <= 0 or NA for sample(s): ",
             paste(ct$sample[bad_tm], collapse = ", "))

    bad_frac <- ct$spike_count > ct$total_mapped
    if (any(bad_frac))
        stop("[spikein_scale] spike_count > total_mapped for sample(s): ",
             paste(ct$sample[bad_frac], collapse = ", "))

    geomean <- exp(mean(log(ct$spike_count)))

    ct$spike_fraction <- ct$spike_count / ct$total_mapped
    ct$factor         <- 1e6 / ct$spike_count
    ct$size_factor    <- geomean / ct$spike_count

    out_factors <- file.path(argv$output_dir, "spikein_scale_factors.tsv")
    write.table(ct, out_factors, sep = "\t", row.names = FALSE, quote = FALSE)
    message("[spikein_scale] wrote ", out_factors)
}

main(argv)
