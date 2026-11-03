#!/usr/bin/env Rscript
# =============================================================================
# featurecounts_merge.R — Merge per-sample featureCounts count files into one
# clean count matrix.
#
# Each input file (per-sample featureCounts output, SAF mode) has columns:
#   Geneid  Chr  Start  End  Strand  Length  <sample>.bam
# This merges them on Geneid into:
#   gene_id  Length  <sample1>  <sample2> ...
#
#   - skip the leading '# Program:featureCounts ...' comment line(s)
#   - carry 'Length' from the first file (annotation-derived, identical across
#     samples) so it stays a single column
#   - strip trailing '.bam' from sample columns so they match sample names
#   - drop genes with zero counts in every sample (raw counts, before any
#     normalization); this matrix feeds both the expression profile and DE
# =============================================================================
suppressWarnings(suppressMessages({
    library(argparser)
}))

# ── Parse args ──
argv <- arg_parser("Merge per-sample featureCounts files into a count matrix")
argv <- add_argument(argv, "--inputs", help = "Comma-separated per-sample featureCounts files")
argv <- add_argument(argv, "--output", help = "Output merged count matrix (tsv)")
argv <- parse_args(argv)

# ── Read one per-sample featureCounts file ──
read_counts <- function(f) {
    dt <- read.delim(f, header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                     comment.char = "#", check.names = FALSE)

    ann_cols <- c("Geneid", "Chr", "Start", "End", "Strand", "Length")
    cnt_cols <- setdiff(names(dt), ann_cols)
    if (length(cnt_cols) != 1)
        stop("[featurecounts_merge] expected 1 count column in ", f,
             ", got ", length(cnt_cols))

    # 先剥 signal-read BAM 的 ".signal.bam" 后缀，再剥普通 ".bam"，否则列名会残留
    # ".signal" 与 samplesheet 的样本名不匹配。
    sample <- sub("\\.signal\\.bam$", "", cnt_cols[1], ignore.case = TRUE)
    sample <- sub("\\.bam$", "", sample, ignore.case = TRUE)
    list(gene_id = dt$Geneid, length = dt$Length, sample = sample, count = dt[[cnt_cols[1]]])
}

# ── Main ──
main <- function(argv) {
    files <- trimws(unlist(strsplit(argv$inputs, ",", fixed = TRUE)))
    files <- files[nzchar(files)]
    if (length(files) == 0) stop("[featurecounts_merge] no input count files given")
    for (f in files) if (!file.exists(f)) stop("[featurecounts_merge] count file not found: ", f)

    counts_list <- lapply(files, read_counts)

    # Length is annotation-derived and identical across samples; take it once
    # from the first file and re-attach after merging.
    length_by_gene <- as.numeric(counts_list[[1]]$length)
    names(length_by_gene) <- counts_list[[1]]$gene_id

    # Full outer join on gene_id (defensive: files share the same SAF, so gene
    # sets are identical in practice, but all=TRUE keeps any stray gene).
    res <- data.frame(gene_id = counts_list[[1]]$gene_id, stringsAsFactors = FALSE)
    for (p in counts_list) {
        one <- data.frame(gene_id = p$gene_id, count = p$count, stringsAsFactors = FALSE)
        names(one) <- c("gene_id", p$sample)
        res <- merge(res, one, by = "gene_id", all = TRUE, sort = FALSE)
    }

    res$Length <- length_by_gene[match(res$gene_id, names(length_by_gene))]
    sample_cols <- setdiff(names(res), c("gene_id", "Length"))
    res <- res[c("gene_id", "Length", sample_cols)]

    # 全样本 raw count 均为 0 的基因不进入下游（profile / DE）。
    # CPM/FPKM 分母是 main_mapped，不是 colSums，删除这些行不影响其余基因归一化。
    n_before <- nrow(res)
    keep <- rowSums(res[, sample_cols, drop = FALSE], na.rm = TRUE) > 0
    res <- res[keep, , drop = FALSE]
    message("[featurecounts_merge] removed ", n_before - nrow(res),
            " genes with zero counts in all samples")

    write.table(res, file = argv$output, sep = "\t", quote = FALSE, row.names = FALSE)
    message("[featurecounts_merge] ", nrow(res), " genes x ", ncol(res),
            " cols -> ", argv$output)
}

main(argv)
