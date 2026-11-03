#!/usr/bin/env Rscript
# =============================================================================
# annotate.R — Merge raw counts + normalized values + gene annotation into one
# annotated profile table. Left join on gene_id: every quantified gene is kept;
# genes absent from the annotation table get empty annotation fields.
#
# Inputs:
#   --raw         raw count matrix       : gene_id  Length  <sample>...
#   --normalized  normalize.R output     : gene_id  <s>.Fpkm|Rpkm ...  <s>.Cpm ...
#   --annotation  local annotation table : gene_id  gene_name ... GO_BP
#
# Output columns:
#   Gene_id  <s>.Count ...  <s>.Fpkm|Rpkm ...  <s>.Cpm ...  gene_name ... GO_BP
# =============================================================================
suppressWarnings(suppressMessages({
    library(argparser)
}))

# ── Parse args ──
argv <- arg_parser("Merge raw + normalized counts with gene annotation")
argv <- add_argument(argv, "--raw",        help = "Raw count matrix (gene_id, Length, samples)")
argv <- add_argument(argv, "--normalized", help = "Normalized matrix (gene_id, <s>.<Suffix>)")
argv <- add_argument(argv, "--annotation", help = "Gene annotation table (first column = gene_id)")
argv <- add_argument(argv, "--output",     help = "Output annotated table (tsv)")
argv <- parse_args(argv)

main <- function(argv) {
    raw  <- read.delim(argv$raw,        header = TRUE, sep = "\t",
                       stringsAsFactors = FALSE, check.names = FALSE)
    norm <- read.delim(argv$normalized, header = TRUE, sep = "\t",
                       stringsAsFactors = FALSE, check.names = FALSE)
    ann  <- read.delim(argv$annotation, header = TRUE, sep = "\t",
                       stringsAsFactors = FALSE, check.names = FALSE,
                       quote = "", comment.char = "")

    # raw -> Gene_id + <s>.Count (Length dropped)
    sample_cols <- setdiff(names(raw), c("gene_id", "Length"))
    if (length(sample_cols) == 0)
        stop("[annotate] no sample columns found in ", argv$raw)
    raw_out <- raw[, c("gene_id", sample_cols), drop = FALSE]
    names(raw_out) <- c("Gene_id", paste0(sample_cols, ".Count"))

    # normalized -> Gene_id + <s>.<Suffix>
    names(norm)[names(norm) == "gene_id"] <- "Gene_id"
    norm_cols <- setdiff(names(norm), "Gene_id")

    # annotation -> Gene_id + annotation columns (original order preserved)
    if (ncol(ann) < 2)
        stop("[annotate] annotation table has no annotation columns: ", argv$annotation)
    ann_cols <- names(ann)[-1]
    names(ann)[1] <- "Gene_id"

    # left join on Gene_id: keep every quantified gene; annotation is optional
    res <- merge(raw_out, norm, by = "Gene_id", all.x = TRUE, sort = FALSE)
    res <- merge(res, ann, by = "Gene_id", all.x = TRUE, sort = FALSE)
    n_unann <- sum(!res$Gene_id %in% ann$Gene_id)
    if (n_unann > 0)
        message("[annotate] ", n_unann, " genes have no annotation (counts kept)")

    # enforce column order: Gene_id, .Count, .Fpkm/.Rpkm/.Cpm, annotation columns
    res <- res[c("Gene_id", paste0(sample_cols, ".Count"), norm_cols, ann_cols)]

    write.table(res, file = argv$output, sep = "\t", quote = FALSE, row.names = FALSE)
    message("[annotate] ", nrow(res), " genes x ", ncol(res), " cols -> ", argv$output)
}

main(argv)
