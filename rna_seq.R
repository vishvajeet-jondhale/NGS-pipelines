# ============================================================
# RNA-SEQ COMPLETE PIPELINE - FROM RAW FASTQ FILES TO RESULTS (conA vs conB)
#
#   STAGE 1  FASTQ -> counts : FastQC -> (fastp) -> HISAT2 -> samtools -> featureCounts
#   STAGE 2  normalisation   : CPM/RPM, RPKM, TPM
#   STAGE 3  sample QC       : library sizes, MDS/PCA, correlation
#   STAGE 4  differential expression : edgeR (classic exactTest, gives up_et / down_et)
#                                      [+ DESeq2 comparison] -> volcano, MA, heatmap
#   STAGE 5  GO enrichment   : g:Profiler GO:BP bar plots for up / down genes
#
# HOW TO USE (RStudio):  edit CONFIG -> press Source.   (Microarray/CEL files are a DIFFERENT flow: use microarray.R)
# Needs in WORKDIR: the FASTQ files, genome FASTA, annotation GTF/GFF3.
# Tools (conda env): hisat2, samtools, featureCounts(subread) ; optional fastqc, fastp
# R packages: edgeR, ggplot2, dplyr, gprofiler2 (+ DESeq2 optional, rtracklayer/GenomicAlignments only as fallback)
# ============================================================

############################ CONFIG ############################
WORKDIR    <- ""      # folder holding FASTQ + genome + annotation ("" = current working directory)
TOOLS_PATH <- "~/miniconda3/envs/bioinfo/bin"   # conda env folder that contains hisat2, samtools, featureCounts ("" = already in PATH)

# ---- samples (same order in SAMPLES and GROUPS) ----
SAMPLES    <- c("conA_rep1", "conA_rep2", "conB_rep1", "conB_rep2")
GROUPS     <- c("conA",      "conA",      "conB",      "conB")
REF_GROUP  <- "conA"       # baseline
TEST_GROUP <- "conB"       # logFC = TEST - REF  (positive = higher in TEST)

# ---- reads ----
FQ_DIR     <- "."          # folder with the FASTQ files
FQ_SUFFIX  <- ".fq"        # file = SAMPLE + suffix: ".fq" ".fastq" ".fq.gz" "_R1.fastq.gz" ...
PAIRED     <- FALSE        # TRUE = paired-end (also needs R2_SUFFIX)
R2_SUFFIX  <- "_R2.fastq.gz"

# ---- reference ----
GENOME_FASTA  <- "GCF_000146045.2_R64_genomic.fna"
ANNOT_FILE    <- "GCF_000146045.2_R64_genomic.gtf"   # GTF or GFF3 (used for counting AND for gene lengths)
COUNT_FEATURE <- "auto"    # feature to count: "auto" = exon (GTF) / gene (GFF3)
COUNT_ATTR    <- "auto"    # gene id attribute: "auto" = gene_id (GTF) / Name (GFF3). Other GFF3 options: "locus_tag", "ID"
STRAND        <- 0         # 0 unstranded | 1 stranded | 2 reversely stranded
THREADS       <- 4
RUN_FASTQC    <- TRUE
TRIM          <- FALSE     # TRUE = trim adapters with fastp first

# ---- OPTIONAL shortcut: you already have a raw count table (first column genes, then one column per sample) ----
COUNTS_FILE   <- ""        # e.g. "raw_count.xlsx" ; "" = start from FASTQ (normal case)

# ---- differential expression / GO ----
FDR_CUT     <- 0.05
LFC_CUT     <- 1           # |log2FC| cutoff (0 = none)
MIN_CPM     <- 1           # keep genes with CPM > MIN_CPM in >= (smallest group size) samples
BCV_NO_REPS <- 0.1         # used ONLY if a group has no replicates
RUN_DESEQ2  <- TRUE
GO_ORGANISM   <- "scerevisiae"   # hsapiens, mmusculus, scerevisiae, dmelanogaster, ...
GO_CORRECTION <- "bonferroni"    # lab: bonferroni ; or "g_SCS", "fdr"

OUT_DIR <- "rnaseq_results"
FORCE   <- FALSE           # TRUE = redo every step (default: finished steps are skipped when you re-run)
############################ END CONFIG ########################

suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(edgeR) })
if (nzchar(WORKDIR)) setwd(path.expand(WORKDIR))
if (nzchar(TOOLS_PATH)) Sys.setenv(PATH = paste(path.expand(TOOLS_PATH), Sys.getenv("PATH"), sep = ":"))
stopifnot(length(SAMPLES) == length(GROUPS), REF_GROUP %in% GROUPS, TEST_GROUP %in% GROUPS)
for (d in c("counts", "normalised", "DE", "qc", "bam", "logs")) dir.create(file.path(OUT_DIR, d), recursive = TRUE, showWarnings = FALSE)
P <- function(...) file.path(OUT_DIR, ...)

# ---------- helpers ----------
sh   <- function(cmd) { st <- system2("bash", c("-o", "pipefail", "-c", shQuote(cmd))); if (st != 0) stop("Command failed: ", cmd, call. = FALSE); invisible(st) }
need <- function(...) { t <- c(...); miss <- t[Sys.which(t) == ""]
  if (length(miss)) stop("Tool(s) not found: ", paste(miss, collapse = ", "), "\n  -> set TOOLS_PATH to your conda env's bin folder (e.g. ~/miniconda3/envs/bioinfo/bin)", call. = FALSE) }
done <- function(...) { if (FORCE) return(FALSE); ok <- all(file.exists(c(...)) & (file.info(c(...))$size > 0 | file.info(c(...))$isdir %in% TRUE)); if (ok) message("[skip] already done: ", paste(c(...), collapse = ", ")); ok }
stem <- function(f) { b <- basename(f); b <- sub("\\.gz$", "", b); sub("\\.(fastq|fq)$", "", b) }
show_and_save <- function(file, expr, w = 7, h = 6) { expr(); pdf(file, width = w, height = h); expr(); invisible(dev.off()) }
get_attr <- function(x, key) {
  m <- regmatches(x, regexpr(paste0("(^|;|; )", key, "[ =]\"?[^;\"]+"), x))
  if (length(m)) sub(paste0("^(;|; )?", key, "[ =]\"?"), "", m[1]) else NA_character_ }

is_gff <- grepl("\\.gff3?(\\.gz)?$", ANNOT_FILE, ignore.case = TRUE)
FEAT <- if (COUNT_FEATURE == "auto") (if (is_gff) "gene" else "exon") else COUNT_FEATURE
ATTR <- if (COUNT_ATTR    == "auto") (if (is_gff) "Name" else "gene_id") else COUNT_ATTR
clean_id <- function(x) sub("^gene-", "", x)

gene_length <- NULL      # data.frame(Genes, Gene_Length) - filled by stage 1 or from the annotation

# ======================================================================
# STAGE 1 - FASTQ -> COUNT TABLE
# ======================================================================
raw_counts_csv <- P("counts", "raw_counts.csv"); lengths_csv <- P("counts", "gene_lengths.csv")

if (nzchar(COUNTS_FILE)) {
  # ---- shortcut: given count table ----
  message("Using the provided count table: ", COUNTS_FILE)
  ext <- tolower(tools::file_ext(COUNTS_FILE))
  counts <- if (ext %in% c("xlsx", "xls")) as.data.frame(readxl::read_excel(COUNTS_FILE)) else
            if (ext == "csv") read.csv(COUNTS_FILE, check.names = FALSE) else read.delim(COUNTS_FILE, check.names = FALSE)
  gene_names   <- as.character(counts[[1]])
  count_matrix <- as.matrix(counts[, -1, drop = FALSE]); storage.mode(count_matrix) <- "numeric"
  rownames(count_matrix) <- gene_names
  SAMPLES <- colnames(count_matrix)
  stopifnot(length(GROUPS) == ncol(count_matrix))

} else if (done(raw_counts_csv, lengths_csv)) {
  # ---- counts from a previous run ----
  counts <- read.csv(raw_counts_csv, check.names = FALSE)
  gene_names <- as.character(counts[[1]])
  count_matrix <- as.matrix(counts[, -1, drop = FALSE]); storage.mode(count_matrix) <- "numeric"; rownames(count_matrix) <- gene_names
  gene_length <- read.csv(lengths_csv, stringsAsFactors = FALSE)

} else {
  message("\n==== STAGE 1: FASTQ -> counts ====")
  fq1 <- file.path(FQ_DIR, paste0(SAMPLES, FQ_SUFFIX)); fq2 <- file.path(FQ_DIR, paste0(SAMPLES, R2_SUFFIX))
  miss <- c(fq1, if (PAIRED) fq2)[!file.exists(c(fq1, if (PAIRED) fq2))]
  if (length(miss)) stop("FASTQ file(s) not found:\n  ", paste(miss, collapse = "\n  "), "\n  -> check SAMPLES, FQ_DIR and FQ_SUFFIX (file = SAMPLE + FQ_SUFFIX)", call. = FALSE)
  stopifnot(file.exists(GENOME_FASTA), file.exists(ANNOT_FILE))
  need("hisat2", "hisat2-build", "samtools")

  # ---- 1a. FastQC ----
  if (RUN_FASTQC && nzchar(Sys.which("fastqc"))) {
    allfq <- c(fq1, if (PAIRED) fq2)
    todo  <- allfq[!file.exists(P("qc", paste0(stem(allfq), "_fastqc.zip")))]
    if (length(todo)) sh(sprintf("fastqc -t %d -o %s %s", THREADS, shQuote(P("qc")), paste(shQuote(todo), collapse = " ")))
  } else message("FastQC skipped (RUN_FASTQC=FALSE or fastqc not installed)")

  # ---- 1b. optional trimming ----
  r1 <- fq1; r2 <- fq2
  if (TRIM) {
    need("fastp"); dir.create("trimmed", showWarnings = FALSE)
    for (i in seq_along(SAMPLES)) {
      o1 <- file.path("trimmed", paste0(SAMPLES[i], "_R1.fq.gz")); o2 <- file.path("trimmed", paste0(SAMPLES[i], "_R2.fq.gz"))
      if (!done(o1)) sh(if (PAIRED) sprintf("fastp -i %s -I %s -o %s -O %s --detect_adapter_for_pe -w %d -h %s -j %s", shQuote(fq1[i]), shQuote(fq2[i]), shQuote(o1), shQuote(o2), THREADS, shQuote(P("qc", paste0(SAMPLES[i], "_fastp.html"))), shQuote(P("qc", paste0(SAMPLES[i], "_fastp.json"))))
                         else sprintf("fastp -i %s -o %s -w %d -h %s -j %s", shQuote(fq1[i]), shQuote(o1), THREADS, shQuote(P("qc", paste0(SAMPLES[i], "_fastp.html"))), shQuote(P("qc", paste0(SAMPLES[i], "_fastp.json")))))
      r1[i] <- o1; r2[i] <- o2
    }
  }

  # ---- 1c. HISAT2 index + alignment ----
  dir.create("hisat2_index", showWarnings = FALSE); idx <- file.path("hisat2_index", "genome")
  if (!any(file.exists(paste0(idx, c(".1.ht2", ".1.ht2l"))))) sh(sprintf("hisat2-build -p %d %s %s > %s 2>&1", THREADS, shQuote(GENOME_FASTA), shQuote(idx), shQuote(P("logs", "hisat2_build.log"))))
  bams <- file.path(P("bam"), paste0(SAMPLES, ".sorted.bam"))
  for (i in seq_along(SAMPLES)) {
    if (done(paste0(bams[i], ".bai"))) next
    message("Aligning ", SAMPLES[i], " ...")
    reads <- if (PAIRED) sprintf("-1 %s -2 %s", shQuote(r1[i]), shQuote(r2[i])) else sprintf("-U %s", shQuote(r1[i]))
    sh(sprintf("hisat2 -p %d -x %s %s 2> %s | samtools sort -@ 2 -o %s -", THREADS, shQuote(idx), reads, shQuote(P("logs", paste0(SAMPLES[i], ".hisat2.log"))), shQuote(bams[i])))
    sh(sprintf("samtools index %s", shQuote(bams[i])))
  }
  aln <- data.frame(Sample = SAMPLES, Overall_alignment_rate = vapply(SAMPLES, function(s) {
    l <- readLines(P("logs", paste0(s, ".hisat2.log")), warn = FALSE); x <- grep("overall alignment rate", l, value = TRUE)
    if (length(x)) sub("%.*", "%", trimws(x)) else NA_character_ }, character(1)))
  print(aln); write.csv(aln, P("qc", "alignment_rates.csv"), row.names = FALSE)

  # ---- 1d. counting ----
  message("Counting reads per gene (feature = ", FEAT, ", attribute = ", ATTR, ") ...")
  if (nzchar(Sys.which("featureCounts"))) {
    fc_out <- P("counts", "featureCounts_raw.txt")
    sh(sprintf("featureCounts -T %d -a %s -t %s -g %s -s %d %s -o %s %s 2> %s", THREADS, shQuote(ANNOT_FILE), FEAT, ATTR, STRAND,
               if (PAIRED) "-p" else "", shQuote(fc_out), paste(shQuote(bams), collapse = " "), shQuote(P("logs", "featureCounts.log"))))
    fc <- read.delim(fc_out, comment.char = "#", check.names = FALSE)
    cm <- as.matrix(fc[, 7:ncol(fc), drop = FALSE]); colnames(cm) <- SAMPLES; rownames(cm) <- clean_id(fc$Geneid)
    gene_length <- data.frame(Genes = clean_id(fc$Geneid), Gene_Length = fc$Length, stringsAsFactors = FALSE)
    print(read.delim(paste0(fc_out, ".summary"), check.names = FALSE))
  } else if (requireNamespace("GenomicAlignments", quietly = TRUE) && requireNamespace("rtracklayer", quietly = TRUE)) {
    message("featureCounts not found -> counting with GenomicAlignments::summarizeOverlaps")
    suppressPackageStartupMessages({ library(GenomicAlignments); library(rtracklayer); library(Rsamtools) })
    gr <- import(ANNOT_FILE); gr <- gr[gr$type == FEAT]
    ids <- clean_id(as.character(mcols(gr)[[ATTR]])); grl <- split(gr[!is.na(ids)], ids[!is.na(ids)])
    se <- summarizeOverlaps(grl, BamFileList(bams), mode = "Union", singleEnd = !PAIRED, ignore.strand = (STRAND == 0), inter.feature = FALSE)
    cm <- assay(se); colnames(cm) <- SAMPLES
    gene_length <- data.frame(Genes = names(grl), Gene_Length = sum(width(reduce(grl))), stringsAsFactors = FALSE)
  } else stop("No counting tool: install subread (featureCounts) in your conda env, or the R packages GenomicAlignments + rtracklayer", call. = FALSE)

  count_matrix <- cm; gene_names <- rownames(cm)
  write.csv(data.frame(Genes = gene_names, count_matrix, check.names = FALSE), raw_counts_csv, row.names = FALSE)
  write.csv(gene_length, lengths_csv, row.names = FALSE)
  message("STAGE 1 done: ", nrow(count_matrix), " genes x ", ncol(count_matrix), " samples -> ", raw_counts_csv)
}
sample_names <- colnames(count_matrix)
print(head(count_matrix))

# ---- gene lengths when they did not come from featureCounts (count-table shortcut) ----
if (is.null(gene_length)) {
  message("Gene lengths from annotation: ", ANNOT_FILE)
  if (grepl("\\.(gtf|gff3?)(\\.gz)?$", ANNOT_FILE, ignore.case = TRUE)) {
    a <- read.table(ANNOT_FILE, header = FALSE, sep = "\t", stringsAsFactors = FALSE, quote = "", comment.char = "#", fill = TRUE)
    a <- a[a[[3]] == FEAT, ]
    g <- clean_id(vapply(a[[9]], get_attr, character(1), key = ATTR))
    gl <- tapply(a[[5]] - a[[4]] + 1, g, sum)
    gene_length <- data.frame(Genes = names(gl), Gene_Length = as.numeric(gl), stringsAsFactors = FALSE)
  } else {   # 6-column lab file: Chromosome Feature Start End Strand Gene
    annotation <- read.table(ANNOT_FILE, header = FALSE, sep = "\t", stringsAsFactors = FALSE, quote = "", comment.char = "")
    colnames(annotation) <- c("Chromosome", "Feature", "Start", "End", "Strand", "Gene")
    gene_length <- data.frame(Genes = annotation$Gene, Gene_Length = annotation$End - annotation$Start + 1)
  }
}
gene_length <- gene_length %>% filter(!is.na(Genes), !is.na(Gene_Length), Gene_Length > 0) %>% distinct()
if (anyDuplicated(gene_length$Genes)) gene_length <- gene_length %>% group_by(Genes) %>% slice_max(Gene_Length, n = 1, with_ties = FALSE) %>% ungroup() %>% as.data.frame()
cat("Genes in counts:", length(gene_names), "| with length:", sum(gene_names %in% gene_length$Genes), "\n")
if (sum(gene_names %in% gene_length$Genes) == 0) stop("No gene IDs match between counts and annotation lengths - check COUNT_ATTR", call. = FALSE)

# ======================================================================
# STAGE 2 - NORMALISATION: CPM -> RPKM -> TPM
# ======================================================================
message("\n==== STAGE 2: normalisation ====")
total.reads    <- colSums(count_matrix, na.rm = TRUE); print(total.reads)        # reads assigned to genes per sample
scaling_factor <- total.reads / 1e6;                    print(scaling_factor)
# CPM = counts / (total reads / 1,000,000)
norm_counts <- as.data.frame(sweep(count_matrix, 2, scaling_factor, "/"))
norm_counts <- cbind(Genes = gene_names, norm_counts)
print(head(norm_counts))

# RPKM = CPM / gene length (kb)
rpkm <- merge(norm_counts, gene_length, by = "Genes")
rpkm$Gene_Length_kb <- rpkm$Gene_Length / 1000
for (s in sample_names) rpkm[[s]] <- rpkm[[s]] / rpkm$Gene_Length_kb
print(head(rpkm))

# TPM: RPK = counts / length(kb); TPM = RPK / (total RPK / 1e6)
rpk <- merge(data.frame(Genes = gene_names, count_matrix, check.names = FALSE), gene_length, by = "Genes")
rpk$Gene_Length_kb <- rpk$Gene_Length / 1000
for (s in sample_names) rpk[[s]] <- rpk[[s]] / rpk$Gene_Length_kb
total_RPK          <- colSums(rpk[, sample_names, drop = FALSE], na.rm = TRUE); print(total_RPK)
scaling_factor_TPM <- total_RPK / 1e6;                                          print(scaling_factor_TPM)
tpm <- rpk
for (s in sample_names) tpm[[s]] <- rpk[[s]] / scaling_factor_TPM[[s]]
print(head(tpm))
cat("TPM column sums (should be 1,000,000):\n"); print(colSums(tpm[, sample_names, drop = FALSE]))

write.csv(norm_counts, P("normalised", "Normalized_CPM_Counts.csv"), row.names = FALSE)
write.csv(rpkm,        P("normalised", "RPKM_Normalized_Counts.csv"), row.names = FALSE)
write.csv(tpm,         P("normalised", "TPM_Normalized_Counts.csv"),  row.names = FALSE)
# CPM = depth only; RPKM = depth + length; TPM = length first, then depth -> every TPM column sums to 1e6 (samples comparable).

# ======================================================================
# STAGE 3 + 4 - SAMPLE QC AND DIFFERENTIAL EXPRESSION (edgeR [+ DESeq2])
# ======================================================================
message("\n==== STAGE 3-4: QC + differential expression ====")
m <- count_matrix; rownames(m) <- make.unique(gene_names); m[is.na(m)] <- 0
group <- factor(GROUPS); group <- relevel(group, ref = REF_GROUP)
print(data.frame(sample = colnames(m), group = group)); print(table(group))
has_reps <- all(table(group)[c(REF_GROUP, TEST_GROUP)] >= 2)

# ---- sample QC plots ----
show_and_save(P("qc", "library_sizes.pdf"), function() barplot(colSums(m) / 1e6, col = as.integer(group) + 1, las = 2, ylab = "Million reads assigned to genes", main = "Library sizes"))
y <- DGEList(counts = m, group = group)
keep <- rowSums(cpm(y) > MIN_CPM) >= min(table(group)[c(REF_GROUP, TEST_GROUP)])
y <- y[keep, , keep.lib.sizes = FALSE]
cat("Genes kept after low-expression filter:", nrow(y), "of", nrow(m), "\n")
y <- calcNormFactors(y)                                              # TMM
if (ncol(m) >= 3) show_and_save(P("qc", "MDS_plot.pdf"), function() plotMDS(y, col = as.integer(group) + 1, labels = colnames(m), main = "MDS (PCA-like) of samples"))
show_and_save(P("qc", "boxplot_logCPM.pdf"), function() boxplot(cpm(y, log = TRUE), col = as.integer(group) + 1, las = 2, ylab = "log2 CPM", main = "Expression distribution after TMM"), w = 8)

# ---- edgeR classic ----
if (has_reps) {
  y  <- estimateCommonDisp(y); y <- estimateTagwiseDisp(y)
  et <- exactTest(y, pair = c(REF_GROUP, TEST_GROUP))
} else {
  warning("No replicates: using fixed dispersion BCV = ", BCV_NO_REPS, " (results are exploratory only)")
  et <- exactTest(y, pair = c(REF_GROUP, TEST_GROUP), dispersion = BCV_NO_REPS^2)
}
tt <- topTags(et, n = Inf)$table; tt$Genes <- rownames(tt)
write.csv(tt, P("DE", "edgeR_all_genes.csv"), row.names = FALSE)
up_et   <- tt[tt$FDR < FDR_CUT & tt$logFC >=  LFC_CUT, ]             # higher in TEST_GROUP
down_et <- tt[tt$FDR < FDR_CUT & tt$logFC <= -LFC_CUT, ]             # higher in REF_GROUP
cat("edgeR  up:", nrow(up_et), " down:", nrow(down_et), "\n")

# ---- volcano / MA / heatmap ----
tt$status <- "NS"; tt$status[tt$FDR < FDR_CUT & tt$logFC >= LFC_CUT] <- "Up"; tt$status[tt$FDR < FDR_CUT & tt$logFC <= -LFC_CUT] <- "Down"
p_volc <- ggplot(tt, aes(logFC, -log10(pmax(FDR, 1e-300)), colour = status)) + geom_point(size = 1) +
  scale_colour_manual(values = c(Up = "red", Down = "blue", NS = "grey60")) +
  geom_hline(yintercept = -log10(FDR_CUT), linetype = 2) + geom_vline(xintercept = c(-LFC_CUT, LFC_CUT), linetype = 2) +
  labs(title = paste("edgeR volcano:", TEST_GROUP, "vs", REF_GROUP), x = "log2 fold change", y = "-log10 FDR") + theme_bw()
print(p_volc); ggsave(P("DE", "volcano_edgeR.pdf"), p_volc, width = 7, height = 6)
de_tags <- c(up_et$Genes, down_et$Genes)
show_and_save(P("DE", "MA_plot_edgeR.pdf"), function() plotSmear(et, de.tags = if (length(de_tags)) de_tags else NULL, main = "MA plot (red = significant)"))
sig_genes <- head(c(up_et$Genes, down_et$Genes), 50)
if (length(sig_genes) >= 2) show_and_save(P("DE", "heatmap_top_DE_genes.pdf"), function()
  heatmap(cpm(y, log = TRUE)[intersect(sig_genes, rownames(y)), , drop = FALSE], scale = "row", margins = c(8, 8), main = "Significant genes (log CPM, row-scaled)"), w = 8, h = 9)

# ---- DESeq2 comparison ----
if (RUN_DESEQ2 && has_reps && requireNamespace("DESeq2", quietly = TRUE)) {
  suppressPackageStartupMessages(library(DESeq2))
  dds <- DESeqDataSetFromMatrix(round(m), data.frame(group = group, row.names = colnames(m)), design = ~ group)
  dds <- DESeq(dds[rowSums(counts(dds)) >= 10, ])
  rs  <- as.data.frame(results(dds, contrast = c("group", TEST_GROUP, REF_GROUP))); rs$Genes <- rownames(rs)
  write.csv(rs, P("DE", "DESeq2_all_genes.csv"), row.names = FALSE)
  up_dds   <- rs$Genes[!is.na(rs$padj) & rs$padj < FDR_CUT & rs$log2FoldChange >=  LFC_CUT]
  down_dds <- rs$Genes[!is.na(rs$padj) & rs$padj < FDR_CUT & rs$log2FoldChange <= -LFC_CUT]
  cat("DESeq2 up:", length(up_dds), " down:", length(down_dds), "\n")
  cat("Overlap up  (edgeR & DESeq2):", length(intersect(up_et$Genes,   up_dds)),   "| edgeR only:", length(setdiff(up_et$Genes,   up_dds)),   "| DESeq2 only:", length(setdiff(up_dds,   up_et$Genes)), "\n")
  cat("Overlap down(edgeR & DESeq2):", length(intersect(down_et$Genes, down_dds)), "| edgeR only:", length(setdiff(down_et$Genes, down_dds)), "| DESeq2 only:", length(setdiff(down_dds, down_et$Genes)), "\n")
  write.csv(data.frame(Genes = intersect(c(up_et$Genes, down_et$Genes), c(up_dds, down_dds))), P("DE", "significant_in_both_methods.csv"), row.names = FALSE)
} else message("DESeq2 skipped (RUN_DESEQ2=FALSE, no replicates, or package missing)")

# ---- up / down tables (lab names) ----
up_classic   <- data.frame(up_et);   up_classic$Genes   <- rownames(up_classic);   row.names(up_classic)   <- NULL
down_classic <- data.frame(down_et); down_classic$Genes <- rownames(down_classic); row.names(down_classic) <- NULL
write.csv(up_classic,   P("DE", "UP_regulated.csv"),   row.names = FALSE)
write.csv(down_classic, P("DE", "DOWN_regulated.csv"), row.names = FALSE)

# ======================================================================
# STAGE 5 - GO ENRICHMENT (needs internet for g:Profiler)
# ======================================================================
message("\n==== STAGE 5: GO enrichment ====")
go_plot <- function(genes, label, fname) {
  if (length(genes) == 0) { message("No ", label, " genes -> no GO analysis"); return(invisible(NULL)) }
  res <- tryCatch(gprofiler2::gost(query = genes, organism = GO_ORGANISM, exclude_iea = TRUE, correction_method = GO_CORRECTION),
                  error = function(e) { message("g:Profiler failed (", conditionMessage(e), ") - internet needed. Re-run later; everything else is already saved."); NULL })
  df <- res$result
  if (is.null(df)) { message("No significant GO terms for ", label); return(invisible(NULL)) }
  if ("parents" %in% names(df)) df$parents <- vapply(df$parents, toString, character(1))   # list column -> text for CSV
  write.csv(df, P("DE", paste0("GO_Enrichment_", fname, ".csv")), row.names = FALSE)
  bp <- df[df$source == "GO:BP", ]; bp <- head(bp[order(bp$p_value), ], 10)
  if (nrow(bp) == 0) { message("No GO:BP terms for ", label); return(invisible(NULL)) }
  bp$negLogP <- -log10(bp$p_value)
  bp$term_name <- ifelse(nchar(bp$term_name) > 60, paste0(substr(bp$term_name, 1, 57), "..."), bp$term_name)
  p <- ggplot(bp, aes(x = negLogP, y = reorder(term_name, negLogP))) +
    geom_col(fill = "pink", width = 0.75) +
    geom_point(aes(size = intersection_size), shape = 21, fill = "blue", colour = "blue") +
    labs(title = paste("Top 10 GO Biological Processes -", label), x = "-log10(P-value)", y = "GO Biological Process", size = "Gene count") + theme_bw()
  print(p); ggsave(P("DE", paste0("GO_BP_", fname, ".pdf")), p, width = 9, height = 5)
}
go_plot(up_classic$Genes,   "Upregulated genes",   "Upregulated")
go_plot(down_classic$Genes, "Downregulated genes", "Downregulated")

# ---- one-page summary ----
summ <- c(paste("Comparison:", TEST_GROUP, "vs", REF_GROUP), paste("Genes with counts:", nrow(count_matrix)),
          paste("Genes tested by edgeR (after filter):", nrow(y)), paste("Upregulated in", TEST_GROUP, ":", nrow(up_et)),
          paste("Downregulated in", TEST_GROUP, ":", nrow(down_et)), paste("Cut-offs: FDR <", FDR_CUT, ", |log2FC| >=", LFC_CUT))
writeLines(summ, P("SUMMARY.txt")); cat("\n", paste(summ, collapse = "\n "), "\n")
message("DONE. All results in: ", normalizePath(OUT_DIR))
