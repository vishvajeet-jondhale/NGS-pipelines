# ============================================================
# AFFYMETRIX MICROARRAY - COMPLETE PIPELINE (one file, three parts)
#   PART 1  exploration : CEL -> PM/MM -> log2 -> density/boxplots -> RMA -> scatter / MA plots
#   PART 2  differential expression : RMA + limma (two groups)  -> up / down probes
#   PART 3  filter (|logFC| & FDR) -> volcano plots -> gene annotation of up/down probes
#
# HOW TO USE
#   RStudio : edit CONFIG, press Source.
#   Terminal: Rscript microarray.R
#             Rscript microarray.R <CEL_DIR> <ANNO_FILE> <OUT_DIR>     (optional overrides of CONFIG)
#             Rscript microarray.R ~/data/cel anno.TXT results 2>&1 | tee microarray.log
#   In the terminal there is no plot pane, so every plot is saved as a PDF automatically.
#   Switch parts on/off with RUN_EXPLORATION / RUN_DE / RUN_ANNOTATION.
# Needs: BiocManager::install(c("affy","limma")) + dplyr + the array's CDF package (affy downloads it, e.g. yeast2cdf)
# ============================================================

############################ CONFIG ############################
CEL_DIR      <- "path/to/cel_files"   # folder with the CEL files
RUN_EXPLORATION <- FALSE      # PART 1
RUN_DE          <- FALSE      # PART 2
RUN_ANNOTATION  <- TRUE      # PART 3 (needs ANNO_FILE; uses PART 2 result)

# ---- Part 1 ----
SAMPLE_X     <- 1      # column numbers of the two samples compared in scatter / MA plots
SAMPLE_Y     <- 4      # (lab: 1 = WT1, 4 = drna1)
SAVE_PLOTS   <- TRUE   # TRUE: PDFs in OUT_DIR/exploration ; FALSE: draw in the RStudio plot pane (ignored in terminal: always TRUE)

# ---- Part 2 ----
# Group of each sample IN THE ORDER PRINTED by sampleNames().
# NULL = guess from file names (WT1,WT2,WT3,drna1,... -> letters before the trailing number)
GROUP_LABELS <- c("WT", "WT", "WT", "MUTANT", "MUTANT", "MUTANT")
REF_GROUP    <- "WT"        # baseline
TEST_GROUP   <- "MUTANT"    # logFC = TEST - REF  (positive = higher in TEST)
FDR_CUT      <- 0.05        # used by Part 2 and Part 3

# ---- Part 3 ----
LFC_CUT    <- 0.6           # |log2 fold change| cutoff for up/down (lab: 0.6)
ANNO_FILE  <- "EWE11465_18380_Results_021517.MAS5.TXT"   # Affymetrix annotation (.TXT/.tsv/.csv)
# column names in the annotation file (the script prints the real ones if these are wrong)
COL_PROBE  <- "Probe Set ID"
COL_ACC    <- "Representative Public ID"
COL_SYMBOL <- "Gene Symbol"
COL_TITLE  <- "Gene Title"

OUT_DIR    <- "microarray_results"   # sub-folders exploration/ and DE/ are made inside
############################ END CONFIG ########################

# ---- terminal support: optional command-line overrides + always save plots ----
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1 && nzchar(args[1])) CEL_DIR   <- args[1]
if (length(args) >= 2 && nzchar(args[2])) ANNO_FILE <- args[2]
if (length(args) >= 3 && nzchar(args[3])) OUT_DIR   <- args[3]
if (!interactive()) SAVE_PLOTS <- TRUE     # no screen in a terminal -> PDFs only

pkgs <- c("affy", "limma", "dplyr")
bad  <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(bad)) stop("Missing R package(s): ", paste(bad, collapse = ", "),
                      "\n  -> BiocManager::install(c('affy','limma')); install.packages('dplyr')", call. = FALSE)
suppressPackageStartupMessages({ library(affy); library(limma); library(dplyr) })

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
EXPL_DIR <- file.path(OUT_DIR, "exploration"); DE_DIR <- file.path(OUT_DIR, "DE")
dir.create(EXPL_DIR, showWarnings = FALSE); dir.create(DE_DIR, showWarnings = FALSE)
dev_open  <- function(name, w = 9, h = 6) if (SAVE_PLOTS) pdf(file.path(EXPL_DIR, paste0(name, ".pdf")), width = w, height = h)
dev_close <- function() if (SAVE_PLOTS) invisible(dev.off())

# ---------------- shared: read CEL files + RMA (done once) ----------------
cel_files <- list.celfiles(path.expand(CEL_DIR), full.names = TRUE)   # finds .CEL and .CEL.gz
if (length(cel_files) == 0) stop("No .CEL / .CEL.gz files found in: ", path.expand(CEL_DIR), "\n  -> check CEL_DIR", call. = FALSE)
print(basename(cel_files))
raw  <- ReadAffy(filenames = cel_files, compress = any(grepl("\\.gz$", cel_files)))
chip <- raw; print(chip)
eset <- rma(raw)                     # background correction + quantile normalisation + summarisation
expr <- exprs(eset); print(head(expr))
print(sampleNames(eset))
n <- ncol(exprs(chip)); cols <- rainbow(n)
SAMPLE_X <- min(SAMPLE_X, n); SAMPLE_Y <- min(SAMPLE_Y, n)
nmX <- sampleNames(chip)[SAMPLE_X]; nmY <- sampleNames(chip)[SAMPLE_Y]

# ======================================================================
# PART 1 - EXPLORATION OF RAW DATA
# ======================================================================
if (RUN_EXPLORATION) {
  # ---- 2. raw intensities ----
  raw_expr <- exprs(chip); print(dim(raw_expr)); print(head(raw_expr))

  # ---- 3. PM / MM ----
  pm_all <- pm(chip); mm_all <- mm(chip)
  print(dim(pm_all)); print(dim(mm_all))

  dev_open("01_PM_MM_overlay")
  plot(pm_all[, SAMPLE_X], pch = 16, cex = 0.3, col = "cyan", xlab = "Probe number", ylab = "Intensity",
       main = paste("PM and MM probe intensities -", nmX))
  points(mm_all[, SAMPLE_X], pch = 16, cex = 0.3, col = "tan")
  legend("topright", c("PM", "MM"), col = c("cyan", "tan"), pch = 16); dev_close()

  # ---- 4. log2 transform ----
  pmlog <- log2(pm_all + 1); mmlog <- log2(mm_all + 1)

  dev_open("02_raw_vs_log2_scatter")
  par(mfrow = c(1, 2))
  plot(pm_all[, SAMPLE_X], pch = 16, cex = 0.3, col = "blue", xlab = "Probe", ylab = "Intensity", main = "Original PM")
  plot(pmlog[, SAMPLE_X], pch = 16, cex = 0.3, col = "red",  xlab = "Probe", ylab = "log2 intensity", main = "log2 PM")
  par(mfrow = c(1, 1)); dev_close()

  dev_open("03_histograms")
  par(mfrow = c(1, 2))
  hist(pm_all[, SAMPLE_X], col = "skyblue", border = "black", main = "Original PM", xlab = "PM intensity")
  hist(pmlog[, SAMPLE_X],  col = "lightcoral", border = "black", main = "log2 PM", xlab = "log2(PM + 1)")
  par(mfrow = c(1, 1)); dev_close()

  # ---- 5. density + boxplot of all samples ----
  dev_open("04_density_log2PM")
  plot(density(pmlog[, 1]), col = cols[1], lwd = 2, main = "Density of log2 PM - all samples", xlab = "log2(PM + 1)",
       ylim = c(0, max(sapply(seq_len(n), function(i) max(density(pmlog[, i])$y)))))
  for (i in seq_len(n)[-1]) lines(density(pmlog[, i]), col = cols[i], lwd = 2)
  legend("topright", legend = colnames(pmlog), col = cols, lwd = 2, cex = 0.7); dev_close()

  dev_open("05_boxplot_log2PM")
  boxplot(pmlog, col = cols, names = colnames(pmlog), las = 2, main = "Boxplot of log2 PM", ylab = "log2 intensity"); dev_close()

  # ---- 6. RMA ----
  chip_rma <- eset                      # RMA already computed above
  rma_expr <- exprs(chip_rma); print(dim(rma_expr)); print(head(rma_expr))
  write.csv(rma_expr, file.path(EXPL_DIR, "RMA_expression_matrix.csv"))

  dev_open("06_boxplots_raw_log2_rma", w = 14, h = 6)
  par(mfrow = c(1, 3))
  boxplot(pm_all,   col = cols, outline = FALSE, names = colnames(pm_all),   las = 2, main = "Raw PM",  ylab = "Intensity")
  boxplot(pmlog,    col = cols, outline = FALSE, names = colnames(pmlog),    las = 2, main = "log2 PM", ylab = "log2 intensity")
  boxplot(rma_expr, col = cols, outline = FALSE, names = colnames(rma_expr), las = 2, main = "RMA",     ylab = "log2 expression")
  par(mfrow = c(1, 1)); dev_close()

  # ---- 7. scatter of two samples across preprocessing stages ----
  dev_open("07_scatter_stages", w = 6, h = 12)
  par(mfrow = c(3, 1))
  plot(pm_all[, SAMPLE_X],   pm_all[, SAMPLE_Y],   pch = 16, cex = 0.3, col = "blue",  xlab = nmX, ylab = nmY, main = "Raw PM")
  plot(pmlog[, SAMPLE_X],    pmlog[, SAMPLE_Y],    pch = 16, cex = 0.3, col = "red",   xlab = nmX, ylab = nmY, main = "log2 PM")
  plot(rma_expr[, SAMPLE_X], rma_expr[, SAMPLE_Y], pch = 16, cex = 0.3, col = "green", xlab = nmX, ylab = nmY, main = "RMA")
  par(mfrow = c(1, 1)); dev_close()

  # ---- 8. MA plots: log2 PM vs RMA ----
  A_pm  <- (pmlog[, SAMPLE_X] + pmlog[, SAMPLE_Y]) / 2;       M_pm  <- pmlog[, SAMPLE_X] - pmlog[, SAMPLE_Y]
  A_rma <- (rma_expr[, SAMPLE_X] + rma_expr[, SAMPLE_Y]) / 2; M_rma <- rma_expr[, SAMPLE_X] - rma_expr[, SAMPLE_Y]
  xlim <- range(c(A_pm, A_rma), na.rm = TRUE); m_max <- max(abs(c(M_pm, M_rma)), na.rm = TRUE)

  dev_open("08_MA_plots", w = 12, h = 6)
  par(mfrow = c(1, 2))
  plot(A_pm,  M_pm,  pch = 16, cex = 0.4, col = rgb(0, 0, 1, 0.25),   xlim = xlim, ylim = c(-m_max, m_max),
       xlab = "A = mean log2 intensity", ylab = "M = log2 ratio", main = "MA plot - log2 PM"); abline(h = 0, col = "red", lwd = 2)
  plot(A_rma, M_rma, pch = 16, cex = 0.4, col = rgb(0, 0.5, 0, 0.25), xlim = xlim, ylim = c(-m_max, m_max),
       xlab = "A = mean log2 expression", ylab = "M = log2 ratio", main = "MA plot - RMA"); abline(h = 0, col = "red", lwd = 2)
  par(mfrow = c(1, 1)); dev_close()

  message("PART 1 done -> ", normalizePath(EXPL_DIR))
}

# ======================================================================
# PART 2 - DIFFERENTIAL EXPRESSION (limma)
# ======================================================================
if (RUN_DE) {
  # ---- groups ----
  if (is.null(GROUP_LABELS)) GROUP_LABELS <- sub("[-_.]?[0-9]+(\\..*)?$", "", sampleNames(eset))
  stopifnot(length(GROUP_LABELS) == ncol(expr))
  Groups <- factor(make.names(GROUP_LABELS)); Groups <- relevel(Groups, ref = make.names(REF_GROUP))
  print(data.frame(sample = sampleNames(eset), group = Groups)); print(table(Groups))
  stopifnot(make.names(TEST_GROUP) %in% levels(Groups))

  # ---- limma ----
  design <- model.matrix(~ 0 + Groups); colnames(design) <- levels(Groups); print(design)
  fit  <- lmFit(eset, design)
  cm   <- makeContrasts(contrasts = paste0(make.names(TEST_GROUP), " - ", make.names(REF_GROUP)), levels = design)
  print(cm)
  fit2  <- contrasts.fit(fit, cm)
  fit12 <- eBayes(fit2)                # empirical Bayes moderation

  results <- topTable(fit12, coef = 1, number = Inf, adjust.method = "BH", sort.by = "P")
  print(head(results))
  significant_genes <- results %>% filter(adj.P.Val < FDR_CUT)
  upregulated_genes   <- significant_genes %>% filter(logFC > 0)    # higher in TEST_GROUP
  downregulated_genes <- significant_genes %>% filter(logFC < 0)    # lower in TEST_GROUP
  cat("Significant (adj.P <", FDR_CUT, "):", nrow(significant_genes),
      "| up:", nrow(upregulated_genes), "| down:", nrow(downregulated_genes), "\n")

  wr <- function(x, f) write.csv(x, file.path(DE_DIR, f))
  wr(results,             "All_differential_expression_results.csv")
  wr(significant_genes,   "Significant_differentially_expressed_genes.csv")
  wr(upregulated_genes,   "Upregulated_genes.csv")
  wr(downregulated_genes, "Downregulated_genes.csv")
  saveRDS(fit12, file.path(DE_DIR, "fit12.rds"))      # reused by Part 3 when Part 2 is switched off
  message("PART 2 done -> ", normalizePath(DE_DIR))
}

# ======================================================================
# PART 3 - VOLCANO PLOT + ANNOTATION OF UP / DOWN PROBES
# ======================================================================
if (RUN_ANNOTATION) {
  if (!exists("fit12")) {
    rds <- file.path(DE_DIR, "fit12.rds")
    if (!file.exists(rds)) stop("Part 3 needs Part 2 results: set RUN_DE <- TRUE (no ", rds, " found)", call. = FALSE)
    fit12 <- readRDS(rds)                              # from a previous run of Part 2
  }
  if (!file.exists(path.expand(ANNO_FILE))) stop("Annotation file not found: ", ANNO_FILE, "\n  -> set ANNO_FILE (or pass it as 2nd argument)", call. = FALSE)

  # ---- 1. full table ----
  diffexp <- topTable(fit12, coef = 1, number = Inf, adjust.method = "BH", sort.by = "P")
  print(head(diffexp))

  # ---- 2. up / down ----
  up   <- subset(diffexp, logFC >=  LFC_CUT & adj.P.Val <= FDR_CUT)
  down <- subset(diffexp, logFC <= -LFC_CUT & adj.P.Val <= FDR_CUT)
  cat("Up:", nrow(up), " Down:", nrow(down), "\n")

  # ---- 3-7. volcano plots ----
  diffexp$negLogP <- -log10(pmax(diffexp$adj.P.Val, .Machine$double.xmin))
  diffexp$color   <- "grey"
  diffexp$color[diffexp$logFC >=  LFC_CUT & diffexp$adj.P.Val <= FDR_CUT] <- "red"
  diffexp$color[diffexp$logFC <= -LFC_CUT & diffexp$adj.P.Val <= FDR_CUT] <- "blue"

  draw <- function() {
    par(mfrow = c(1, 2))
    plot(diffexp$logFC, diffexp$negLogP, pch = 16, cex = 0.5, col = "black",
         xlab = "Log2 fold change", ylab = "-Log10 adjusted P", main = "Basic volcano plot")
    abline(v = c(-LFC_CUT, LFC_CUT), col = "blue", lty = 2); abline(h = -log10(FDR_CUT), col = "red", lty = 2)
    plot(diffexp$logFC, diffexp$negLogP, pch = 16, cex = 0.6, col = diffexp$color,
         xlab = "Log2 fold change", ylab = "-Log10 adjusted P", main = "Coloured volcano plot")
    abline(v = c(-LFC_CUT, LFC_CUT), lty = 2); abline(h = -log10(FDR_CUT), lty = 2)
    legend("topright", c("Up", "Down", "NS"), col = c("red", "blue", "grey"), pch = 16)
    par(mfrow = c(1, 1))
  }
  if (interactive()) draw()                                    # on screen (RStudio only)
  pdf(file.path(DE_DIR, "volcano.pdf"), width = 11, height = 6); draw(); invisible(dev.off())

  # ---- 8-9. add probe IDs as a column ----
  add_id <- function(x) { x <- data.frame(x); x <- cbind(ID = rownames(x), x); rownames(x) <- NULL; x }
  UP_1 <- add_id(up); DOWN_1 <- add_id(down)

  # ---- 10. annotation file ----
  ext <- tolower(tools::file_ext(ANNO_FILE))
  anno <- if (ext == "csv") read.csv(path.expand(ANNO_FILE), comment.char = "#", stringsAsFactors = FALSE, check.names = FALSE)
          else read.delim(path.expand(ANNO_FILE), header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE, quote = "")
  print(head(anno))
  need <- c(COL_PROBE, COL_ACC, COL_SYMBOL, COL_TITLE)
  miss <- setdiff(need, colnames(anno))
  if (length(miss)) stop("Annotation columns missing: ", paste(miss, collapse = ", "),
                         "\nAvailable columns:\n", paste(colnames(anno), collapse = ", "),
                         "\n-> edit COL_* in CONFIG")
  anno_small <- anno[, need]; colnames(anno_small) <- c("ID", "Representative.Public.ID", "Gene.Symbol", "Gene.Title")

  # ---- 11-12. merge ----
  UP_result   <- inner_join(UP_1,   anno_small, by = "ID")
  DOWN_result <- inner_join(DOWN_1, anno_small, by = "ID")
  print(head(UP_result)); print(head(DOWN_result))
  cat("Annotated up:", nrow(UP_result), "of", nrow(UP_1), "| annotated down:", nrow(DOWN_result), "of", nrow(DOWN_1), "\n")

  # ---- 14. save ----
  write.csv(diffexp,     file.path(DE_DIR, "Complete_Differential_Expression_Results.csv"), row.names = TRUE)
  write.csv(UP_result,   file.path(DE_DIR, "Upregulated_Genes_Annotated.csv"),   row.names = FALSE)
  write.csv(DOWN_result, file.path(DE_DIR, "Downregulated_Genes_Annotated.csv"), row.names = FALSE)
  message("PART 3 done -> ", normalizePath(DE_DIR))
}
message("ALL DONE. Results in: ", normalizePath(OUT_DIR))
