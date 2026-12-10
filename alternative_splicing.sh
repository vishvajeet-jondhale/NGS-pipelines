#!/usr/bin/env bash
# ============================================================
# ALTERNATIVE SPLICING  (FastQC -> HISAT2 -> samtools -> SGSeq in R)
# ------------------------------------------------------------
# HOW TO USE
#   1. Put the FASTQ, genome FASTA and GTF in one folder, cd there
#   2. Edit ONLY the CONFIG block below
#   3. bash alternative_splicing.sh
# Needs: fastqc hisat2 samtools Rscript (+ R package SGSeq)
# ============================================================
set -euo pipefail

############################ CONFIG ############################
SAMPLES=(conA_rep1 conA_rep2 conB_rep1 conB_rep2)   # sample names (no extension)
FQ_DIR="."                         # folder with the FASTQ files
FQ_SUFFIX=".fq"                    # what follows the sample name: .fq  .fastq.gz  _R1.fastq.gz ...
PAIRED="no"                        # yes -> also uses R2_SUFFIX
R2_SUFFIX="_R2.fastq.gz"
GENOME_FASTA="GCF_000146045.2_R64_genomic.fna"
GTF="GCF_000146045.2_R64_genomic.gtf"
GFF=""                             # optional: if the GTF does not exist it is made from this GFF (gffread)
THREADS=4
CONDA_ENV=""                       # e.g. rnaseq-aligners ; leave "" if tools are already in PATH
############################ END CONFIG ########################

log(){ echo -e "\n[$(date +%H:%M:%S)] $*"; }
need(){ for t in "$@"; do command -v "$t" >/dev/null 2>&1 || { echo "ERROR: '$t' not found (activate the right conda env)"; exit 1; }; done; }

if [[ -n "$CONDA_ENV" ]]; then
  source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate "$CONDA_ENV"
fi
need fastqc hisat2 hisat2-build samtools Rscript

fq1(){ echo "${FQ_DIR}/${1}${FQ_SUFFIX}"; }
fq2(){ echo "${FQ_DIR}/${1}${R2_SUFFIX}"; }
for s in "${SAMPLES[@]}"; do
  [[ -f "$(fq1 "$s")" ]] || { echo "ERROR: missing $(fq1 "$s")  (check SAMPLES / FQ_SUFFIX)"; exit 1; }
done
[[ -f "$GENOME_FASTA" ]] || { echo "ERROR: genome $GENOME_FASTA not found"; exit 1; }

# ---------- STEP 1: FastQC ----------
log "STEP 1: FastQC"
mkdir -p qc_raw logs bam hisat2_index
files=()
for s in "${SAMPLES[@]}"; do
  files+=("$(fq1 "$s")"); [[ "$PAIRED" == "yes" ]] && files+=("$(fq2 "$s")")
done
fastqc "${files[@]}" --outdir qc_raw --threads "$THREADS"

# ---------- STEP 2: HISAT2 index ----------
IDX="hisat2_index/genome"
if ls ${IDX}.*.ht2* >/dev/null 2>&1; then
  log "STEP 2: HISAT2 index already exists - skipping"
else
  log "STEP 2: building HISAT2 index"
  hisat2-build -p "$THREADS" "$GENOME_FASTA" "$IDX" 2>&1 | tee logs/hisat2_build.log
fi

# ---------- STEP 3: align + sort + index ----------
for s in "${SAMPLES[@]}"; do
  log "STEP 3: aligning ${s}"
  if [[ "$PAIRED" == "yes" ]]; then INPUT=(-1 "$(fq1 "$s")" -2 "$(fq2 "$s")"); else INPUT=(-U "$(fq1 "$s")"); fi
  hisat2 -p "$THREADS" -x "$IDX" "${INPUT[@]}" \
         --rg-id "$s" --rg "SM:$s" --rg "PL:ILLUMINA" --rg "LB:RNAseq" \
         2> "logs/${s}.hisat2.log" \
    | samtools sort -@ 2 -o "bam/${s}_sort.bam" -
  samtools index "bam/${s}_sort.bam"
done

# ---------- STEP 4: alignment statistics ----------
log "STEP 4: flagstat"
for s in "${SAMPLES[@]}"; do echo "===== $s ====="; samtools flagstat "bam/${s}_sort.bam"; done
ls -lh bam/

# ---------- GTF check (SGSeq needs a GTF) ----------
if [[ ! -f "$GTF" ]]; then
  if [[ -n "$GFF" && -f "$GFF" ]]; then
    need gffread; log "Converting $GFF -> $GTF"; gffread "$GFF" -T -o "$GTF"
  else
    echo "ERROR: GTF '$GTF' not found. Give a GTF, or set GFF=... to convert."; exit 1
  fi
fi

# ---------- STEP 5-11: SGSeq in R ----------
export SAMPLES_STR="${SAMPLES[*]}" GTF
cat > run_sgseq.R <<'RCODE'
suppressPackageStartupMessages({ library(SGSeq); library(GenomicRanges); library(S4Vectors) })

samples  <- strsplit(Sys.getenv("SAMPLES_STR"), " ")[[1]]
gtf_file <- Sys.getenv("GTF")
dir.create("sgseq_results", showWarnings = FALSE)

# sample table
file_bam <- file.path("bam", paste0(samples, "_sort.bam"))
stopifnot(all(file.exists(file_bam)))
v  <- data.frame(sample_name = samples, file_bam = file_bam, stringsAsFactors = FALSE)
si <- getBamInfo(v)            # read length, paired/single, library size
print(si)

# annotation -> transcript features
tx      <- importTranscripts(gtf_file)
TxFeat  <- convertToTxFeatures(tx)
cat("Transcript features:", length(TxFeat), "\n")

# annotated features only
sgfc_annotated <- analyzeFeatures(si, features = TxFeat, cores = 1, verbose = TRUE)
print(sgfc_annotated)

# de-novo prediction + quantification
sgfc_pred <- analyzeFeatures(si, which = NULL, features = NULL,
                             alpha = 2, psi = 0, beta = 0.2, gamma = 0.2,
                             min_junction_count = NULL, min_anchor = 1,
                             min_n_sample = 1, min_overhang = NA,
                             annotation = NULL, max_complexity = 20,
                             verbose = TRUE, cores = 1)
print(sgfc_pred); print(dim(sgfc_pred))
write.csv(counts(sgfc_pred), "sgseq_results/feature_counts.csv")
write.csv(FPKM(sgfc_pred),   "sgseq_results/feature_FPKM.csv")

# annotate with known genes
sgfc_pred <- annotate(sgfc_pred, TxFeat)
print(head(unique(mcols(rowRanges(sgfc_pred))$geneName), 20))

# splice variants (AS, AE, AFE, ALE, A3SS, A5SS, RI, ...)
sgvc_pred <- analyzeVariants(sgfc_pred)
print(sgvc_pred); print(dim(sgvc_pred))

vt <- variantType(sgvc_pred)
cat("\nVariant categories:\n"); print(sort(table(vt), decreasing = TRUE))
write.csv(as.data.frame(table(vt)), "sgseq_results/variant_type_counts.csv", row.names = FALSE)

tryCatch({
  vf  <- variantFreq(sgvc_pred)                       # PSI per sample
  out <- cbind(as.data.frame(mcols(sgvc_pred)[, c("variantID", "eventID", "geneName", "variantType")]), vf)
  write.csv(out, "sgseq_results/variants_PSI.csv", row.names = FALSE)
}, error = function(e) message("variantFreq table skipped: ", conditionMessage(e)))

# plots: first gene's splice graph + first event's variant usage
pdf("sgseq_results/splice_plots.pdf", width = 9, height = 7)
tryCatch(plotFeatures(sgfc_pred, geneID = 1), error = function(e) message("plotFeatures: ", conditionMessage(e)))
tryCatch(plotVariants(sgvc_pred, eventID = 1, color_novel = "red"),
         error = function(e) message("plotVariants: ", conditionMessage(e)))
dev.off()

cat("\nINTERPRETATION GUIDE\n",
    "- AS/AE/AFE/ALE = alternative start/end/first exon/last exon; A3SS/A5SS = alt 3'/5' splice site; RI = retained intron\n",
    "- Compare PSI (variantFreq) between replicates and conditions; disagreeing replicates = low support, not a real effect\n",
    "- Low junction counts (0-3) vs exon coverage (30-70) -> any condition-specific call is only suggestive\n")
RCODE

Rscript run_sgseq.R
log "DONE. Results: sgseq_results/"
