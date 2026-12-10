#!/usr/bin/env bash
# ============================================================
# BISULFITE-SEQ / DNA METHYLATION
# FastQC -> Bismark genome prep -> align -> dedup -> sort/index
# -> methylation extraction (CpG/CHG/CHH) -> M-bias -> IGV
# ------------------------------------------------------------
# Edit ONLY the CONFIG block, then:  bash bisulfite_seq.sh
# Needs: fastqc bismark bowtie2 samtools
# ============================================================
set -euo pipefail

############################ CONFIG ############################
R1="R1.fastq.gz"
R2="R2.fastq.gz"            # ignored when PAIRED=no
PAIRED="yes"                # yes | no
REF="ref.fa"                # reference genome FASTA
THREADS=4
IGNORE_R1=0                 # bases to ignore at 5' end of read1 in extraction (look at M-bias, e.g. 2)
IGNORE_R2=0                 # same for read2
IGV_LOCUS="chrREF:448002-448272"
############################ END CONFIG ########################

log(){ echo -e "\n[$(date +%H:%M:%S)] $*"; }
need(){ for t in "$@"; do command -v "$t" >/dev/null 2>&1 || { echo "ERROR: '$t' not found"; exit 1; }; done; }
need fastqc bismark bismark_genome_preparation deduplicate_bismark bismark_methylation_extractor samtools
[[ -f "$R1" && -f "$REF" ]] || { echo "ERROR: check R1 / REF paths"; exit 1; }
[[ "$PAIRED" == "yes" && ! -f "$R2" ]] && { echo "ERROR: R2 not found"; exit 1; }

OUT=bismark_output; GEN=bismark_genome
mkdir -p fastqc "$OUT" "$GEN"
base=$(basename "$R1"); base=${base%.gz}; base=${base%.fastq}; base=${base%.fq}

# ---- 1. QC ----
log "1. FastQC"
if [[ "$PAIRED" == "yes" ]]; then fastqc "$R1" "$R2" -o fastqc; else fastqc "$R1" -o fastqc; fi
# look for: per-base quality, adapter content, duplication, GC. Good reads need no trimming.

# ---- 2. genome preparation ----
log "2. Bismark genome preparation"
[[ -f "$GEN/$(basename "$REF")" ]] || cp "$REF" "$GEN/"
[[ -d "$GEN/Bisulfite_Genome" ]] || bismark_genome_preparation --bowtie2 "$GEN/"

# ---- 3. alignment ----
log "3. Bismark alignment"
if [[ "$PAIRED" == "yes" ]]; then
  bismark --bowtie2 -1 "$R1" -2 "$R2" -o "$OUT/" "$GEN/"
else
  bismark --bowtie2 "$R1" -o "$OUT/" "$GEN/"
fi
BAM=$(ls "$OUT"/${base}_bismark_bt2*.bam | grep -v deduplicated | head -1)
echo "Alignment BAM: $BAM"
echo "Alignment report:"; cat "$OUT"/${base}_bismark_bt2*_report.txt | grep -v deduplicated | head -40

# ---- 4. deduplicate ----
log "4. Remove PCR duplicates"
if [[ "$PAIRED" == "yes" ]]; then FLAG_DEDUP="-p"; FLAG_EXT="--paired-end"; else FLAG_DEDUP="-s"; FLAG_EXT="--single-end"; fi
deduplicate_bismark $FLAG_DEDUP --bam "$BAM" --output_dir "$OUT"
DEDUP="${BAM%.bam}.deduplicated.bam"

# ---- 5. sort + index + stats ----
log "5. Sort / index / stats"
SORTED="$OUT/${base}_dedup_sorted.bam"
samtools sort -@ "$THREADS" -o "$SORTED" "$DEDUP"
samtools index "$SORTED"
samtools flagstat "$SORTED"
samtools idxstats "$SORTED"

# ---- 6. methylation extraction ----
log "6. Methylation extraction"
EXTRA=()
[[ "$IGNORE_R1" -gt 0 ]] && EXTRA+=(--ignore "$IGNORE_R1")
[[ "$IGNORE_R2" -gt 0 && "$PAIRED" == "yes" ]] && EXTRA+=(--ignore_r2 "$IGNORE_R2")
bismark_methylation_extractor $FLAG_EXT --bedGraph --counts --report \
    -o "$OUT" "${EXTRA[@]}" "$DEDUP"
bismark2report --dir "$OUT" 2>/dev/null || true

echo; echo "=== GLOBAL METHYLATION (from splitting report) ==="
grep -h "C methylated in" "$OUT"/*splitting_report.txt

# ---- 7. M-bias ----
log "7. M-bias report -> $(ls "$OUT"/*M-bias.txt)"
echo "Check whether % methylation is flat along read positions; a spike at the first/last bases"
echo "means you should re-run extraction with IGNORE_R1 / IGNORE_R2 > 0."

# ---- 8. IGV ----
log "8. IGV (open the GUI yourself)"
cat <<TXT
  Genomes -> Load Genome from File -> $REF
  File -> Load from File -> $(ls "$OUT"/*.bedGraph.gz | head -1)
  File -> Load from File -> $SORTED   (needs ${SORTED}.bai)
  Go to locus: $IGV_LOCUS
  Right-click BAM -> Color alignments by -> Bisulfite mode -> CG
  Red = non-converted C (methylated), Blue = converted C->T (unmethylated)
  Mixed red+blue at one CpG = variable methylation between molecules
TXT
log "DONE. Everything is in $OUT/"
