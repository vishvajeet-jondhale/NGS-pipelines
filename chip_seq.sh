#!/usr/bin/env bash
# ============================================================
# CHIP-SEQ (single-end, ChIP vs Input)
# FastQC -> BWA -> SAM/BAM -> MACS2 -> merge peaks (HOMER)
# -> annotate (HOMER) -> closest gene (bedtools) -> MEME motifs
# ------------------------------------------------------------
# Edit ONLY the CONFIG block, then:  bash chip_seq.sh
# Needs: fastqc bwa samtools macs2 bedtools meme (+ HOMER optional)
# ============================================================
set -euo pipefail

############################ CONFIG ############################
GENOME="E.coli_BW25113.fasta"
GFF="E.coli_BW25113_annotation.gff"      # annotation (GFF3). A BED is built from it automatically
GENOME_SIZE="4.6e6"                      # MACS2 -g  (E.coli 4.6e6, yeast 1.2e7, human hs, mouse mm)
# Parallel lists: item i of CHIP_FASTQS is paired with item i of INPUT_FASTQS and called NAMES[i]
CHIP_FASTQS=(SO_4933_C_CHR1_R1.fastq.gz SO_4933_D_CHR1_R1.fastq.gz)
INPUT_FASTQS=(SO_4933_C_INR1_R1.fastq.gz SO_4933_D_INR1_R1.fastq.gz)
NAMES=(C D)
BWA_MODE="aln"        # aln (reads <=100 bp, as in the lab) | mem (longer reads)
THREADS=4
MAPQ=20
PVAL="0.001"          # MACS2 -p ; set "" to use QVAL instead
NOMODEL="auto"        # auto = build MACS2 shift model, and if it fails retry with fixed --extsize
                      # yes  = ALWAYS use --nomodel --extsize (same setting for every sample = comparable)
                      # no   = never fall back (script stops if the model fails)
EXTSIZE=147           # fragment size used when --nomodel is applied (MACS2 suggests 147)
QVAL="0.05"
MERGE_DIST=300        # HOMER mergePeaks -d
MEME_MAX_PEAKS=500    # strongest N peaks go to MEME (keeps it fast); 0 = all
MEME_NMOTIFS=3
############################ END CONFIG ########################

log(){ echo -e "\n[$(date +%H:%M:%S)] $*"; }
need(){ for t in "$@"; do command -v "$t" >/dev/null 2>&1 || { echo "ERROR: '$t' not found"; exit 1; }; done; }
need fastqc bwa samtools macs2 bedtools
[[ ${#CHIP_FASTQS[@]} -eq ${#INPUT_FASTQS[@]} && ${#CHIP_FASTQS[@]} -eq ${#NAMES[@]} ]] || { echo "ERROR: CHIP_FASTQS, INPUT_FASTQS, NAMES must have equal length"; exit 1; }
HAVE_HOMER=no; command -v annotatePeaks.pl >/dev/null 2>&1 && HAVE_HOMER=yes
HAVE_MEME=no;  command -v meme >/dev/null 2>&1 && HAVE_MEME=yes
mkdir -p qc bam peaks

stem(){ b=$(basename "$1"); b=${b%.gz}; b=${b%.fastq}; b=${b%.fq}; echo "$b"; }

# ---- 1. QC ----
log "1. FastQC"
fastqc -o qc "${CHIP_FASTQS[@]}" "${INPUT_FASTQS[@]}"

# ---- 2. index ----
log "2. BWA index"
[[ -f "${GENOME}.bwt" ]] || bwa index "$GENOME"

# ---- 3-4. align -> filtered BAM -> sorted + indexed ----
align_one(){   # $1 = fastq ; result: bam/<stem>_sorted.bam
  local fq="$1" s; s=$(stem "$1")
  if [[ -s "bam/${s}_sorted.bam.bai" ]]; then echo "[skip] bam/${s}_sorted.bam already exists"; return 0; fi
  if [[ "$BWA_MODE" == "aln" ]]; then
    bwa aln -q 20 -t "$THREADS" "$GENOME" "$fq" > "bam/${s}.sai"
    bwa samse "$GENOME" "bam/${s}.sai" "$fq" > "bam/${s}.sam"
  else
    bwa mem -t "$THREADS" "$GENOME" "$fq" > "bam/${s}.sam"
  fi
  samtools flagstat "bam/${s}.sam"
  samtools view -b -q "$MAPQ" -@ "$THREADS" "bam/${s}.sam" -o "bam/${s}.bam"
  samtools sort -@ "$THREADS" "bam/${s}.bam" -o "bam/${s}_sorted.bam"
  samtools index -@ "$THREADS" "bam/${s}_sorted.bam"
  samtools idxstats "bam/${s}_sorted.bam"
}
log "3-4. Alignment"
for fq in "${CHIP_FASTQS[@]}" "${INPUT_FASTQS[@]}"; do align_one "$fq"; done

# ---- 5. MACS2 ----
log "5. MACS2 peak calling"
if [[ -n "$PVAL" ]]; then CUT=(-p "$PVAL"); else CUT=(-q "$QVAL"); fi
run_macs(){   # $1 = ChIP bam, $2 = input bam, $3 = name, rest = extra macs2 options
  local t="$1" c="$2" nm="$3"; shift 3
  macs2 callpeak -t "$t" -c "$c" -f BAM -g "$GENOME_SIZE" -n "$nm" -B "${CUT[@]}" --outdir peaks "$@"
}
for i in "${!NAMES[@]}"; do
  n=${NAMES[$i]}
  T="bam/$(stem "${CHIP_FASTQS[$i]}")_sorted.bam"; C="bam/$(stem "${INPUT_FASTQS[$i]}")_sorted.bam"
  if [[ "$NOMODEL" == "yes" ]]; then
    run_macs "$T" "$C" "$n" --nomodel --extsize "$EXTSIZE"
  elif [[ "$NOMODEL" == "auto" ]]; then
    if ! run_macs "$T" "$C" "$n"; then
      echo "!! MACS2 could not build the shift model for $n -> retrying with --nomodel --extsize $EXTSIZE"
      run_macs "$T" "$C" "$n" --nomodel --extsize "$EXTSIZE"
    fi
  else
    run_macs "$T" "$C" "$n"
  fi
  echo "$n peaks: $(wc -l < peaks/${n}_peaks.narrowPeak)"
done

# ---- 6. IGV ----
log "6. IGV: load $GENOME, $GFF, peaks/*_peaks.narrowPeak, *_summits.bed, *_treat_pileup.bdg ; autoscale; compare ChIP vs input"

# ---- annotation BED from GFF (cols: chr start end ID score strand source TYPE phase attrs) ----
ANNOT_BED="annotation.bed"
awk -F'\t' 'BEGIN{OFS="\t"} !/^#/ && NF>=9 { id=$9; sub(/;.*/,"",id); sub(/^ID=/,"",id);
     print $1,$4-1,$5,id,".",$7,$2,$3,$8,$9 }' "$GFF" | sort -k1,1 -k2,2n > "$ANNOT_BED"
FEATURE_COL=18      # 10 narrowPeak cols + 8th col of annotation BED (= feature type)

# ---- 7-9. HOMER merge + annotate ----
if [[ "$HAVE_HOMER" == "yes" ]]; then
  log "7-9. HOMER mergePeaks / annotatePeaks"
  for n in "${NAMES[@]}"; do
    mergePeaks "peaks/${n}_peaks.narrowPeak" -d "$MERGE_DIST" > "peaks/${n}_merge${MERGE_DIST}.txt" || true
    pos2bed.pl "peaks/${n}_merge${MERGE_DIST}.txt" > "peaks/${n}_merge${MERGE_DIST}.bed" || true
    wc -l "peaks/${n}_merge${MERGE_DIST}.bed" || true
    annotatePeaks.pl "peaks/${n}_peaks.narrowPeak" "$GENOME" -gff "$GFF" > "peaks/${n}_annotated_peaks.tsv" || true
  done
else
  log "HOMER not installed -> skipping merge/annotate (bedtools steps below still run)"
fi

# ---- 10. closest genes ----
log "10. bedtools closest"
for n in "${NAMES[@]}"; do
  sort -k1,1 -k2,2n "peaks/${n}_peaks.narrowPeak" > "peaks/${n}_peaks_sorted.bed"
  bedtools closest -a "peaks/${n}_peaks_sorted.bed" -b "$ANNOT_BED" -d > "peaks/${n}_closest.bed"
  awk -F'\t' -v c="$FEATURE_COL" '$c=="gene"' "peaks/${n}_closest.bed" > "peaks/${n}_closest_genes.bed"
  echo "$n: $(wc -l < peaks/${n}_closest_genes.bed) peaks with a nearest gene (last column = distance, 0 = inside gene)"
done
# shared peaks between every pair of samples
for ((i=0;i<${#NAMES[@]};i++)); do for ((j=i+1;j<${#NAMES[@]};j++)); do
  a=${NAMES[$i]}; b=${NAMES[$j]}
  bedtools intersect -a "peaks/${a}_peaks_sorted.bed" -b "peaks/${b}_peaks_sorted.bed" -u > "peaks/shared_${a}_${b}.bed"
  echo "Shared peaks ${a} & ${b}: $(wc -l < peaks/shared_${a}_${b}.bed)"
done; done

# ---- 11. peak sequences ----
log "11. Peak sequences"
for n in "${NAMES[@]}"; do
  bedtools getfasta -fi "$GENOME" -bed "peaks/${n}_peaks.narrowPeak" -fo "peaks/${n}_peak_sequences.fasta"
done

# ---- 12. MEME ----
if [[ "$HAVE_MEME" == "yes" ]]; then
  log "12. MEME motif discovery"
  for n in "${NAMES[@]}"; do
    if [[ "$MEME_MAX_PEAKS" -gt 0 ]]; then
      sort -k8,8nr "peaks/${n}_peaks.narrowPeak" | head -n "$MEME_MAX_PEAKS" > "peaks/${n}_top.bed"
      bedtools getfasta -fi "$GENOME" -bed "peaks/${n}_top.bed" -fo "peaks/${n}_meme_input.fasta"
    else cp "peaks/${n}_peak_sequences.fasta" "peaks/${n}_meme_input.fasta"; fi
    meme "peaks/${n}_meme_input.fasta" -dna -nmotifs "$MEME_NMOTIFS" -maxsize 1000000 -oc "${n}_meme_out"
    echo "Open ${n}_meme_out/meme.html"
  done
else log "MEME not installed -> skipping motif step (or upload peaks/*_meme_input.fasta to the MEME web server)"; fi
log "DONE. Outputs in peaks/"
