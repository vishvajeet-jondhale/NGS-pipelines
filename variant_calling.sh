#!/usr/bin/env bash
# ============================================================
# VARIANT CALLING + ANNOTATION - COMPLETE PIPELINE (one file, four switchable parts)
#   RUN_CALLING  FastQC -> Bowtie2 -> sort/index -> Picard dup-mark + read groups
#                -> GATK HaplotypeCaller -> [BQSR if known sites] -> GenotypeGVCFs -> hard filter
#   RUN_SNPEFF   chromosome renaming -> SnpEff annotation -> HIGH-impact variants
#                (annotates the PASS file of this run, or any existing VCF given in VCF_IN)
#   RUN_VARSCAN  second caller: samtools mpileup -> VarScan SNPs + indels
#   RUN_BRESEQ   independent breseq run (microbial resequencing, SRA accession or local FASTQ)
# Edit ONLY CONFIG, then:  bash variant_calling.sh 2>&1 | tee variant_calling.log
# Re-running is safe: finished steps are skipped (FORCE="yes" redoes everything).
# ============================================================
set -euo pipefail

############################ CONFIG ############################
SAMPLE="conditionA_Rep2"
# ---- which parts to run ("yes"/"no") ----
RUN_CALLING="yes"      # FASTQ -> BAM -> GATK variants -> hard filter
RUN_SNPEFF="yes"       # SnpEff annotation
RUN_VARSCAN="no"       # VarScan SNP + indel calling
RUN_BRESEQ="no"        # breseq
VCF_IN="variants/conditionA_Rep2.snpEff_input.vcf.gz"              # annotate THIS vcf/vcf.gz instead of the PASS file from RUN_CALLING (lets you start directly at SnpEff)
BAM_IN=""              # VarScan on THIS BAM instead of the one produced by RUN_CALLING
FASTQ_1="conditionA_Rep2.fastq"       # single-end: this file only
FASTQ_2=""                            # paired-end: second file ("" = single-end)
REF="GCF_000146045.2_R64_genomic.fa"
THREADS=4
PLOIDY=2                              # lab used GATK default (2). Haploid yeast/bacteria -> 1
KNOWN_SITES=""                        # trusted known-sites VCF.gz for BQSR ; "" = skip BQSR (do NOT use this sample's own calls)
# read group (picard)
RGID="Rep2"; RGLB="conditionA_lib1"; RGPL="ILLUMINA"; RGPU="conditionA.Rep2"; RGSM="conditionA"; RGCN="IBAB"
# hard-filter thresholds
QD=10.0; FS=60.0; MQ=40.0; MQRS=-12.5
# SnpEff
SNPEFF_DB="R64-1-1.75"                # snpEff databases | grep -i <organism>
CHR_RENAME="assembly_report"          # assembly_report | mapfile | yeast (built-in S. cerevisiae R64 map) | none
ASSEMBLY_REPORT="GCF_000146045.2_R64_assembly_report.txt"   # NCBI *_assembly_report.txt ; if missing, the built-in yeast map is used
CHR_MAP=""                            # CHR_RENAME=mapfile: tab file  OLD_NAME<TAB>NEW_NAME
MITO_FROM="MT"; MITO_TO="Mito"        # name of the mitochondrial chr in the VCF after step 1 -> name used by the SnpEff DB
# ---- VarScan (RUN_VARSCAN) ----
VARSCAN_JAR="VarScan.v2.4.6.jar"   # downloaded automatically if missing
VARSCAN_EXTRA=""                   # e.g. "--min-coverage 8 --min-var-freq 0.2 --p-value 0.05"
# ---- breseq (RUN_BRESEQ) ----
BRESEQ_FASTA_URL="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_genomic.fna.gz"
BRESEQ_REF_URL=""                  # optional extra annotation (GenBank .gbff recommended, as 2nd -r) ; "" = FASTA only like the lab
BRESEQ_REF_FILE=""                 # local reference (.fna/.gbk) - if set, the URL above is ignored
SRA_ACCESSION="SRR12340679"        # "" = use local reads below
READS=()                           # local FASTQs when SRA_ACCESSION="" e.g. (r1.fastq.gz r2.fastq.gz)
BRESEQ_OUT="breseq_output"
FORCE="no"                         # yes = redo every step even if its output already exists (default: resume where it stopped)
############################ END CONFIG ########################

log(){ echo -e "\n[$(date +%H:%M:%S)] $*"; }
need(){ for t in "$@"; do command -v "$t" >/dev/null 2>&1 || { echo "ERROR: '$t' not found (conda activate the env that has it)"; exit 1; }; done; }
skip(){   # skip FILE...  -> 0 (= step already done) when every file/dir exists and is non-empty; FORCE=yes disables
  [[ "${FORCE:-no}" == "yes" ]] && return 1
  local f; for f in "$@"; do [[ -s "$f" || -d "$f" ]] || return 1; done
  echo "[skip] already done: $*"; return 0
}
have(){ compgen -G "$1" >/dev/null; }      # have 'dir/*.bam' -> true if the glob matches a file
fqs(){ local b; b=$(basename "$1"); b=${b%.gz}; b=${b%.fastq}; b=${b%.fq}; echo "$b"; }   # name FastQC gives its report
[[ -f "$REF" ]] || { echo "ERROR: reference $REF not found"; exit 1; }
mkdir -p fastqc bowtie_index alignment picard variants
REFBASE="${REF%.*}"

FINAL_BAM=""
if [[ "$RUN_CALLING" == "yes" ]]; then
need fastqc bowtie2 bowtie2-build samtools picard gatk bcftools tabix
[[ -f "$FASTQ_1" ]] || { echo "ERROR: FASTQ_1 ($FASTQ_1) not found"; exit 1; }
[[ -z "$FASTQ_2" || -f "$FASTQ_2" ]] || { echo "ERROR: FASTQ_2 ($FASTQ_2) not found"; exit 1; }

log "1. FastQC"
# new FastQC builds only accept --outdir (the old short -o is gone) ; QC failure must not stop the pipeline
if ! have "fastqc/$(fqs "$FASTQ_1")_fastqc.*" || [[ "$FORCE" == "yes" ]]; then
  if [[ -n "$FASTQ_2" ]]; then FQ_FILES=("$FASTQ_1" "$FASTQ_2"); else FQ_FILES=("$FASTQ_1"); fi
  fastqc "${FQ_FILES[@]}" --outdir fastqc -t "$THREADS" || echo "WARNING: FastQC failed - continuing (QC report is optional)"
else echo "[skip] already done: fastqc/$(fqs "$FASTQ_1")_fastqc.*"; fi

log "2. Bowtie2"
skip bowtie_index/ref.rev.2.bt2 || bowtie2-build --threads "$THREADS" "$REF" bowtie_index/ref
if [[ -n "$FASTQ_2" ]]; then IN=(-1 "$FASTQ_1" -2 "$FASTQ_2"); else IN=(-U "$FASTQ_1"); fi
if ! skip "alignment/${SAMPLE}.sorted.bam.bai" && ! skip "alignment/${SAMPLE}.sam"; then
  bowtie2 -x bowtie_index/ref "${IN[@]}" -S "alignment/${SAMPLE}.sam.tmp" -p "$THREADS" && mv "alignment/${SAMPLE}.sam.tmp" "alignment/${SAMPLE}.sam"
fi

log "3-5. SAM -> BAM -> sorted -> index"
if ! skip "alignment/${SAMPLE}.sorted.bam.bai"; then
  samtools view -@ "$THREADS" -b -o "alignment/${SAMPLE}.bam.tmp" "alignment/${SAMPLE}.sam" && mv "alignment/${SAMPLE}.bam.tmp" "alignment/${SAMPLE}.bam"
  samtools sort -@ "$THREADS" -O bam -o "alignment/${SAMPLE}.sorted.bam.tmp" "alignment/${SAMPLE}.bam" && mv "alignment/${SAMPLE}.sorted.bam.tmp" "alignment/${SAMPLE}.sorted.bam"
  samtools index -@ "$THREADS" "alignment/${SAMPLE}.sorted.bam"
fi

log "6-7. Alignment statistics"
samtools flagstat "alignment/${SAMPLE}.sorted.bam"
samtools idxstats "alignment/${SAMPLE}.sorted.bam"
samtools stats "alignment/${SAMPLE}.sorted.bam" > "alignment/${SAMPLE}.stats.txt"
grep '^SN' "alignment/${SAMPLE}.stats.txt" || true

log "8. Reference index (+IGV: load $REF and alignment/${SAMPLE}.sorted.bam)"
skip "${REF}.fai" || samtools faidx "$REF"

log "11-12. Picard MarkDuplicates + read groups"
skip "picard/${SAMPLE}.dup_metrics.txt" "picard/${SAMPLE}.markdup.bam" || \
picard MarkDuplicates I="alignment/${SAMPLE}.sorted.bam" O="picard/${SAMPLE}.markdup.bam" M="picard/${SAMPLE}.dup_metrics.txt"
skip "alignment/${SAMPLE}.RG.markdup.bai" || \
picard AddOrReplaceReadGroups I="picard/${SAMPLE}.markdup.bam" O="alignment/${SAMPLE}.RG.markdup.bam" \
       RGID="$RGID" RGLB="$RGLB" RGPL="$RGPL" RGPU="$RGPU" RGSM="$RGSM" RGCN="$RGCN" CREATE_INDEX=true
samtools view -H "alignment/${SAMPLE}.RG.markdup.bam" | grep '^@RG' || true
FINAL_BAM="alignment/${SAMPLE}.RG.markdup.bam"

log "13-14. Sequence dictionary"
[[ -f "${REFBASE}.dict" ]] || gatk CreateSequenceDictionary -R "$REF" -O "${REFBASE}.dict"

if [[ -n "$KNOWN_SITES" && -f "$KNOWN_SITES" ]]; then
  log "16. BQSR with $KNOWN_SITES"
  skip "alignment/BQSR_${SAMPLE}.table" || gatk BaseRecalibrator -R "$REF" -I "$FINAL_BAM" --known-sites "$KNOWN_SITES" -O "alignment/BQSR_${SAMPLE}.table"
  skip "alignment/${SAMPLE}.BQSR.bai" || gatk ApplyBQSR -R "$REF" -I "$FINAL_BAM" --bqsr-recal-file "alignment/BQSR_${SAMPLE}.table" -O "alignment/${SAMPLE}.BQSR.bam"
  FINAL_BAM="alignment/${SAMPLE}.BQSR.bam"
else echo "No KNOWN_SITES -> BQSR skipped (correct for organisms without a trusted variant set)"; fi

log "15+17. HaplotypeCaller (GVCF) -> GenotypeGVCFs"
skip "variants/${SAMPLE}.g.vcf.gz.tbi" || \
gatk HaplotypeCaller -R "$REF" -I "$FINAL_BAM" -O "variants/${SAMPLE}.g.vcf.gz" -ERC GVCF -ploidy "$PLOIDY"
skip "variants/${SAMPLE}.variants_final.vcf.gz.tbi" || \
gatk GenotypeGVCFs  -R "$REF" -V "variants/${SAMPLE}.g.vcf.gz" -O "variants/${SAMPLE}.variants_final.vcf.gz"

log "18. Hard filtering"
skip "variants/${SAMPLE}.variants_final.filtered.vcf.gz.tbi" || \
gatk VariantFiltration -R "$REF" -V "variants/${SAMPLE}.variants_final.vcf.gz" \
  --filter-expression "QD < $QD" --filter-name LowQD \
  --filter-expression "FS > $FS" --filter-name HighFS \
  --filter-expression "MQ < $MQ" --filter-name LowMQ \
  --filter-expression "MQRankSum < $MQRS" --filter-name LowMQRankSum \
  -O "variants/${SAMPLE}.variants_final.filtered.vcf.gz"
skip "variants/${SAMPLE}.PASS.vcf.gz.tbi" || { bcftools view -f PASS "variants/${SAMPLE}.variants_final.filtered.vcf.gz" -Oz -o "variants/${SAMPLE}.PASS.vcf.gz" && tabix -f -p vcf "variants/${SAMPLE}.PASS.vcf.gz"; }
echo "Raw: $(bcftools view -H variants/${SAMPLE}.variants_final.vcf.gz | wc -l)  PASS: $(bcftools view -H variants/${SAMPLE}.PASS.vcf.gz | wc -l)  SNPs: $(bcftools view -v snps -H variants/${SAMPLE}.PASS.vcf.gz | wc -l)  indels: $(bcftools view -v indels -H variants/${SAMPLE}.PASS.vcf.gz | wc -l)"

fi   # ---- end of RUN_CALLING ----

if [[ -z "$FINAL_BAM" ]]; then   # calling not run now: reuse BAM from an earlier run
  FINAL_BAM="alignment/${SAMPLE}.BQSR.bam"; [[ -f "$FINAL_BAM" ]] || FINAL_BAM="alignment/${SAMPLE}.RG.markdup.bam"
  [[ -f "$FINAL_BAM" ]] || FINAL_BAM=""
fi

# ======================= SnpEff =======================
if [[ "$RUN_SNPEFF" == "yes" ]]; then
need snpEff bcftools tabix
log "19. Chromosome names for SnpEff"
mkdir -p variants
PASS="${VCF_IN:-variants/${SAMPLE}.PASS.vcf.gz}"; SNPIN="variants/${SAMPLE}.snpEff_input.vcf.gz"
[[ -f "$PASS" ]] || { echo "ERROR: VCF to annotate not found: $PASS (run RUN_CALLING first or set VCF_IN)"; exit 1; }
bcftools query -f '%CHROM\n' "$PASS" | sort -u > variants/vcf_chromosomes.txt
MODE_RENAME="$CHR_RENAME"
if [[ "$MODE_RENAME" == "assembly_report" && ! -f "$ASSEMBLY_REPORT" ]]; then
  echo "NOTE: $ASSEMBLY_REPORT not found -> using the built-in S. cerevisiae R64 chromosome map instead"; MODE_RENAME="yeast"
fi
if [[ "$MODE_RENAME" == "mapfile" && ! -f "$CHR_MAP" ]]; then echo "ERROR: CHR_MAP file '$CHR_MAP' not found"; exit 1; fi
case "$MODE_RENAME" in
  assembly_report)   # columns: 1 Sequence-Name ... 7 RefSeq-Accn
    grep -v '^#' "$ASSEMBLY_REPORT" | tr -d '\r' | awk -F'\t' 'BEGIN{OFS="\t"} {print $7,$1}' > variants/chr_map_all.txt ;;
  mapfile)  cp "$CHR_MAP" variants/chr_map_all.txt ;;
  yeast)    # built-in S. cerevisiae R64 (RefSeq -> SnpEff names)
    printf 'NC_001133.9\tI\nNC_001134.8\tII\nNC_001135.5\tIII\nNC_001136.10\tIV\nNC_001137.3\tV\nNC_001138.5\tVI\nNC_001139.9\tVII\nNC_001140.6\tVIII\nNC_001141.2\tIX\nNC_001142.9\tX\nNC_001143.9\tXI\nNC_001144.5\tXII\nNC_001145.3\tXIII\nNC_001146.8\tXIV\nNC_001147.6\tXV\nNC_001148.4\tXVI\nNC_001224.1\tMito\n' > variants/chr_map_all.txt ;;
  none)     : > variants/chr_map_all.txt ;;
  *)        echo "ERROR: unknown CHR_RENAME '$CHR_RENAME'"; exit 1 ;;
esac
awk 'BEGIN{OFS="\t"} NR==FNR{v[$1]=1; next} ($1 in v){print $1,$2}' variants/vcf_chromosomes.txt variants/chr_map_all.txt > variants/chr_map.txt
sed -i "s/\t${MITO_FROM}\$/\t${MITO_TO}/" variants/chr_map.txt          # SnpEff DB uses Mito, NCBI uses MT
echo "VCF contigs NOT in map (should be none):"; comm -23 variants/vcf_chromosomes.txt <(cut -f1 variants/chr_map.txt | sort -u) || true
if ! skip "${SNPIN}.tbi"; then
  if [[ -s variants/chr_map.txt ]]; then
    bcftools annotate --rename-chrs variants/chr_map.txt -O z -o "$SNPIN" "$PASS"
  else cp "$PASS" "$SNPIN"; fi
  tabix -f -p vcf "$SNPIN"
fi
bcftools query -f '%CHROM\n' "$SNPIN" | sort -u
echo "Variants before/after rename: $(bcftools view -H "$PASS" | wc -l) / $(bcftools view -H "$SNPIN" | wc -l)"

log "20. SnpEff database ($SNPEFF_DB)"
snpEff -version || true
if ! snpEff dump "$SNPEFF_DB" >/dev/null 2>&1; then
  snpEff download -v "$SNPEFF_DB" || { echo "ERROR: could not download SnpEff DB '$SNPEFF_DB'. Available yeast DBs:"; snpEff databases 2>/dev/null | grep -i cerevisiae | head -10 || true; exit 1; }
fi

log "21. SnpEff annotation"
skip "variants/${SAMPLE}.variants_annotated.vcf" || { snpEff -stats "variants/${SAMPLE}_snpEff_summary.html" "$SNPEFF_DB" "$SNPIN" > "variants/${SAMPLE}.variants_annotated.vcf.tmp" && mv "variants/${SAMPLE}.variants_annotated.vcf.tmp" "variants/${SAMPLE}.variants_annotated.vcf"; }
ANN="variants/${SAMPLE}.variants_annotated.vcf"

log "22-24. Validation + HIGH impact"
echo "ERROR_CHROMOSOME_NOT_FOUND (must be 0): $(grep -c 'ERROR_CHROMOSOME_NOT_FOUND' "$ANN" || true)"
echo "Variant records: $(grep -v '^#' "$ANN" | wc -l)   with ANN: $(grep -v '^#' "$ANN" | grep -c 'ANN=' || true)"
grep -v '^#' "$ANN" | awk -F'\t' '$8 ~ /ANN=[^;]*\|HIGH\|/' > "variants/${SAMPLE}.HIGH_impact.txt" || true
echo "HIGH-impact sites: $(wc -l < "variants/${SAMPLE}.HIGH_impact.txt")"
echo "Effect counts (first annotation of each variant):"
{ grep -v '^#' "$ANN" | grep -o 'ANN=[^|]*|[^|]*|[^|]*' | cut -d'|' -f2,3 | sort | uniq -c | sort -k1,1nr | head -15; } || true
log "SnpEff done. Summary: variants/${SAMPLE}_snpEff_summary.html"
fi   # ---- end of RUN_SNPEFF ----

# ============================================================
if [[ "$RUN_VARSCAN" == "yes" ]]; then
  log "PART 2: VarScan"
  need samtools java bgzip bcftools
  mkdir -p varscan
  VS_BAM="${BAM_IN:-$FINAL_BAM}"
  [[ -n "$VS_BAM" && -f "$VS_BAM" ]] || { echo "ERROR: no BAM for VarScan (set BAM_IN, or run the calling part first)"; exit 1; }
  [[ -f "$REF.fai" ]] || samtools faidx "$REF"
  if [[ ! -f "$VARSCAN_JAR" ]]; then
    need wget
    wget -O "$VARSCAN_JAR" https://github.com/dkoboldt/varscan/releases/download/v2.4.6/VarScan.v2.4.6.jar || { rm -f "$VARSCAN_JAR"; echo "ERROR: could not download VarScan - put $VARSCAN_JAR in this folder"; exit 1; }
  fi
  P="varscan/${SAMPLE}"
  skip "${P}.mpileup" || { samtools mpileup -f "$REF" "$VS_BAM" > "${P}.mpileup.tmp" && mv "${P}.mpileup.tmp" "${P}.mpileup"; }
  if ! skip "${P}.varscan.snp.vcf.gz.tbi"; then
    java -jar "$VARSCAN_JAR" mpileup2snp   "${P}.mpileup" --output-vcf 1 $VARSCAN_EXTRA > "${P}.varscan.snp.vcf"
    bgzip -f "${P}.varscan.snp.vcf";   bcftools index -t -f "${P}.varscan.snp.vcf.gz"
  fi
  if ! skip "${P}.varscan.indel.vcf.gz.tbi"; then
    java -jar "$VARSCAN_JAR" mpileup2indel "${P}.mpileup" --output-vcf 1 $VARSCAN_EXTRA > "${P}.varscan.indel.vcf"
    bgzip -f "${P}.varscan.indel.vcf"; bcftools index -t -f "${P}.varscan.indel.vcf.gz"
  fi
  if ! skip "${P}.varscan.all.vcf.gz.tbi"; then
    bcftools concat -a "${P}.varscan.snp.vcf.gz" "${P}.varscan.indel.vcf.gz" -Oz -o "${P}.varscan.all.vcf.gz"
    bcftools index -t -f "${P}.varscan.all.vcf.gz"
  fi
  echo "Total variants: $(bcftools view -H ${P}.varscan.all.vcf.gz | wc -l)"
  echo "SNPs:           $(bcftools view -v snps -H ${P}.varscan.all.vcf.gz | wc -l)"
  echo "Indels:         $(bcftools view -v indels -H ${P}.varscan.all.vcf.gz | wc -l)"
  echo "Genotype distribution:"; bcftools query -f '[%GT\n]' "${P}.varscan.all.vcf.gz" | sort | uniq -c || true
  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT\t%DP\t%RD\t%AD\t%FREQ\t%GQ]\n' "${P}.varscan.all.vcf.gz" > "${P}.varscan_genotypes.tsv" 2>/dev/null || true
  [[ -s "${P}.varscan_genotypes.tsv" ]] && { head "${P}.varscan_genotypes.tsv" || true; }
fi

# ============================================================
if [[ "$RUN_BRESEQ" == "yes" ]]; then
  log "PART 3: breseq"
  need breseq
  mkdir -p breseq_inputs
  if [[ -n "$BRESEQ_REF_FILE" ]]; then BREF="$BRESEQ_REF_FILE"
  else
    need wget
    [[ -f breseq_inputs/ref.fna ]] || { wget -O breseq_inputs/ref.fna.gz "$BRESEQ_FASTA_URL" && gunzip -f breseq_inputs/ref.fna.gz; }
    BREF="breseq_inputs/ref.fna"
    if [[ -n "$BRESEQ_REF_URL" ]]; then
      [[ -f breseq_inputs/ref_annot.gbff ]] || { wget -O breseq_inputs/ref_annot.gbff.gz "$BRESEQ_REF_URL" && gunzip -f breseq_inputs/ref_annot.gbff.gz; }
      BREF2="breseq_inputs/ref_annot.gbff"
    fi
  fi
  if [[ -n "$SRA_ACCESSION" ]]; then
    need prefetch fasterq-dump
    if ! have "${SRA_ACCESSION}*.fastq.gz"; then
      prefetch "$SRA_ACCESSION"
      fasterq-dump "$SRA_ACCESSION" --split-files -e "$THREADS"
      for f in "${SRA_ACCESSION}"*.fastq; do [[ -f "$f" ]] && gzip -f "$f"; done
    fi
    if [[ -f "${SRA_ACCESSION}_1.fastq.gz" && -f "${SRA_ACCESSION}_2.fastq.gz" ]]; then READS=("${SRA_ACCESSION}_1.fastq.gz" "${SRA_ACCESSION}_2.fastq.gz")
    elif [[ -f "${SRA_ACCESSION}.fastq.gz" ]]; then READS=("${SRA_ACCESSION}.fastq.gz")              # single-end run
    else READS=("${SRA_ACCESSION}_1.fastq.gz"); fi
  fi
  [[ ${#READS[@]} -gt 0 ]] || { echo "ERROR: no reads (set SRA_ACCESSION or READS)"; exit 1; }
  for r in "${READS[@]}"; do [[ -f "$r" ]] || { echo "ERROR: read file $r not found"; exit 1; }; done
  RARGS=(-r "$BREF"); [[ -n "${BREF2:-}" ]] && RARGS+=(-r "$BREF2")
  skip "$BRESEQ_OUT/output/index.html" || breseq "${RARGS[@]}" -j "$THREADS" -o "$BRESEQ_OUT" "${READS[@]}"

  { ls -R "$BRESEQ_OUT" | head -40; } || true
  echo "HTML report: $BRESEQ_OUT/output/index.html"
  VCF="$BRESEQ_OUT/data/output.vcf"; [[ -f "$VCF" ]] || VCF="$BRESEQ_OUT/output/output.vcf"
  if [[ -f "$VCF" ]]; then
    echo "VCF records: $(bcftools view -H "$VCF" | wc -l) | SNPs: $(bcftools view -v snps -H "$VCF" | wc -l) | indels: $(bcftools view -v indels -H "$VCF" | wc -l)"
  fi
  GD="$BRESEQ_OUT/output/output.gd"; [[ -f "$GD" ]] || GD="$BRESEQ_OUT/data/output.gd"
  if [[ -f "$GD" ]]; then
    echo "--- GenomeDiff head ---"; { head -30 "$GD"; } || true
    echo "--- read statistics lines ---"; { grep -E 'MAPPED|READSEQ|READS|BASES' "$GD" | head -30; } || true
    # Mapping % = mapped reads / input reads x 100 (lab example: 909879 / 1032576 = 88.1 %)
    echo "--- GenomeDiff entry types (SNP, INS, DEL, SUB, MOB, RA, MC, JC, UN ...) ---"
    grep -v '^#' "$GD" | cut -f1 | sort | uniq -c || true
    echo "--- last entries ---"; { grep -v '^#' "$GD" | tail -20; } || true
    echo "--- unresolved regions (UN) ---"; grep -v '^#' "$GD" | awk -F'\t' '$1=="UN"' || true
  else echo "WARNING: GenomeDiff file not found in $BRESEQ_OUT"; fi
  # approximate mapping rate computed independently from breseq's own BAM
  if command -v samtools >/dev/null 2>&1 && [[ -f "$BRESEQ_OUT/data/reference.bam" ]]; then
    tot=0; for r in "${READS[@]}"; do n=$( (zcat -f "$r" | wc -l) ); tot=$((tot + n/4)); done
    mapped=$(samtools view -F 2308 "$BRESEQ_OUT/data/reference.bam" | cut -f1 | sort -u | wc -l)
    [[ "$tot" -gt 0 ]] && awk -v m="$mapped" -v t="$tot" 'BEGIN{printf "Approx. mapping rate: %d / %d reads = %.1f %% (use the GD/summary value for the official number)\n", m, t, 100*m/t}'
  fi
fi
log "DONE"
