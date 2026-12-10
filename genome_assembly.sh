#!/usr/bin/env bash
# ============================================================
# DE NOVO GENOME ASSEMBLY (bacterial, paired-end)
# FastQC -> Velvet -> QUAST -> RagTag (correct+scaffold) -> AUGUSTUS
# -> gffread (CDS) -> BUSCO -> BLAST strain identification
# Edit ONLY CONFIG, then:  bash genome_assembly.sh
# ============================================================
set -euo pipefail

############################ CONFIG ############################
R1="SR1.fastq"
R2="SR2.fastq"
REFERENCE="GCA_014131755.1_ASM1413175v1_genomic.fna"   # closely related genome for RagTag/QUAST
KMER=31
COV_CUTOFF=5
AUGUSTUS_SPECIES="E_coli_K12"          # augustus --species=help  to list
BUSCO_LINEAGE=""                       # "" = --auto-lineage-prok ; or e.g. enterobacterales_odb10
THREADS=4
BLAST_DB=""                            # "" = remote NCBI nt (needs internet) ; or path to local db
OUTDIR="Assembly_step1"
FORCE="no"                         # yes = redo every step even if its output already exists (default: resume where it stopped)
############################ END CONFIG ########################

log(){ echo -e "\n[$(date +%H:%M:%S)] $*"; }
need(){ for t in "$@"; do command -v "$t" >/dev/null 2>&1 || { echo "ERROR: '$t' not found"; exit 1; }; done; }
skip(){   # skip FILE...  -> 0 (= step already done) when every file/dir exists and is non-empty; FORCE=yes disables
  [[ "${FORCE:-no}" == "yes" ]] && return 1
  local f; for f in "$@"; do [[ -s "$f" || -d "$f" ]] || return 1; done
  echo "[skip] already done: $*"; return 0
}
have(){ compgen -G "$1" >/dev/null; }      # have 'dir/*.bam' -> true if the glob matches a file
fqs(){ local b; b=$(basename "$1"); b=${b%.gz}; b=${b%.fastq}; b=${b%.fq}; echo "$b"; }   # name FastQC gives its report
need fastqc velveth velvetg quast.py ragtag.py augustus gffread busco blastn
[[ -f "$R1" && -f "$R2" && -f "$REFERENCE" ]] || { echo "ERROR: check R1 / R2 / REFERENCE"; exit 1; }

log "1. FastQC";            skip "$(fqs "$R1")_fastqc.zip" "$(fqs "$R2")_fastqc.zip" || fastqc "$R1" "$R2"
log "2. Velvet hashing (k=$KMER)"
skip "$OUTDIR/Roadmaps" "$OUTDIR/Sequences" || velveth "$OUTDIR" "$KMER" -shortPaired -fastq -separate "$R1" "$R2"
log "3. Velvet graph + contigs"
skip "$OUTDIR/contigs.fa" "$OUTDIR/Log" || velvetg "$OUTDIR" -cov_cutoff "$COV_CUTOFF" -unused_reads yes
CONTIGS="$OUTDIR/contigs.fa"

log "4. QUAST on contigs"
skip quast_contigs/report.txt || quast.py -o quast_contigs "$CONTIGS"
echo "Check N50, number of contigs, total length in quast_contigs/report.txt"

log "5. RagTag correct";    skip ragtag_corrected/ragtag.correct.fasta || { rm -rf ragtag_corrected; ragtag.py correct "$REFERENCE" "$CONTIGS" -o ragtag_corrected; }
log "6. RagTag scaffold";   skip ragtag_output/ragtag.scaffold.fasta || { rm -rf ragtag_output; ragtag.py scaffold "$REFERENCE" ragtag_corrected/ragtag.correct.fasta -o ragtag_output; }
SCAF=ragtag_output/ragtag.scaffold.fasta
skip quast_scaffolds/report.txt || quast.py -o quast_scaffolds -r "$REFERENCE" "$SCAF"

log "7. AUGUSTUS gene prediction"
skip contig_genes.gff || { augustus --species="$AUGUSTUS_SPECIES" "$CONTIGS" > contig_genes.gff.tmp && mv contig_genes.gff.tmp contig_genes.gff; }
log "8. gffread: extract CDS"
skip multi.fasta || { gffread contig_genes.gff -g "$CONTIGS" -w multi.fasta.tmp && mv multi.fasta.tmp multi.fasta; }
grep -c '^>' multi.fasta || true

log "9. QUAST after gene prediction (with reference + gene annotation)"
skip quast_after_gene_prediction/report.txt || { quast.py -o quast_after_gene_prediction -r "$REFERENCE" -g contig_genes.gff "$CONTIGS" || \
  quast.py -o quast_after_gene_prediction "$CONTIGS"; }

log "10. BUSCO completeness"
if [[ -n "$BUSCO_LINEAGE" ]]; then LIN=(-l "$BUSCO_LINEAGE"); else LIN=(--auto-lineage-prok); fi
if have "busco_output/short_summary*" && [[ "$FORCE" != "yes" ]]; then echo "[skip] BUSCO already done"; else busco -i "$SCAF" -m genome -o busco_output -c "$THREADS" "${LIN[@]}" -f; fi
echo "Summary: busco_output/short_summary*.txt  (C = complete, S single, D duplicated, F fragmented, M missing)"

log "11. BLAST: strain identification using first 20 predicted genes"
awk '/^>/{n++} n<=20' multi.fasta > blast_query.fasta
if [[ -n "$BLAST_DB" ]]; then DB=(-db "$BLAST_DB" -num_threads "$THREADS"); else DB=(-db nt -remote); fi
skip blast_hits.tsv || { blastn -query blast_query.fasta "${DB[@]}" -max_target_seqs 5 \
       -outfmt "6 qseqid sseqid pident length evalue bitscore stitle" > blast_hits.tsv.tmp && mv blast_hits.tsv.tmp blast_hits.tsv; }
echo "Most frequent subject titles (= likely strain/species):"
cut -f7 blast_hits.tsv | sort | uniq -c | sort -k1,1nr | head
log "DONE"
