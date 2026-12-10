# NGS Pipelines

Configurable, re-runnable command-line pipelines for common genomics and transcriptomics analyses, written while studying MSc Bioinformatics at IBAB. Each script has a single `CONFIG` block at the top: edit that, then run the script. Most scripts check that required tools are installed and skip steps whose output already exists, so re-running is safe.

> **Development note:** These scripts were drafted with the help of an AI assistant (Claude) and then run, tested and debugged by me on course datasets. Test them on your own data before relying on them.

## Pipelines

| Script | Analysis | Main tools |
|---|---|---|
| `variant_calling.sh` | FASTQ → BAM → variant calling → hard filtering → functional annotation | FastQC, Bowtie2, Picard, GATK HaplotypeCaller, SnpEff, VarScan, breseq |
| `rna_seq.R` | FASTQ → counts → normalisation → differential expression → GO enrichment | HISAT2, samtools, featureCounts, edgeR, DESeq2, g:Profiler |
| `chip_seq.sh` | ChIP vs input → peak calling → peak annotation → motifs | BWA, MACS2, HOMER, bedtools |
| `bisulfite_seq.sh` | DNA methylation (CpG/CHG/CHH) from bisulfite reads | Bismark, Bowtie2, samtools |
| `alternative_splicing.sh` | Splice-event detection from RNA-seq | HISAT2, samtools, SGSeq (R) |
| `genome_assembly.sh` | De novo bacterial assembly, scaffolding, annotation, QC | Velvet, QUAST, RagTag, AUGUSTUS, BUSCO |
| `qiime2_16S.sh` | 16S rRNA analysis: denoising, diversity, taxonomy, differential abundance | QIIME 2 (Deblur/DADA2), ANCOM-BC |
| `microarray.R` | Affymetrix array: normalisation, differential expression, annotation | affy, limma (R) |

## Usage

```bash
git clone https://github.com/vishvajeet-jondhale/NGS-pipelines.git
cd NGS-pipelines
# 1. activate a conda environment that has the tools listed above
# 2. edit ONLY the CONFIG block at the top of the script
bash chip_seq.sh 2>&1 | tee run.log        # shell pipelines
Rscript rna_seq.R                          # R pipelines
```

### Tips

- **QIIME 2:** view a `.qzv` offline with `qiime tools view da-barplot.qzv`.
- **Microarray:** to avoid memory/stack problems run
  `ulimit -s 8192; export R_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; Rscript microarray.R 2>&1 | tee microarray.log`
  after setting `CEL_DIR` in the script.

## Known limitations

- `chip_seq.sh`: the MEME motif step is not yet integrated (MEME must be installed separately).
- `genome_assembly.sh`: the final BLAST strain-identification step has not been verified end to end.
- Input data (FASTQ, genomes, annotations) are not included; see `.gitignore`.
- Tool versions are not pinned yet (tools were installed via conda/bioconda).

## Author

Vishvajeet Jondhale (GitHub: vishvajeet-jondhale), MSc Bioinformatics, Institute of Bioinformatics and Applied Biotechnology (IBAB), Bengaluru
