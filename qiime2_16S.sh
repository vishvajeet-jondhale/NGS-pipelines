#!/usr/bin/env bash
# ============================================================
# 16S rRNA / MICROBIOME ANALYSIS WITH QIIME 2  (tested syntax for QIIME 2 2026.7)
# import -> demux -> Deblur/DADA2 -> tree -> alpha/beta diversity
# -> rarefaction -> taxonomy -> barplot -> ANCOM-BC -> report tables
# Edit ONLY CONFIG, activate the qiime2 conda env, then:  bash qiime2_16S.sh 2>&1 | tee qiime.log
# (.qzv files: open at https://view.qiime2.org  - or set OPEN_VIEWERS=yes on a desktop)
# Re-running is safe: finished steps are skipped (FORCE=yes redoes everything).
# ============================================================
set -euo pipefail

############################ CONFIG ############################
MODE="emp"                         # emp = barcodes + sequences fastq (lab)  |  manifest = already demultiplexed (manifest.tsv)
BARCODES="barcodes.fastq.gz"       # .fastq or .fastq.gz - plain files are gzipped automatically
SEQUENCES="sequences.fastq.gz"
MANIFEST="manifest.tsv"            # MODE=manifest ONLY: columns sample-id, absolute-filepath (single-end, Phred33V2)
METADATA="sample-metadata.tsv"
BARCODE_COLUMN="barcode-sequence"  # MODE=emp: metadata column holding barcodes

DENOISER="deblur"                  # deblur | dada2
TRIM_LENGTH=120                    # deblur --p-trim-length  / dada2 --p-trunc-len (look at demux.qzv quality plot)
SAMPLING_DEPTH=1000                # rarefaction depth for core-metrics (choose from table summary)
MAX_DEPTH=10000                    # alpha-rarefaction max depth
THREADS=4

# metadata columns
GROUP_COLUMN="body-site"           # main categorical variable (beta-group-significance, filtering)
OTHER_COLUMNS=("subject")          # further categorical columns to test with PERMANOVA
EMPEROR_AXIS="days-since-experiment-start"   # numeric column for Emperor custom axis ; "" = skip

CLASSIFIER="QIIME2_SILVA/SILVA_144_SSURef_NR99_uniform_classifier_V3V4-341f-806r.qza"   # "" = skip taxonomy
FILTER_WHERE="[body-site]='gut'"   # sub-set for ANCOM-BC ; "" = use all samples
ANCOM_FORMULA="subject"            # ANCOM-BC formula (column name(s))
Q_CUT=0.05                         # q-value cutoff for the significant-taxa table
TAXA_LEVEL=6                       # 6 = genus, 7 = species
OPEN_VIEWERS="no"
FORCE="no"                         # yes = redo every step even if its output already exists (default: resume where it stopped)
############################ END CONFIG ########################

log(){ echo -e "\n[$(date +%H:%M:%S)] $*"; }
need(){ for t in "$@"; do command -v "$t" >/dev/null 2>&1 || { echo "ERROR: '$t' not found (conda activate qiime2-...)"; exit 1; }; done; }
need qiime
# interpreter of the active QIIME env (the one with pandas); a stray old 'python' on PATH caused SyntaxError on f-strings
PY="$(head -1 "$(command -v qiime)" | sed 's/^#!//; s/^ *//')"
[[ -x "$PY" ]] || PY="$(command -v python3 || command -v python)"
"$PY" -c 'import sys, pandas; assert sys.version_info >= (3, 8)' 2>/dev/null || { echo "ERROR: $PY is not a Python 3.8+ with pandas (conda activate qiime2-...)"; exit 1; }
echo "Using Python: $PY"

# --- resume support: a qiime command is skipped only when ALL its outputs (--o-* / --output-path / --output-dir) already exist ---
qiime(){
  local outs=() prev="" a o all=yes
  for a in "$@"; do
    case "$prev" in --o-*|--output-path|--output-dir) outs+=("$a");; esac
    prev="$a"
  done
  if [[ "$FORCE" != "yes" && ${#outs[@]} -gt 0 ]]; then
    for o in "${outs[@]}"; do [[ -s "$o" || -d "$o" ]] || { all=no; break; }; done
    if [[ "$all" == "yes" ]]; then echo "[skip] already done: ${outs[*]}"; return 0; fi
  fi
  command qiime "$@"
}
view(){ if [[ "$OPEN_VIEWERS" == "yes" ]]; then qiime tools view "$1" || true; else echo "   -> view $1 at https://view.qiime2.org"; fi; }
[[ -f "$METADATA" ]] || { echo "ERROR: $METADATA not found"; exit 1; }
CM=core-metrics-results

# ---- 1-2. import ----
log "1-2. Import"
if [[ "$MODE" == "emp" ]]; then
  [[ -f "$BARCODES" && -f "$SEQUENCES" ]] || { echo "ERROR: $BARCODES / $SEQUENCES not found in $(pwd)"; exit 1; }
  if [[ ! -s emp-single-end-sequences.qza || "$FORCE" == "yes" ]]; then
    rm -rf emp-single-end-sequences; mkdir -p emp-single-end-sequences
    # QIIME requires the files to be named barcodes.fastq.gz / sequences.fastq.gz (real gzip)
    if [[ "$BARCODES"  == *.gz ]]; then cp "$BARCODES"  emp-single-end-sequences/barcodes.fastq.gz;  else gzip -c "$BARCODES"  > emp-single-end-sequences/barcodes.fastq.gz;  fi
    if [[ "$SEQUENCES" == *.gz ]]; then cp "$SEQUENCES" emp-single-end-sequences/sequences.fastq.gz; else gzip -c "$SEQUENCES" > emp-single-end-sequences/sequences.fastq.gz; fi
  fi
  qiime tools import --type EMPSingleEndSequences --input-path emp-single-end-sequences --output-path emp-single-end-sequences.qza
  # ---- 3. demultiplex ----
  log "3. Demultiplex"
  qiime demux emp-single --i-seqs emp-single-end-sequences.qza --m-barcodes-file "$METADATA" \
        --m-barcodes-column "$BARCODE_COLUMN" --o-per-sample-sequences demux.qza --o-error-correction-details demux-details.qza
else
  [[ -f "$MANIFEST" ]] || { echo "ERROR: MODE=manifest but $MANIFEST not found"; exit 1; }
  qiime tools import --type 'SampleData[SequencesWithQuality]' --input-path "$MANIFEST" \
        --input-format SingleEndFastqManifestPhred33V2 --output-path demux.qza
fi
# ---- 4. demux QC ----
qiime demux summarize --i-data demux.qza --o-visualization demux.qzv; view demux.qzv

# ---- 5-6. denoise ----
log "5. Denoise with $DENOISER"
if [[ "$DENOISER" == "deblur" ]]; then
  qiime deblur denoise-16S --i-demultiplexed-seqs demux.qza --p-trim-length "$TRIM_LENGTH" --p-sample-stats \
        --o-representative-sequences rep-seqs.qza --o-table table.qza --o-stats denoise-stats.qza
  qiime deblur visualize-stats --i-deblur-stats denoise-stats.qza --o-visualization denoise-stats.qzv
else
  qiime dada2 denoise-single --i-demultiplexed-seqs demux.qza --p-trunc-len "$TRIM_LENGTH" --p-n-threads "$THREADS" \
        --o-representative-sequences rep-seqs.qza --o-table table.qza --o-denoising-stats denoise-stats.qza
  qiime metadata tabulate --m-input-file denoise-stats.qza --o-visualization denoise-stats.qzv
fi
view denoise-stats.qzv

# ---- 7-8. summaries (new QIIME: feature-table summarize writes --o-summary, not --o-visualization) ----
qiime feature-table summarize --i-table table.qza --m-metadata-file "$METADATA" \
      --o-feature-frequencies feature-frequencies.qza --o-sample-frequencies sample-frequencies.qza --o-summary table.qzv
view table.qzv
echo ">> Use table.qzv 'Interactive Sample Detail' to pick SAMPLING_DEPTH (keep most samples)."
qiime feature-table tabulate-seqs --i-data rep-seqs.qza --o-visualization rep-seqs.qzv

# ---- 9. tree ----
log "9. Phylogeny"
qiime phylogeny align-to-tree-mafft-fasttree --i-sequences rep-seqs.qza --o-alignment aligned-rep-seqs.qza \
      --o-masked-alignment masked-aligned-rep-seqs.qza --o-tree unrooted-tree.qza --o-rooted-tree rooted-tree.qza \
      --p-n-threads "$THREADS"

# ---- 10. core metrics ----
log "10. Core diversity metrics (depth $SAMPLING_DEPTH)"
[[ -f "$CM/bray_curtis_emperor.qzv" ]] || rm -rf "$CM"      # remove only an unfinished core-metrics folder
qiime diversity core-metrics-phylogenetic --i-phylogeny rooted-tree.qza --i-table table.qza \
      --p-sampling-depth "$SAMPLING_DEPTH" --m-metadata-file "$METADATA" --output-dir "$CM" --p-n-jobs-or-threads "$THREADS"

# ---- 11. alpha significance ----
log "11. Alpha diversity significance"
for m in faith_pd shannon observed_features evenness; do
  qiime diversity alpha-group-significance --i-alpha-diversity "$CM/${m}_vector.qza" \
        --m-metadata-file "$METADATA" --o-visualization "$CM/${m//_/-}-group-significance.qzv"
  view "$CM/${m//_/-}-group-significance.qzv"
done

# ---- 12. beta significance (PERMANOVA, pairwise) ----
log "12. Beta diversity significance"
for col in "$GROUP_COLUMN" "${OTHER_COLUMNS[@]}"; do
  for d in unweighted_unifrac weighted_unifrac bray_curtis jaccard; do
    # lab ran all 4 metrics for the main column and only unweighted UniFrac for the others
    if [[ "$col" != "$GROUP_COLUMN" && "$d" != "unweighted_unifrac" ]]; then continue; fi
    tag=$([[ "$col" == "$GROUP_COLUMN" ]] && echo "$col" || echo "${col}-significance")
    qiime diversity beta-group-significance --i-distance-matrix "$CM/${d}_distance_matrix.qza" \
          --m-metadata-file "$METADATA" --m-metadata-column "$col" --p-method permanova --p-pairwise \
          --o-visualization "$CM/${d//_/-}-${tag}.qzv"
  done
done

# ---- 13. Emperor ----
if [[ -n "$EMPEROR_AXIS" ]]; then
  log "13. Emperor"
  for d in unweighted_unifrac bray_curtis; do
    qiime emperor plot --i-pcoa "$CM/${d}_pcoa_results.qza" --m-metadata-file "$METADATA" \
          --p-custom-axes "$EMPEROR_AXIS" --o-visualization "$CM/${d//_/-}-emperor-${EMPEROR_AXIS}.qzv"
  done
fi

# ---- 14. alpha rarefaction ----
log "14. Alpha rarefaction"
qiime diversity alpha-rarefaction --i-table table.qza --i-phylogeny rooted-tree.qza --m-metadata-file "$METADATA" \
      --p-max-depth "$MAX_DEPTH" --p-metrics observed_features --p-metrics shannon --p-metrics faith_pd \
      --o-visualization alpha-rarefaction.qzv

# ---- 15-16. taxonomy + barplot ----
HAVE_TAX=no
if [[ -n "$CLASSIFIER" && -f "$CLASSIFIER" ]]; then
  HAVE_TAX=yes; log "15-16. Taxonomy"
  qiime feature-classifier classify-sklearn --i-classifier "$CLASSIFIER" --i-reads rep-seqs.qza --o-classification taxonomy.qza --p-n-jobs "$THREADS"
  qiime metadata tabulate --m-input-file taxonomy.qza --o-visualization taxonomy.qzv
  qiime taxa barplot --i-table table.qza --i-taxonomy taxonomy.qza --m-metadata-file "$METADATA" --o-visualization taxa-bar-plots.qzv
else
  echo "!! CLASSIFIER not found ('$CLASSIFIER') -> taxonomy and genus-level ANCOM-BC skipped."
  echo "   classifier files near here (set CLASSIFIER to one of them to enable taxonomy):"
  find . .. -maxdepth 3 -name '*classifier*.qza' 2>/dev/null | head -5 | sed 's/^/     /' || true
fi

# ---- 17. subset ----
if [[ -n "$FILTER_WHERE" ]]; then
  log "17. Filter samples: $FILTER_WHERE"
  qiime feature-table filter-samples --i-table table.qza --m-metadata-file "$METADATA" --p-where "$FILTER_WHERE" --o-filtered-table sub-table.qza
else
  [[ -s sub-table.qza ]] || cp table.qza sub-table.qza
fi
qiime feature-table summarize --i-table sub-table.qza --m-metadata-file "$METADATA" \
      --o-feature-frequencies sub-feature-frequencies.qza --o-sample-frequencies sub-sample-frequencies.qza --o-summary sub-table.qzv

# ---- 18. ANCOM-BC feature level (da-barplot has no threshold option in this QIIME version; taxonomy is optional) ----
log "18. ANCOM-BC (ASV level)"
qiime composition ancombc --i-table sub-table.qza --m-metadata-file "$METADATA" --p-formula "$ANCOM_FORMULA" --o-differentials ancombc.qza
if [[ "$HAVE_TAX" == "yes" ]]; then
  qiime composition da-barplot --i-data ancombc.qza --i-taxonomy taxonomy.qza --o-visualization da-barplot.qzv
else
  qiime composition da-barplot --i-data ancombc.qza --o-visualization da-barplot.qzv
fi
qiime tools export --input-path ancombc.qza --output-path ancombc-export

# ---- 19-21. genus level ----
if [[ "$HAVE_TAX" == "yes" ]]; then
  log "19-21. Collapse to level $TAXA_LEVEL + ANCOM-BC"
  qiime taxa collapse --i-table sub-table.qza --i-taxonomy taxonomy.qza --p-level "$TAXA_LEVEL" --o-collapsed-table sub-table-l${TAXA_LEVEL}.qza
  qiime composition ancombc --i-table sub-table-l${TAXA_LEVEL}.qza --m-metadata-file "$METADATA" --p-formula "$ANCOM_FORMULA" --o-differentials l${TAXA_LEVEL}-ancombc.qza
  qiime composition da-barplot --i-data l${TAXA_LEVEL}-ancombc.qza --o-visualization l${TAXA_LEVEL}-da-barplot.qzv
  qiime tools export --input-path l${TAXA_LEVEL}-ancombc.qza --output-path l${TAXA_LEVEL}-ancombc-export
fi

# ---- 22. significant taxa table (all comparisons found in the export) ----
log "22. Significant taxa table"
export TAXA_LEVEL HAVE_TAX Q_CUT
"$PY" - <<'PY'
import os, glob, pandas as pd
lvl = os.environ["TAXA_LEVEL"]; qcut = float(os.environ["Q_CUT"])
dirs = {"ASV": "ancombc-export"}
if os.environ["HAVE_TAX"] == "yes": dirs[f"L{lvl}"] = f"l{lvl}-ancombc-export"
def find(d, name):
    hits = glob.glob(os.path.join(d, "**", name), recursive=True)
    return hits[0] if hits else None
out = []
for lab, d in dirs.items():
    f_lfc, f_q = find(d, "lfc_slice.csv"), find(d, "q_val_slice.csv")
    if not f_lfc or not f_q:
        print(f"[{lab}] lfc/q-value tables not found in {d}; files there:", glob.glob(os.path.join(d, "**", "*"), recursive=True)); continue
    lfc = pd.read_csv(f_lfc); q = pd.read_csv(f_q)
    idc = lfc.columns[0]
    q = q.set_index(q.columns[0]).reindex(lfc[idc]).reset_index(drop=True)
    for c in [c for c in lfc.columns[1:] if "intercept" not in c.lower() and c in q.columns]:
        r = pd.DataFrame({"Level": lab, "Comparison": c, "Taxon": lfc[idc], "Log2FC": lfc[c], "q_value": q[c].values})
        r = r[r["q_value"] < qcut].copy()
        r["Direction"] = r["Log2FC"].apply(lambda x: "Higher vs reference" if x > 0 else "Lower vs reference")
        out.append(r.sort_values("q_value"))
res = pd.concat(out) if out else pd.DataFrame(columns=["Level", "Comparison", "Taxon", "Log2FC", "q_value", "Direction"])
res.to_csv("significant_taxa_ancombc.csv", index=False)
print(f"Significant taxa (q < {qcut}): {len(res)}"); print(res.to_string(index=False))
PY

# ---- 23-28. exports ----
log "23-28. Exports"
for m in faith_pd shannon observed_features evenness; do qiime tools export --input-path "$CM/${m}_vector.qza" --output-path "exported-${m//_/-}"; done
for d in unweighted_unifrac weighted_unifrac bray_curtis jaccard; do qiime tools export --input-path "$CM/${d}_distance_matrix.qza" --output-path "exported-${d//_/-}"; done
qiime tools export --input-path "$CM/rarefied_table.qza" --output-path exported-rarefied-table
qiime tools export --input-path rep-seqs.qza --output-path exported-rep-seqs
qiime tools export --input-path table.qza --output-path exported-table
if [[ "$HAVE_TAX" == "yes" ]]; then qiime tools export --input-path taxonomy.qza --output-path exported-taxonomy; fi

# ---- 30-38. report folder ----
log "Report folder"
mkdir -p Report_Results/{Visualizations,Artifacts,Tables,Figures,Exports/ASV,Exports/L${TAXA_LEVEL}}
shopt -s nullglob
cp *.qzv "$CM"/*.qzv Report_Results/Visualizations/
for f in table.qza rep-seqs.qza rooted-tree.qza sub-table*.qza ancombc.qza l*-ancombc.qza taxonomy.qza; do
  [[ -f "$f" ]] && cp "$f" Report_Results/Artifacts/
done
cp significant_taxa_ancombc.csv Report_Results/Tables/
for f in ancombc-export/*.csv; do cp "$f" Report_Results/Exports/ASV/; done
for f in l*-ancombc-export/*.csv; do cp "$f" "Report_Results/Exports/L${TAXA_LEVEL}/"; done
if [[ -f exported-taxonomy/taxonomy.tsv ]]; then cp exported-taxonomy/taxonomy.tsv Report_Results/Tables/taxonomy_assignments.tsv; fi
shopt -u nullglob

export METADATA GROUP_COLUMN OTHER_COLUMNS_STR="${OTHER_COLUMNS[*]}"
"$PY" - <<'PY'
import os, glob, pandas as pd
from pathlib import Path
md = pd.read_csv(os.environ["METADATA"], sep="\t", dtype=str)
md = md[~md.iloc[:, 0].astype(str).str.startswith("#")]          # drop the '#q2:types' row
idcol = md.columns[0]
keep = [idcol, os.environ["GROUP_COLUMN"]] + [c for c in os.environ["OTHER_COLUMNS_STR"].split() if c in md.columns]
res = md[keep].copy().rename(columns={idcol: "SampleID"})
for d in ["exported-faith-pd", "exported-shannon", "exported-observed-features", "exported-evenness"]:
    f = glob.glob(f"{d}/*.tsv")
    if not f: continue
    t = pd.read_csv(f[0], sep="\t"); t.columns = ["SampleID"] + list(t.columns[1:])
    t["SampleID"] = t["SampleID"].astype(str)
    res = res.merge(t, on="SampleID", how="left")
res.to_csv("Report_Results/Tables/alpha_diversity_summary.csv", index=False); print(res.to_string(index=False))
out = Path("Report_Results/Tables/beta_diversity_distance_matrices"); out.mkdir(parents=True, exist_ok=True)
for name, d in {"Unweighted_Unifrac": "exported-unweighted-unifrac", "Weighted_Unifrac": "exported-weighted-unifrac",
                "Bray_Curtis": "exported-bray-curtis", "Jaccard": "exported-jaccard"}.items():
    df = pd.read_csv(f"{d}/distance-matrix.tsv", sep="\t", index_col=0)
    df.to_csv(out / f"{name}.tsv", sep="\t"); print(name, df.shape)
md[keep].to_csv("Report_Results/Tables/beta_diversity_sample_metadata.csv", index=False)
PY
echo; echo "FINAL FILES:"; find Report_Results -type f | sort
echo; echo "ALL DONE."
