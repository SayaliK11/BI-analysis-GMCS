#!/usr/bin/env bash
# =============================================================================
# 01_qiime2_pipeline.sh
# QIIME2 processing of paired-end 16S rRNA (V3-V4) amplicon data:
#   import -> primer removal -> DADA2 -> Greengenes2 closed-reference mapping
#   -> taxonomy + tree -> core diversity (depth) -> exports for R
#   (optional) SILVA 138.1 naive-Bayes classifier as an independent cross-check
#
# Usage:   conda activate qiime2-amplicon-2024.2   # or your QIIME2 environment
#          bash 01_qiime2_pipeline.sh
# Every variable below can be overridden from the environment, e.g.
#          THREADS=16 RAW_DIR=/data/fastq bash 01_qiime2_pipeline.sh
# =============================================================================
set -euo pipefail

# ---------------------------- USER SETTINGS ---------------------------------
PROJECT_DIR="${PROJECT_DIR:-$PWD}"
RAW_DIR="${RAW_DIR:-$PROJECT_DIR/raw_fastq}"       # files: <sample>_R1.fastq.gz, <sample>_R2.fastq.gz
METADATA="${METADATA:-$PROJECT_DIR/metadata.tsv}"  # QIIME2 metadata (see metadata_template.tsv)
WORK_DIR="${WORK_DIR:-$PROJECT_DIR/qiime2}"        # all QIIME2 artefacts and exports go here

# Greengenes2 2024.09 reference files (download from the Greengenes2 release page)
GG2_DIR="${GG2_DIR:-$PROJECT_DIR/reference}"
GG2_BACKBONE="${GG2_BACKBONE:-$GG2_DIR/2024.09.backbone.full-length.fna.qza}"
GG2_TAXONOMY="${GG2_TAXONOMY:-$GG2_DIR/2024.09.taxonomy.asv.nwk.qza}"
GG2_TREE="${GG2_TREE:-$GG2_DIR/2024.09.phylogeny.id.nwk.qza}"
GG2_IDENTITY="${GG2_IDENTITY:-0.97}"

# Primers (V3-V4; Klindworth et al. 2013: 341F / 805R). Illumina overhangs were
# already absent from the SRA reads; add them here only if your reads still carry them.
FWD_PRIMER="${FWD_PRIMER:-CCTACGGGNGGCWGCAG}"
REV_PRIMER="${REV_PRIMER:-GACTACHVGGGTATCTAATCC}"

# DADA2 truncation lengths: choose from the demux.qzv quality plot
TRUNC_F="${TRUNC_F:-250}"
TRUNC_R="${TRUNC_R:-200}"
THREADS="${THREADS:-8}"

# Rarefaction depth for core-metrics / rarefaction curves.
# "auto" = minimum per-sample read count after Greengenes2 mapping.
SAMPLING_DEPTH="${SAMPLING_DEPTH:-auto}"

# Optional SILVA 138.1 cross-check (downloads SILVA, trains a V3-V4 classifier; slow)
RUN_SILVA="${RUN_SILVA:-no}"
SILVA_CONFIDENCE="${SILVA_CONFIDENCE:-0.7}"
# ----------------------------------------------------------------------------

mkdir -p "$WORK_DIR" && cd "$WORK_DIR"
cp "$METADATA" metadata.tsv
qiime info > qiime_info.txt                      # record software versions
EXP=export; mkdir -p "$EXP"

echo "### 1. Manifest"
ls -1 "$RAW_DIR"/*_R1.fastq.gz | xargs -n1 basename | sed 's/_R1.fastq.gz$//' > sample_ids.txt
printf "sample-id\tforward-absolute-filepath\treverse-absolute-filepath\n" > manifest.tsv
while read -r s; do
  printf "%s\t%s/%s_R1.fastq.gz\t%s/%s_R2.fastq.gz\n" "$s" "$RAW_DIR" "$s" "$RAW_DIR" "$s"
done < sample_ids.txt >> manifest.tsv

echo "### 2. Import and raw read summary"
qiime tools import --type 'SampleData[PairedEndSequencesWithQuality]' \
  --input-path manifest.tsv --input-format PairedEndFastqManifestPhred33V2 \
  --output-path demux.qza
qiime demux summarize --i-data demux.qza --o-visualization demux.qzv
qiime tools export --input-path demux.qzv --output-path "$EXP/demux_raw"

echo "### 3. Primer removal (cutadapt); reads without primers are discarded"
qiime cutadapt trim-paired --i-demultiplexed-sequences demux.qza \
  --p-front-f "$FWD_PRIMER" --p-front-r "$REV_PRIMER" \
  --p-discard-untrimmed --p-cores "$THREADS" \
  --o-trimmed-sequences trimmed.qza --verbose > cutadapt_log.txt
qiime demux summarize --i-data trimmed.qza --o-visualization trimmed.qzv
qiime tools export --input-path trimmed.qzv --output-path "$EXP/demux_trimmed"

echo "### 4. DADA2 denoising"
qiime dada2 denoise-paired --i-demultiplexed-seqs trimmed.qza \
  --p-trunc-len-f "$TRUNC_F" --p-trunc-len-r "$TRUNC_R" \
  --p-trim-left-f 0 --p-trim-left-r 0 --p-n-threads "$THREADS" \
  --o-table feature-table.qza --o-representative-sequences rep-seqs.qza \
  --o-denoising-stats denoising-stats.qza --verbose
qiime tools export --input-path denoising-stats.qza --output-path "$EXP/dada2_stats"
qiime tools export --input-path feature-table.qza   --output-path "$EXP/dada2_table"
qiime tools export --input-path rep-seqs.qza        --output-path "$EXP/dada2_repseqs"
biom convert -i "$EXP/dada2_table/feature-table.biom" -o "$EXP/dada2_table/feature-table.tsv" --to-tsv

echo "### 5. Greengenes2 closed-reference mapping (non-v4-16s)"
qiime greengenes2 non-v4-16s \
  --i-table feature-table.qza --i-sequences rep-seqs.qza \
  --i-backbone "$GG2_BACKBONE" --p-perc-identity "$GG2_IDENTITY" --p-threads "$THREADS" \
  --o-mapped-table feature-table_gg2.qza --o-representatives rep-seqs_gg2.qza
qiime feature-table summarize --i-table feature-table_gg2.qza \
  --m-sample-metadata-file metadata.tsv --o-visualization feature-table_gg2.qzv
qiime tools export --input-path feature-table_gg2.qzv --output-path "$EXP/gg2_summary"

echo "### 5b. Audit: ASVs that did not map to the backbone"
qiime vsearch cluster-features-closed-reference \
  --i-table feature-table.qza --i-sequences rep-seqs.qza \
  --i-reference-sequences "$GG2_BACKBONE" --p-perc-identity "$GG2_IDENTITY" --p-threads "$THREADS" \
  --o-clustered-table audit_table.qza --o-clustered-sequences audit_seqs.qza \
  --o-unmatched-sequences audit_unmatched.qza
qiime tools export --input-path audit_unmatched.qza --output-path "$EXP/unmatched"
echo "Unmatched ASVs: $(grep -c '^>' "$EXP/unmatched/dna-sequences.fasta")"
(printf "feature-id\n"; grep '^>' "$EXP/unmatched/dna-sequences.fasta" | sed 's/^>//') > unmatched_ids.tsv
qiime feature-table filter-features --i-table feature-table.qza \
  --m-metadata-file unmatched_ids.tsv --o-filtered-table unmatched_table.qza
qiime tools export --input-path unmatched_table.qza --output-path "$EXP/unmatched_table"
biom convert -i "$EXP/unmatched_table/feature-table.biom" -o "$EXP/unmatched_table/feature-table.tsv" --to-tsv

echo "### 6. Taxonomy and phylogeny (Greengenes2)"
qiime greengenes2 taxonomy-from-table --i-reference-taxonomy "$GG2_TAXONOMY" \
  --i-table feature-table_gg2.qza --o-classification taxonomy_gg2.qza
mkdir -p tree
qiime phylogeny filter-tree --i-tree "$GG2_TREE" --i-table feature-table_gg2.qza \
  --o-filtered-tree tree/rooted_tree_gg2ref.qza

echo "### 7. Sampling depth"
if [[ "$SAMPLING_DEPTH" == "auto" ]]; then
  F=$(find "$EXP/gg2_summary" -name 'sample-frequency-detail.csv' | head -n1)
  SAMPLING_DEPTH=$(awk -F, '$2+0>0{print int($2)}' "$F" | sort -n | head -n1)
fi
echo "Using sampling depth = $SAMPLING_DEPTH   (set the same value in config.R, or leave depth = NULL there)"

qiime diversity core-metrics-phylogenetic \
  --i-table feature-table_gg2.qza --i-phylogeny tree/rooted_tree_gg2ref.qza \
  --p-sampling-depth "$SAMPLING_DEPTH" --m-metadata-file metadata.tsv \
  --p-n-jobs-or-threads "$THREADS" --output-dir core
qiime diversity alpha-rarefaction --i-table feature-table_gg2.qza \
  --i-phylogeny tree/rooted_tree_gg2ref.qza --p-max-depth "$SAMPLING_DEPTH" \
  --p-steps 20 --p-iterations 10 --m-metadata-file metadata.tsv \
  --o-visualization alpha-rarefaction.qzv
qiime tools export --input-path core/weighted_unifrac_distance_matrix.qza --output-path "$EXP/weighted_unifrac"

echo "### 8. Exports for R"
qiime tools export --input-path feature-table_gg2.qza --output-path "$EXP/feature-table_gg2"
biom convert -i "$EXP/feature-table_gg2/feature-table.biom" -o "$EXP/feature-table_gg2/feature-table.tsv" --to-tsv
qiime tools export --input-path taxonomy_gg2.qza --output-path "$EXP/taxonomy_gg2"
qiime tools export --input-path tree/rooted_tree_gg2ref.qza --output-path "$EXP/tree_gg2ref"

echo "### 8b. Sanity check: feature IDs agree between table, taxonomy and tree"
export LC_ALL=C
awk 'NR>2{print $1}'        "$EXP/feature-table_gg2/feature-table.tsv" | tr -d '\r' | sort -u > ids_table.txt
awk -F'\t' 'NR>1{print $1}' "$EXP/taxonomy_gg2/taxonomy.tsv"           | tr -d '\r' | sort -u > ids_taxonomy.txt
Rscript -e 'library(ape); t<-read.tree("export/tree_gg2ref/tree.nwk"); writeLines(t$tip.label)' | sort -u > ids_tree.txt
echo "table not in taxonomy: $(comm -23 ids_table.txt ids_taxonomy.txt | wc -l)"
echo "table not in tree:     $(comm -23 ids_table.txt ids_tree.txt | wc -l)"

if [[ "$RUN_SILVA" == "yes" ]]; then
  echo "### 9. OPTIONAL: SILVA 138.1 classifier (cross-check on all DADA2 ASVs)"
  qiime rescript get-silva-data --p-version '138.1' --p-target 'SSURef_NR99' \
    --p-include-species-labels --o-silva-sequences silva-rna.qza --o-silva-taxonomy silva-tax.qza
  qiime rescript reverse-transcribe --i-rna-sequences silva-rna.qza --o-dna-sequences silva-dna.qza
  qiime rescript cull-seqs --i-sequences silva-dna.qza --o-clean-sequences silva-clean.qza
  qiime rescript filter-seqs-length-by-taxon --i-sequences silva-clean.qza --i-taxonomy silva-tax.qza \
    --p-labels Archaea Bacteria Eukaryota --p-min-lens 900 1200 1400 \
    --o-filtered-seqs silva-filt.qza --o-discarded-seqs silva-disc.qza
  qiime rescript dereplicate --i-sequences silva-filt.qza --i-taxa silva-tax.qza --p-mode uniq \
    --o-dereplicated-sequences silva-derep.qza --o-dereplicated-taxa silva-derep-tax.qza
  qiime feature-classifier extract-reads --i-sequences silva-derep.qza \
    --p-f-primer "$FWD_PRIMER" --p-r-primer "$REV_PRIMER" --p-n-jobs "$THREADS" \
    --p-read-orientation forward --o-reads silva-v3v4.qza
  qiime rescript dereplicate --i-sequences silva-v3v4.qza --i-taxa silva-derep-tax.qza --p-mode uniq \
    --o-dereplicated-sequences silva-v3v4-derep.qza --o-dereplicated-taxa silva-v3v4-tax.qza
  qiime feature-classifier fit-classifier-naive-bayes \
    --i-reference-reads silva-v3v4-derep.qza --i-reference-taxonomy silva-v3v4-tax.qza \
    --o-classifier silva-v3v4-classifier.qza
  qiime feature-classifier classify-sklearn --i-classifier silva-v3v4-classifier.qza \
    --i-reads rep-seqs.qza --p-confidence "$SILVA_CONFIDENCE" --o-classification taxonomy_silva.qza
  qiime tools export --input-path taxonomy_silva.qza --output-path "$EXP/taxonomy_silva"
fi

echo "Done. Next: Rscript 02_postqiime_analysis.R config.R"
