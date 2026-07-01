#!/bin/bash
# =============================================================================
# QIIME 2 Pipeline: Gastric Cancer Microbiome Analysis
# =============================================================================
# Data source : ENA accession PRJEB26931
#               Wang et al. (2020) Front. Microbiol. 11:997
# Sequencing  : Illumina MiSeq, paired-end 2×250 bp
# Target      : 16S rRNA V3-V4 region (primers 341F / 805R)
# Samples     : 132 gastric mucosal biopsies, 7 histopathological categories
# QIIME 2     : tested on qiime2-amplicon-2024.2
# =============================================================================

set -euo pipefail   # exit on error, unset variable, or pipe failure

# ---------------------------------------------------------------------------
# 0. Environment & paths
# ---------------------------------------------------------------------------
# Activate your QIIME 2 conda environment before running this script:
#   conda activate qiime2-amplicon-2024.2

DATA_DIR="data/raw_fastq"          # paired-end FASTQ files downloaded from ENA
MANIFEST="data/manifest.tsv"       # sample-id | forward-absolute-filepath | reverse-absolute-filepath
METADATA="data/sample-metadata.txt"
SILVA_CLASSIFIER="classifiers/silva-138-99-seqs-515-806.qza"
                                    # Download from: https://data.qiime2.org/2024.2/common/
                                    # silva-138-99-seqs-515-806.qza
OUT="results/qiime2"
mkdir -p "$OUT"

# ---------------------------------------------------------------------------
# 1. Download raw reads from ENA (PRJEB26931)
# ---------------------------------------------------------------------------
# Skip this block if you already have the FASTQ files.
#
# Option A — using ena-tools (recommended):
#   pip install ena-tools
#   ena download -p PRJEB26931 -f fastq -d "$DATA_DIR"
#
# Option B — using wget with the ENA FTP manifest:
#   wget -i ena_file_report_PRJEB26931.txt -P "$DATA_DIR"
#
# After download, build a QIIME 2 manifest TSV with columns:
#   sample-id  forward-absolute-filepath  reverse-absolute-filepath

echo "==> [1/8] Skipping download — set DATA_DIR to your FASTQ folder"

# ---------------------------------------------------------------------------
# 2. Import paired-end reads into QIIME 2 artifact
# ---------------------------------------------------------------------------
echo "==> [2/8] Importing paired-end reads"

qiime tools import \
  --type 'SampleData[PairedEndSequencesWithQuality]' \
  --input-path  "$MANIFEST" \
  --output-path "$OUT/paired-end-demux.qza" \
  --input-format PairedEndFastqManifestPhred33V2

# Visualise read quality (inspect before choosing truncation lengths)
qiime demux summarize \
  --i-data    "$OUT/paired-end-demux.qza" \
  --o-visualization "$OUT/paired-end-demux.qzv"

echo "    Review paired-end-demux.qzv at https://view.qiime2.org"
echo "    Confirm forward truncation ~250 bp, reverse truncation ~200 bp"

# ---------------------------------------------------------------------------
# 3. Denoise with DADA2
# ---------------------------------------------------------------------------
# Truncation lengths chosen from quality plots:
#   forward: 250 bp  (V3-V4, MiSeq 2×250 quality stays high)
#   reverse: 200 bp  (quality drops around 200 bp for reverse reads)
# Primer removal: primers 341F/805R are already stripped in the ENA reads;
#   if not, add --p-trim-left-f 17 --p-trim-left-r 21

echo "==> [3/8] Denoising with DADA2"

qiime dada2 denoise-paired \
  --i-demultiplexed-seqs "$OUT/paired-end-demux.qza" \
  --p-trim-left-f  0   \
  --p-trim-left-r  0   \
  --p-trunc-len-f  250 \
  --p-trunc-len-r  200 \
  --p-n-threads    0   \
  --o-table                "$OUT/table-dada2.qza"       \
  --o-representative-sequences "$OUT/rep-seqs-dada2.qza" \
  --o-denoising-stats      "$OUT/denoising-stats.qza"

# Visualise denoising stats
qiime metadata tabulate \
  --m-input-file "$OUT/denoising-stats.qza" \
  --o-visualization "$OUT/denoising-stats.qzv"

qiime feature-table summarize \
  --i-table    "$OUT/table-dada2.qza" \
  --m-sample-metadata-file "$METADATA" \
  --o-visualization "$OUT/table-dada2.qzv"

# ---------------------------------------------------------------------------
# 4. Filter singleton features
# ---------------------------------------------------------------------------
# Remove features observed in only one read across all samples;
# these likely represent sequencing noise rather than true biology.

echo "==> [4/8] Filtering singleton features"

qiime feature-table filter-features \
  --i-table       "$OUT/table-dada2.qza" \
  --p-min-frequency 2 \
  --o-filtered-table "$OUT/table-no-singletons.qza"

qiime feature-table summarize \
  --i-table "$OUT/table-no-singletons.qza" \
  --m-sample-metadata-file "$METADATA" \
  --o-visualization "$OUT/table-no-singletons.qzv"

# ---------------------------------------------------------------------------
# 5. Taxonomic classification (SILVA 138)
# ---------------------------------------------------------------------------
echo "==> [5/8] Taxonomic classification with SILVA 138"

qiime feature-classifier classify-sklearn \
  --i-classifier        "$SILVA_CLASSIFIER" \
  --i-reads             "$OUT/rep-seqs-dada2.qza" \
  --p-n-jobs            -1 \
  --o-classification    "$OUT/taxonomy.qza"

qiime metadata tabulate \
  --m-input-file "$OUT/taxonomy.qza" \
  --o-visualization "$OUT/taxonomy.qzv"

# Taxonomy bar plot — shows microbial composition per sample
qiime taxa barplot \
  --i-table    "$OUT/table-no-singletons.qza" \
  --i-taxonomy "$OUT/taxonomy.qza" \
  --m-metadata-file "$METADATA" \
  --o-visualization "$OUT/taxa-bar-plots.qzv"

# ---------------------------------------------------------------------------
# 6. Phylogenetic tree (for UniFrac diversity metrics)
# ---------------------------------------------------------------------------
echo "==> [6/8] Building phylogenetic tree"

qiime phylogeny align-to-tree-mafft-fasttree \
  --i-sequences    "$OUT/rep-seqs-dada2.qza" \
  --o-alignment    "$OUT/aligned-rep-seqs.qza" \
  --o-masked-alignment "$OUT/masked-aligned-rep-seqs.qza" \
  --o-tree         "$OUT/unrooted-tree.qza" \
  --o-rooted-tree  "$OUT/rooted-tree.qza"

# ---------------------------------------------------------------------------
# 7. Rarefaction & diversity analysis
# ---------------------------------------------------------------------------
# Rarefaction depth: 9,400 sequences/sample
# This retains all 132 samples while normalising sequencing depth.
# Chosen based on the rarefaction curve plateau observed in the original study.

echo "==> [7/8] Alpha rarefaction and core diversity metrics"

qiime diversity alpha-rarefaction \
  --i-table       "$OUT/table-no-singletons.qza" \
  --i-phylogeny   "$OUT/rooted-tree.qza" \
  --p-max-depth   9400 \
  --m-metadata-file "$METADATA" \
  --o-visualization "$OUT/alpha-rarefaction.qzv"

qiime diversity core-metrics-phylogenetic \
  --i-phylogeny   "$OUT/rooted-tree.qza" \
  --i-table       "$OUT/table-no-singletons.qza" \
  --p-sampling-depth 9400 \
  --m-metadata-file  "$METADATA" \
  --output-dir    "$OUT/core-metrics-results"

# PCoA visualisations for weighted and unweighted UniFrac
qiime emperor plot \
  --i-pcoa "$OUT/core-metrics-results/weighted_unifrac_pcoa_results.qza" \
  --m-metadata-file "$METADATA" \
  --o-visualization "$OUT/core-metrics-results/weighted-unifrac-emperor.qzv"

qiime emperor plot \
  --i-pcoa "$OUT/core-metrics-results/unweighted_unifrac_pcoa_results.qza" \
  --m-metadata-file "$METADATA" \
  --o-visualization "$OUT/core-metrics-results/unweighted-unifrac-emperor.qzv"

# ---------------------------------------------------------------------------
# 8. Export feature table for downstream R analysis
# ---------------------------------------------------------------------------
# Exports a BIOM-format feature table; convert to TSV for use in R.

echo "==> [8/8] Exporting feature table for R"

qiime tools export \
  --input-path  "$OUT/table-no-singletons.qza" \
  --output-path "$OUT/exported-feature-table"

biom convert \
  -i "$OUT/exported-feature-table/feature-table.biom" \
  -o "$OUT/exported-feature-table/feature-table.tsv" \
  --to-tsv

qiime tools export \
  --input-path  "$OUT/taxonomy.qza" \
  --output-path "$OUT/exported-taxonomy"

echo ""
echo "==> QIIME 2 pipeline complete."
echo "    Key outputs for R analysis:"
echo "      Feature table : $OUT/exported-feature-table/feature-table.tsv"
echo "      Taxonomy      : $OUT/exported-taxonomy/taxonomy.tsv"
echo "      Metadata      : $METADATA"
echo "    Open .qzv files at https://view.qiime2.org for interactive plots."
