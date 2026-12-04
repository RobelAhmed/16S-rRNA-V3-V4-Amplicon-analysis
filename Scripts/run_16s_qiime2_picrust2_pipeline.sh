#!/usr/bin/env bash
set -euo pipefail

# =============================================================================
# 16S rRNA (V3-V4) Amplicon Analysis Pipeline: QIIME 2 + DADA2 + SILVA 138 + PICRUSt2
# Samples: A1, A2, A3, A4
# =============================================================================

WORKDIR="/home/kallyan/Downloads/robel/robel_new_sample"
CLASSIFIER="/home/kallyan/Downloads/robel/silva-138-99-nb-classifier.qza"
THREADS=4

export PATH="/home/kallyan/miniconda3/envs/qiime2/bin:$PATH"
cd "$WORKDIR"

echo "=== [1/6] Importing Paired-End FASTQ Files ==="
qiime tools import \
  --type 'SampleData[PairedEndSequencesWithQuality]' \
  --input-path manifest.tsv \
  --output-path paired-end-demux.qza \
  --input-format PairedEndFastqManifestPhred33V2

qiime demux summarize \
  --i-data paired-end-demux.qza \
  --o-visualization demux-summary.qzv

echo "=== [2/6] Trimming 341F/806R Primers & 5' Spacers with Cutadapt ==="
qiime cutadapt trim-paired \
  --i-demultiplexed-sequences paired-end-demux.qza \
  --p-front-f CCTACGGGNGGCWGCAG \
  --p-front-r GGACTACHVGGGTWTCTAAT \
  --p-discard-untrimmed \
  --p-minimum-length 150 \
  --p-cores "$THREADS" \
  --o-trimmed-sequences trimmed-demux.qza

qiime demux summarize \
  --i-data trimmed-demux.qza \
  --o-visualization trimmed-demux-summary.qzv

echo "=== [3/6] DADA2 Paired-End Denoising & Chimera Removal ==="
qiime dada2 denoise-paired \
  --i-demultiplexed-seqs trimmed-demux.qza \
  --p-trunc-len-f 0 \
  --p-trunc-len-r 0 \
  --p-trim-left-f 0 \
  --p-trim-left-r 0 \
  --p-max-ee-f 2.0 \
  --p-max-ee-r 2.0 \
  --p-min-overlap 12 \
  --p-n-threads "$THREADS" \
  --o-table asv-table.qza \
  --o-representative-sequences rep-seqs.qza \
  --o-denoising-stats denoising-stats.qza

qiime feature-table summarize \
  --i-table asv-table.qza \
  --m-sample-metadata-file metadata.tsv \
  --o-visualization asv-table-summary.qzv

qiime feature-table tabulate-seqs \
  --i-data rep-seqs.qza \
  --o-visualization rep-seqs-summary.qzv

qiime metadata tabulate \
  --m-input-file denoising-stats.qza \
  --o-visualization denoising-stats.qzv

echo "=== [4/6] Taxonomic Classification (SILVA 138.1 Naive Bayes) ==="
qiime feature-classifier classify-sklearn \
  --i-classifier "$CLASSIFIER" \
  --i-reads rep-seqs.qza \
  --p-n-jobs "$THREADS" \
  --o-classification taxonomy.qza

qiime metadata tabulate \
  --m-input-file taxonomy.qza \
  --o-visualization taxonomy.qzv

qiime taxa barplot \
  --i-table asv-table.qza \
  --i-taxonomy taxonomy.qza \
  --m-metadata-file metadata.tsv \
  --o-visualization taxa-bar-plots.qzv

echo "=== [5/6] Exporting ASV Table, Taxonomy, Representative Sequences & BIOM ==="
rm -rf exported-asv-table exported-taxonomy exported-rep-seqs exported-denoising-stats
qiime tools export --input-path asv-table.qza --output-path exported-asv-table
biom convert -i exported-asv-table/feature-table.biom -o asv-table.tsv --to-tsv
qiime tools export --input-path taxonomy.qza --output-path exported-taxonomy
qiime tools export --input-path rep-seqs.qza --output-path exported-rep-seqs
qiime tools export --input-path denoising-stats.qza --output-path exported-denoising-stats

sed '1s/Feature ID\tTaxon\tConfidence/#OTUID\ttaxonomy\tconfidence/' exported-taxonomy/taxonomy.tsv > /tmp/formatted_tax_A.tsv
biom add-metadata \
  -i exported-asv-table/feature-table.biom \
  -o asv-table-with-taxonomy.biom \
  --observation-metadata-fp /tmp/formatted_tax_A.tsv \
  --sc-separated taxonomy
rm -f /tmp/formatted_tax_A.tsv

echo "=== [6/6] PICRUSt2 Functional Prediction ==="
rm -rf picrust2_out
picrust2_pipeline.py \
  -s exported-rep-seqs/dna-sequences.fasta \
  -i exported-asv-table/feature-table.biom \
  -o picrust2_out \
  --threads "$THREADS" \
  --no_gap_fill \
  --verbose

echo "=== Formatting Tables & Generating Figures ==="
/home/kallyan/miniconda3/bin/python3 export_and_format.py
/home/kallyan/miniconda3/bin/python3 scripts/generate_summary_tables.py
/home/kallyan/miniconda3/bin/python3 scripts/plot_taxonomy_and_picrust2_figures.py

echo "=== PIPELINE COMPLETE ==="
