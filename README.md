# 16S rRNA V3–V4 Amplicon Sequencing Pipeline

Reproducible QIIME 2, DADA2, SILVA 138, and PICRUSt2 workflow for paired-end 16S rRNA (V3–V4) amplicon sequencing analysis. The pipeline processes raw paired-end Illumina reads from primer trimming and ASV denoising to taxonomic classification, summary tables, functional pathway prediction (EC, KO, MetaCyc), and publication-ready figures.

```
raw paired-end FASTQ (R1, R2) + manifest.tsv + metadata.tsv
  │ 01 QIIME 2 import & demultiplexed quality summary
  │ 02 cutadapt (341F / 806R primer & 5' spacer removal)
  │ 03 DADA2 (filter, denoise, merge, consensus chimera removal) → ASV table + rep-seqs
  │ 04 SILVA 138 99% naive Bayes taxonomic classification & taxa barplots
  │ 05 Export ASV table, taxonomy, representative sequences, denoising stats & annotated BIOM
  │ 06 PICRUSt2 functional prediction (phylogenetic placement → HSP → EC, KO, MetaCyc pathways)
  │ 07 Merge ASV/taxonomy tables & generate Read Tracking, Phylum, Genus, and PICRUSt2 summaries
  └ 08 Generate 300 DPI Top 10 Phylum/Genus bar plots & PICRUSt2 heatmap/bar plots
```

## Key Settings

| Step | Setting |
| :--- | :--- |
| Primers (V3–V4) | 341F `CCTACGGGNGGCWGCAG`, 806R `GGACTACHVGGGTWTCTAAT` |
| Cutadapt | Paired-end 5' trimming (removes phased heterogeneity spacers + primers), `--p-discard-untrimmed`, `--p-minimum-length 150` |
| DADA2 | `--p-trunc-len-f 0`, `--p-trunc-len-r 0`, `--p-max-ee-f 2.0`, `--p-max-ee-r 2.0`, `--p-min-overlap 12`, consensus chimera removal |
| Taxonomy | SILVA 138.1 SSU NR99 pre-trained naive Bayes classifier (`classify-sklearn`) |
| PICRUSt2 | Full prokaryotic pipeline (`EC`, `KO`, and `MetaCyc` pathway abundances & coverages, `--no_gap_fill`) |
| Normalization & Plots | Relative abundance (%) normalization across samples; 300 DPI stacked/grouped taxonomy bar plots and row Z-score pathway heatmap |

## Software

| Tool | Version |
| :--- | :--- |
| QIIME 2 (amplicon distribution) | 2025.7 |
| Cutadapt / DADA2 / BIOM | Bundled with QIIME 2 2025.7 |
| PICRUSt2 (HMMER, EPA-NG, GAPPA, castor, MinPath) | 2.0.3-b+ |
| Python (`pandas`, `numpy`, `matplotlib`, `openpyxl`) | 3.10+ |

## Installation

Create the conda environment(s) with Miniconda/Mamba:

```bash
# 1. QIIME 2 amplicon environment
conda env create --name qiime2 \
  --file https://raw.githubusercontent.com/qiime2/distributions/refs/heads/dev/2025.7/amplicon/released/qiime2-amplicon-ubuntu-latest-conda.yml

# 2. PICRUSt2 and Python plotting/Excel libraries (can be installed in a separate env or inside qiime2)
conda create -y -n picrust2 -c conda-forge -c bioconda picrust2 pandas numpy matplotlib openpyxl
```

Update the environment paths in `pipeline/config.sh` if your conda installation is in a different location.

## How to Use

1. **Clone this repository** and place your paired-end FASTQ files in `raw_data/`.
2. **Download the SILVA 138 reference classifier** (~210 MB):
   ```bash
   bash pipeline/get_references.sh
   ```
3. **Prepare your sample files** using the provided templates:
   - Copy `manifest.example.tsv` → `manifest.tsv` and update paths to your R1/R2 FASTQ files.
   - Copy `metadata.example.tsv` → `metadata.tsv` and list your sample IDs and groups.
4. **Configure parameters** in `pipeline/config.sh` (primer sequences, DADA2 parameters, thread count, and conda paths).
5. **Run the pipeline**:
   ```bash
   bash pipeline/run_all.sh          # Run all steps (1–8)
   bash pipeline/run_all.sh 6        # Re-run from step 6 (PICRUSt2) onward
   bash pipeline/run_all.sh 7 8      # Re-run only summary tables and figures
   ```

## Output Structure

Running the pipeline organizes all deliverables into three directories:

- `01_ASV_and_Taxonomy_Results/`
  - `asv-table-with-taxonomy.xlsx` / `.tsv` / `.biom` — Annotated ASV count table with SILVA 138 ranks and DNA sequences
  - `summary_tables.xlsx` — Multi-sheet Excel summary (Read Tracking, Phylum, and Genus abundances)
  - `read_tracking_and_asv_summary.csv`, `phylum_abundance_summary.csv`, `genus_abundance_summary.csv`
  - `Figure_Top10_Phylum_Stacked_Only.png`, `Figure_Top10_Genus_Stacked_Only.png`, `Figure_Top10_Phylum_Abundance_Barplot.png`, `Figure_Top10_Genus_Abundance_Barplot.png`
- `02_PICRUSt2_Functional_Results/`
  - `picrust2_functional_predictions.xlsx` — Multi-sheet Excel workbook (MetaCyc Pathway Abundance & Coverage, KEGG Orthology `KO`, Enzyme Commission `EC`) with raw and relative (%) abundances
  - `picrust2_top25_pathways_summary.csv`, `picrust2_most_variable_pathways_summary.csv`, `picrust2_top25_KO_genes_summary.csv`, `picrust2_top25_EC_enzymes_summary.csv`
  - `Figure_PICRUSt2_Pathway_Heatmap.png`, `Figure_PICRUSt2_Top_Pathways_Barplot.png`
  - `picrust2_out/` — Raw PICRUSt2 output directory
- `03_QIIME2_Artifacts_and_Visualizations/`
  - `.qza` artifacts and `.qzv` interactive visualizations (`demux-summary.qzv`, `trimmed-demux-summary.qzv`, `denoising-stats.qzv`, `asv-table-summary.qzv`, `rep-seqs-summary.qzv`, `taxonomy.qzv`, `taxa-bar-plots.qzv`)

## Data

Raw sequencing reads and large output artifacts are excluded from this repository via `.gitignore`. <!-- Add your NCBI SRA / ENA BioProject accession here, e.g. "Raw reads are deposited under NCBI BioProject PRJNAxxxxxx." -->

## References

- Bolyen E. et al. (2019). Reproducible, interactive, scalable and extensible microbiome data science using QIIME 2. *Nature Biotechnology* 37:852–857.
- Martin M. (2011). Cutadapt removes adapter sequences from high-throughput sequencing reads. *EMBnet.journal* 17:10–12.
- Callahan B.J. et al. (2016). DADA2: High-resolution sample inference from Illumina amplicon data. *Nature Methods* 13:581–583.
- Quast C. et al. (2013). The SILVA ribosomal RNA gene database project: improved data processing and web-based tools. *Nucleic Acids Research* 41:D590–D596.
- Douglas G.M. et al. (2020). PICRUSt2 for prediction of metagenome functions. *Nature Biotechnology* 38:685–688.

## License

This project is licensed under the MIT License — see [LICENSE](LICENSE) for details.
