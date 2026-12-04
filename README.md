# 16S rRNA V3–V4 Amplicon Sequencing Pipeline

Reproducible QIIME 2, DADA2, SILVA 138, and PICRUSt2 workflow for paired-end 16S rRNA (V3–V4) amplicon sequencing analysis. The pipeline processes raw paired-end Illumina reads from primer trimming and ASV denoising to taxonomic classification, summary tables, functional pathway prediction (EC, KO, MetaCyc), and publication-ready figures.


## Software

| Tool | Version |
| :--- | :--- |
| QIIME 2 (amplicon distribution) | 2025.7 |
| Cutadapt / DADA2 / BIOM | Bundled with QIIME 2 2025.7 |
| PICRUSt2 (HMMER, EPA-NG, GAPPA, castor, MinPath) | 2.0.3-b+ |
| Python (`pandas`, `numpy`, `matplotlib`, `openpyxl`) | 3.10+ |



## License

This project is licensed under the MIT License — see [LICENSE](LICENSE) for details.
