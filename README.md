# Potato-2x4x-3D-Epigenome-ABC

Analysis and figure-generation code for **"Multi-modal 3D epigenomic and enhancer–promoter mapping reveals scale-dependent cis-regulatory divergence and conserved core enhancers between diploid A056 and autotetraploid Russet Burbank potato"** (Wang et al.).

This repository contains the custom server preprocessing, multi-omics statistical modeling, orthogonal benchmarking and publication-figure scripts underlying **Figures 1–5**, **Supplementary Figures S1–S5** and **Supplementary Tables S1–S10**, organized into modular directories by figure. Early exploratory preview scripts are omitted; each folder holds the reproducible calculation chain and final dual-track vector plotting script for that figure.

## Overview of the Multi-Omics Atlas

We profiled *in vitro* stem segments (0 d) of diploid potato line **A056** (2*n* = 2*x* = 24) and autotetraploid cultivar **Russet Burbank** (**RB**, 2*n* = 4*x* = 48) across **30 sequencing libraries** (28 target libraries paired with 2 matched rabbit IgG negative control CUT&Tag libraries, 100% authenticated across 9,209 diagnostic biallelic SNPs):

- ***In situ* Hi-C** (*n* = 3 biological replicates per genotype; 10-, 20-, 40- and 100-kb ICE-balanced matrices plus `eq33M` equal-depth benchmarks)
- **Strand-specific RNA-seq** (*n* = 3 per genotype; baseline `mm2` and relaxed-mismatch `mm10` STAR alignments)
- **ATAC-seq** (*n* = 2 per genotype; organellar NUMT/NUPT-masked chromatin accessibility)
- **CUT&Tag** for **H3K4me3**, **H3K27ac** and **H3K27me3** (*n* = 2 per mark per genotype) paired with **rabbit IgG** negative controls (*n* = 1 per genotype)

## Repository Structure

Scripts marked `†` run on a Linux server (alignment, relaxed-mismatch sensitivity and BAM-level SNP fingerprinting); all other scripts run in R (`>= 4.3.2`).

| Folder | Scope | Core Scripts |
| :--- | :--- | :--- |
| `00_server_preprocessing` | Server alignment & 30-library QC `†` | `01_run_RNAseq_STAR_TPM_bigwig.sh` `†` (fastp, STAR baseline alignment, TPM & CPM bigWig), `02_rerun_RNAseq_STAR_mm10_benchmark.sh` `†` (relaxed 10-mismatch STAR sensitivity), `03_extract_IgG_QC_and_30lib_SNP_identity.sh` `†` (paired IgG metrics & 9,209-SNP genotype authentication across 30 BAMs) |
| `01_Fig1_atlas_and_QC` | **Fig. 1 & Fig. S1** — 30-library atlas, QC funnel & stratified TSS profiles | `01_chipseeker_peak_annotation.R`, `02_calc_fig1_qc_and_tracks.R`, `03_calc_cross_figure_modules.R`, `04a_prep_mm10_and_30lib_QC.R`, `04b_integrate_mm10_IgG_and_tables_S1_S10.R`, `05_calc_figS1g_tss_profile_zerophase_smooth.R`, `06_plot_fig1_and_S1.R` |
| `02_Fig2_chromatin_states` | **Fig. 2 & Fig. S2** — Six-state chromatin segmentation & chromosomal polarity | `01_calc_chromatin_states_and_colocalization.R`, `02a_calc_arm_pericentromere_igg_calibration.R`, `02b_calc_diff_peak_normalization_benchmarks.R`, `02c_harmonize_orthologs_and_source_tables.R`, `03_plot_fig2_and_S2.R` |
| `03_Fig3_3D_genome` | **Fig. 3 & Fig. S3** — A/B compartments, `eq33M` TADs/loops, GC-matched border motifs & *NTT* stripe pyramids | `01_calc_compartments_TADs_and_APA.R`, `02a_calc_loop_stratification.R`, `02b_calc_boundary_qc_harmonization.R`, `02c_calc_eq33M_saddle_and_compA_loops.R`, `03_calc_GC_matched_TAD_boundary_motifs.R`, `04_calc_fig3i_NTT_locus_OE_and_diff_stripe.R`, `05_plot_fig3_and_S3.R` |
| `04_Fig4_cis_coupling` | **Fig. 4 & Fig. S4** — Symmetric cis-coupling, 22-replicate *Z*-scores & bin-wise `IgG(bin)` metagenes | `01_calc_DEGs_enrichment_and_loci.R`, `02_calc_symmetric_cis_coupling_and_22rep_zscores.R`, `03_calc_binwise_IgG_genebody_metagene.R`, `04_plot_fig4_and_S4.R` |
| `05_Fig5_ABC_enhancers` | **Fig. 5 & Fig. S5** — Promoter/exon-free ABC enhancer network, `M0–M4` sensitivity & `StEnh1–StEnh15` | `01a_calc_base_abc_network.R`, `01b_calc_abc_distance_and_candidates.R`, `01c_calc_abc_partial_cor.R`, `02_calc_clean_noncoding_abc_catalog.R`, `03_calc_unique_enhancer_conservation_and_M0_M4_sensitivity.R`, `04_prioritize_intergenic_StEnh1_to_StEnh15.R`, `05_calc_GC_matched_enhancer_TF_motifs.R`, `06_plot_fig5_and_S5.R` |
| `shared` | All figures | Unified Morandi color palette (`morandi_palette_kit.R`) and multi-panel `183 × 247 mm` vector page assembly & atomic export helpers (`lean_6row_kit.R`) |
| `config` | All scripts | Centralized environment-variable path configuration (`config/paths.R`) |

## Usage

1. Configure input and output locations in `config/paths.R`, or export environment variables with the same names before running:
   - `POTATO_CODE`: path to this repository root (default: `.`).
   - `POTATO_DATA`: processed multi-omics input directory containing `01_CUTTag_560/`, `02_ATAC_560/`, `03_HiC_0d_fixed/`, `04_RNA_0d/`, `05_Reference_and_Motif/` (A6-26 reference annotation, `organelle_numt_nupt.bed` and PlantTFDB/PlantRegMap PWMs) and `06_Server_Audit_M4_M7/` (default: `./data`).
   - `POTATO_ANNO`: functional and GO/KEGG annotation table directory for the diploid potato A6-26 genome (default: `$POTATO_DATA/05_Reference_and_Motif`).
   - `POTATO_RES`: output directory for intermediate `.rds` caches, source tables (`.tsv`/`.xlsx`) and vector figures (`.pdf`/`.svg`/`.png`) (default: `./results`).
2. Run scripts from the repository root (e.g., `Rscript 01_Fig1_atlas_and_QC/01_chipseeker_peak_annotation.R`). Every R script automatically loads `config/paths.R` via `POTATO_CODE`.
3. Within each figure module (`01_Fig1_atlas_and_QC` through `05_Fig5_ABC_enhancers`), run the numbered calculation scripts (`01_...` to `05_...`) before the final plotting script (`plot_fig*_and_S*.R`). Code comments and output table headers are annotated in Chinese and English for clarity.

## Software Dependencies

- **Server preprocessing**: `fastp`, `STAR` (v2.7+), `BWA-MEM`, `Bowtie2`, `SAMtools`, `BCFTools`, `GATK4 MarkDuplicates` (v4.6.0.0), `MACS3`, `deepTools` (`bamCoverage`, `bigwigCompare`), `HiC-Pro`, `cooler`, `FitHiC2`.
- **R environment (`R >= 4.3.2`)**: `data.table`, `GenomicRanges`, `GenomicFeatures`, `txdbmaker`, `AnnotationDbi`, `ChIPseeker`, `rtracklayer`, `Biostrings`, `Rsamtools`, `rhdf5`, `DESeq2`, `clusterProfiler` (v4.10.1), `org.At.tair.db`, `TFBSTools`, `motifmatchr`, `ggplot2`, `patchwork`, `ggrepel`, `ggseqlogo`, `RColorBrewer`, `scales`, `ragg`, `svglite`, `systemfonts`, `openxlsx`.

## Data Availability

Raw sequencing reads and processed matrices (*in situ* Hi-C, strand-specific RNA-seq, ATAC-seq, and H3K4me3, H3K27ac, H3K27me3 and paired rabbit IgG CUT&Tag across all 30 SNP-authenticated libraries) are deposited in the NCBI Sequence Read Archive (SRA) and National Genomics Data Center (NGDC) Genome Sequence Archive (GSA) as detailed in the Data Availability section of the manuscript. Processed peak catalogs, 30-library QC and SNP verification tables, chromatin state assignments, Hi-C compartments/domains/loops, `mm10` and DEG tables, clean ABC enhancer predictions and `StEnh1–StEnh15` cloning coordinates are provided in **Supplementary Tables S1–S10**.

## License

Released under the [MIT License](LICENSE).
