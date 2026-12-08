# proteome-genetic-prioritization

Code for prioritizing proteins detected in a conditioned-medium (CM) proteome using human genetics, then following up the
prioritized genes in public skin and diabetic-foot-ulcer transcriptomes and in the STRING interaction network. Note: Code was generated with the assistance of Claude Code (Opus 5.5, Anthropic). 

The analyses, in order:

1. **Transcriptome-wide Mendelian randomization (TWMR)** of every CM gene's expression on type 2 diabetes (T2D) risk, with
   Steiger directionality, colocalization, an independent re-estimation with the MendelianRandomization package, a
   sensitivity analysis, and instrument strength (per-instrument F and conditional F) for the significant genes. `twmr/`
2. **Transcriptomics follow-up** of HSD17B12 and ARG1 in diabetic foot skin and ulcers (GSE165816 single-cell, GSE134431 bulk). `transcriptomics/`
3. **STRING network analysis** of the whole CM proteome and of the interaction partners of HSD17B12 and ARG1. `string/`

## Repository layout

```
twmr/                    TWMR pipeline (see twmr/README.md for steps, inputs, software and checks)
  run_all.sh             runs steps 1-8 in order
  twmr_v3.py             SNP filters; per-gene models (instruments, neighboring genes, LD)
  MR_v5.R                TWMR estimate, SE, calibrated heterogeneity test with outlier removal
  make_results.py        Bonferroni threshold, gene lists, final gene table
  steiger_v3.R           Steiger directionality
  coloc_v3.sh            colocalization (coloc.abf)
  check_gene_mr.R        re-estimation with the MendelianRandomization package
  instrument_strength.R  per-instrument F and LD-aware conditional F (Sanderson et al. 2021)
  inputs/                build the CM gene list and the T2D outcome file from the raw inputs
  sensitivity/           model-building choices varied one at a time
transcriptomics/
  GSE165816/             foot-skin scRNA-seq (Theocharidis et al., Nat Commun 2022)
  GSE134431/             diabetic foot ulcer bulk RNA-seq (Sawaya et al., Nat Commun 2020)
  figures/               supplementary figure for HSD17B12
string/                  STRING v12.5 network and partner analyses, figure scripts
results/                 small supplementary tables (below)
```

## Analyses

### TWMR (`twmr/`)

TWMR (Porcu et al. 2019, Nat Commun 10:3300) of gene expression (eQTLGen cis-eQTLs) on T2D (Suzuki et al. 2024, European
meta-analysis), with 1000 Genomes European samples as the LD reference. `twmr/README.md` describes each step, where the
implementation differs from the published method, and the checks done on the code.

**Instrument strength** (`twmr/instrument_strength.R`). For each significant gene, using its final instrument set (after
outlier removal):
- per-instrument F = z², with z recovered from the standardized effect and the SNP's sample size;
- conditional F of the focal gene given the other genes in its model (Sanderson et al. 2021, Stat Med), as in
  `MVMR::strength_mvmr` but with the LD between instruments taken into account. For single-gene models the mean
  per-instrument F is reported.

With the LD matrix set to the identity, the implementation reproduces `strength_mvmr` (MVMR v0.4.9) to machine precision.

### Transcriptomics (`transcriptomics/`)

| Script | What it does |
|---|---|
| `GSE165816/GSE165816_sample_table.R` | Sample table (tissue, group, donor) from the GEO series matrix and the paper's clinical table |
| `GSE165816/GSE165816_footskin_pseudobulk_HSD17B12_ARG1.R` | Per-donor pseudobulk of all 33 foot-skin samples; HSD17B12 and ARG1 across healthy, diabetic, DFU healer, DFU non-healer |
| `GSE165816/GSE165816_footskin_celltypes_step1_cluster.R` | Clustering of all foot-skin cells (Seurat 5 + Harmony) and marker tables for labeling |
| `GSE165816/GSE165816_footskin_celltypes_step2_HSD17B12.R` | Cell-type proportions and within-cell-type HSD17B12; decomposition into expression and composition |
| `GSE165816/GSE165816_footskin_chemistry.R` | 10x chemistry (V2 or V3) of each sample, from cell-barcode whitelists |
| `GSE165816/GSE165816_footskin_celltypes_step2b_chemistry_adjusted.R` | Step 2 adjusted for 10x chemistry |
| `GSE165816/GSE165816_footskin_HSD17B12_specificity_chemistry.R` | HSD17B12 change against expression-matched genes; chemistry-adjusted comparison |
| `GSE165816/arg1_capture_check.R` | Whether low ARG1 reflects few differentiated keratinocytes being captured |
| `GSE165816/GSE165816_footskin_cluster_labels_PROPOSED.csv` | Hand-reviewed cluster labels (input to step 2; step 2 writes `..._FINAL.csv`) |
| `GSE134431/GSE134431_HSD17B12_ARG1.R` | HSD17B12 and ARG1 in diabetic foot skin, healing and non-healing ulcers |
| `GSE134431/GSE134431_ulcer_timepoints.R` | Ulcer samples by donor, biopsy week and healing group |
| `figures/supp_fig_HSD17B12.R` | Supplementary figure: HSD17B12 in foot skin, chemistry-adjusted |

The GEO count matrices are keyed by gene symbol only, so genes are matched by symbol and checked against their Ensembl ID
(ARG1 = ENSG00000118520, HSD17B12 = ENSG00000149084); see the script headers.

The scripts are run from one folder that holds the scripts, the downloaded data (`GSE165816_data/`, `GSE134431_data/`)
and each other's outputs (for example `supp_fig_HSD17B12.R` reads tables written by the GSE165816 scripts). Order for
GSE165816: sample table, pseudobulk, step 1, step 2, chemistry, step 2b, specificity, ARG1 capture check.

### STRING (`string/`)

| Script | What it does |
|---|---|
| `string_partners_HSD17B12_ARG1.py` | Top 20 STRING partners of HSD17B12 and ARG1 with per-channel evidence, from the STRING API; PubMed co-mention check for text-mining partners. `string_run_info.json` records the STRING version and settings used |
| `cm_network.R` | STRING v12.5 network of the whole CM proteome (combined score >= 0.7), Leiden modules named by Reactome enrichment, and the positions of HSD17B12, ARG1 and SLC12A2 |
| `cm_network_AB_final.R` | Print-size two-panel network figure (runs `cm_network.R` with outputs redirected) |
| `supp_fig3_string_partners_v3.R` | Supplementary figure: STRING partners of ARG1 and HSD17B12 |

The R scripts use the STRING v12.5 human flat files (`9606.protein.info`, `.aliases`, `.links`, `.enrichment.terms`) from
https://stringdb-downloads.org, placed in `string_v12.5_files/`. Set `here` at the top of each R script to the folder that
holds the scripts and that subfolder, and in `cm_network.R` set `sym_file` to the CM gene list. These are placeholders
(`/path/to/...`) in this repository.

## Results (`results/`)

| File | Content |
|---|---|
| `supp_instrument_strength.csv` | Instrument strength for the 22 significant genes: number of instruments, genes in the model, mean / median / minimum per-instrument F, number with F < 10, conditional F |
| `cm_network_stats.csv` | Symbol-to-STRING mapping, link filtering and network statistics for the CM proteome network |
| `string_partners_top20.tsv` | Top 20 STRING v12.5 partners of HSD17B12 and ARG1, with scores per evidence channel |

## Data not included

Raw and downloaded data are not in this repository (see `.gitignore`):

- eQTLGen cis-eQTL summary statistics and allele frequencies (https://www.eqtlgen.org)
- T2D GWAS, Suzuki et al. 2024, European meta-analysis
- 1000 Genomes Phase 3 European reference panel (PLINK format)
- GEO series GSE165816 and GSE134431 (https://www.ncbi.nlm.nih.gov/geo/), and the clinical table in Supplementary Dataset 4 of Theocharidis et al. 2022
- STRING v12.5 flat files (https://stringdb-downloads.org)
- The CM proteomics results and the CM gene lists derived from them (unpublished)

## Software

R 4.4 with data.table, ggplot2, ragg, patchwork, ggrepel, igraph, Matrix, readxl, Seurat 5, SeuratObject, harmony, coloc,
MendelianRandomization (and MVMR for the optional instrument-strength cross-check); Python 3.9+ (standard library only);
PLINK 1.9 and GCTA 1.95 for the TWMR pipeline. Versions for the TWMR pipeline are listed in `twmr/README.md`.
