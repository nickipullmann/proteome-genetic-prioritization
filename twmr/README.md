# TWMR of CM genes on type 2 diabetes: final analysis code

Final version, 2026-12-02. This folder holds only the code that produced the reported results.
Earlier versions and troubleshooting scripts are not here.

## What it does

For each gene whose protein was detected in the conditioned medium (CM), it estimates the causal effect of
gene expression on type 2 diabetes (T2D) risk by transcriptome-wide Mendelian randomization
(TWMR; Porcu et al. 2019, Nat Commun 10:3300), then runs the follow-up analyses for the significant genes.

## Run everything

From the pipeline folder (the one that contains `data/`, `ref/` and `twmr/`):

```bash
bash twmr/run_all.sh runs/NEW_RUN_NAME data/cm_genes.txt data/t2d_suzuki2024_eur_rs.tsv "/path/to/EUR_Metal_LDSC-CORR_Neff.v2.txt"
```

On a 14-core laptop: models about 20 minutes, estimates about 80 minutes, colocalization about 10 minutes.
Results are written to `runs/NEW_RUN_NAME/results/`. Nothing outside the run folder is changed.

## Steps and scripts

| Step | Script | What it does |
|---|---|---|
| 1 | `twmr_v3.py prep` | SNP filters, applied before any selection: autosomal, outside the MHC (chr6:26.2-33.8 Mb), not strand-ambiguous, in the T2D file with matching alleles, present and polymorphic in the LD panel. |
| 2 | `twmr_v3.py build` | Per gene: independent eQTLs (GCTA-COJO, conditional P < 1e-3); other genes regulated by those eQTLs; gene-correlation filter (r2 >= 0.4 over at least 3 shared independent eQTLs); the remaining genes' independent eQTLs added as instruments; pruning to pairwise r2 < 0.1. Writes `<gene>.matrix`, `.n`, `.ld`, `.model.tsv`. |
| 3 | `MR_v5.R` | Estimate (Porcu's equation 2), standard error (delta method), heterogeneity (Cochran's Q) with removal of up to 3 outlying instruments, calibrated for the size of the LD panel. |
| 4 | `make_results.py lists` | Bonferroni threshold (0.05 / genes tested, counting every input gene) and the gene lists for the follow-up. |
| 5 | `steiger_v3.R` | Steiger directionality test. |
| 6 | `coloc_v3.sh` | Colocalization (coloc.abf, default priors) of the eQTL and T2D signals. |
| 7 | `check_gene_mr.R` | Independent re-estimation with the MendelianRandomization R package. |
| 8 | `make_results.py table` | Final gene table (`gene_table.tsv`). |

Sensitivity analysis (after the main run): `bash twmr/sensitivity/run_sensitivity.sh runs/NEW_RUN_NAME data/cm_genes.txt`.
It repeats steps 2 and 3 with each unspecified choice set differently, one at a time (see the header of that script).

Instrument strength (after the main run): `Rscript twmr/instrument_strength.R runs/NEW_RUN_NAME [<MVMR library path>]`.
For each significant gene it uses the final instrument set (after outlier removal) and reports the per-instrument F (z² recovered
from the standardized effects) and the conditional F of Sanderson et al. 2021 (Stat Med), computed as in `MVMR::strength_mvmr`
and extended to account for LD between instruments. Output: `results/supp_instrument_strength.csv`. The MVMR package
(GitHub: WSpiller/MVMR) is needed only for the optional cross-check against `strength_mvmr`.

## Inputs

| File | Content |
|---|---|
| `data/cis-eQTL_significant_20181017.txt.gz` | eQTLGen significant cis-eQTLs (FDR < 0.05), as downloaded |
| `data/cis-eQTLs_full_20180905.txt.gz` | eQTLGen full cis-eQTL summary statistics (colocalization) |
| `data/2018-07-18_SNP_AF_for_AlleleB_combined_allele_counts_and_MAF_pos_added.txt.gz` | eQTLGen allele frequencies (colocalization) |
| `ref/cache/chr1..22.{bed,bim,fam}` | 1000 Genomes Phase 3, European samples (n = 503), PLINK format; variants are matched by position and alleles |
| gene list | One Ensembl gene ID per line (CM genes) |
| outcome file | T2D GWAS restricted to eQTLGen SNPs, columns: `SNP EffectAllele NonEffectAllele Beta SE Neff` |
| full T2D file | Suzuki et al. 2024 European meta-analysis as downloaded, columns include `Chromsome Position EffectAllele NonEffectAllele Beta SE EAF Ncases Ncontrols Neff` |

Genome build GRCh37 throughout.

### Preparing the gene list and the outcome file

Both are made from the raw files by the scripts in `inputs/`:

```bash
python3 twmr/inputs/make_symbol_list.py /path/to/proteomics_results.xlsx data/cm_symbols.txt
python3 twmr/inputs/make_gene_list.py data/cm_symbols.txt data/hgnc_complete_set.txt data/cis-eQTL_significant_20181017.txt.gz twmr/inputs/manual_symbol_map.tsv data/cm_genes.txt
python3 twmr/inputs/make_outcome_file.py data/cis-eQTL_significant_20181017.txt.gz "/path/to/EUR_Metal_LDSC-CORR_Neff.v2.txt" data/t2d_suzuki2024_eur_rs.tsv
```

`data/cm_symbols.txt` holds the gene symbols of the proteins detected in the CM sample (one per line): protein groups that are not contaminants and have a quantity in at least one of the two technical replicates of the CM sample. Protein groups found only in the other sample of the submission are not included. `make_symbol_list.py` needs the Python package openpyxl.
`data/hgnc_complete_set.txt` is the HGNC complete set as downloaded.
`inputs/manual_symbol_map.tsv` lists the two symbols that no database rule resolves, each checked against the protein's UniProt accession.

## Software

PLINK v1.90b7.2, GCTA v1.95.3 (both on the PATH as `plink` and `gcta`), R v4.4.3 with packages `coloc` (v5.2.3) and
`MendelianRandomization` (v0.10.0), Python v3.9 or later (standard library only).

## Outputs (in `runs/NAME/results/`)

`estimates.tsv` (one row per gene with a model), `significant_genes.txt`, `het_excluded_genes.txt`,
`steiger.tsv`, `coloc.tsv`, `mr_package_check.tsv`, `gene_table.tsv` (one row per input gene), and `supp_instrument_strength.csv` (from `instrument_strength.R`).
`runs/NAME/settings.txt` records the input files, SNP counts at each filter, and all thresholds.
`runs/NAME/genes/<gene>.model.tsv` records, for each gene, which other genes were considered and why each was kept or removed.

## Where this differs from Porcu et al.

1. **LD panel.** 1000 Genomes European (n = 503) instead of UK10K (n = 3,781).
2. **Heterogeneity P value.** Calibrated by simulation for the size of the LD panel (header of `MR_v5.R`). With 503 people the
   uncalibrated test flags far too often in models with many instruments.
3. **Estimator.** The published equation 2 is used as written. The released code adds a regularization term that is not in the paper;
   that version is reported for reference only (`alpha_reg`, `SE_reg`, `P_reg`).
4. **Standard error.** Each SNP's own sample sizes are used (the released code uses fixed numbers), and the covariance of the inputs
   is ordered to match the derivatives (`diag(k+1) %x% C`; the released code has `C %x% R`, which is correct only when instruments are uncorrelated).
5. **Model building.** No code was released for these steps; they follow the published description. Choices the paper leaves open:
   at least 3 shared independent eQTLs are needed to compare two genes; the focal gene is always kept, and of two correlated
   neighboring genes the one sharing more eQTLs with the focal gene is kept; when pruning, the focal gene's instruments are considered first.
6. **Genes that cannot be distinguished** (identical instruments): the focal gene is untestable if it is one of them; otherwise the redundant gene is removed,
   which leaves the focal estimate unchanged.

## Checks done on this code (2026-12-02)

Known-answer simulations (model building, estimator, calibrated heterogeneity test); re-derivation of the model files from the raw
inputs with separate code (`audit_v3_checks.py`, all checks passed on 331 models); agreement with the MendelianRandomization package
for all significant genes; sensitivity analysis. The scripts for these checks are not included here and are available on request.
