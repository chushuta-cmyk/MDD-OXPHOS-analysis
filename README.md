# Residual intergene correlation inflates OXPHOS pathway enrichment across major depressive disorder blood transcriptomes

Analysis scripts and frozen `GO:0006119` gene-set definition accompanying the manuscript *Residual intergene correlation inflates OXPHOS pathway enrichment across major depressive disorder blood transcriptomes*. Raw GEO/GWAS inputs and result tables are not redistributed.

## Repository layout

- `blood/` — Peripheral blood cohort scripts (`GSE98793`, `GSE39653`, `GSE19738`, `GSE251778`), anxiety boundary cohorts (`GSE61672`, `GSE228702`), and cross-cohort pathway/meta-analysis scripts (`cross_cohort/`).
- `brain/` — Postmortem brain cohort scripts (`GSE53987`, `GSE54563`, `GSE80655`) and `cross_cohort/` boundary script.
- `methylation/` — Paired whole-blood DNA methylation scripts (`GSE251780`) and archived external methylation scripts (`GSE298549`, `GSE88890`, `GSE113725`, excluded from this manuscript).
- `cross_cohort/` — Targeted preranked OXPHOS test across cohorts.
- `genetics/` — Cross-trait GWAS pathway (MAGMA/FUMA) and SMR/TWAS formatting scripts.
- `figures/` & `lookups/` — Figure assembly scripts and auxiliary lookup utilities.
- `data/gene_sets/GO0006119_official_148.tsv` — Frozen 148-symbol `GO:0006119` set (`org.Hs.eg.db` v3.22.0).

## Datasets

| Accession | Tissue / Platform | Role |
|---|---|---|
| `GSE98793` | Whole blood microarray (GPL570) | Discovery cohort |
| `GSE39653` | PBMC microarray (GPL10558) | Discovery cohort |
| `GSE19738` | Whole blood microarray, basal subset (Agilent GPL6848) | Independent follow-up cohort |
| `GSE251778` | Leukocyte RNA-seq (HiSeq 4000 GPL20301; NovaSeq 6000 GPL24676) | Independent follow-up cohort |
| `GSE53987` | Postmortem brain microarray (GPL570; HIP, BA46, STR) | Contextual brain contrast |
| `GSE54563` | Postmortem brain microarray (GPL6947; ACC) | Contextual brain contrast |
| `GSE80655` | Postmortem brain RNA-seq (GPL11154; ACC, nAcc, DLPFC) | Contextual brain contrast |
| `GSE61672` | Whole blood microarray (GPL10558) | Anxiety boundary cohort |
| `GSE228702` | Whole blood 3′-RNA-seq (GPL24247; SAD × ELA) | Anxiety boundary cohort |
| `GSE251780` | Whole blood EPIC methylation (paired subset of `GSE251778`) | Leukocyte deconvolution and promoter DNAm |

## Usage & path configuration

Each script defines placeholder directory variables near the top:

- `DATA_ROOT` — Local directory holding downloaded GEO matrices/counts or supplementary inputs.
- `WORK_ROOT` — Workspace holding intermediate per-cohort outputs consumed by cross-cohort scripts.
- `ARCHIVE_ROOT` — Directory holding assembled input/output tables for figure and genetics scripts.
- `OUTPUT_ROOT` — Output directory (default `./output/`).

Edit those placeholders for your environment, then run from the repository root:

```bash
Rscript blood/GSE98793/GSE98793__blood_microarray__differential_expression.R
python3 genetics/MULTI__genetics__fuma_mdd_anxiety.py
```

All 32 `.R` and `.py` scripts are mapped in [`RENAME_MAP.tsv`](RENAME_MAP.tsv) (plus `blood/cross_cohort/MULTI__blood_oxphos__singscore_sex_stratified.R` for sex-stratified `singscore` checks).

## Environment & license

- **R (>= 4.5)**: `limma`, `edgeR`, `fgsea`, `singscore`, `metafor`, `sandwich`, `AnnotationDbi`, `org.Hs.eg.db` (v3.22.0), `EpiDISH`, `minfi`, `data.table`, `matrixStats`, `ggplot2`.
- **Python (>= 3.10)**: `pandas`, `numpy`, `scipy`, `statsmodels`, `matplotlib`, `tabulate`.
- **License**: MIT License ([`LICENSE`](LICENSE)).
