# GSE228702 — Whole-Blood 3′-RNA-seq (Social Anxiety × Early Adversity)

- **GEO Accession:** [GSE228702](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE228702) (Edelmann et al., *Front Psychiatry* 2023)
- **Platform:** Illumina NovaSeq 6000 (GPL24247)
- **Samples / Covariates:** 160 participants in a 2 × 2 SAD × ELA design; cell-count-adjusted expression matrix, age, gender
- **Role:** Contextual peripheral social anxiety and early-adversity boundary cohort
- **Script:** `GSE228702__blood_rnaseq__sad_ela_boundary.R`
- **Inputs (`WORK_ROOT`):** `GSE228702_adjusted_expression_Cellcounts_granulatorAbis0_nnls.csv.gz`, `GSE228702_series_matrix.txt.gz`
- **Outputs (`OUTPUT_ROOT`):** `blood/GSE228702/{results,figures,logs}/`

```bash
Rscript blood/GSE228702/GSE228702__blood_rnaseq__sad_ela_boundary.R
```
