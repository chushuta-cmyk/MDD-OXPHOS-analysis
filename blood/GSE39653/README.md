# GSE39653 — PBMC Microarray (Discovery Cohort)

- **GEO Accession:** [GSE39653](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE39653) (Savitz et al., *Brain Behav Immun* 2013)
- **Platform:** Illumina HumanHT-12 v4.0 (GPL10558)
- **Samples / Covariates:** 45 PBMC samples (21 MDD, 24 controls; bipolar samples excluded); diagnosis only
- **Role:** Second discovery GO-BP screen cohort
- **Script:** `GSE39653__blood_microarray__differential_expression.R`
- **Inputs (`DATA_ROOT`):** `GSE39653` series matrix / expression deposit
- **Outputs (`OUTPUT_ROOT`):** `blood/GSE39653/results_fixed/`

```bash
Rscript blood/GSE39653/GSE39653__blood_microarray__differential_expression.R
```
