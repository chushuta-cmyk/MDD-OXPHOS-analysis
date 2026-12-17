# GSE54563 — Postmortem Brain Microarray (Anterior Cingulate Cortex)

- **GEO Accession:** [GSE54563](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE54563) (Chang et al., *PLoS One* 2014)
- **Platform:** Illumina HumanHT-12 v3.0 (GPL6947)
- **Samples / Covariates:** 50 ACC profiles (25 matched MDD–control pairs); diagnosis and pair blocking
- **Role:** Contextual postmortem brain contrast
- **Script:** `GSE54563__brain_microarray__differential_expression.R`
- **Inputs (`DATA_ROOT`):** `GSE54563_series_matrix.txt`
- **Outputs (`OUTPUT_ROOT`):** `brain/GSE54563/results_fixed/`

```bash
Rscript brain/GSE54563/GSE54563__brain_microarray__differential_expression.R
```
