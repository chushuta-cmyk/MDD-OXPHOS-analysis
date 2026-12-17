# GSE53987 — Postmortem Brain Microarray (Hippocampus, BA46, Striatum)

- **GEO Accession:** [GSE53987](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE53987) (Lanz et al., *Transl Psychiatry* 2019)
- **Platform:** Affymetrix Human Genome U133 Plus 2.0 (GPL570)
- **Samples / Covariates:** Hippocampus (32), BA46 (34), and striatum (32); diagnosis, age, PMI, pH, matched tetrad block
- **Role:** Contextual postmortem brain contrasts
- **Script:** `GSE53987__brain_microarray__differential_expression.R`
- **Inputs (`DATA_ROOT`):** `GSE53987_series_matrix.txt`
- **Outputs (`OUTPUT_ROOT`):** `brain/GSE53987/results_fixed/`

```bash
Rscript brain/GSE53987/GSE53987__brain_microarray__differential_expression.R
```
