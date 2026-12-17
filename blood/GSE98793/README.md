# GSE98793 — Whole-Blood Microarray (Discovery Cohort)

- **GEO Accession:** [GSE98793](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE98793) (Leday et al., *Biol Psychiatry* 2018)
- **Platform:** Affymetrix Human Genome U133 Plus 2.0 (GPL570)
- **Samples / Covariates:** 192 whole-blood samples (128 MDD, 64 controls); age, sex, batch, and comorbid GAD status
- **Role:** Primary discovery GO-BP screen and GAD-stratified contextual check
- **Script:** `GSE98793__blood_microarray__differential_expression.R`
- **Inputs (`DATA_ROOT`):** `GSE98793` series matrix
- **Outputs (`OUTPUT_ROOT`):** `blood/GSE98793/results_fixed/`

```bash
Rscript blood/GSE98793/GSE98793__blood_microarray__differential_expression.R
```
