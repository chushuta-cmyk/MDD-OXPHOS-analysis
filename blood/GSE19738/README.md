# GSE19738 — Basal Whole-Blood Microarray (Follow-up Cohort)

- **GEO Accession:** [GSE19738](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE19738) (Spijker et al., *Biol Psychiatry* 2010)
- **Platform:** Agilent Whole Human Genome 4x44K Microarray (GPL6848)
- **Samples / Covariates:** 67 unstimulated basal whole-blood samples (33 MDD, 34 controls); age and sex
- **Role:** Independent microarray follow-up cohort
- **Script:** `GSE19738__blood_microarray__differential_expression.R`
- **Inputs (`DATA_ROOT`):** `GSE19738_series_matrix.txt.gz`
- **Outputs (`OUTPUT_ROOT`):** `blood/GSE19738/{results,unified_tables}/`

```bash
Rscript blood/GSE19738/GSE19738__blood_microarray__differential_expression.R
```
