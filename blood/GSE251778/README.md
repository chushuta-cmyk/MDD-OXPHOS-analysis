# GSE251778 — Leukocyte RNA-seq (Follow-up Cohort)

- **GEO Accession:** [GSE251778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE251778) (Mokhtari et al., *EBioMedicine* 2025)
- **Platforms:** Illumina HiSeq 4000 (GPL20301, 64 males) and NovaSeq 6000 (GPL24676, 105 females)
- **Samples / Covariates:** 169 leukocyte RNA-seq samples (80 MDD, 89 controls); sex (collinear with sequencing platform)
- **Role:** Independent RNA-seq follow-up cohort; source of the paired `GSE251780` DNAm subset
- **Scripts:** `GSE251778__blood_rnaseq__differential_expression.R`, `GSE251778__blood_rnaseq__weighted_camera_sensitivity.R`
- **Inputs (`WORK_ROOT`):** `GSE251778_Mokhtari_rna_counts.csv.gz` and sample metadata
- **Outputs (`OUTPUT_ROOT`):** `blood/GSE251778/{results_fixed,cross_cohort_out}/`

```bash
Rscript blood/GSE251778/GSE251778__blood_rnaseq__differential_expression.R
Rscript blood/GSE251778/GSE251778__blood_rnaseq__weighted_camera_sensitivity.R
```
