# GSE61672 — Community Whole-Blood Microarray (Anxiety Boundary)

- **GEO Accession:** [GSE61672](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE61672) (Wingo and Gibson, *Brain Behav Immun* 2015)
- **Platform:** Illumina HumanHT-12 v4.0 (GPL10558)
- **Samples / Covariates:** 531 participants for continuous GAD-7 modeling and 336 (157 extreme anxiety cases, 179 controls) for case–control contrast; age, BMI, ethnicity, batch, RIN
- **Role:** Contextual peripheral anxiety boundary cohort
- **Script:** `GSE61672__blood_microarray__anxiety_boundary.R`
- **Inputs (`WORK_ROOT`):** `GSE61672_series_matrix.txt.gz`
- **Outputs (`OUTPUT_ROOT`):** `blood/GSE61672/{data,results,figures,logs}/`

```bash
Rscript blood/GSE61672/GSE61672__blood_microarray__anxiety_boundary.R
```
