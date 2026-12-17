# GSE251780 — Paired Whole-Blood EPIC Methylation (Subset of GSE251778)

- **GEO Accession:** [GSE251780](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE251780) (Mokhtari et al., *EBioMedicine* 2025)
- **Platform:** Illumina Infinium MethylationEPIC BeadChip
- **Samples / Covariates:** 147 participants paired with `GSE251778` RNA-seq; sex and EpiDISH RPC leukocyte fractions
- **Role:** Leukocyte deconvolution, OXPHOS promoter DNA methylation, aggregate RNA–DNAm regression, and 100-gene *cis* screen
- **Scripts:** `GSE251780__blood_methylation__paired_ewas_rna_dnam.R`, `GSE251780__blood_methylation__cell_adjusted_sensitivity.R`, `GSE251780__blood_methylation__promoter_planA_historical.R`, `GSE251780__blood_methylation__promoter_v322_recalculation.R`, `GSE251780__blood_methylation__promoter_v322_table_assembly.R`
- **Inputs (`WORK_ROOT` / `ARCHIVE_ROOT`):** `GSE251780_Mokhtari_MatrixProcessed_AverageAndPvalue.txt.gz`, `GSE251780_metadata.csv`, paired RNA counts
- **Outputs (`OUTPUT_ROOT`):** `methylation/GSE251780/`, `methylation/recalc_v322/`, `methylation/github_repo_GSE251780/`

```bash
Rscript methylation/GSE251780/GSE251780__blood_methylation__paired_ewas_rna_dnam.R
```
