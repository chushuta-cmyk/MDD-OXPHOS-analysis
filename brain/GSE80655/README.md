# GSE80655 — Postmortem Brain RNA-seq (ACC, Nucleus Accumbens, DLPFC)

- **GEO Accession:** [GSE80655](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE80655) (Ramaker et al., *Genome Med* 2017)
- **Platform:** Illumina HiSeq 2000 (GPL11154)
- **Samples / Covariates:** ACC (48), nAcc (44), and DLPFC (47); within-region MDD vs control models
- **Role:** Contextual postmortem brain contrasts
- **Script:** `GSE80655__brain_rnaseq__differential_expression.R`
- **Inputs (`DATA_ROOT`):** `GSE80655_raw_counts_GRCh38.p13_NCBI.tsv` and series metadata
- **Outputs (`OUTPUT_ROOT`):** `brain/GSE80655/results_fixed/`

```bash
Rscript brain/GSE80655/GSE80655__brain_rnaseq__differential_expression.R
```
