# Sex-stratified participant-level singscore sensitivity analysis across blood MDD cohorts.

suppressPackageStartupMessages({
  library(singscore)
  library(data.table)
  library(metafor)
})

set.seed(20261023)

# --- Path configuration: EDIT these placeholder roots for your machine ----------
DATA_ROOT   <- "<DATA_ROOT>"   # author analysis workspace (cleaned expression / metadata objects)
OUTPUT_ROOT <- "./output"      # results are written here (relative to repository root)

out_dir <- file.path(OUTPUT_ROOT, "blood/cross_cohort")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

oxphos150 <- sort(unique(scan(text = paste(
  "ABCD1 ACTN3 AFG1L AK4 ANTKMT ATP5F1A ATP5F1B ATP5F1C ATP5F1D ATP5F1E",
  "ATP5F1EP2 ATP5IF1 ATP5ME ATP5MF ATP5MG ATP5PB ATP5PD ATP5PF ATP5PO ATP7A",
  "ATPSCKMT BCL2L13 BID CCNB1 CDK1 CHCHD10 CHCHD2 COA6 COQ9 COX4I1 COX4I2",
  "COX5A COX5B COX6A1 COX6A2 COX6B1 COX6B2 COX6C COX7A2 COX7A2L COX7A2P2",
  "COX7B COX7B2 COX7C COX8A COX8C CYC1 CYCS DNAJC15 DNAJC30 DGUOK ETFRF1",
  "FXN ISCU MLXIPL MSH2 MT-ATP6 MT-ATP8 MT-CO1 MT-CO2 MT-CO3 MT-CYB",
  "MT-ND1 MT-ND2 MT-ND3 MT-ND4 MT-ND4L MT-ND5 MT-ND6 NDUFA1 NDUFA10 NDUFA11",
  "NDUFA12 NDUFA13 NDUFA2 NDUFA5 NDUFA6 NDUFA7 NDUFA8 NDUFA9 NDUFAB1 NDUFAF1",
  "NDUFB1 NDUFB10 NDUFB11 NDUFB2 NDUFB3 NDUFB4 NDUFB5 NDUFB6 NDUFB7 NDUFB8",
  "NDUFB9 NDUFC1 NDUFC2 NDUFS1 NDUFS2 NDUFS3 NDUFS4 NDUFS5 NDUFS6 NDUFS7",
  "NDUFS8 NDUFV1 NDUFV2 NDUFV3 NUPR1 PARK7 PINK1 PPIF SDHA SDHAF2 SDHB SDHC",
  "SDHD SHMT2 SLC25A23 SLC25A33 SLC25A51 SNCA STOML2 TEFM TNF UQCC2 UQCC3",
  "UQCR10 UQCR11 UQCRB UQCRC1 UQCRC2 UQCRFS1 UQCRH UQCRQ", sep = " "),
  what = character())))

collapse_expression <- function(x) {
  stopifnot(is.matrix(x), !is.null(rownames(x)))
  genes <- toupper(trimws(rownames(x)))
  keep <- !is.na(genes) & nzchar(genes) & rowSums(is.finite(x)) == ncol(x)
  x <- x[keep, , drop = FALSE]
  genes <- genes[keep]
  if (anyDuplicated(genes)) {
    rv <- apply(x, 1, var)
    ord <- order(genes, -rv)
    x <- x[ord, , drop = FALSE]
    genes <- genes[ord]
    first <- !duplicated(genes)
    x <- x[first, , drop = FALSE]
    genes <- genes[first]
  }
  rownames(x) <- genes
  x
}

score_cohort <- function(expr_path, genes) {
  expr <- readRDS(expr_path)
  if (!is.matrix(expr)) expr <- as.matrix(expr)
  expr <- collapse_expression(expr)
  use <- intersect(genes, rownames(expr))
  if (length(use) < 10) stop("Fewer than 10 OXPHOS genes measured.")
  ranked <- singscore::rankGenes(expr)
  sc <- singscore::simpleScore(ranked, upSet = use, centerScore = TRUE,
                               knownDirection = TRUE)$TotalScore
  z <- as.numeric(scale(as.numeric(sc)))
  names(z) <- colnames(expr)
  list(z = z, measured = length(use))
}

# --- cohort definitions -----------------------------------------------------
C <- list(
  GSE98793 = list(
    expr = file.path(DATA_ROOT, "transcriptomics/blood/GSE98793/results_fixed/GSE98793_expression_cleaned.rds"),
    meta = file.path(DATA_ROOT, "transcriptomics/blood/GSE98793/results_fixed/GSE98793_metadata.rds"),
    sex_col = "gender", group_col = "disease_group",
    sex_map = c(M = "male", F = "female"), case = "MDD"),
  GSE19738 = list(
    expr = file.path(DATA_ROOT, "analysis_framework/GSE19738/results/GSE19738_gene_expression.rds"),
    meta = file.path(DATA_ROOT, "analysis_framework/GSE19738/results/GSE19738_metadata.rds"),
    sex_col = "Sex", group_col = "MDD",
    sex_map = c(male = "male", female = "female"), case = 1)
)

results <- list()
for (nm in names(C)) {
  cfg <- C[[nm]]
  meta <- readRDS(cfg$meta)
  if (!is.data.frame(meta)) meta <- as.data.frame(meta)
  scores <- score_cohort(cfg$expr, oxphos150)
  meta <- meta[rownames(meta) %in% names(scores$z), , drop = FALSE]
  meta$z <- scores$z[rownames(meta)]
  meta$sex <- as.character(meta[[cfg$sex_col]])
  meta$sex <- ifelse(meta$sex %in% names(cfg$sex_map),
                     cfg$sex_map[meta$sex], meta$sex)
  meta$grp <- as.character(meta[[cfg$group_col]])
  meta$case <- meta$grp == as.character(cfg$case)
  cat(sprintf("%s: n=%d, measured=%d\n", nm, nrow(meta), scores$measured))
  print(table(sex = meta$sex, case = meta$case))
  for (sx in c("female", "male")) {
    sub <- meta[meta$sex == sx, , drop = FALSE]
    if (nrow(sub) < 8) next
    y <- sub$z; g <- sub$case
    d <- mean(y[g]) - mean(y[!g])
    se <- sqrt(var(y[g]) / sum(g) + var(y[!g]) / sum(!g))
    p <- tryCatch(t.test(y ~ g)$p.value, error = function(e) NA_real_)
    results[[paste(nm, sx)]] <- data.frame(
      Cohort = nm, Sex = sx, N_total = nrow(sub),
      N_MDD = sum(g), N_Control = sum(!g),
      Mean_z_MDD = mean(y[g]), Mean_z_Control = mean(y[!g]),
      Diff_z_MDD_minus_Control = d, SE = se, P = p,
      Measured_genes = scores$measured)
  }
}

tab <- rbindlist(results)
fwrite(tab, file.path(out_dir, "sex_stratified_singscore_results.tsv"),
       sep = "\t", quote = FALSE)

cat("\nPer-stratum results:\n"); print(tab)

# --- female-stratum meta (GSE98793 + GSE19738) ------------------------------
ftab <- tab[Sex == "female"]
if (nrow(ftab) >= 2) {
  fit <- tryCatch(rma(yi = Diff_z_MDD_minus_Control, sei = SE,
                      data = ftab, method = "REML"),
                  error = function(e) NULL)
  if (!is.null(fit)) {
    meta_out <- data.frame(
      Cohorts = paste(ftab$Cohort, collapse = ", "),
      k = nrow(ftab), Beta = fit$b[1], SE = fit$se,
      CI_low = fit$ci.lb, CI_high = fit$ci.ub,
      Z = fit$zval, P = fit$pval, I2 = fit$I2, Tau2 = fit$tau2)
    fwrite(meta_out, file.path(out_dir, "sex_stratified_female_meta.tsv"),
           sep = "\t", quote = FALSE)
    cat("\nFemale-stratum REML meta (GSE98793 + GSE19738):\n"); print(meta_out)
  }
} else {
  cat("\nNot enough female strata for meta.\n")
}

# also male-stratum meta for symmetry
mtab <- tab[Sex == "male"]
if (nrow(mtab) >= 2) {
  fit <- tryCatch(rma(yi = Diff_z_MDD_minus_Control, sei = SE,
                      data = mtab, method = "REML"),
                  error = function(e) NULL)
  if (!is.null(fit)) {
    meta_out_m <- data.frame(
      Cohorts = paste(mtab$Cohort, collapse = ", "),
      k = nrow(mtab), Beta = fit$b[1], SE = fit$se,
      CI_low = fit$ci.lb, CI_high = fit$ci.ub,
      Z = fit$zval, P = fit$pval, I2 = fit$I2, Tau2 = fit$tau2)
    fwrite(meta_out_m, file.path(out_dir, "sex_stratified_male_meta.tsv"),
           sep = "\t", quote = FALSE)
    cat("\nMale-stratum REML meta (GSE98793 + GSE19738):\n"); print(meta_out_m)
  }
}

cat("\nDONE. Outputs written to:\n", out_dir, "\n")
