---
layout: default
title: Effect-size estimation
nav_order: 5
description: "Per-marker, per-tau γ̂(τ), SE, and a heterogeneity test via SPAsqr Wald mode."
has_children: false
---

# **Effect-size estimation: `--spasqr-mode wald`**

Workflows 1 and 2 use **score mode** to scan the genome and report a $p$-value for each variant. To estimate effect sizes for selected variants, use **Wald mode** (`--spasqr-mode wald`).

For each variant and quantile, Wald mode fits a smoothed quantile regression model that includes the variant as a covariate. It reports the effect size estimate $\hat\gamma(\tau)$, its standard error, and a Wald $p$-value. It also tests whether the effect is the same across quantiles.

Fitting a separate model for each variant at each quantile makes a genome-wide Wald analysis impractical. Use Wald mode for a short list of variants, such as genome-wide significant hits from score mode or other variants of interest.

## Complete pipeline

This example uses the RINT-transformed phenotype file (`simu_geno_int.txt`) and the prediction list (`simu_geno_ldak_pred.list`) from [Workflow 1]({{ site.baseurl }}/docs/workflow-1.html).

```bash
# 1. List the variants to estimate, one ID per line
cat > simu_geno_wald_extract <<EOF
SNP_1031
SNP_1040
SNP_1428
SNP_187
SNP_2170
SNP_2287
SNP_3240
SNP_4380
EOF

# 2. Run SPAsqr in Wald mode
./grab2 --method SPAsqr --spasqr-mode wald --spasqr-h-scale 5 \
    --bfile simu_geno \
    --pheno simu_geno_int.txt --pheno-name Quantitative1,Quantitative2 \
    --covar simu_geno.pheno   --covar-name MALE,PC1,PC2,PC3,PC4 \
    --pred-list simu_geno_ldak_pred.list \
    --extract simu_geno_wald_extract \
    --spasqr-taus 0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9 \
    --threads 8 \
    --out spasqr_effect
```

## Step by step

### 1. Variant list

Create a text file with one variant ID per line. The IDs must match the `ID` column in the `.bim` file. You can use the [example variant list](https://github.com/qhengncsu/SPAsqr.github.io/blob/main/data/simu_geno_wald_extract).

### 2. Run GRAB in Wald mode

Most options are the same as in Workflow 1. Use `--spasqr-mode wald` to estimate effect sizes and `--extract simu_geno_wald_extract` to select the variants. We use a narrower bandwidth (`--spasqr-h-scale 5`) to reduce smoothing bias.

## Output format

GRAB writes one file per trait. In this example, the files are `spasqr_effect.Quantitative1.SPAsqr` and `spasqr_effect.Quantitative2.SPAsqr`. With nine quantiles, each file has 41 columns by default. The first 10 give variant details, quality control metrics, and the combined $p$-value. Three sets of nine columns give the Wald $p$-values, effect size estimates, and standard errors, in that order. The last four columns report the heterogeneity test results.

```
CHROM  POS  ID  REF  ALT  MISS_RATE  ALT_FREQ  MAC  LOG10P_HWE  LOG10P_CCT
LOG10P_tau0.1  ...  LOG10P_tau0.9
BETA_tau0.1    ...  BETA_tau0.9
SE_tau0.1      ...  SE_tau0.9
BETA_HOM  SE_HOM  HET_Q  LOG10P_HET
```

As in score mode, `--output-z` adds the optional `Z_tau` block, for 50 columns in total.

| Columns | Meaning |
| --- | --- |
| `BETA_tau<τ>` | Estimated effect at quantile $\tau$. In this example, the input trait is on the RINT scale, so the estimate is also on that scale. |
| `SE_tau<τ>` | Standard error of `BETA_tau<τ>`. |
| `LOG10P_tau<τ>` | Two-sided Wald $p$-value at quantile $\tau$, reported as $-\log_{10}p$. `LOG10P_CCT` combines them across quantiles. |
| `BETA_HOM`, `SE_HOM` | Common effect size estimate and its standard error under the hypothesis that the effect size is the same at all quantiles. |
| `HET_Q`, `LOG10P_HET` | Wald statistic for that hypothesis and its $p$-value, reported as $-\log_{10}p$. With $K$ quantiles, `HET_Q` follows a $\chi^2$ distribution with $K-1$ degrees of freedom when the effect is the same at all quantiles. |
| `Z_tau<τ>` | Written with `--output-z`. Wald $Z$-score. |

The heterogeneity test assumes that the effect size estimates are approximately normally distributed. For rare variants, this approximation can give poorly calibrated $p$-values. GRAB runs the test only for variants with a minor allele frequency at or above `--spasqr-het-min-maf` (default 0.01). Below that threshold, GRAB reports `NA` for `BETA_HOM`, `SE_HOM`, `HET_Q`, and `LOG10P_HET`. It still reports the effect size estimate at each quantile.

## Other options

| Flag | Default | Description |
| --- | --- | --- |
| `--spasqr-taus` | `0.1,0.3,0.5,0.7,0.9` | Quantile levels, comma-separated (max 20). |
| `--spasqr-h-scale` | `5` | Bandwidth divisor, `h = IQR / k`. Wald mode defaults to a narrower bandwidth than score mode (`5` vs `3`) to reduce smoothing bias. |
| `--spasqr-het-min-maf` | `0.01` | Minimum MAF for the heterogeneity test. `0` runs the test for every variant. |
| `--output-z` | off | Also write the `Z_tau` columns. |
