---
layout: default
title: Effect-size estimation
nav_order: 5
description: "Per-marker, per-tau γ̂(τ), SE, and a heterogeneity test via SPAsqr Wald mode."
has_children: false
---

# **Effect-size estimation: `--spasqr-mode wald`**

The score test in Workflows 1 and 2 tells us which variants are associated with the trait. To see how large an effect is at the median or in either tail, use Wald mode. GRAB fits a model with the variant included at each quantile. Repeating these fits across the genome is impractical, so choose a short list of variants, such as hits from the score test.

## Run Wald mode
{: #complete-pipeline }

Use the phenotype file and prediction list from [Workflow 1]({{ site.baseurl }}/docs/workflow-1.html). Give `--extract` a text file with one variant ID per line, matching the IDs in the `.bim` file. The commands below use the [example variant list](https://github.com/qhengncsu/SPAsqr.github.io/blob/main/data/simu_geno_wald_extract).

```bash
# 1. Select variants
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

## Output format

GRAB writes one file per trait, here `spasqr_effect.Quantitative1.SPAsqr` and `spasqr_effect.Quantitative2.SPAsqr`. With nine quantiles, each row has 41 columns. The first 10 match the score-mode output fields. The rest give the quantile-specific results and the test for a common effect across quantiles.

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
| `BETA_tau<τ>` | Estimated effect $\hat\gamma(\tau)$ at quantile $\tau$, on the RINT scale in this example. |
| `SE_tau<τ>` | Standard error of `BETA_tau<τ>`. |
| `LOG10P_tau<τ>` | Two-sided Wald $p$-value at quantile $\tau$, reported as $-\log_{10}p$. `LOG10P_CCT` combines them across quantiles. |
| `BETA_HOM`, `SE_HOM` | Common effect estimate and its standard error under the hypothesis that the effect size is the same at all quantiles. |
| `HET_Q`, `LOG10P_HET` | Wald statistic for that hypothesis and its $p$-value, reported as $-\log_{10}p$. With $K$ quantiles, `HET_Q` follows a $\chi^2$ distribution with $K-1$ degrees of freedom when the effect is the same at all quantiles. |
| `Z_tau<τ>` | Written with `--output-z`. Wald $Z$-score. |

For rare variants, the normal approximation used by the heterogeneity test can be poor. By default, GRAB reports `NA` for `BETA_HOM`, `SE_HOM`, `HET_Q`, and `LOG10P_HET` when the minor allele frequency is below 0.01. You still get an effect estimate at each quantile.

## Other options

| Flag | Default | What it does |
| --- | --- | --- |
| `--spasqr-taus` | `0.1,0.3,0.5,0.7,0.9` | Quantile levels, comma-separated (max 20). |
| `--spasqr-h-scale` | `5` | Bandwidth divisor, `h = IQR / k`. Wald mode defaults to a narrower bandwidth than score mode (`5` vs `3`) to reduce smoothing bias. |
| `--spasqr-het-min-maf` | `0.01` | Minimum MAF for the heterogeneity test. `0` runs the test for every variant. |
| `--output-z` | off | Also write the `Z_tau` columns. |
