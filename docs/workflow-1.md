---
layout: default
title: "Workflow 1: LOCO PGS + SPA<sub>SQR</sub>"
nav_order: 3
description: "End-to-end recipe for running SPAsqr with a LOCO PGS (without a sparse GRM)."
has_children: false
---

# **Workflow 1: LOCO PGS + SPA<sub>SQR</sub>**

Suppose we are testing variants on chromosome 1. We first subtract a polygenic score trained on chromosomes 2–22 from the phenotype, then fit the null quantile regression model. We repeat this for each chromosome, always leaving out the chromosome we are testing. These leave-one-chromosome-out (LOCO) polygenic scores account for relatedness and improve power. We can train them with a linear model in [LDAK-KVIK](https://dougspeed.com/ldak-kvik/) or [REGENIE](https://rgcgithub.github.io/regenie/).

## Inputs

The [`data/`](https://github.com/qhengncsu/SPAsqr.github.io/tree/main/data) folder contains the input files for this example.

```
simu_geno.{bed,bim,fam}    PLINK 1 genotypes (5000 subjects, 5000 variants, 22 autosomes, 1250 families of 4)
simu_geno.pheno            phenotypes + covariates
```

```
$ head -3 simu_geno.pheno
FID     IID     MALE  PC1         PC2         PC3          PC4         Quantitative1  Quantitative2
S00001  S00001  0     0.0065558   -0.0190989  0.00331922   0.00574267  0.447611215    -1.38874574
S00002  S00002  1     0.00947819  -0.0120386  -0.0226929   0.0132888   -1.28469274    0.626376502
```

The example tests `Quantitative1` and `Quantitative2`, adjusting for `MALE` and `PC1`–`PC4`. GRAB adds an intercept. LDAK-KVIK and REGENIE require `FID IID` as the first two columns. GRAB also accepts `IID` alone.

## Association analysis
{: #complete-pipeline }

### 1. Rank-based inverse normal transformation

```bash
./grab2 --int-pheno --pheno simu_geno.pheno --pheno-name Quantitative1,Quantitative2 --out simu_geno_int
```

We recommend rank-based inverse normal transformation (RINT). In our UK Biobank analyses, RINT generally improved power, possibly because the scores explained more variance on the transformed scale. `simu_geno_int.txt` contains the sample IDs and transformed traits.

```
$ head -3 simu_geno_int.txt
FID     IID     Quantitative1   Quantitative2
S00001  S00001  0.40780638     -1.39757115
S00002  S00002  -1.28887908    0.636848104
```

### 2. Train the LOCO PGS

```bash
./ldak6.2.linux \
    --kvik-step1 ldak_step1 \
    --bfile simu_geno \
    --pheno simu_geno_int.txt --mpheno ALL \
    --covar simu_geno.pheno   --covar-names MALE,PC1,PC2,PC3,PC4 \
    --max-threads 8
```

LDAK-KVIK writes one `.loco.prs` file per trait, numbered in phenotype-file order. Each row is a participant. `Chr1` gives the score trained with chromosome 1 left out, and likewise for the other chromosomes.

```
$ head -3 ldak_step1.step1.pheno1.loco.prs
FID     IID     Chr1     Chr2     Chr3     ...  Chr22
S00001  S00001  0.2954   0.3367   0.2901        0.3047
S00002  S00002  -0.3886  -0.4240  -0.3571       -0.4109
```

This example uses the same variants for training and testing. In practice, you can train on a few hundred thousand genotyped SNPs and test all imputed variants.

### 3. Build the prediction list

```bash
cat > simu_geno_ldak_pred.list <<EOF
Quantitative1   $(pwd)/ldak_step1.step1.pheno1.loco.prs
Quantitative2   $(pwd)/ldak_step1.step1.pheno2.loco.prs
EOF
```

GRAB needs to know which score file belongs to each trait. Give it a two-column list in REGENIE format, with the trait name followed by the absolute file path. Here, `$(pwd)` supplies the current directory.

### 4. Run SPA<sub>SQR</sub>

```bash
./grab2 --method SPAsqr \
    --bfile simu_geno \
    --pheno simu_geno_int.txt --pheno-name Quantitative1,Quantitative2 \
    --covar simu_geno.pheno   --covar-name MALE,PC1,PC2,PC3,PC4 \
    --pred-list simu_geno_ldak_pred.list \
    --spasqr-taus 0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9 \
    --threads 8 \
    --out spasqr_results
```

Use the phenotype file used for PGS training. GRAB writes one summary statistics file per trait, here `spasqr_results.Quantitative1.SPAsqr` and `spasqr_results.Quantitative2.SPAsqr`.

## Output format

Each row is one variant. With nine quantiles, the file has 28 columns (10 variant and summary fields, nine quantile-specific $p$-values, and nine Z scores).

GRAB reports $-\log_{10}p$. A value above 7.30 corresponds approximately to $p < 5\times10^{-8}$. Use `10^(-LOG10P)` to recover $p$. Two rows from `spasqr_results.Quantitative1.SPAsqr` are shown below.

```
CHROM  POS     ID        REF  ALT  MISS_RATE  ALT_FREQ  MAC   LOG10P_HWE  LOG10P_CCT
7      62000   SNP_1428  A    G    0          0.4624    4624  0.904       7.178
10     122000  SNP_2170  A    G    0          0.267     2670  0.714       5.639
```

```
LOG10P_tau0.1  LOG10P_tau0.2  LOG10P_tau0.3  LOG10P_tau0.4  LOG10P_tau0.5  LOG10P_tau0.6  LOG10P_tau0.7  LOG10P_tau0.8  LOG10P_tau0.9
5.682          7.823          7.706          7.060          6.497          6.105          5.847          5.741          5.827
6.374          6.140          5.180          4.184          3.491          3.200          3.258          3.480          3.434
```

```
Z_Norm_tau0.1  Z_Norm_tau0.2  Z_Norm_tau0.3  Z_Norm_tau0.4  Z_Norm_tau0.5  Z_Norm_tau0.6  Z_Norm_tau0.7  Z_Norm_tau0.8  Z_Norm_tau0.9
+4.74          +5.66          +5.61          +5.35          +5.11          +4.94          +4.82          +4.77          +4.81
-5.08          -4.96          -4.51          -3.99          -3.60          -3.42          -3.45          -3.59          -3.56
```

| Columns | Meaning |
| --- | --- |
| `LOG10P_HWE` | $-\log_{10}$ of the Hardy–Weinberg equilibrium $p$-value. |
| `LOG10P_CCT` | $-\log_{10}$ of the Cauchy-combined $p$-value across all quantiles. |
| `LOG10P_tau<τ>` | $-\log_{10}$ of the saddlepoint $p$-value at each quantile. |
| `Z_Norm_tau<τ>` | Z score $S/\sqrt{\operatorname{Var}(S)}$ before saddlepoint correction. |
| `Z_tau<τ>` | Written with `--output-z`. Signed $Z$-score consistent with `LOG10P_tau`: `sign(Z_Norm_tau) × Φ⁻¹(1 − p/2)`. Nearly identical to `Z_Norm_tau` for common variants, but may differ for rare ones. |

## Other options

### REGENIE instead of LDAK-KVIK

Use this command in place of steps 2 and 3. REGENIE writes the LOCO scores and `simu_geno_regenie_pred.list`.

```bash
# 2. Train the LOCO PGS with REGENIE (writes simu_geno_regenie_pred.list)
./regenie \
    --step 1 \
    --bed simu_geno \
    --phenoFile simu_geno_int.txt --phenoColList Quantitative1,Quantitative2 \
    --covarFile simu_geno.pheno   --covarColList MALE,PC1,PC2,PC3,PC4 \
    --bsize 1000 --threads 8 \
    --out simu_geno_regenie
```

In step 4, use `--pred-list simu_geno_regenie_pred.list`.

In a REGENIE `.loco` file, rows are chromosomes and columns are participants labeled `FID_IID`. GRAB detects the format from the header.

LDAK-KVIK reports scores on the training phenotype scale. REGENIE uses standardized, covariate-adjusted residuals. To match REGENIE’s scale, GRAB standardizes the phenotype and divides it by the residual standard deviation after covariate adjustment.

### Raw phenotypes (without RINT)

To skip RINT, use `simu_geno.pheno` in both the training and association commands. Point `--pred-list` to the scores trained on these raw traits.

#### Phenotype files and transformations
{: #loco-pgs-scale }

| Apply RINT? | LOCO PGS supplied via `--pred-list` | File to pass to `--pheno` | `--pheno-transform` |
|---|---|---|---|
| Yes | LDAK-KVIK, trained on `simu_geno_int.txt` | `simu_geno_int.txt` | Omit (GRAB defaults to `raw`) |
| Yes | REGENIE, trained on `simu_geno_int.txt` | `simu_geno_int.txt` | Omit (GRAB defaults to `standardize`) |
| Yes | None | `simu_geno.pheno` | Omit (GRAB defaults to `int`) |
| No | LDAK-KVIK, trained on `simu_geno.pheno` | `simu_geno.pheno` | Omit (GRAB defaults to `raw`) |
| No | REGENIE, trained on `simu_geno.pheno` | `simu_geno.pheno` | Omit (GRAB defaults to `standardize`) |
| No | None | `simu_geno.pheno` | Specify `--pheno-transform raw` |

### `grab2 --method SPAsqr` flags

Required:

| Flag | What it does |
| --- | --- |
| `--method SPAsqr` | Selects SPA<sub>SQR</sub>. |
| `--bfile`, `--pfile`, `--vcf`, `--bgen` | Supply one genotype input (PLINK 1 prefix, PLINK 2 prefix, VCF, or BGEN). |
| `--pheno` | Phenotype file starting with `FID IID` or `IID` (`#FID`/`#IID` headers also work). |
| `--out` | Output prefix. |

Optional:

| Flag | Default | What it does |
| --- | --- | --- |
| `--pred-list` | — | Path to the LOCO PGS prediction list. Omit this option to run GRAB without an offset. |
| `--pheno-transform` | depends on the LOCO PGS | `int` (RINT), `standardize`, or `raw`. See [defaults by PGS source](#loco-pgs-scale). |
| `--pheno-name` | all trait columns | List of traits to test, comma-separated. |
| `--covar` | — | Covariate file. Can also serve as `--pheno`. |
| `--covar-name` | — | Covariate columns, comma-separated. |
| `--spasqr-taus` | `0.1,0.3,0.5,0.7,0.9` | Quantile levels to test (max 20). |
| `--spasqr-h-scale` | `3` | Bandwidth divisor in `h = IQR / k`. A larger divisor gives less smoothing. |
| `--output-z` | off | Adds the `Z_tau` columns derived from the quantile-specific $p$-values. |
| `--threads` | `1` | Number of threads. To avoid contention, use fewer threads than available CPU cores. |

SNP filters apply before association testing.

| Flag | Default | What it does |
| --- | --- | --- |
| `--maf` | `1e-5` | Minimum minor allele frequency. |
| `--mac` | `10` | Minimum minor allele count. |
| `--geno` | `0.1` | Maximum per-variant missingness. |
| `--extract` | — | File of variant IDs to test, one per line. |
| `--chr` | all autosomes | Chromosomes to test, comma-separated. |
