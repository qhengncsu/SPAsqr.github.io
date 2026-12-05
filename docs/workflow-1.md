---
layout: default
title: "Workflow 1: LOCO PGS + SPA<sub>SQR</sub>"
nav_order: 3
description: "End-to-end recipe for running SPAsqr with a LOCO PGS (without a sparse GRM)."
has_children: false
---

# **Workflow 1: LOCO PGS + SPA<sub>SQR</sub>**

SPA<sub>SQR</sub> uses **leave-one-chromosome-out (LOCO) polygenic scores (PGS)** as offsets to account for relatedness and improve power. For each chromosome, GRAB subtracts the LOCO PGS trained on all other chromosomes from the trait before fitting the null model. A LOCO PGS from a linear model works well as an offset in quantile regression. You can train it with [**LDAK-KVIK**](https://dougspeed.com/ldak-kvik/) or [**REGENIE**](https://rgcgithub.github.io/regenie/).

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

We analyze two traits, `Quantitative1` and `Quantitative2`, adjusting for `MALE` and `PC1`–`PC4`. GRAB adds the intercept automatically. LDAK-KVIK and REGENIE expect the first two columns of the phenotype file to be `FID` and `IID`. GRAB also accepts files that start with `IID` alone.

## Complete pipeline

To reproduce the example output, run steps 1, 3 and 4 in the example data directory using the two supplied `ldak_step1.step1.pheno*.loco.prs` files. Step 2 retrains the scores and overwrites those files if run in the same directory. To compare a new fit with the example, train in a separate working directory.

```bash
# 1. Rank-based inverse-normal-transform the traits
./grab2 --int-pheno --pheno simu_geno.pheno --pheno-name Quantitative1,Quantitative2 --out simu_geno_int

# 2. Train the LOCO PGS with LDAK-KVIK
./ldak7.01.linux \
    --kvik-step1 ldak_step1 \
    --bfile simu_geno \
    --pheno simu_geno_int.txt --mpheno ALL \
    --covar simu_geno.pheno   --covar-names MALE,PC1,PC2,PC3,PC4 \
    --max-threads 8

# 3. Build the prediction list
cat > simu_geno_ldak_pred.list <<EOF
Quantitative1   $(pwd)/ldak_step1.step1.pheno1.loco.prs
Quantitative2   $(pwd)/ldak_step1.step1.pheno2.loco.prs
EOF

# 4. Run SPAsqr
./grab2 --method SPAsqr \
    --bfile simu_geno \
    --pheno simu_geno_int.txt --pheno-name Quantitative1,Quantitative2 \
    --covar simu_geno.pheno   --covar-name MALE,PC1,PC2,PC3,PC4 \
    --pred-list simu_geno_ldak_pred.list \
    --spasqr-taus 0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9 \
    --threads 8 \
    --out spasqr_results
```

## Step by step

### 1. Rank-based inverse normal transformation

```bash
./grab2 --int-pheno --pheno simu_geno.pheno --pheno-name Quantitative1,Quantitative2 --out simu_geno_int
```

We recommend applying a rank-based inverse normal transformation (RINT) to each trait before analysis. In our UK Biobank analyses, we typically saw greater power after RINT, possibly because the LOCO PGS explained more of the variance in the transformed trait. The command writes the original `FID` and `IID` columns and the transformed traits to `simu_geno_int.txt`.

```
$ head -3 simu_geno_int.txt
FID     IID     Quantitative1   Quantitative2
S00001  S00001  0.40780638     -1.39757115
S00002  S00002  -1.28887908    0.636848104
```

### 2. Train the LOCO PGS

```bash
./ldak7.01.linux \
    --kvik-step1 ldak_step1 \
    --bfile simu_geno \
    --pheno simu_geno_int.txt --mpheno ALL \
    --covar simu_geno.pheno   --covar-names MALE,PC1,PC2,PC3,PC4 \
    --max-threads 8
```

To repeat your own fit, add `--random-seed 12345` to the LDAK command. On these example data, LDAK 6.2 and 7.01 produced byte-identical LOCO PGS files for both traits at the same seed, tested with `12345` and `67890`. Changing the seed changed the scores and downstream association statistics. Use the supplied scores to reproduce the table below.

In step 1, we transformed the traits and saved them in `simu_geno_int.txt`. Here we pass that file to LDAK-KVIK to train the LOCO PGS. LDAK-KVIK writes one file per trait. In this example, `ldak_step1.step1.pheno1.loco.prs` contains the LOCO PGS for `Quantitative1`, and `ldak_step1.step1.pheno2.loco.prs` contains the LOCO PGS for `Quantitative2`. Each row represents one participant. The columns `Chr1` through `Chr22` give that participant’s LOCO PGS with the corresponding chromosome left out.

```
$ head -3 ldak_step1.step1.pheno1.loco.prs
FID     IID     Chr1     Chr2     Chr3     ...  Chr22
S00001  S00001  0.2954   0.3367   0.2901        0.3047
S00002  S00002  -0.3886  -0.4240  -0.3571       -0.4109
```

We use the same genotype file to train the LOCO PGS and test for association in this example. You can choose different sets of variants for the two steps. A common approach is to train the LOCO PGS on a few hundred thousand genotyped SNPs and then test the full set of imputed variants.

### 3. Build the prediction list

```bash
cat > simu_geno_ldak_pred.list <<EOF
Quantitative1   $(pwd)/ldak_step1.step1.pheno1.loco.prs
Quantitative2   $(pwd)/ldak_step1.step1.pheno2.loco.prs
EOF
```

The **prediction list** tells GRAB where to find each trait’s LOCO PGS file. It uses the same format as REGENIE’s prediction list, with one trait per line and two columns. The first column gives the trait name and the second gives the file path. Here, `$(pwd)` expands to the full path of the current directory.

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

Pass GRAB the same phenotype file you used to train the LOCO PGS (see the [transformation table](#loco-pgs-scale)). GRAB fits the null models and tests the variants. With `--out spasqr_results`, it writes the summary statistics for each trait to `spasqr_results.<trait>.SPAsqr`.

## Output format

Each row gives the association results for one variant. With nine quantiles, the default output has 28 columns. The first 10 give variant details, quality control metrics, and the combined $p$-value. The next nine give the quantile-specific $p$-values (`LOG10P_tau`), and the last nine give the corresponding Z scores from the normal approximation (`Z_Norm_tau`).

GRAB reports all $p$-values as $-\log_{10}p$, so a larger value indicates stronger evidence of association. The genome-wide threshold $p < 5\times10^{-8}$ corresponds to `LOG10P > 7.30`. To recover the $p$-value, use `10^(-LOG10P)`. Using the supplied LOCO PGS and GRAB v2.0.0a9, the example below shows the rows for `SNP_1428` and `SNP_2170` in `spasqr_results.Quantitative1.SPAsqr`. The example rounds `LOG10P` columns to three decimal places and Z scores to two, with an explicit sign for positive Z scores. GRAB writes up to six significant digits and omits the leading plus sign.

```
CHROM  POS     ID        REF  ALT  MISS_RATE  ALT_FREQ  MAC   LOG10P_HWE  LOG10P_CCT
7      62000   SNP_1428  A    G    0          0.4624    4624  0.904       7.178
10     122000  SNP_2170  A    G    0          0.267     2670  0.714       5.640
```

```
LOG10P_tau0.1  LOG10P_tau0.2  LOG10P_tau0.3  LOG10P_tau0.4  LOG10P_tau0.5  LOG10P_tau0.6  LOG10P_tau0.7  LOG10P_tau0.8  LOG10P_tau0.9
5.682          7.823          7.705          7.058          6.497          6.103          5.846          5.741          5.827
6.374          6.140          5.181          4.184          3.491          3.200          3.258          3.480          3.434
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

### Use LOCO PGS from REGENIE as the offset
{: #regenie-instead-of-ldak-kvik }

To use LOCO PGS from REGENIE in place of LOCO PGS from LDAK-KVIK, run REGENIE step 1 on the same phenotype and covariate files. REGENIE writes both the LOCO PGS files and the prediction list, so this command replaces steps 2 and 3 above. Pass the resulting prediction list to GRAB with `--pred-list simu_geno_regenie_pred.list`.

```bash
# 2. Train the LOCO PGS with REGENIE (writes simu_geno_regenie_pred.list)
./regenie \
    --step 1 \
    --bed simu_geno \
    --phenoFile simu_geno_int.txt --phenoColList Quantitative1,Quantitative2 \
    --covarFile simu_geno.pheno   --covarColList MALE,PC1,PC2,PC3,PC4 \
    --bsize 1000 --threads 8 \
    --out simu_geno_regenie

# 3. Run SPAsqr with REGENIE's LOCO PGS
./grab2 --method SPAsqr \
    --bfile simu_geno \
    --pheno simu_geno_int.txt --pheno-name Quantitative1,Quantitative2 \
    --covar simu_geno.pheno   --covar-name MALE,PC1,PC2,PC3,PC4 \
    --pred-list simu_geno_regenie_pred.list \
    --spasqr-taus 0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9 \
    --threads 8 \
    --out spasqr_results
```

In REGENIE’s `.loco` files, chromosomes are rows and participants are columns. REGENIE joins `FID` and `IID` with an underscore. GRAB recognizes the format from the header.

LDAK-KVIK reports the LOCO PGS on the scale of the training phenotype, so GRAB uses the phenotype as supplied. REGENIE trains its LOCO PGS on standardized residuals after covariate adjustment. To match that scale, GRAB standardizes the phenotype and divides it by the residual standard deviation after covariate adjustment.

### Raw phenotypes (without RINT)

To skip RINT, train the LOCO PGS with LDAK-KVIK or REGENIE using `simu_geno.pheno`, then pass the same file to GRAB.

```bash
./grab2 --method SPAsqr \
    --bfile simu_geno \
    --pheno simu_geno.pheno --pheno-name Quantitative1,Quantitative2 \
    --covar simu_geno.pheno --covar-name MALE,PC1,PC2,PC3,PC4 \
    --pred-list simu_geno_ldak_pred.list \
    --spasqr-taus 0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9 \
    --threads 8 \
    --out spasqr_results
```

The table below summarizes how to choose the phenotype file and transformation option for analyses with or without RINT.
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

| Flag | Description |
| --- | --- |
| `--method SPAsqr` | Selects SPA<sub>SQR</sub>. |
| `--bfile` | PLINK 1 prefix. `--pfile` (PLINK 2), `--vcf`, and `--bgen` are also accepted; exactly one is needed. |
| `--pheno` | Phenotype file starting with `FID IID` or `IID` (`#FID`/`#IID` headers also work). |
| `--out` | Output prefix. |

Optional:

| Flag | Default | Description |
| --- | --- | --- |
| `--pred-list` | — | Path to the LOCO PGS prediction list. Omit this option to run GRAB without an offset. |
| `--pheno-transform` | depends on the LOCO PGS | Transformation GRAB applies to the trait: `int`, `standardize`, or `raw` (none). Defaults to `raw` with an LDAK-KVIK LOCO PGS and to `int` without `--pred-list`; always `standardize` with a REGENIE LOCO PGS. See also the [transformation table](#loco-pgs-scale). |
| `--pheno-name` | all trait columns | List of traits to test, comma-separated. |
| `--covar` | — | Covariate file; may be the same file as `--pheno`. |
| `--covar-name` | — | Covariate columns, comma-separated. |
| `--spasqr-taus` | `0.1,0.3,0.5,0.7,0.9` | Quantile levels to test (max 20). |
| `--spasqr-h-scale` | `3` | Bandwidth divisor in `h = IQR / k`. A larger divisor gives less smoothing. |
| `--output-z` | off | Adds the `Z_tau` columns derived from the quantile-specific $p$-values. |
| `--threads` | `1` | Number of threads. To avoid contention, use fewer threads than available CPU cores. |

SNP filters apply before association testing.

| Flag | Default | Description |
| --- | --- | --- |
| `--maf` | `1e-5` | Minimum minor allele frequency. |
| `--mac` | `10` | Minimum minor allele count. |
| `--geno` | `0.1` | Maximum per-variant missingness. |
| `--extract` | — | File of variant IDs to test, one per line. |
| `--chr` | all autosomes | Chromosomes to test, comma-separated. |
