---
layout: default
title: "Workflow 2: LOCO PGS + GRM + SPA<sub>SQR</sub>"
nav_order: 4
description: "End-to-end recipe for running SPAsqr with a LOCO PGS and a sparse GRM."
has_children: false
---

# **Workflow 2: LOCO PGS + GRM + SPA<sub>SQR</sub>**

In cohorts with strong relatedness, a LOCO PGS offset alone may leave the tests poorly calibrated. REGENIE’s LOCO PGS is usually less predictive than LDAK-KVIK’s, and the type I error rate can remain inflated. With LDAK-KVIK’s LOCO PGS, the adjustment can instead deflate the test statistics.

To further improve the calibration of our tests in the presence of strong relatedness, we include a **sparse genetic relationship matrix (GRM)** when estimating the variance of the score statistic under the null hypothesis. The matrix records how closely each pair is related. GRAB uses these pairwise coefficients to adjust the variance estimate, which helps correct both inflation and deflation of the association test. For admixed cohorts, we recommend omitting the GRM because population structure can confound estimates of relatedness.

The example below builds a sparse GRM with PLINK 2 v2.0.0-b.1.5 (see [minimum version and installation instructions]({{ site.baseurl }}/docs/installation.html#external-tools)) and adds it to [Workflow 1]({{ site.baseurl }}/docs/workflow-1.html).

## Complete pipeline

Follow steps 1–3 of Workflow 1 to prepare the LOCO PGS. In steps 4 and 5, build the sparse GRM and include it in the association test.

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

# 4. Build the sparse GRM with PLINK 2
./plink2 \
    --bfile simu_geno \
    --maf 0.01 \
    --make-grm-sparse 0.05 \
    --threads 8 \
    --out simu_geno

# 5. Run SPAsqr with the LOCO PGS and the sparse GRM
./grab2 --method SPAsqr \
    --bfile simu_geno \
    --pheno simu_geno_int.txt --pheno-name Quantitative1,Quantitative2 \
    --covar simu_geno.pheno   --covar-name MALE,PC1,PC2,PC3,PC4 \
    --pred-list simu_geno_ldak_pred.list \
    --sp-grm-plink2 simu_geno.grm.sp \
    --spasqr-taus 0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9 \
    --threads 8 \
    --out spasqr_results
```

## Step by step

### 4. Build the sparse GRM

```bash
./plink2 \
    --bfile simu_geno \
    --maf 0.01 \
    --make-grm-sparse 0.05 \
    --threads 8 \
    --out simu_geno
```

We use `--maf 0.01` to build the GRM from common variants. The option `--make-grm-sparse 0.05` retains relatedness coefficients greater than or equal to 0.05 and sets the rest to zero.

PLINK 2 writes the matrix to `simu_geno.grm.sp` and the participant IDs to `simu_geno.grm.id`. Each row of `.grm.sp` contains two participant indices and their relatedness coefficient. The indices start at zero, so index $i$ refers to row $i+1$ in `.grm.id`.

```
# Illustrative .grm.sp rows
0   0   1.0024
1   1   0.9981
2   2   1.0107
3   0   0.5012      # consistent with full siblings or a parent and child
4   3   0.2503      # consistent with half siblings
```

These are estimated genetic relationship coefficients. The expected values are 0.5 for a parent and child or full siblings, 0.25 for half siblings, and 0.125 for first cousins. Several pedigree relationships can have the same expected value.

### 5. Run SPA<sub>SQR</sub> with the GRM

```bash
./grab2 --method SPAsqr \
    --bfile simu_geno \
    --pheno simu_geno_int.txt --pheno-name Quantitative1,Quantitative2 \
    --covar simu_geno.pheno   --covar-name MALE,PC1,PC2,PC3,PC4 \
    --pred-list simu_geno_ldak_pred.list \
    --sp-grm-plink2 simu_geno.grm.sp \
    --spasqr-taus 0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9 \
    --threads 8 \
    --out spasqr_results
```

Add `--sp-grm-plink2 simu_geno.grm.sp` to the command from Workflow 1. GRAB uses the sparse GRM to adjust the variance of each score statistic.

## Other options

### Use LOCO PGS from REGENIE as the offset
{: #regenie-instead-of-ldak-kvik }

To use LOCO PGS from REGENIE in place of LOCO PGS from LDAK-KVIK, train the LOCO PGS as described in [Workflow 1]({{ site.baseurl }}/docs/workflow-1.html#regenie-instead-of-ldak-kvik). In step 5, pass GRAB the REGENIE prediction list with `--pred-list simu_geno_regenie_pred.list` and use the sparse GRM from step 4.

### GRM from other tools: `--sp-grm-grab`

If you used another tool to build the GRM, you can supply a single text file with participant IDs using `--sp-grm-grab` in place of `--sp-grm-plink2`.

```
# Illustrative GRAB-format rows
IID1    IID2     VALUE
IID_0   IID_0   1.0024
IID_1   IID_1   0.9981
IID_3   IID_0   0.5012
IID_4   IID_3   0.2503
```

Use a tab-delimited file with the header `IID1 IID2 VALUE`. The IDs must match those in the `.fam` file, so a separate `.grm.id` file is unnecessary. Include the diagonal entries and list each related pair only once. GRAB fills in the symmetric entries and treats any unlisted pair as zero.

```bash
./grab2 --method SPAsqr \
    --bfile simu_geno \
    --pheno simu_geno_int.txt --pheno-name Quantitative1,Quantitative2 \
    --covar simu_geno.pheno   --covar-name MALE,PC1,PC2,PC3,PC4 \
    --pred-list simu_geno_ldak_pred.list \
    --sp-grm-grab simu_geno.grm.grab \
    --spasqr-taus 0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9 \
    --threads 8 \
    --out spasqr_results
```
