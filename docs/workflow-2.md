---
layout: default
title: "Workflow 2: LOCO PGS + GRM + SPA<sub>SQR</sub>"
nav_order: 4
description: "End-to-end recipe for running SPAsqr with a LOCO PGS and a sparse GRM."
has_children: false
---

# **Workflow 2: LOCO PGS + GRM + SPA<sub>SQR</sub>**

When many participants are closely related, the LOCO score alone may leave the association tests poorly calibrated. With REGENIE scores, which are usually less predictive, the type I error rate can remain inflated. With LDAK-KVIK scores, the test statistics can be too small. Here we use a **sparse genetic relationship matrix (GRM)** to adjust the variance of the score statistic. For admixed cohorts, we recommend omitting the GRM because population structure can confound estimates of relatedness.

## Association analysis
{: #complete-pipeline }

Start with the transformed traits and prediction list from steps 1–3 of [Workflow 1]({{ site.baseurl }}/docs/workflow-1.html). Two steps remain.

### 4. Build the sparse GRM

```bash
./plink2 \
    --bfile simu_geno \
    --maf 0.01 \
    --make-grm-sparse 0.05 \
    --threads 8 \
    --out simu_geno
```

Use a PLINK 2 build that supports `--make-grm-sparse` (late 2025 or later). Here, `--maf 0.01` selects variants with a minor allele frequency of at least 1%. The `0.05` cutoff keeps the matrix sparse by dropping small relatedness coefficients.

PLINK 2 writes the matrix to `simu_geno.grm.sp` and the participant IDs to `simu_geno.grm.id`. Each row of `.grm.sp` contains two participant indices and their relatedness coefficient. Indices start at zero. For example, `3 0` refers to the fourth and first participants in `.grm.id`.

```
$ head simu_geno.grm.sp
0   0   1.0024
1   1   0.9981
2   2   1.0107
3   0   0.5012
4   3   0.2503
```

### 5. Run SPA<sub>SQR</sub> with the GRM

Pass the matrix to GRAB with `--sp-grm-plink2`. Use the same phenotype, covariates, and LOCO scores as in Workflow 1.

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

## Other options

### REGENIE instead of LDAK-KVIK

If you trained the scores with REGENIE, use `--pred-list simu_geno_regenie_pred.list` in step 5.

### GRM from other tools: `--sp-grm-grab`

For a GRM indexed by participant IDs, replace `--sp-grm-plink2 simu_geno.grm.sp` in step 5 with `--sp-grm-grab simu_geno.grm.grab`.

```
$ head simu_geno.grm.grab
IID1    IID2     VALUE
IID_0   IID_0   1.0024
IID_1   IID_1   0.9981
IID_3   IID_0   0.5012
IID_4   IID_3   0.2503
```

Use a tab-delimited file with the header `IID1 IID2 VALUE`. The IDs must match those in the `.fam` file, so a separate `.grm.id` file is unnecessary. Include the diagonal entries and list each related pair once. GRAB fills in the symmetric entries and treats any unlisted pair as zero.
