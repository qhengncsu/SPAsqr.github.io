---
layout: default
title: FAQ
nav_order: 6
description: "Frequently asked questions about SPAsqr."
has_children: false
---

# **Frequently asked questions**

## Data input and missing values

### How does GRAB handle missing phenotypes and covariates?
{: #how-does-grab-represent-and-handle-missing-phenotype-and-covariate-values }

GRAB reads blank cells, `NA`, `na`, `NaN`, `nan`, `.`, and `-` as missing.

- **Phenotypes.** If a participant is missing one trait, GRAB skips that participant for that trait only. Missing phenotypes are never imputed.
- **Covariates.** GRAB fills missing values with the column mean. An entirely missing column produces an error.

---

## Workflow

### Which `--pheno-transform` should I use?

With a LOCO PGS, use the same phenotype file and covariates you used for training. For example, if you trained on `simu_geno_int.txt`, pass that file to GRAB and leave `--pheno-transform` unset.

- **LDAK-KVIK.** The scores use the training phenotype scale. GRAB defaults to `raw`. You can override this setting.
- **REGENIE.** The scores use standardized residuals. GRAB rescales the phenotype automatically and warns if it has to override a setting other than `standardize`.
- **No LOCO PGS.** GRAB applies RINT by default. Use `--pheno-transform raw` to keep the original scale.

The [transformation table]({{ site.baseurl }}/docs/workflow-1.html#loco-pgs-scale) lists the file and option for each case.
