---
layout: default
title: Overview
nav_order: 1
description: "SPAsqr: saddlepoint-approximated smoothed quantile regression for biobank-scale GWAS."
permalink: /
---

# **SPA<sub>SQR</sub>**

SPA<sub>SQR</sub> tests genetic variants for association with quantitative traits at biobank scale. Run it with `grab2 --method SPAsqr` in [GRAB](https://github.com/GeneticAnalysisinBiobanks/GRAB), available for Linux, macOS, and Windows.

## What is quantile regression GWAS?

Linear regression estimates a variant’s effect on the mean of a trait. Quantile regression (QR) estimates its effect at different points in the trait distribution. Take blood glucose as an example. A variant might shift the 90th percentile substantially while barely moving the median. An average alone would tell us little about that difference. Differences across quantiles can also suggest subgroup effects worth investigating. Rank-based QR tests can be less sensitive to transformations that preserve the order of trait values, such as a rank-based inverse normal transformation.

## Why SPA<sub>SQR</sub>?

- **Association test.** Tests each quantile and combines the $p$-values into one per variant using the Cauchy combination test.
- **Rare variants.** A saddlepoint approximation calibrates $p$-values for rare variants.
- **Relatedness.** Leave-one-chromosome-out (LOCO) polygenic scores (PGS) account for relatedness. A sparse genetic relationship matrix (GRM) can further calibrate the score test.
- **Power.** Convolution smoothing improves power over unsmoothed quantile regression.
- **Speed.** The multithreaded C++ implementation has runtimes comparable to REGENIE and LDAK-KVIK.

![SPASQR association results for glucose in UK Biobank](docs/assets/images/glu_combined_leadb.png)

## Pipeline

[Install GRAB and the tools for your workflow]({{ site.baseurl }}/docs/installation.html).

1. **[Workflow 1 — LOCO PGS]({{ site.baseurl }}/docs/workflow-1.html).** For mild relatedness, train LOCO scores with [LDAK-KVIK](https://dougspeed.com/ldak-kvik/) or [REGENIE](https://rgcgithub.github.io/regenie/). GRAB fits the null QR models with these scores as offsets, then uses the residuals to test each variant.
2. **[Workflow 2 — LOCO PGS and sparse GRM]({{ site.baseurl }}/docs/workflow-2.html).** For strong relatedness, add a sparse GRM to adjust the variance of the score statistic. Build it with [PLINK 2](https://www.cog-genomics.org/plink/2.0/) and pass it to GRAB with `--sp-grm-plink2`. For admixed cohorts, we recommend omitting the GRM because population structure can confound estimates of relatedness.
3. **[Effect-size estimation]({{ site.baseurl }}/docs/effect-size-estimation.html) (optional).** For selected variants, use `--spasqr-mode wald` to estimate effects and standard errors at each quantile and test whether the effects differ across quantiles.

## Getting help
{: #ai-agents-and-llms-can-help-you }

See the [FAQ]({{ site.baseurl }}/docs/faq.html) for questions about missing data and phenotype transformations. To run the tutorial with Claude Code or Codex, give it the tutorial URL and ask it to install GRAB and run the examples.

Send bug reports and suggestions to heng.qiang6@gmail.com.
