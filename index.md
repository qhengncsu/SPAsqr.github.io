---
layout: default
title: Overview
nav_order: 1
description: "SPAsqr: saddlepoint-approximated smoothed quantile regression for biobank-scale GWAS."
permalink: /
---

# **SPA<sub>SQR</sub>**

SPA<sub>SQR</sub> applies smoothed quantile regression to test genetic variants for association with quantitative traits in biobank-scale studies. It is offered as the `SPAsqr` method as part of our GWAS software [**GRAB**](https://github.com/GeneticAnalysisinBiobanks/GRAB), a single C++ executable for Linux, macOS, and Windows. GRAB supports several genotype formats, including PLINK 1 (BED), PLINK 2 (PGEN), BGEN, VCF, and BCF2.

## What is quantile regression GWAS?

Linear GWAS tests whether a variant is associated with the mean of a quantitative trait. Quantile regression (QR) GWAS tests for association at different quantiles of the trait distribution.

Looking across quantiles can reveal effects that vary in magnitude or direction. For example, a variant may have a stronger effect at the upper quantiles than near the median. QR GWAS can be more powerful than linear GWAS for such heterogeneous signals. QR GWAS is also generally less sensitive to monotonic transformations of the trait than linear GWAS, such as rank-based inverse normal transformation.

Several mechanisms could lead to effect size heterogeneity across quantiles.

- **Gene–environment interactions.** The effect of a variant may vary with sex, age, socioeconomic conditions, or lifestyle factors.
- **Gene–gene interactions (epistasis).** A variant may interact with another locus or with an individual’s broader polygenic background.
- **Nonlinear biological effects.** A variant with a multiplicative effect may change a trait by the same percentage across its range, producing a larger absolute change at higher trait values.

Which mechanisms explain the heterogeneity pattern at a given locus remains an open question. However, heterogeneous signals appear common across quantitative traits, and associations detected by QR GWAS can replicate across populations at rates comparable to those observed for linear GWAS.

SPA<sub>SQR</sub> is designed for QR GWAS and can detect many associations that linear GWAS misses. At loci detected by both methods, SPA<sub>SQR</sub> can also provide stronger evidence of association. Its quantile-specific Z scores show how the direction and strength of association vary across the trait distribution. SPA<sub>SQR</sub> also offers a Wald test that assesses whether the effect sizes differ across quantiles.

## Why SPA<sub>SQR</sub>?

- **Association across quantiles.** SPA<sub>SQR</sub> tests for association at several quantiles and combines their $p$-values into one $p$-value per variant using the Cauchy combination test. 
- **Rare variants.** SPA<sub>SQR</sub> implements saddlepoint approximation to provide calibrated $p$-values for rare variants.
- **Relatedness.** SPA<sub>SQR</sub> uses leave-one-chromosome-out (LOCO) polygenic scores (PGS) as an offset to control for relatedness. An optional sparse genetic relationship matrix (GRM) provides further variance calibration.
- **Power.** SPA<sub>SQR</sub> leverages convolution smoothing which improves power compared with non-smooth quantile regression.
- **Speed.** SPA<sub>SQR</sub> is a multithreaded C++ implementation with computational efficiency comparable to popular GWAS software such as REGENIE and LDAK-KVIK.

![Regional association plots and quantile-specific effects for HbA1c and weight in the Mexico City Prospective Study](docs/assets/images/mcps_hba1c_weight.png)

## Pipeline

1. **Workflow 1 — LOCO PGS + SPA<sub>SQR</sub>.** For cohorts with mild relatedness, we first train the LOCO PGS with [LDAK-KVIK](https://dougspeed.com/ldak-kvik/) or [REGENIE](https://rgcgithub.github.io/regenie/). Then, we use the LOCO PGS as an offset in fitting null QR models. Finally, we use the residuals from the null QR models to perform GWAS in a score test framework.

2. **Workflow 2 — LOCO PGS + GRM + SPA<sub>SQR</sub>.** For cohorts with strong relatedness, in addition to the steps of Workflow 1, we may incorporate a sparse genetic relationship matrix (GRM) to further calibrate the variance of the score statistic. To achieve this, we may compute a sparse GRM with [PLINK 2](https://www.cog-genomics.org/plink/2.0/) and supply the GRM file to GRAB with the option `--sp-grm-plink2`. For admixed cohorts, we recommend against supplying a GRM because the GRM will be confounded with population structure.

3. **Effect-size estimation (optional).** To estimate the effect size of selected variants, run GRAB with `--spasqr-mode wald`. The Wald mode also provides standard errors and tests whether the effect size is different across quantiles.

## Where to go next

- [Installation]({{ site.baseurl }}/docs/installation.html) 
- [Workflow 1: LOCO PGS + SPA<sub>SQR</sub>]({{ site.baseurl }}/docs/workflow-1.html)
- [Workflow 2: LOCO PGS + GRM + SPA<sub>SQR</sub>]({{ site.baseurl }}/docs/workflow-2.html)
- [Effect-size estimation]({{ site.baseurl }}/docs/effect-size-estimation.html) 
- [FAQ]({{ site.baseurl }}/docs/faq.html)

## Turning the tutorial into an AI agent
{: #ai-agents-and-llms-can-help-you }

This tutorial may be supplied to an AI agent as a step-by-step guide (or "context"), to running SPA<sub>SQR</sub>. For instance, one may give Claude Code/Codex the tutorial URL, and they will leverage the information in this tutorial to install the software and nail every detail in running an SPA<sub>SQR</sub> analysis. This is a simple way to minimize friction when using SPA<sub>SQR</sub> for your own research.

We welcome bug reports and suggestions at heng.qiang6@gmail.com to further improve the quality of our software.
