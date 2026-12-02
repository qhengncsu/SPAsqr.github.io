# Documentation for SPA<sub>SQR</sub>

SPA<sub>SQR</sub> is a [GRAB](https://github.com/GeneticAnalysisinBiobanks/GRAB) method for GWAS of quantitative traits. It tests variants at several quantiles, uses a saddlepoint approximation to calibrate rare-variant tests, and combines the quantile-specific $p$-values into one result per variant.

The [tutorial](https://qhengncsu.github.io/SPAsqr.github.io/) includes installation instructions, example data, commands, and output formats.

1. **Train LOCO scores** with LDAK-KVIK or REGENIE. For cohorts with strong relatedness, you can add a sparse GRM from PLINK 2 (`--make-grm-sparse`) or GCTA.
2. **Test variants** with `grab2 --method SPAsqr`. GRAB fits a null model per chromosome with the LOCO score as an offset. The smoothing bandwidth is `IQR(Y - PGS) / k`, with `k = 3` by default (`--spasqr-h-scale`). Each trait has its own output file with quantile-specific results (`LOG10P_tau`, `Z_Norm_tau`) and a combined test (`LOG10P_CCT`).
3. **Estimate effect sizes** for selected variants with `--spasqr-mode wald`. Wald mode also tests whether the effects differ across quantiles.
