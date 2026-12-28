# Rerandomized IVW in two-sample Mendelian randomization

Analysis code for *Directional Pleiotropy or Effect Heterogeneity? Identification Limits for Rerandomized IVW in Two-Sample Mendelian Randomization* by Siyi Chen.

The paper asks how precisely we can estimate an association after selecting variants, and when that association has a causal interpretation. The variance correction leaves the RIVW slope unchanged. The one-sided mixture (MRCS) is a sensitivity analysis. A lower fitted slope alone cannot distinguish directional pleiotropy from heterogeneous causal effects.

## Start here

Run the commands from the repository root. These checks use base R and the supplied simulation and summary files. They run offline.

```sh
Rscript --vanilla analysis/matched_example.R
Rscript --vanilla analysis/table4.R --from-draws
Rscript --vanilla analysis/check_main_simulations.R
```

The [matched example](analysis/matched_example.R) fits the same simulated summaries under two causal explanations. It reports the slope, intervals and sensitivity bounds for the full set and a prespecified subset. The full-set slope is about 0.344. The [simulation check](analysis/check_main_simulations.R) compares variance and width ratios and counts how often one interval covers both causal targets.

The [Table 4 script](analysis/table4.R) checks three original analyses and five analyses with independent discovery. With `--from-draws` it uses [the original fits](data/table4_original_draws.csv) and [the independent-discovery fits](data/table4_new_draws.csv) to regenerate the medians and ranges and compare them with [the manuscript table values](data/table4_summary.csv). The fixed estimates in panel A come from the [original comparison](output/opengwas/20261210T083130Z/table4-comparison.csv).

Each analysis uses 250 seeds with the GWAS summaries held fixed. Minimum and maximum describe variation in selection. Confidence limits apply to one draw. Panel C summarizes the smallest upper bound on a nonnegative projected direct effect that would bring zero into each causal interval.

## Fit the methods

```r
source("analysis/projection.R")
d <- read.csv("data/revision_matched_pair.csv")
set.seed(20261213)
z <- rnorm(nrow(d))
fit <- with(d, fit_projection(x, y, sx, sy, noise = z, finite = TRUE))
fit$beta
fit$rms
fit$score
fit$finite
```

Supply exposure and outcome estimates (`x`, `y`) and their standard errors (`sx`, `sy`) in the same allele orientation and variant order. Reuse the same noise for paired comparisons. Each row of a returned confidence set is a connected interval. Retain infinite limits and separate components.

| Method | Implementation |
| --- | --- |
| RIVW Wald, moment, stabilized moment, full score and finite-sample sets | [projection.R](analysis/projection.R) |
| Overlap correction and dominant-variant hybrid | [projection.R](analysis/projection.R) and [compare_overlap.R](analysis/compare_overlap.R) |
| Original and refined profile intervals | [weak_profile.R](analysis/weak_profile.R) |
| Paired RIVW, filtered RIVW and MRCS | [shared.R](evidence/analysis/shared.R) and [archive](analysis/archive) |

The analysis uses `rho = 0` for independent study errors. For overlap, `rho` is the sampling-error correlation. If it comes from an independent calibration sample, supply its standard error in `rho_se`. See [check_adjustment.R](analysis/check_adjustment.R) for examples. The finite-sample construction assumes the Gaussian model and known variances described in the paper.

## Refit the applications

The repository includes simulated observations, study identifiers and derived results. The full refit uses variant-level inputs. Run these commands in the extracted companion code and data archive, or copy its `evidence/data/european/` and `output/opengwas/` inputs into the corresponding directories here.

```sh
Rscript --vanilla analysis/reproduce_examples.R
Rscript --vanilla evidence/analysis/run_applications.R evidence/data/european
Rscript --vanilla evidence/analysis/check_influence.R evidence/data/european
Rscript --vanilla analysis/table4.R
Rscript --vanilla evidence/analysis/plot_evidence.R
```

The first command checks the simulated example, refits the randomized estimators, verifies Table 4 and prints the worked intervals in Table S7B. The next two commands regenerate the independent-discovery fits and the single-variant omissions. Only the omissions and worked confidence intervals use the first draw alone. Use `--write-table4` on the Table 4 script to replace its three result files after refitting.

For fresh inputs, follow the [data preparation instructions](evidence/README.md). A live retrieval can differ from the archived release. The scripts check the original variant order and fits where relevant.

## Simulations and tables

R 4.4.1 was used for the analyses. The simulation drivers write to `data/`. Run them in a separate copy to preserve the supplied results. The first argument gives the number of repetitions and the second gives the number of workers for the following commands.

```sh
Rscript --vanilla analysis/replay_original_simulations.R 5000 4
Rscript --vanilla analysis/run_revision.R 5000 4
Rscript --vanilla evidence/analysis/run_simulations.R 5000 4
Rscript --vanilla evidence/analysis/plot_evidence.R --simulations-only
```

The original replay writes to `output/replayed-simulations/`. The plotting command regenerates Figure 1 and Figures S1 and S2. Figure S3 uses the application diagnostics from the full refit.

[Reproduction instructions](evidence/README.md) cover the remaining simulations, the numerical checks and Tables S8–S10. The scripts in [R](R) preserve the earlier interface from [commit 8fc2f88](https://github.com/chen-siyi7/MRCS/tree/8fc2f88ed9ade250805ddace2a9bc5594f147a5d). Use [analysis](analysis) for the revised paper.

## Dependencies

- The quick checks above use base R. The profile calculations use `pbivnorm`. The accelerated mixture fits use `Rcpp` and a C++ compiler.
- The original simulations use `mr.raps` (0.4.3). The scripts also support the optional `mr.divw` and `mixIE` comparators. To refit the simulated clusters, use [MR-Clust at 039ed85](https://github.com/cnfoley/mrclust/tree/039ed855bda28b76195222a8ddd2b7b5041b775b) and run `analysis/run_mrclust.R`.
- Plots use `ggplot2`, `patchwork`, `scales` and `withr`. The Python scripts use the Python 3 standard library.
- Fresh retrieval and harmonization use `ieugwasr`, `TwoSampleMR` and, for European discovery, PLINK 1.9.

The source code is available under the [MIT license](LICENSE).
