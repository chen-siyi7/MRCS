# MRCS: Mendelian Randomization with Corrected Scores

Code and manuscript for *A Rerandomized Corrected-Score Estimator for Mendelian
Randomization with Winner's Curse and Weak Instruments*.

This repository implements a two-sample Mendelian randomization estimator that removes
winner's-curse and weak-instrument attenuation bias **jointly**, using a
rerandomization-based post-selection correction together with a corrected
estimating equation. For inference under between-instrument effect
heterogeneity it pairs the point estimate with a Cochran-*Q* overdispersion
(heterogeneity-robust) standard error. The repository also contains the
simulation that establishes the identifiability limit of mixture-based
pleiotropy correction on two-sample summary statistics.

> **A note on naming.** The recommended estimator is the rerandomized
> corrected score, denoted **RIVW** (rerandomized inverse-variance weighting)
> in the code and manuscript, with a Cochran-*Q* heterogeneity-robust standard
> error (`est_rivw_Q`). **MRCS** refers specifically to the optional
> location-shift *mixture* extension (`est_mrcs_v2`), which the paper shows is
> not identified for polygenic exposures and does not recommend in that
> setting. The repository is named MRCS after the overall corrected-score
> framework.

## Repository layout

```
R/            estimators, simulation drivers, applications, plotting
manuscript/   main text and supplement (.tex and compiled .pdf)
figures/      figures used in the manuscript (.pdf and .png)
results/      simulation result tables (.csv) consumed by the manuscript
```

## R code

| File | Purpose |
|------|---------|
| `R/mrcs_core.R` | Core estimators: `est_ivw_naive`, `est_rivw` (corrected score), `est_rivw_Q` (heterogeneity-robust, recommended), `est_mrcs_v2` (mixture extension), `est_mixie` (wrapper for the mixIE package), and the rerandomization/filter helpers. All other scripts source this. |
| `R/run_mrcs.R` | Main simulation (scenarios S0, P1–P8) → `results/main_results.csv`. |
| `R/run_winners_curse.R` | Winner's-curse study across instrument strength → `results/winners_curse.csv`. |
| `R/run_power_study.R` | Power and type-I error → `results/power_all_methods.csv`. |
| `R/sim_heterogeneity.R` | Identifiability/heterogeneity simulation and `figures/heterogeneity.pdf`. |
| `R/run_application.R` | Two real-data analyses via IEU OpenGWAS (LDL→CHD, BMI→T2D). |
| `R/diagnose_activation.R` | Dissects mixture guard activation on the applications. |
| `R/make_all_plots.R` | Builds the RMSE, power, and winner's-curse figures. |

## Reproducing the results

### Dependencies

```r
install.packages(c("remotes"))
remotes::install_github("MRCIEU/TwoSampleMR")   # instrument extraction + harmonization
remotes::install_github("ZhaotongL/mixIE")       # mixIE comparator
```

The simulations use only base R. The applications additionally require a free
OpenGWAS token (https://api.opengwas.io); set it before running:

```r
Sys.setenv(OPENGWAS_JWT = "your_token_here")
```

### Simulations and figures

```sh
cd R
Rscript run_mrcs.R            # -> ../results/main_results.csv
Rscript run_winners_curse.R  # -> ../results/winners_curse.csv
Rscript run_power_study.R    # -> ../results/power_all_methods.csv
Rscript sim_heterogeneity.R  # -> ../results/heterogeneity_sim.csv, ../figures/heterogeneity.pdf
Rscript make_all_plots.R     # -> ../figures/{rmse,power,winners_curse}.pdf
```

### Applications

```sh
cd R
Rscript run_application.R    # pulls from OpenGWAS, writes per-analysis CSVs
```

Datasets (IEU OpenGWAS IDs): LDL cholesterol `ieu-a-300`, coronary heart
disease `ieu-a-798`, body mass index `ieu-b-40`, type 2 diabetes
`ebi-a-GCST006867` (unadjusted for body mass index).

## Data availability

All analyses use publicly available GWAS summary statistics accessed through
the IEU OpenGWAS database (https://gwas.mrcieu.ac.uk). No individual-level data
are used.

## Building the manuscript

```sh
cd manuscript
pdflatex MRCS_main.tex
pdflatex MRCS_supplement.tex
pdflatex MRCS_main.tex        # resolve cross-references (xr)
pdflatex MRCS_supplement.tex
pdflatex MRCS_main.tex
```

## License

Released under the MIT License; see `LICENSE`.
