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
