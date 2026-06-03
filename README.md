# MRCS: Mendelian Randomization with Corrected Scores

Code and manuscript for *A Rerandomized Corrected-Score Estimator for Mendelian
Randomization with Winner's Curse and Weak Instruments*.

## Repository layout

```
R/            estimators, simulation drivers, applications, plotting
manuscript/   main text and supplement (.tex and compiled .pdf)
figures/      figures used in the manuscript (.pdf and .png)
results/      simulation result tables (.csv) consumed by the manuscript
```

### Dependencies

```r
install.packages(c("remotes"))
remotes::install_github("MRCIEU/TwoSampleMR")   # instrument extraction + harmonization
remotes::install_github("ZhaotongL/mixIE")       # mixIE comparator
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
