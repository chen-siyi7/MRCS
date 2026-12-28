# Reproduction guide

Run all commands from the repository root. Use a separate working copy for reruns, since the simulation and application drivers write new CSV files. For the offline checks and an example of fitting the model, see the [main README](../README.md).

## Simulation comparisons

The first two commands check variance calculations and the treatment of sampling-error correlation. The remaining commands regenerate the score, heteroscedasticity, overlap and fit-count comparisons. Use the same R and package versions as the original run for exact numerical comparisons.

```sh
Rscript --vanilla analysis/check_variance.R
Rscript --vanilla analysis/check_adjustment.R
Rscript --vanilla analysis/check_score_inference.R 5000 3
Rscript --vanilla analysis/check_architectures.R 1000 4
Rscript --vanilla analysis/check_overlap.R 5000 4
Rscript --vanilla analysis/check_winner_fits.R 4
```

The four overlap blocks share inputs. Run them in order. The dominance and profile scripts then compare procedures on paired draws and fresh designs. Block 3 of the profile script examines nearly coincident roots and a small remaining denominator.

```sh
for block in 1 2 3 4; do
  Rscript --vanilla analysis/check_joint.R 1000 4 "$block"
done
Rscript --vanilla analysis/check_dominance.R 1000 4
for block in 1 2 3; do
  Rscript --vanilla analysis/check_profile.R 1000 4 "$block"
done
Rscript --vanilla analysis/check_turning_math.R
```

To generate the LaTeX tables from either the stored results or a full rerun, use Python 3 with assertions enabled. The scripts write the panels for Tables S8–S10 at the repository root and detailed grids in `output/details/`.

```sh
python3 analysis/report_overlap.py
python3 analysis/report_dominance.py
python3 analysis/report_profile.py
python3 analysis/report_turning.py
```

The following checks also use the application inputs described below. The finite-sample comparison uses the retained LDL variants to calibrate one design. The profile check verifies fallback behavior in the applications. The last command replays the four robustness scenarios in Tables 3 and S1.

```sh
Rscript --vanilla analysis/check_finite_projection.R
Rscript --vanilla analysis/check_profile_math.R
Rscript --vanilla analysis/reproduce_examples.R --robustness
```

## Original studies

For a fresh extraction, configure `OPENGWAS_JWT` in your local R environment. Keep the token out of source files and version control. These calls require access to [IEU OpenGWAS](https://api.opengwas.io/).

```sh
Rscript analysis/rerun_opengwas.R
Rscript analysis/rerun_thresholds.R
```

The first script prints the output directory containing harmonized inputs and a comparison with the original fits. Set the environment variable `MRCS_ORIGINAL` to that directory before running the Table 4 refit. The default points to the original extraction in the companion archive. Passing that extraction directory as the sole argument to `analysis/rerun_opengwas.R` runs the original comparison offline.

## Independent discovery

The [study design](data/european/design.csv) pairs Million Veteran Program discovery with Pan-UK Biobank European-ancestry exposures and FinnGen R5 outcomes. The [source manifest](data/european/provenance.csv) lists file names, URLs, ancestry and checksums. Obtain the files from the original providers under their terms. For BMI and systolic blood pressure, extract the named member of the dbGaP archive. Use the EUR reference panel and PLINK 1.9 for clumping.

Set `INPUTS` to the source directory, `WORK` to a scratch directory, `EUR` to the PLINK reference prefix and `PLINK` to the PLINK executable.

```sh
for pair in bmi_t2d tg_chd ldl_chd hdl_chd sbp_stroke; do
  python3 evidence/analysis/extract_european.py screen "$pair" --inputs "$INPUTS" --work "$WORK"
  python3 evidence/analysis/extract_european.py extract "$pair" --inputs "$INPUTS" --work "$WORK" --panel "$EUR" --plink "$PLINK"
done
Rscript --vanilla evidence/analysis/harmonize_european.R
Rscript --vanilla evidence/analysis/run_applications.R evidence/data/european
Rscript --vanilla evidence/analysis/check_influence.R evidence/data/european
Rscript --vanilla analysis/table4.R
```

Discovery precedes clumping. The scripts require unique compatible variants in both estimation studies. Within a draw, filtered RIVW and MRCS use the same variants. The leave-one-out check holds the first draw's randomization values fixed for all remaining variants.

The earlier BioBank Japan discovery analyses use [separate study identifiers](data/application_design.csv). To repeat those comparisons, run `Rscript evidence/analysis/fetch_applications.R` in an authenticated OpenGWAS session. Then run the application and influence scripts without the directory argument.
