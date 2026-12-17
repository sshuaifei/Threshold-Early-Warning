# Reproducibility guide

## Running individual analyses

Run commands from the repository root. The [main instructions](../README.md) describe the required software.

| Command | Result |
| --- | --- |
| `Rscript export_tables.R` | Rebuild all nine CSV tables and the figure data without Ghostscript |
| `Rscript render_figures.R` | Draw Figures 1 and 2 from the archived estimates |
| `Rscript run_application.R report` | Recalculate the PBC results using the archived thresholds |
| `Rscript run_simulation.R plan` | Write the simulation designs without generating cohorts |
| `Rscript run_simulation.R full 100 1` | Run the simulation study and export Tables 1–3 and Figure 1 |
| `Rscript run_application.R full` | Refit the PBC models and export Table 4, Tables S1–S5 and Figure 2 |
| `Rscript run_all.R full 100 1` | Run both analyses and produce the combined report |

The last two numeric arguments specify the number of repetitions per scenario and the number of workers. Standalone full runs use `outputs/simulation/` and `outputs/application/`. The combined run uses the same working directories and places the combined tables, figures and summaries in `outputs/full/`. Use the combined run or the two standalone commands. To repeat an application fit, move any existing `outputs/application/` directory or supply a fresh directory to the standalone command.

A simulation can resume from its checkpoints when the configuration, scenario list, source files, R version and survival version match. A full run may save patient-level records in local model objects. Keep `outputs/` private. The supplied [Git ignore rules](../.gitignore) exclude this directory.

## Simulation study

The [simulation code](../R/simulation/) implements 22 main scenarios and 10 risk-layer validation scenarios. The main simulation has no independently specified true cross-grade threshold. The risk-layer validation generates events using prespecified change points.

The Naive method sets the misclassification magnitude used in estimation to zero. The corrected benchmark uses the generating magnitude and the specified direction parameter. The sensitivity grid comprises 0, 0.20 and 0.45. Only these three values contribute to the reported sensitivity ranges.

[Archived simulation results](../results/archive/simulation/) include replicate records for the original and sample-size batches. The eight additional robustness scenarios have aggregate comparisons and completion records only. A new simulation produces its own replicate records.

In six main scenarios, the original runs did not request a corrected cross-grade point estimate at the generating magnitude. Table 2 marks these entries as **NR**. All six scenarios contributed 100 complete sensitivity ranges each. The full driver requests the additional estimates and reports their actual availability. A new run can therefore differ from the archived report.

Bias and RMSE use paired evaluable repetitions. Relative RMSE reduction is 100 times the difference between Naive and corrected RMSE divided by Naive RMSE. Positive values favour correction. Truth inclusion is the proportion of evaluable sensitivity ranges containing the prespecified value. The two identifiable sets describe sensitivity to the assumed misclassification magnitude. Their numerical approximations do not quantify confidence interval coverage.

## PBC application

The [application code](../R/application/) reads 1,945 visits from 312 patients directly from `survival::pbcseq`. It retains the original input precision for age. The UK-PBC risk score is standardised using baseline measurements. During ten-fold validation, each training sample supplies its own preprocessing parameters.

The [threshold archive](../results/archive/application/) contains three files.

| File | Use |
| --- | --- |
| `cohort_thresholds.csv` | Full-cohort fits at 0, 0.20 and 0.53 |
| `fold_thresholds.csv` | Training thresholds for the Naive and anchored corrected analyses in each fold |
| `grid_thresholds.csv` | Thresholds at 54 points from 0 to 0.53 in increments of 0.01 |

The fold assignment uses seed 20261108. Report mode reconstructs the folds and applies the saved rules to the held-out patients. Full mode estimates the thresholds within each training fold. Both modes evaluate the three-year risk of death or liver transplantation.

In Tables S1 and S2, rows denote Naive classifications and columns denote corrected classifications. Marginal counts are given in Table S4. Patients with an unavailable cross-grade threshold retain an unavailable warning status.

Table S5 reports the full cohort, each method's own grades and jointly comparable patients. The last group comprises patients classified in the same grade with an estimable cross-grade threshold under both methods. The risk difference is the risk at or above the threshold minus the risk below it. The between-method contrast uses the unrounded Naive risk difference minus the corrected risk difference. Columns ending in `_pp` are in percentage points.

## Output and verification

The report writes tables to `outputs/report/tables/`, figures to `outputs/report/figures/` and numerical summaries to `outputs/report/summaries/`. The latter directory includes the figure data, external anchoring calculations and R session information. CSV files retain more digits than the printed tables.

The [verification script](../verify.R) checks likelihood gradients against central differences, misclassification matrices, scenario order, table contents, classification totals, estimability and risk contrasts. It also checks both figure datasets and the presence of PDF, EPS and PNG files. These checks validate the archived report. A full simulation and a complete refit are separate computations.

The [graphics code](../R/common/) draws both figures in R. Ghostscript embeds fonts in PDF files and converts EPS text to outlines. If the executable is unavailable on the search path, set the environment variable `R_GSCMD` to its full path before running the scripts.

## Data and software references

- R Core Team. *R: A Language and Environment for Statistical Computing*. R Foundation for Statistical Computing, Vienna, Austria. [R Project](https://www.R-project.org/).
- Therneau TM. *A Package for Survival Analysis in R*. R package version 3.8-3, 2024. [CRAN](https://CRAN.R-project.org/package=survival).
- Therneau TM, Grambsch PM. *Modeling Survival Data: Extending the Cox Model*. Springer, 2000.
- [Mayo Clinic Primary Biliary Cirrhosis, sequential data](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/pbcseq.html). See `help("pbcseq", package = "survival")` for variable definitions and the original data references.

The tested version of `survival` declares LGPL version 2 or later. A [copy of the version 2 license](SURVIVAL_DATA_LICENSE.txt) is included for reference. The repository does not redistribute the R package, the underlying PBC dataset or Ghostscript.
