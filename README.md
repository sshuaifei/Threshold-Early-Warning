# A Threshold Early-Warning Framework for Disease Progression in Biopsy-Graded Diseases

**Yunfei Tang, Tuyu Han and Wenyuan Sun**

This repository contains the R code for the simulation study and the application to primary biliary cholangitis (PBC). The framework estimates a grading threshold for grade assignment and a cross-grade threshold for risk stratification within each grade. The two estimation procedures are coupled through a common misclassification assumption.

The [four main tables](tables/main/), [five supplementary tables](tables/supplement/) and [two figures](figures/) are included. The [reproducibility guide](docs/reproducibility.md) describes the simulation design, data source, archived estimates and full analysis.

## Reproduce the manuscript results

The analysis was tested with R 4.5.0, the R package [survival](https://CRAN.R-project.org/package=survival) 3.8-3 and Ghostscript 10.05.1. If needed, run `install.packages("survival")` in R. Install [Ghostscript](https://ghostscript.com/releases/gsdnld.html) for figure export.

From the directory containing `run_all.R`, run the following commands in a terminal.

```sh
Rscript run_all.R report
Rscript verify.R
```

On Windows, `run_report.cmd` runs both commands. In RStudio, open the repository as the working directory and run `source("run_all.R", encoding = "UTF-8")` to generate the report.

The report uses archived simulation results and fitted thresholds. It loads `survival::pbcseq` locally, reconstructs the ten patient-level folds and reapplies the corresponding training thresholds. It then recalculates grade assignment, early-warning status and three-year risks. It does not simulate new cohorts or refit the threshold models.

New files are written to `outputs/report/`. The verification script compares the nine tables with the reference CSV files and checks the numerical calculations, figure data and exported files. The results are recorded in `outputs/report/verification.csv`.

## Tables and figures

| Manuscript item | Content |
| --- | --- |
| [Table 1](tables/main/Table_1.csv) | Bias, RMSE, sensitivity range width and truth inclusion for grading thresholds |
| [Table 2](tables/main/Table_2.csv) | Cross-grade sensitivity range widths and availability of point estimates |
| [Table 3](tables/main/Table_3.csv) | Cross-grade thresholds in the risk-layer validation with prespecified change points |
| [Table 4](tables/main/Table_4.csv) | Threshold estimates, sensitivity ranges and estimability in the PBC cohort |
| [Table S1](tables/supplement/Table_S1.csv) | Changes in grade assignment |
| [Table S2](tables/supplement/Table_S2.csv) | Changes in early-warning status |
| [Table S3](tables/supplement/Table_S3.csv) | Threshold estimates at all 54 points of the PBC sensitivity grid |
| [Table S4](tables/supplement/Table_S4.csv) | Grade and early-warning distributions |
| [Table S5](tables/supplement/Table_S5.csv) | Three-year risks in the full cohort and in out-of-fold validation |
| [Figure 1](figures/Figure_1.pdf) | Relative RMSE reductions for grading and cross-grade thresholds |
| [Figure 2](figures/Figure_2.pdf) | Sensitivity of the estimated thresholds to the misclassification magnitude used in estimation |

## Run the analysis from the beginning

```sh
Rscript run_simulation.R plan
Rscript run_all.R full 100 1
```

The first command lists the scenarios without fitting models. The second runs 100 repetitions per scenario with one worker, refits the PBC models and exports new results to `outputs/full/`. This takes substantially longer than report mode. The [guide](docs/reproducibility.md#simulation-study) explains why the number of requested estimates in Table 2 may differ between the archived and full runs.

## Data and licensing

The PBC analysis uses the [sequential PBC data](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/pbcseq.html) distributed with the R package `survival`. The repository contains fitted thresholds and aggregate PBC results. Patient records, individual decisions and fitted-model caches are excluded.

The original code and accompanying documentation are available under the [MIT License](LICENSE). Third-party software and data retain their own terms. See [data and software references](docs/reproducibility.md#data-and-software-references) and [citation metadata](CITATION.cff).
