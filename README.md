# Replication code for: Industrialization, rising adiposity, and increased human susceptibility to knee osteoarthritis

Replication code for the OA HeLP study of industrialization, adiposity, leptin, and knee osteoarthritis among the Orang Asli of Peninsular Malaysia.

Using cross-sectional data from 31 communities, we asked whether knee osteoarthritis (OA) was more common in more industrialized communities and how body fat mass and circulating leptin related to knee OA. We used a causal diagram to identify adjustment variables, then estimated each hypothesized effect separately using Bayesian generalized additive models and g-computation.

Three of the five primary models estimate the effects of community industrialization, fat mass, and circulating leptin on radiographic knee OA, one exposure at a time. The other two estimate the effect of industrialization on fat mass and the effect of fat mass on leptin. The secondary analyses repeat the three knee OA models with symptomatic knee OA as the outcome. The archive also includes two physical-activity sensitivity models and the simulation checks used to interpret the results.

## Try the example

The two examples below need only R. If you downloaded the archive as a ZIP file, extract it first. If you need to install R, use the installer for your operating system. [Download R](https://cran.r-project.org/)

Open a terminal in the folder containing this README. You can use the Terminal app or the Terminal tab in RStudio or Positron. If the terminal opens in another folder, type `cd` followed by a space and the path to the archive folder, in quotes. The shell commands below work in Bash or Zsh. On Windows, you can use Git Bash. Run `Rscript --version` in that terminal to check that it can find R.

`Rscript` comes with R. It runs the named `.R` file in a fresh R session and returns you to the terminal when it finishes. Run these two commands one at a time. They write CSV files to the `results` folder.

```sh
Rscript analysis.R
Rscript simulation-summary.R
```

The first command analyzes the included `example-visits.csv`, which contains 495 fictional visits from 488 people in 31 communities. The example was generated independently of participant records. It includes repeat visits, community-level industrialization, covariate missingness, and a smaller leptin sample. Open `results/table-1.csv` to see Table 1 for this fictional cohort. Use `Rscript make-example.R` to regenerate the same visit data.

The second command reads `simulation-repetitions.csv`, which contains the archived results of the paper’s simulation study. Open `results/simulation-summary.csv` to see the values reported in Supplementary Table S2, along with the results for the other simulation scenarios.

For access to the de-identified study data, contact the Orang Asli Health and Lifeways Project (OA HeLP) at orang.asli.health@gmail.com. OA HeLP reviews requests in consultation with participating communities. To run the analyses on approved study data, replace `example-visits.csv` with the path to your visit-level CSV and use a separate output folder, such as `study-results`, throughout that run. The header of `example-visits.csv` lists the 18 fields the analysis uses. For a participant with repeat visits, the code keeps the visit with the most nonmissing values across those fields. Ties go to the earliest visit.

## Install the model software

The study used R 4.6.1 and CmdStan 2.38.0. CmdStan fits the Bayesian models and needs a C++ compiler and build tools. Install the tools for your operating system before continuing. [Stan installation instructions](https://mc-stan.org/install/#prerequisite-c17-toolchain)

The block below is R code. To run it, type `R` in the terminal you opened in the archive folder, or use the R console in RStudio or Positron with the archive folder set as its working directory. The first four lines install the package versions recorded in `renv.lock` into `r-library` and make them available in this R session. Run the last line if you need to install CmdStan 2.38.0.

```r
if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv", repos = "https://cloud.r-project.org")
dir.create("r-library", showWarnings = FALSE)
renv::restore(project = ".", library = "r-library", prompt = FALSE)
.libPaths(c(normalizePath("r-library"), .libPaths()))
cmdstanr::install_cmdstan(version = "2.38.0")
```

Return to the terminal for the remaining commands. If you started R by typing `R`, enter `q()` to leave it. Run the following lines from the archive folder each time you open a new terminal for model fitting. The first tells `Rscript` where to find the restored packages. The second prints the CmdStan version it will use.

```sh
export R_LIBS="$PWD/r-library"
Rscript -e 'print(cmdstanr::cmdstan_version())'
```

If the version reported is different from 2.38.0, set the terminal’s `CMDSTAN` environment variable to the folder containing your CmdStan 2.38.0 installation. [CmdStan path settings](https://mc-stan.org/cmdstanr/reference/set_cmdstan_path.html)

## Fit the models and build the exhibits

To run one model, fit hypothesis 4 (H4) on the fictional data and draw the figure for the effect of fat mass on leptin. This runs the full sampling procedure. When it finishes, open `results/H4-effect.csv` for the estimated contrast and `results/figure-S9.pdf` for the figure.

```sh
Rscript fit.R example-visits.csv H4 results
Rscript figures.R results S9
```

To fit all ten models and build their tables and figures, run the following commands in order. As written, they analyze the fictional cohort. To reproduce the paper’s participant-based estimates, use the approved study data. The [file inventory](#file-inventory) lists what each script produces.

```sh
Rscript analysis.R example-visits.csv results
Rscript adjustments.R results
Rscript fit.R example-visits.csv all results
Rscript tables.R example-visits.csv results
Rscript priors.R example-visits.csv results
Rscript figures.R results
```

The R scripts write to `results` by default. Main Figure 1 contains field photographs and a map of the study communities.

| Model | Exposure and outcome |
| --- | --- |
| H1 | Community industrialization and radiographic knee OA |
| H2 | Community industrialization and fat mass |
| H3 | Fat mass and radiographic knee OA |
| H4 | Fat mass and circulating leptin |
| H5 | Circulating leptin and radiographic knee OA |

The secondary models are `H1-symptomatic`, `H3-symptomatic`, and `H5-symptomatic`. The sensitivity models are `H3-without-activity-same-sample` and `H3-without-activity-expanded-sample`. Each model can be fitted separately by replacing `all` with its name. If the full run stops early, check the output folder for each model’s `-effect.csv` and `-draws.rds` files. Rerun any unfinished models by name, then continue with `tables.R`. Prior checks can also be run separately, for example `Rscript priors.R example-visits.csv results H4`.

Each observed-outcome fit starts with ten chains of 7,000 iterations, including 2,000 warm-up iterations, retaining every fifth post-warm-up draw. Up to four chains run in parallel by default. To use fewer cores, for example, run `export MC_CORES=2` in the terminal before fitting.

H2 reports differences in arithmetic mean fat mass in kilograms. H4 reports geometric mean leptin ratios. H5 averages the probability difference for a doubling of leptin among participants whose doubled concentration is within both the sample’s upper range and the upper range predicted from their covariates (see `doubling_supported()` in `models.R`). The separate H1 and H2 outcome-distribution checks use the 488- and 480-person study samples, respectively. Their panels in Figure S6 use the 484- and 476-person analytic samples.

### Rebuild the causal diagrams

To reproduce Figure 2 and Supplementary Figures S1–S5, start with `diagrams.tex`. Only these figures require LaTeX.

1. Install a full LaTeX distribution for your operating system, such as MacTeX on macOS or TeX Live on Windows or Linux. It includes XeLaTeX, the program that turns the source file into a PDF, and TikZ, the drawing package that creates the boxes and arrows. [LaTeX downloads](https://www.latex-project.org/get/)
2. Download Inter, the free font used for the diagram labels, and install it on your computer. Include the file `Inter_18pt-SemiBold.ttf` from the download’s `static` folder for the bold labels. [Inter on Google Fonts](https://fonts.google.com/specimen/Inter)
3. Open a terminal in the archive folder and run the following command.

   ```sh
   xelatex diagrams.tex
   ```

Open `diagrams.pdf` in the same folder. The first page is Figure 2, followed by Figures S1–S5 in order.

## Rerun the simulation study

Each data row in `simulation-repetitions.csv` describes one repetition of the simulation study. The number passed to `simulate.R` is the row number, counting from 1 after the header. For example, row 2116 is an H4 simulation with a known increase in leptin. To generate its outcomes using the fictional participants and fit the H4 model, run this command after installing the model software.

```sh
Rscript simulate.R example-visits.csv 2116 results/example-refit/repetitions
```

The command writes `repetition-2116.csv` in the specified folder. To inspect the generated outcomes without fitting, add `generate` at the end of the command. This writes `outcome-2116.csv` and requires only base R.

To reproduce Table S2 from the archived fits, `Rscript simulation-summary.R` is enough. The block below refits all 4,792 repetitions using the fictional visits and saves the new summary in `results/example-refit/simulation-summary.csv`. To regenerate the study simulations, set `visits` to the approved visit-level CSV and `run_dir` to a separate folder such as `study-results/refit`.

Paste the whole block into a Bash or Zsh terminal from the archive folder. The loop visits each data row in turn and skips any repetition with a saved result, including a fit recorded as unusable. If interrupted, rerun the block with the same input file and output folder to resume. The last command checks that all repetitions are present before writing the summary.

```bash
visits="example-visits.csv"
run_dir="results/example-refit"
for i in $(seq 1 4792); do
  file=$(printf '%s/repetitions/repetition-%04d.csv' "$run_dir" "$i")
  if [ ! -f "$file" ]; then
    Rscript simulate.R "$visits" "$i" "$run_dir/repetitions" || break
  fi
done
Rscript simulation-summary.R "$run_dir" "$run_dir/repetitions"
```

False-positive rates and power count all attempts. Coverage and bias use usable signal fits. Relative bias is the mean paired estimation error divided by the mean true effect. The simulation summaries use one-sided 95% exact binomial bounds for proportions and a Student-t bound for relative bias. The directional rule compares the posterior probability, rounded half up to two decimal places, with 0.95.

## File inventory

| File | Type | Description |
| --- | --- | --- |
| [README.md](README.md) | Guide | Gives the commands for running the analyses and explains how to request access to the study data. |
| [.zenodo.json](.zenodo.json) | Archive metadata | Supplies the title, description, and creator for the Zenodo record. |
| [renv.lock](renv.lock) | R environment | Records the R version and the package versions and sources used by `renv` to restore the analysis packages. |
| [example-visits.csv](example-visits.csv) | Example data | Contains 495 fictional visits from 488 participants in 31 communities. |
| [make-example.R](make-example.R) | R script | Regenerates `example-visits.csv` from a fixed random seed. |
| [causal-model.dag](causal-model.dag) | DAGitty graph | Specifies the variables and assumed causal relationships used to derive the adjustment sets. |
| [adjustments.R](adjustments.R) | R script | Reads `causal-model.dag` and writes the minimal sufficient adjustment set used for each hypothesis in Table S1. |
| [diagrams.tex](diagrams.tex) | LaTeX source | Defines the six diagrams for Figure 2 and Figures S1–S5, which compile into a single PDF. |
| [analysis.R](analysis.R) | R script | Writes Table 1, summaries for each analytic sample and industrialization band, and pairwise Spearman correlations among BMI, percentage body fat, and fat mass. |
| [models.R](models.R) | Shared R code | Defines the model specifications and the functions that select participants, construct priors, and calculate exposure–response curves and effect contrasts. |
| [sampling.R](sampling.R) | Shared R code | Defines the model-fitting function called by `fit.R` and `simulate.R`, along with functions for sampling diagnostics and posterior predictive checks. |
| [fit.R](fit.R) | R script | Fits one selected model or all ten and saves effect summaries, posterior draws, sampling diagnostics, and posterior predictive checks. |
| [priors.R](priors.R) | R script | Samples from the model priors, runs the prior predictive checks, and combines prior predictions with saved posterior intervals for Figure S6. |
| [tables.R](tables.R) | R script | Uses the visit data and saved draws to summarize curve shape, measurement variability, physical-activity sensitivity, and the across-range and 10-kg contrasts. |
| [figures.R](figures.R) | R script | Reads saved results and writes PDFs for Figure 3 and Figures S6–S9. |
| [simulation-repetitions.csv](simulation-repetitions.csv) | Simulation results | Records the scenario, seed, fit status, true and estimated effects, interval bounds, and posterior probability of an increase for each of 4,792 repetitions. |
| [simulate.R](simulate.R) | R script | Generates outcomes for one selected repetition and either saves those outcomes or fits the model and saves the result. |
| [simulation-summary.R](simulation-summary.R) | R script | Summarizes the archived or regenerated repetitions by scenario to produce the values for Table S2 and the other simulation results in SI Appendix section 3. |
