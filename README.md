# Microbiome Analysis Using mixOmics in R

This repository contains an R script (`261124_mixOmics.R`) for exploring microbiome data using differential abundance analysis and sparse Partial Least Squares (sPLS) modeling. The analysis compares host-DNA depletion treatments and examines microbial features associated with a sample-type label.

## Analysis workflow

1. **Data preprocessing:** Load a `phyloseq` object, retain bacterial taxa with nonzero abundance, and apply centered log-ratio (CLR) transformation.
2. **Differential abundance analysis:** Fit a linear mixed-effects model for each taxon, using `treatment` as a fixed effect and `subject_id` as a random intercept. Calculate q-values and Benjamini–Hochberg-adjusted p-values, then visualize effect estimates against `-log10(q-value)`.
3. **sPLS modeling:** Split the data into training (80%) and test (20%) sets. Fit sPLS models to the binary `sample_type_1` outcome using the `caret` and `mixOmicsCaret` packages.
4. **Hyperparameter tuning:** Use repeated 5-fold cross-validation (10 repeats) to explore the number of selected variables (`keepX`). Compare an initial grid (T1), a refined grid (T2), and a fixed setting (T3: `ncomp = 2`, `keepX = 6`).
5. **Model interpretation and evaluation:** Plot selected microbial-feature loadings, compare training/test AUC values, and display ROC curves.

## Repository contents

```text
.
├── 261124_mixOmics.R   # Main analysis script
└── README.md           # Project documentation
```

## Requirements

- R and an R environment such as RStudio
- R packages: `phyloseq`, `microbiome`, `lmerTest`, `qvalue`, `reactable`, `caret`, `mixOmics`, `mixOmicsCaret`, `pROC`, `MetBrewer`, and `tidyverse`
- `BiocManager` and `devtools` for installing some dependencies
- An input `phyloseq` object saved as an `.rds` file (not included in this repository)

The script includes package installation commands. `mixOmicsCaret` is installed from GitHub (`jonathanth/mixOmicsCaret`).

## How to run

1. Download or clone this repository.
2. Open `261124_mixOmics.R` in RStudio.
3. Install the required packages if they are not already available.
4. Change the input path in the script to the location of your own `.rds` file:

   ```r
   my_phyloseq <- readRDS("path/to/your/phyloseq_data.rds")
   ```

5. Run the script **section by section**, reviewing the figures and model outputs in RStudio.

The input data must have a bacterial taxonomy field (`Domain`) and sample metadata compatible with the analysis, including `control`, `depletion_method1`–`depletion_method5`, `subject_id`, and `sample_type`.

## Expected outputs

- Differential abundance results with effect estimates, p-values, q-values, and BH-adjusted p-values
- Interactive results table and effect-size/significance plots
- Cross-validation AUC plots for sPLS parameter tuning
- sPLS loading plot highlighting selected microbial features
- Training/test AUC comparison and ROC curves

The current script displays these outputs in R; it does not automatically export the plots or tables as files.

## Notes

- The input `.rds` file is not part of this repository. Update the hard-coded path before running the analysis.
- The script calls `spls_evaluation()`, but that helper function is **not defined** in the uploaded script. Provide its definition or skip that line before proceeding.
- `view()` may need to be changed to `View()` when running in RStudio.
- The train/test split is performed at the sample level. If observations from the same subject are correlated, consider a subject-level split for a more independent evaluation.
- This is an exploratory analysis script; model performance and selected features depend on the input dataset.
