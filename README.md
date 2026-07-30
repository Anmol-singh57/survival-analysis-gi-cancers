# Survival Analysis of Colorectal and Stomach Cancers

A comparative MSc Health Data Science study using open-access TCGA clinical data
for colon (COAD), rectal (READ) and stomach (STAD) cancer.

## Main results

| Cohort | Patients | Deaths | Observed death proportion | Median KM survival |
| --- | ---: | ---: | ---: | ---: |
| COAD (colon) | 437 | 95 | 21.7% | 2,821 days |
| READ (rectum) | 161 | 27 | 16.8% | 1,741 days |
| STAD (stomach) | 412 | 168 | 40.8% | 881 days |

The observed death proportion is the share of analysed patients recorded as having
died; censoring means it is not an incidence rate.

- Stage was the most consistent prognostic variable. Adjusted demographic estimates
  were imprecise or unreliable where subgroup counts were sparse.
- Four prespecified covariate-by-cancer interaction tests found no detectable effect
  heterogeneity (age p=0.46, sex p=0.81, ordinal stage p=0.10 and residual disease
  p=0.48). Non-significance does not establish equivalence, invariance or causality.
- A colorectal-trained random survival forest had a C-index of 0.646 in stomach,
  compared with a 0.648 pooled out-of-fold stomach benchmark. The reverse point
  estimates were 0.763 and 0.760. Uncertainty in these differences was not estimated.
- The transferred Cox point estimate was 0.655. The transferred forest had an
  integrated Brier score of 0.192 and mean time-dependent AUC of 0.671 in stomach.
  The Brier score measures overall prediction error; absolute-risk calibration was
  not assessed.

## Reproducibility files

These files are committed to the repository:

```
README.md
environment-thesis.yml
environment-thesis_rsf.yml
rsf_common.py
Clean/                              # committed analysis-ready input
Results/                           # committed result tables (report snapshot)
Notebooks/
  Thesis.ipynb
  Thesis.html
  Thesis_rsf.ipynb
  Thesis_rsf.html
report/
  Thesis.pdf                         # dissertation (submitted)
  Thesis.docx
  AI_Use_Commentary.pdf              # standalone GenAI-use statement (submitted alongside)
  AI_Use_Commentary.docx
  Survival_Analysis_of_Colorectal.pptx
  Survival_Analysis_Supplementary_Slides.pptx
```

The two `.ipynb` files contain saved execution counts and outputs, and their
single-file HTML exports embed the displayed figures. Executing the notebooks
writes freshly regenerated copies to directories ending in `_final`
(`Clean_final/`, `Results_final/` and `Figures_final/`), leaving the committed
artifacts above unchanged.

## Data and preprocessing

The clinical data come from the NCI Genomic Data Commons TCGA projects
TCGA-COAD, TCGA-READ and TCGA-STAD. Raw GDC TSV files are not redistributed.
The cleaned CSVs use pseudonymous `patient_...` labels and contain no direct
identifiers.
If `Coad/clinical.tsv`, `Read/clinical.tsv` and `Stad/clinical.tsv` are all
available, `Thesis.ipynb` repeats preprocessing and writes one record per
patient to `Clean_final/`. Otherwise it reads the committed analysis-ready files
from `Clean/`, copies the selected columns to `Clean_final/`, and continues
end-to-end.

## Reproduce the run

Create the two pinned environments:

```bash
conda env create -f environment-thesis.yml
conda env create -f environment-thesis_rsf.yml
```

Register their kernels once:

```bash
conda run -n thesis_final python -m ipykernel install --user --name thesis_final --display-name "Python (thesis_final)"
conda run -n thesis_rsf_final python -m ipykernel install --user --name thesis_rsf_final --display-name "Python (thesis_rsf_final)"
```

Execute and export the notebooks in this order:

```bash
conda run -n thesis_final jupyter nbconvert --to notebook --execute --inplace Notebooks/Thesis.ipynb
conda run -n thesis_final jupyter nbconvert --to html Notebooks/Thesis.ipynb --output Thesis.html --output-dir Notebooks
conda run -n thesis_rsf_final jupyter nbconvert --to notebook --execute --inplace Notebooks/Thesis_rsf.ipynb
conda run -n thesis_rsf_final jupyter nbconvert --to html Notebooks/Thesis_rsf.ipynb --output Thesis_rsf.html --output-dir Notebooks
```

Run the main notebook first because the forest notebook reads `Clean_final/` and
the Cox C-index table in `Results_final/`. Random seeds, folds, forest parameters,
SHAP sample sizes and preprocessing choices are visible in the notebooks.

## Analysis outline

1. Collapse raw clinical records to one record per patient, or load the committed
   cleaned data.
2. Perform exploratory analysis and Kaplan-Meier/log-rank comparisons.
3. Fit ridge-penalised Cox models and check proportional-hazards assumptions.
4. Evaluate random survival forests and matched Cox models with five-fold
   cross-validation.
5. Calculate permutation importance and model-agnostic SHAP explanations.
6. Compare adjusted hazards, interaction terms and cross-cancer prediction.

## Author

Anmol Singh - MSc Health Data Science, University of Birmingham  
Supervisor: Dr Sudip Mondal

Repository: <https://github.com/Anmol-singh57/survival-analysis-gi-cancers>
