# Survival Analysis of Colorectal and Stomach Cancers

A comparative study using TCGA clinical data.

![Python](https://img.shields.io/badge/python-3.10-blue) ![License](https://img.shields.io/badge/license-MIT-green)

MSc Health Data Science dissertation project. A full survival analysis pipeline (Kaplan-Meier, penalised Cox regression, random survival forest with SHAP, and cross-cancer transfer learning) applied to three gastrointestinal cancer cohorts in The Cancer Genome Atlas (TCGA): colon (COAD), rectum (READ) and stomach (STAD). The central question is not only what predicts survival in each cancer, but which predictors behave the same way across cancers, and whether a model trained on one cancer transfers to another, in both directions.

## Key results

Cohorts (after deduplication to one record per patient and exclusion of records with missing survival time):

| Cohort | Patients | Deaths | Observed death proportion | Median KM survival |
| --- | --- | --- | --- | --- |
| COAD (colon) | 437 | 95 | 21.7% | 2,821 days |
| READ (rectum) | 161 | 27 | 16.8% | 1,741 days |
| STAD (stomach) | 412 | 168 | 40.8% | 881 days |

The "observed death proportion" is the share of analysed patients recorded as having died; because follow-up is censored it is not an incidence rate.

Discrimination (concordance index):

| Model | COAD | READ | STAD |
| --- | --- | --- | --- |
| Penalised Cox (in-sample) | 0.76 | 0.83 | 0.70 |
| Random survival forest (5-fold CV) | 0.76 | 0.66 | 0.65 |

### Headline findings

- **Stage is the dominant predictor** of survival across all three cancers, at every level of the pipeline (log-rank, Cox, permutation importance, SHAP). Residual disease after surgery is the second most consistent signal. Demographic variables carry no reliable prognostic signal after adjustment.
- **No detectable difference in predictor effects.** Testing each predictor for a difference in effect between colorectal and stomach, all four covariate-by-cancer interaction tests are non-significant (age p = 0.46, residual disease p = 0.48, sex p = 0.81, stage p = 0.10). These tests do not establish equivalence, but the results are consistent with a shared prognostic structure.
- **Cross-cancer transfer works, in both directions.** A random survival forest trained only on colorectal patients, and never shown a stomach patient, scores a concordance index of 0.646 on stomach against a within-stomach benchmark of 0.648; run in reverse, a stomach-trained forest scores 0.763 on colorectal against a within-colorectal benchmark of 0.760. Transfer therefore reaches the within-cohort benchmark in each direction. A Cox model transferred in place of the forest performs almost identically (0.655 against 0.646), so the result is not specific to the forest. Splitting stomach patients by their colorectal-predicted risk separates survival sharply (log-rank p = 1.54e-7; integrated Brier score 0.192; mean time-dependent AUC 0.671, corroborated by time-dependent ROC-AUCs of 0.658, 0.674 and 0.678 at one, two and three years).
- **What does not transfer is absolute risk.** After adjusting for age, stage and sex, colon has a hazard ratio of 0.36 versus stomach (95% CI 0.27 to 0.47), so stomach is roughly three times worse stage-for-stage. Later-stage diagnosis alone cannot explain this, though residual confounding cannot be excluded. This is why discrimination transfers but calibration does not: the risk ordering is shared across cancers, but the absolute level is not. The concordance index is only comparable within a target cohort, not between cohorts, so each transfer direction is judged against its own within-cohort benchmark.

## Methods

Each cancer is analysed independently before any cross-cancer comparison is made. The pipeline runs in the following order:

1. Exploratory data analysis of observed times, age, sex and stage distributions.
2. Kaplan-Meier estimation with log-rank tests, stratified by stage, sex and age group.
3. Penalised (ridge) Cox proportional hazards regression on an eight-variable clinical subset.
4. Random survival forest on the full eleven-variable set (including T, N and M stage), evaluated by five-fold cross-validation, with permutation importance and SHAP explanations.
5. Cross-cancer analyses: an adjusted between-cancer comparison; transfer of a colorectal-trained forest to stomach, with ROC-AUC, a method comparison, and the reverse direction against each cohort's own within-cohort benchmark; and an invariance-style test of which predictors keep the same effect across cancers.

## Repository structure

```
.
├── README.md
├── LICENSE
├── .gitignore
├── environment-thesis.yml         # conda env for KM + Cox (lifelines, scipy<1.12)
├── environment-thesis_rsf.yml     # conda env for RSF + SHAP + transfer (scikit-survival, shap)
├── rsf_common.py                  # shared feature definitions and encoders, imported by Thesis_rsf_v3.ipynb
├── Clean/                         # cleaned, analysis-ready per-patient data (committed)
├── Figures/                       # generated figures (all figures in the report; committed)
├── Results/                       # generated result tables (committed)
├── Notebooks/
│   ├── Main2_v3.ipynb             # EDA, Kaplan-Meier, Cox        (thesis env)
│   └── Thesis_rsf_v3.ipynb        # random survival forest, SHAP, cross-cancer transfer (thesis_rsf env)
└── report/
    ├── Thesis_v4.pdf                                 # dissertation
    ├── Thesis_v4.docx                                # dissertation (editable source)
    ├── Survival_Analysis_of_Colorectal_V2.pptx      # presentation slides
    └── Survival_Analysis_Supplementary_Slides.pptx  # supplementary slides (backup detail)
```

`Clean/`, `Figures/` and `Results/` are all kept under version control, so the analysis can be read and re-run without the raw download. Running the two notebooks regenerates every figure and table reported in the dissertation into `Figures/` and `Results/`.

## Data

All clinical data come from TCGA via the NCI Genomic Data Commons (GDC) portal, portal.gdc.cancer.gov. Only clinical data are used (not genomic or imaging), and TCGA clinical data are open-access.

Raw GDC downloads (.tsv) are not redistributed in this repository (see `.gitignore`); to reproduce the preprocessing from scratch, download the clinical files for projects TCGA-COAD, TCGA-READ and TCGA-STAD from the GDC portal and place them in `Coad/`, `Read/` and `Stad/` as `clinical.tsv`. The cleaned, analysis-ready data in `Clean/` and all results are included, so the analysis runs end-to-end without the raw files: if the raw TSVs are absent, `Main2_v3.ipynb` automatically falls back to the committed `Clean/` files.

**Note on preprocessing:** the GDC clinical file stores one row per diagnosis-and-follow-up combination, so the pipeline first collapses to one record per patient (keyed on the case identifier) before any analysis. This step is essential; treating rows as patients inflates each cohort roughly threefold.

## Environment setup

Two conda environments are used because the Cox and forest stacks have an incompatible dependency (lifelines requires scipy<1.12, which conflicts with scikit-survival).

```bash
# KM and Cox
conda env create -f environment-thesis.yml
conda activate thesis

# Random survival forest, SHAP and transfer
conda env create -f environment-thesis_rsf.yml
conda activate thesis_rsf
```

## Reproducing the analysis

Run the two notebooks in `Notebooks/` in order:

1. `Main2_v3.ipynb` (exploratory analysis, Kaplan-Meier, Cox) runs in the `thesis` environment. It writes the cleaned per-patient data and the Cox outputs, or, if the raw TSVs are absent, reads the committed `Clean/` files.
2. `Thesis_rsf_v3.ipynb` (random survival forest, SHAP, cross-cancer transfer) runs in the `thesis_rsf` environment and reads the cleaned files, so run `Main2_v3.ipynb` first. It imports shared feature definitions and encoders from `rsf_common.py`, which sits at the repository root.

Each notebook opens with a setup cell that locates the project root and adds it to the import path, so both run correctly whether launched from the repository root or from `Notebooks/`. Figures are written to `Figures/` and result tables to `Results/`; both match the values reported in the dissertation, including the corrected cross-cancer Cox transfer (concordance index 0.655 on stomach). To render a full run to HTML for the record, execute a notebook and export it, for example:

```bash
jupyter nbconvert --to html --execute Notebooks/Main2_v3.ipynb
jupyter nbconvert --to html --execute Notebooks/Thesis_rsf_v3.ipynb
```

## Report and presentation

The dissertation (`Thesis_v4.pdf`), the presentation slides and a supplementary slide deck (backup detail for questions) are in `report/`.

## Author

Anmol Singh — MSc Health Data Science, University of Birmingham
Supervisor: Dr Sudip Mondal
