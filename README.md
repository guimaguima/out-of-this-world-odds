# Out of This World Odds: A Bayesian MCMC Framework for Exoplanet Discovery

Research code accompanying our work presented at **COBAL/EBEB** 2027.

**Enzo Braz · Gabriel Guimarães · João Smolinski**  
Universidade Federal de Minas Gerais (UFMG), Brazil

## Overview

This project investigates Bayesian binary classification of Kepler Objects of Interest (KOIs), distinguishing confirmed exoplanets from false positives. We use a Bernoulli generalized linear model (GLM) with a logit link and estimate its posterior distribution through Markov chain Monte Carlo (MCMC) using R and Stan (`rstanarm`).

The study examines predictive performance, posterior uncertainty, and sensitivity to both prior specification and the choice of covariates. The predictors describe orbital transit geometry, planetary and stellar properties, and observational characteristics.

## Data
We use the [Kepler Exoplanet Search Results](https://www.kaggle.com/datasets/nasa/kepler-exoplanet-search-results) dataset obtained from Kaggle, originally sourced from the NASA Exoplanet Archive. The copy included in this repository, [`data/cumulative.csv`](data/cumulative.csv), contains 9,564 KOIs, including 2,293 confirmed objects, 5,023 false positives, and 2,248 candidates. Only confirmed objects and false positives are used for supervised classification. Observations with missing values in the selected predictors are excluded.

See the [NASA Exoplanet Archive KOI documentation](https://exoplanetarchive.ipac.caltech.edu/docs/Kepler_KOI_docs.html) and [column definitions](https://exoplanetarchive.ipac.caltech.edu/docs/API_kepcandidate_columns.html) for the original catalog and variable descriptions. The exact Kaggle dataset version and download date have not been recorded in this repository.

## Data Availability

The dataset used in this study was obtained from the Kepler Exoplanet Search Results dataset on Kaggle, originally sourced from the NASA Exoplanet Archive.

The original dataset is included in `data/cumulative.csv` to ensure reproducibility.

The GPL-3.0 license of this repository applies to the source code, not to the third-party dataset.

## Methodology

The Bayesian logistic regression model is defined as

$$
Y_i \mid \boldsymbol{x}_i,\boldsymbol{\beta} \sim \operatorname{Bernoulli}(p_i), \qquad
\operatorname{logit}(p_i) = \beta_0 + \boldsymbol{x}_i^\top\boldsymbol{\beta}.
$$

Here, $Y_i=1$ denotes a confirmed exoplanet and $Y_i=0$ a false positive. Four model specifications are evaluated:

| Model | Specification |
| --- | --- |
| [Small](models/prediction_model_small.R) | 8 covariates |
| [Intermediate](models/prediction_model.R) | 11 covariates |
| [Giant](models/prediction_model_giant.R) | 15 covariates |
| [EDA-based](models/prediction_model_eda.R) | 6 main effects and 3 pairwise interactions |

The small, intermediate, and giant models use standardized covariates. The EDA-based model uses log transformations for selected variables, median/MAD scaling, and interactions motivated by exploratory analysis.

Each specification is evaluated under seven prior configurations: Student-t (two scales), Gaussian (two scales), Laplace, and Cauchy (two scales). Inference uses four chains with 4,000 iterations per chain, yielding 8,000 post-warmup draws under the default warmup setting. A fixed random seed (42) is used.

The scripts implement:

- Stratified 70/30 training and test splits.
- MCMC diagnostics through trace plots, autocorrelation, and posterior summaries.
- Posterior coefficient summaries, odds ratios, and 95% highest posterior density (HPD) intervals on the coefficient scale.
- Classification using posterior mean, median, and mode probability estimates, with thresholds chosen on training data using Youden's index.
- Posterior predictive analysis and held-out ROC-AUC, F1 score, accuracy, sensitivity, specificity, and log predictive density (LPD).

## Repository structure

```text
Exoplanets/
├── data/
│   └── cumulative.csv
├── models/
│   ├── prediction_model_small.R
│   ├── prediction_model.R
│   ├── prediction_model_giant.R
│   └── prediction_model_eda.R
├── outputs/
│   ├── prediction_model_small.txt
│   ├── prediction_model.txt
│   ├── prediction_model_giant.txt
│   └── prediction_model_eda.txt
├── eda
│   ├── EDA.R 
├── LICENSE
└── README.md
```

## Getting started

Install R and the packages used by the scripts:

```r
install.packages(c(
  "tidyverse", "tidymodels", "rstanarm", "bayesplot",
  "corrplot", "HDInterval", "tidybayes", "ggplot2",
  "pROC", "caret", "matrixStats", "car", "skimr",
  "broom", "patchwork"
))
```

Clone the repository:

```bash
git clone https://github.com/guimaguima/Exoplanets.git
cd Exoplanets
```

Run the exploratory analysis from the repository root:

```bash
Rscript EDA.R
```

Run the standardized models from the `models/` directory (their paths are relative to that directory):

```bash
cd models
Rscript prediction_model_small.R
Rscript prediction_model.R
Rscript prediction_model_giant.R
cd ..
```

The EDA-based script currently expects the repository root as its working directory:

```bash
Rscript models/prediction_model_eda.R > outputs/prediction_model_eda.txt
```

## Reported results

The following values summarize the highest ROC-AUC recorded in each bundled output log, across the prior configurations and posterior probability estimators. They are archived experimental results, not independently rerun benchmarks.

| Model | ROC-AUC |
| --- | ---: |
| Small | 0.9072 |
| Intermediate | 0.9131 |
| Giant | **0.9235** |
| EDA-based | 0.7970 |

The giant specification achieved the highest recorded discrimination performance, consistent with the ROC-AUC of approximately 0.92 reported in our conference abstract. Full summaries and prior-specific results are available in [`outputs/`](outputs/).

## Reproducibility and limitations

The archived analysis uses observation-level splits, and multiple specifications are compared on their respective held-out partitions. These partitions may contain different observations because complete-case filtering depends on the chosen predictors; a common, host-star-grouped evaluation split and an independent final test set would strengthen the comparison. 


## Citation

If you use this repository, please cite:

> Braz, E., Guimarães, G., & Smolinski, J. *Out of This World Odds: A Bayesian MCMC Framework for Exoplanet Discovery*. COBAL/EBEB, conference contribution.

## License

The source code is distributed under the GNU General Public License, version 3. See [LICENSE](LICENSE) for details. Consult the original data provider for dataset usage and attribution requirements.
