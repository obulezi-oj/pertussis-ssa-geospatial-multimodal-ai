# Expanded Geospatial Econometrics, Spatio-Temporal Ensemble Modelling & Multi-Modal Deep Learning for Pertussis (*Bordetella pertussis*) Control in Sub-Saharan Africa

[![R Version](https://img.shields.io/badge/R-%E2%89%A5%204.5.0-276DC3?logo=r&logoColor=white)](https://www.r-project.org/)
[![Reporting Standards](https://img.shields.io/badge/Standards-TRIPOD%2BAI%20%7C%20CLAIM-00468B)](#reproducibility--reporting-standards)
[![Deep Learning](https://img.shields.io/badge/Deep%20Learning-LibTorch%20%7C%20Luz%20%7C%20TabNet-AD002A)](https://torch.mlverse.org/)

**Author:** Dr. O. J. Obulezi  
**Compliance:** TRIPOD+AI & CLAIM Reporting Standards  

---

## Overview

This repository contains a fully reproducible, end-to-end statistical computing and machine learning pipeline (`R script_3.R`) designed to model, forecast, triage, and identify therapeutic candidates against *Bordetella pertussis* across 16 high-priority Sub-Saharan African (SSA) countries (`NGA`, `ETH`, `COD`, `TZA`, `UGA`, `KEN`, `GHA`, `CMR`, `AGO`, `MOZ`, `MDG`, `ZMB`, `MLI`, `BFA`, `NER`, `SEN`).

The workflow harmonizes live epidemiological surveillance APIs, continental geospatial grids, multi-modal pediatric clinical cohorts, and cheminformatics libraries into **24 publication-grade CSV tables** and **24 high-resolution (300 DPI) figures**.

---

## Analytical Architecture

The pipeline executes seven automated stages across four translational modalities:

1. **Automated Data Ingestion & Harmonization (`Step 1/7`)**
   * Queries live **WHO Global Health Observatory (GHO)** OData APIs (pertussis cases, DTP3/DTP1 coverage, under-5 mortality) and **World Bank Open Data APIs** (total population, crude birth rate, urbanization) from 2005–2025.
   * Generates/loads harmonized datasets across four analytical tiers: longitudinal national surveillance, subnational hexagonal geospatial grids ($N = 6,500$), multi-modal pediatric clinical/imaging/acoustic records ($N = 3,200$), and small-molecule QSAR libraries ($N = 2,400$)[cite: 27].
2. **Modality 1 — Longitudinal Surveillance Forecasting (`Step 2/7`)**
   * Fits `ARIMA`, `ETS`, and exogenous DTP3-conditioned `ARIMAX_DTP3` dynamic regression models using `fable` and `tsibble` to generate 5-year national case projections across sentinel SSA nations[cite: 27].
3. **Modality 2 — Spatial Econometrics, Geostatistics & 12-Model Spatial Super-Learner (`Step 3/7`)**
   * **Spatial Autocorrelation & Clustering:** Computes Global Moran's $I$, Geary's $C$, Local Indicators of Spatial Association (LISA), and Getis-Ord $G_i^*$ hotspot $z$-scores ($k = 8$ nearest neighbors)[cite: 27].
   * **Spatial Econometrics:** Compares non-spatial `OLS` against Spatial Lag (`SAR` via `lagsarlm`) and Spatial Error (`SEM` via `errorsarlm`) specifications[cite: 27].
   * **Geostatistics:** Fits empirical semivariograms and continuous Ordinary Kriging surfaces in Africa Albers Equal Area projection via `gstat` and `automap`[cite: 27].
   * **Leakage-Free Spatial ML Benchmark:** Partitions continental grids via 5-fold contiguous geographic block cross-validation (`spatialsample`) to benchmark 11 base learners (Penalized GLM, Random Forest, ExtraTrees, XGBoost, LightGBM, Bagged Trees, MARS, RBF-SVM, Weighted $k$-NN, Naive Bayes, Deep MLP) combined via a non-negative LASSO `Super-Learner` meta-ensemble (`stacks`), evaluated with DeLong ROC tests, logistic calibration, and Decision Curve Analysis (`dcurves`)[cite: 27].
4. **Modality 3 — Multi-Modal Clinical Deep Learning & QSAR Virtual Screening (`Step 4/7`)**
   * **Clinical Deep Fusion:** Extracts 32-dimensional embeddings from chest radiographs and cough mel-spectrograms using pretrained `ResNet-50` (`torchvision`) and fuses them with structured hematological/vital biomarkers across five architectures: Residual Gated Late-Fusion NN, 1D Convolutional Feature-Interaction Network, Attentive `TabNet`, Multi-Modal `XGBoost`, and a Deep Meta-Ensemble (with automatic `nnet` fallback if LibTorch is unavailable)[cite: 27].
   * **Cheminformatics QSAR:** Trains an equal-weighted `XGBoost` + `LightGBM` ensemble to prioritize potent antimicrobial and anti-toxin candidates ($\text{MIC} < 2.0\ \mu\text{g/mL}$) across four *B. pertussis* targets (`Pertussis_Toxin_S1`, `23S_rRNA_Macrolide_Site`, `Filamentous_Hemagglutinin`, and `Adenylate_Cyclase_Toxin`)[cite: 27].
5. **Automated Publication Outputs (`Steps 5/7 – 7/7`)**
   * Exports all 24 summary tables and 24 Lancet-styled figures (`300 DPI`) alongside a TRIPOD+AI computational audit log[cite: 27].

---

## Repository Structure

```text
Pertussis SSA/
├── R script_3.R                                      # Master end-to-end analytical pipeline
├── data/
│   ├── 01_ssa_pertussis_epidemiology/                # Harmonized WHO GHO & World Bank surveillance CSVs
│   ├── 02_ssa_geospatial_grids/                      # Continental N = 6,500 hexagonal grid covariates
│   ├── 03_clinical_audio_imaging/                    # Pediatric clinical cohort & cxr_media/ directory
│   └── 04_macrolide_qsar_genomics/                   # Small-molecule QSAR screening datasets
└── pertussis_outputs/
    ├── tables/                                       # Table_01 through Table_24 (.csv)
    └── figures/                                      # Fig_01 through Fig_24 (.png, 300 DPI)
```[cite: 27]

---

## Prerequisites & Installation

* **R:** Version `4.5.0` or higher recommended[cite: 27].
* **Hardware:** Multi-core CPU (CUDA-capable GPU optional for accelerated `torch` / `luz` execution).
* **Dependencies:** The script automatically checks for, installs, and loads all required CRAN packages (`tidyverse`, `sf`, `spdep`, `spatialreg`, `gstat`, `automap`, `spatialsample`, `tidymodels`, `stacks`, `xgboost`, `lightgbm`, `bonsai`, `torch`, `torchvision`, `luz`, `tabnet`, `fable`, `probably`, `dcurves`, `pROC`, `patchwork`, `rnaturalearth`, etc.) as well as the `LibTorch` C++ runtime[cite: 27].

---

## Usage

1. Clone this repository:
   ```bash
   git clone [https://github.com/](https://github.com/)<your-username>/pertussis-ssa-geospatial-multimodal-ai.git
   cd pertussis-ssa-geospatial-multimodal-ai
