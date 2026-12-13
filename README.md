# Multi-omics Integration for Breast Cancer Prognosis

## Overview

This project investigates whether integrating transcriptomic and proteomic measurements improves overall survival prediction beyond conventional clinical variables in breast cancer.

## Research Questions

- Does integrating RNA expression and RPPA measurements improve survival discrimination beyond age and pathological stage?
- Does proteomic information provide incremental prognostic value beyond clinical and transcriptomic features?

## Dataset

TCGA Breast Invasive Carcinoma, PanCancer Atlas, accessed through cBioPortal.

Study ID: `brca_tcga_pan_can_atlas_2018`

## Methodology

- Patient-level harmonization of clinical, RNA and RPPA data.
- Molecular missingness and cohort selection assessment.
- Leakage-controlled preprocessing and modality-specific PCA.
- Ridge-regularized Cox proportional hazards modelling.
- Six prespecified modality configurations.
- Stratified cross-validation and held-out evaluation.
- Paired bootstrap confidence intervals.

## Results

To be updated after completing the experiments.

## Reproducibility

Install the dependencies using:

`pip install -r requirements-lock.txt`

Download the source data and place the extracted files in `data/raw/`.

Run the data preparation, training and evaluation scripts from the repository root.

## Limitations

The analysis uses a retrospective matched TCGA cohort and internal validation. RPPA provides targeted protein measurements rather than comprehensive proteome coverage. The results do not establish clinical utility or external generalizability.

## References

- TCGA Network. Comprehensive molecular portraits of human breast tumours. Nature, 2012.
- Liu et al. An Integrated TCGA Pan-Cancer Clinical Data Resource to Drive High-Quality Survival Outcome Analytics. Cell, 2018.
- Cox DR. Regression Models and Life-Tables. JRSS B, 1972.
