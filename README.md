# Aim of this project

## Research question: 
Does integrating transcriptomic and proteomic information improve breast cancer survival prediction beyond conventional clinical variables?
We have used TCGA Breast Invasive Carcinoma (TCGA-BRCA) PanCancer Atlas dataset

For every patient, we will attempt to obtain three different types of information.
Clinical data such as (Age, cancer stage), Transcriptomics data such as RNA expression, Proteomics RPPA abundance.

high RNA expression does not necessarily imply high protein abundance because of:
- Post-transcriptional regulation.
- Differences in translation efficiency.
- Protein degradation.
- Post-translational modifications.
- Feedback mechanisms in signalling pathways.
For example, two patients may have similar expression of a cancer-associated gene but different activation levels of its corresponding protein. These differences may contribute to tumour progression and patient survival.

RNA and protein measurements could therefore contain complementary prognostic information.

Our goal is to investigate whether this complementary information actually improves predictions on unseen patients.


We are going to conduct six controlled experiments.
Experiment	Input features	Purpose
M1	Clinical	Establish baseline
M2	RNA	Transcriptomic predictive power
M3	RPPA	Proteomic predictive power
M4	RNA + RPPA	Molecular integration
M5	Clinical + RNA	Incremental value of RNA
M6	Clinical + RNA + RPPA	Full multi-omics integration

The two most important comparisons are:
\[
\Delta C_1=C_{M6}-C_{M1}
\]

Does multi-omics improve upon clinical information?
\[
\Delta C_2=C_{M6}-C_{M5}
\]

Does adding proteomic information provide additional value beyond transcriptomics and clinical information?

Importantly, we are not assuming that the integrated model will perform better. Demonstrating that it does not improve predictions under rigorous validation is also a valid research result.


Downloaded data on 12th Dec, 2026
Study ID: brca_tcga_pan_can_atlas_2018

Link: https://www.cbioportal.org/study/summary?id=brca_tcga_pan_can_atlas_2018







