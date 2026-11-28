# TF-NULISA-ALS: Tear Fluid Biomarkers for Amyotrophic Lateral Sclerosis

## Description

This repository contains the analysis code for the manuscript *Tear Fluid Biomarkers for ALS: A Cross-Biofluid NULISA Study* (Demleitner AF, Denkinger MN, Galhoz A, Tzeplaeff L, Wolff AW, Feneberg E, Menden MP, Ashton NJ, Lingor P; submitted).

The study measured 124 proteins with the NULISA CNS Disease 120 panel in tear fluid (TF), cerebrospinal fluid (CSF), plasma and serum, collected at the same time point from 58 participants (36 patients with ALS, 22 neurological controls). The primary TF analysis of ALS vs. controls includes 50 participants (32 ALS, 18 controls) after exclusion of eight high-volume TF samples (wetting length ≥ 30 mm/5 min in at least one eye).

## Data availability

The clinical and NULISA data contain information on individual patients and are not publicly available because of data protection (GDPR). Pseudonymised data are available from the corresponding authors on reasonable request. Place the files in `data/` (see [`data/README.md`](data/README.md)). Protein annotations from UniProt and the Human Protein Atlas are public and included in `data/`.

## Usage

This project was conducted in [R](https://www.r-project.org) (version 4.4.2). All required packages are listed and installed in `scripts/00_packages.R`.

Open `TF-NULISA-ALS.Rproj` (or set the working directory to the repository root) and run `run_all.R`, or run the scripts in numerical order, as each builds on objects created by the previous ones:

| Script | Description |
|---|---|
| `00_packages.R` | Installs (if missing) and loads all required CRAN and Bioconductor packages. |
| `01_data_preparation.R` | Imports the clinical and NULISA data, links samples to participants, applies the tear fluid normalisation strategies (wetting length, elution volume, sample median) and loads protein properties (mass, net charge, secretion status). Contains the (not run) code used to retrieve the UniProt annotations. |
| `02_functions.R` | Helper functions: expression matrices for limma/PCA, limma models, volcano plots, PCA plots, correlation heatmaps. |
| `03_clinical_tables.R` | Table 1, Table 2, sex-disaggregated descriptive statistics, Supplementary Tables 1 and 3, including the statistical tests. |
| `04_differential_expression.R` | Differential expression with limma: ALS vs. controls in each biofluid, low- vs. high-volume TF, and TF vs. CSF, serum and plasma. |
| `05_detectability_normalisation.R` | Figure 1b–c (detectability, PCA by normalisation strategy) and Supplementary Figures 1–3. |
| `06_tear_volume.R` | Low- vs. high-volume TF: Supplementary Figures 4–6 and Supplementary Table 4. |
| `07_ALS_vs_control.R` | Figure 2 (differential expression, correlations with other biofluids and clinical data, NfL), Supplementary Figures 7–10 and Supplementary Tables 5–6. |
| `08_biofluid_comparison.R` | Figure 3 (PCA, mean-level correlations, TF vs. CSF/serum/plasma, input lists for STRING networks), Supplementary Figures 11–14 and Supplementary Tables 2, 7 and 8. |
| `09_values_in_text.R` | Values reported in the main text. |

Figures are written to `figures/` and tables to `tables/`, which are created by the scripts as needed. The protein–protein interaction networks (Figure 3f–g) were created in [STRING](https://string-db.org) from the target lists written by `08_biofluid_comparison.R`; Figure 1a was created with BioRender.

## Contact

For any inquiries related to this work, please contact Antonia Demleitner at Antonia.Demleitner@tum.de.
