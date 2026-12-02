# CERS2–TNBC Lipidomics Reanalysis

### Exploratory analysis of ceramide chain-length patterns in triple-negative breast cancer

## About the Project

This project investigates whether cryopreservation alters ceramide profiles and fatty acyl-chain distributions in triple-negative breast cancer (TNBC).

Using publicly available LC-MS lipidomics data from a TNBC CAM-PDX model, I compared fresh and cryopreserved samples and examined whether the observed changes resemble published CERS2-knockout lipid signatures.

The analysis focuses on data quality, normalization, differential signals, and ceramide chain-length balance.

## Datasets

**TNBC lipidomics**
- MetaboLights: [MTBLS13377](https://www.ebi.ac.uk/metabolights/MTBLS13377)
- Source: Wongreantong et al., *Journal of Lipid Research* (2026)
- DOI: https://doi.org/10.1016/j.jlr.2026.101074
- Samples: 16 fresh and 12 cryopreserved CAM-PDX observations per ionization mode

**CERS2 knockout reference**
- Spiegel et al. (2022)
- Supplementary lipidomics dataset: `TableS04_Lipodomic_dataset.xlsx`
- HCT116 gene-trap and deletion experiments

## Analysis Workflow

All scripts are written in R and organized sequentially.

| Script | Description |
|---|---|
| `01_data_preparation.R` | Dataset import, sample selection and ceramide annotation |
| `02_CERS2_knockout_reference.R` | CERS2 knockout lipid signatures |
| `03_CERS2_TNBC_comparison.R` | Cross-study lipid-composition comparison |
| `04_LCMS_quality_control.R` | Pooled-QC, blank and feature-quality assessment |
| `05_normalization_differential_analysis.R` | Raw, median-normalized and QC-corrected analyses |
| `06_ceramide_chain_length_analysis.R` | Long-/short-chain ceramide signal ratios |
| `07_validation_sensitivity_analysis.R` | Robustness and sensitivity checks |

## Methods

- Positive and negative ionization modes analyzed separately.
- Ceramide features screened using detection rate, QC CV and blank interference.
- Differential signals modeled using preservation condition, incubation day and, where appropriate, injection order.
- Multiple testing corrected using the Benjamini–Hochberg method.
- Ceramides grouped by annotated N-acyl-chain length: C14–C18 versus C22–C26.
- Within-sample geometric-mean signal ratios used to examine chain-length balance.
- Repeated annotations and alternative normalization approaches evaluated through sensitivity analyses.

## Key Findings

Previously executed analyses identified:

- **176 positive-mode** and **134 negative-mode** putative ceramide features.
- **140 positive-mode** and **117 negative-mode** features passing provisional QC.
- Lower measured signals for most ceramide features in cryopreserved samples, with effect sizes sensitive to normalization.
- **73 matched features** representing **18 total lipid compositions** in the initial CERS2 reference comparison.
- Estimated long-/short-chain signal ratios of approximately **1.34** in both ionization modes under the best-QC feature-selection approach.

These results suggest preservation-associated changes in ceramide signals but do not establish CERS2 inhibition or a causal shift in ceramide biosynthesis.

## Repository Structure

```text
TNBC-Ceramide-Lipidomics/
├── README.md
├── scripts/
│   ├── 01_data_preparation.R
│   ├── 02_CERS2_knockout_reference.R
│   ├── 03_CERS2_TNBC_comparison.R
│   ├── 04_LCMS_quality_control.R
│   ├── 05_normalization_differential_analysis.R
│   ├── 06_ceramide_chain_length_analysis.R
│   └── 07_validation_sensitivity_analysis.R
├── data/
│   └── raw/
├── results/
└── figures/
```

## Reproducibility

The analysis uses R and the `readxl` package.

Run scripts sequentially from the repository root:

```r
source("scripts/01_data_preparation.R")
source("scripts/02_CERS2_knockout_reference.R")
source("scripts/03_CERS2_TNBC_comparison.R")
source("scripts/04_LCMS_quality_control.R")
source("scripts/05_normalization_differential_analysis.R")
source("scripts/06_ceramide_chain_length_analysis.R")
source("scripts/07_validation_sensitivity_analysis.R")
```

## Limitations

- The TNBC observations come from a single patient-derived CAM-PDX model.
- Lipid annotations are putative and may include unresolved isomers or adducts.
- LC-MS signals do not directly represent absolute lipid concentrations.
- CERS2-knockout HCT116 cells and TNBC CAM-PDX tissues are biologically different systems.
- Enzyme activity and ceramide biosynthetic flux were not directly measured.

## Author

**Mansi Trivedi** 
B.Pharm, University of Mumbai

Research interests: Computational biology, lipidomics, pharmacometabolomics and biomarker discovery.

## Project Status

Independent exploratory computational reanalysis. Findings are hypothesis-generating and require further analytical and biological validation.
