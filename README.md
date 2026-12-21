# PME13

**A generalizable normalization framework to decouple protocol and instrument effects: Application to high-sensitivity proteomics multicentric study (PME13)**

[![Preprint](https://img.shields.io/badge/bioRxiv-2026.08.16.744113-b31b1b.svg)](https://www.biorxiv.org/content/10.64898/2026.08.16.744113v1)
[![PRIDE](https://img.shields.io/badge/PRIDE-PXD082645-blue.svg)](https://www.ebi.ac.uk/pride/archive/projects/PXD082645/public)
[![Language](https://img.shields.io/badge/language-R-blue.svg)](#requirements)

This repository contains the code and processed data used to reproduce the main and supplementary figures/tables of the PME13 multicentric proteomics study.

This work is aligned with the goals of the [EuPA Standardization Initiative](https://eupa.org/eupa-initiatives/standardization/).

## Repository contents

| Path | Description |
| --- | --- |
| `PME13_Analysis.R` | R script reproducing the figures and tables of the paper. |
| `PME13_CombinedTable.7z` | Compressed combined MaxQuant (DDA) and DIA-NN (DIA) output table. Extract to `PME13_CombinedTable.parquet` before running the analysis. |
| `PME13_metadata.txt` | Tab-separated metadata describing the 1,680 acquired files (35 laboratories/datasets; DDA and DIA; 1,10,100 ng tiers; peptide and protein-level samples). |
| `CITATION.cff` | Citation metadata for the repository and the linked preprint. |
| `LICENSE`, `LICENSE-DATA.txt` | License terms for the analysis code (MIT) and processed data/metadata (CC BY 4.0). |

## Data availability

- **Preprint:** [bioRxiv 2026.08.16.744113](https://www.biorxiv.org/content/10.64898/2026.08.16.744113v1)
- **Raw mass spectrometry data:** [PRIDE accession PXD082645](https://www.ebi.ac.uk/pride/archive/projects/PXD082645/public)
- **Processed data:** included in this repository as `PME13_CombinedTable.7z`.

## Requirements

- R (4.x recommended)
- R packages used by the analysis script:

```r
install.packages(c(
  "ggplot2", "stringr", "tidyr", "tidyverse", "ggrepel", "ggpubr",
  "ggupset", "MASS", "RColorBrewer", "scales", "future.apply",
  "arrow", "Polychrome", "rstudioapi"
))
```

## Getting started

1. Clone this repository.

```bash
git clone https://github.com/MSPCF/PME13.git
cd PME13
```

2. Extract the combined data table so that `PME13_CombinedTable.parquet` is in the repository root, next to `PME13_Analysis.R`.

```bash
7z x PME13_CombinedTable.7z
```

On Windows you can also right-click `PME13_CombinedTable.7z` and use **7-Zip → Extract Here**.

3. Open `PME13_Analysis.R` in RStudio and run it from top to bottom. The script sets the working directory to the script location using RStudio's source editor context and creates the output folders `figures/` and `tables/` automatically.

## Analysis overview

The input data are already intensity-normalized per file and filtered to protein groups with at least two peptides within each dataset.

| Output | Description |
| --- | --- |
| `figures/Fig1a.*` | Counts of protein groups, peptides, and features by taxonomy, loading tier, and acquisition method (DDA/DIA). |
| `figures/Fig1b.*` | Contaminant/host/bacterial feature composition across tiers and methods. |
| `figures/Fig1c.*` | UpSet plot of shared protein groups between DDA and DIA by taxonomy. |
| `figures/Fig1d.*` | Global coefficient of variation (CV) of protein intensities by method and tier. |
| `figures/Fig2.*` | Features (PSMs) per dataset colored by MS instrument across tiers and methods. |
| `figures/Fig3a.*` | Recovery ratio (rho) of heat-stressed vs. reference signals per dataset. |
| `figures/Fig3b.*` | Recovery ratio (rho) by MS instrument. |
| `figures/Fig4a.*` | Coefficients and confidence intervals of the linear model for recovery. |
| `figures/Fig4b-d.*` | Recovery by loading tier, reduction/alkylation, and DDM. |
| `figures/FigS2a-b.*` | Contaminant PSMs per replicate for DDA and DIA acquisitions. |
| `figures/FigS3a-b.*` | Protein intensity CV per laboratory/dataset and tier for DDA and DIA. |
| `figures/<METHOD>_<INSTRUMENT>/` | Per-instrument summary plots and tab-separated metadata/quantification tables. |
| `tables/TableS2.txt` | Linear-model sensitivity analysis across recovery-validity thresholds (rho = 1, 1.2, 1.4, 1.6, and no cutoff). |

## Notes on the data

`PME13_CombinedTable.parquet` contains, among other fields:

- identification and quantification fields: `file`, `DB`, `AC`, `Sequence`, `Modified.sequence`, `z`, `Proteins`, `PG`, `Protein.names`, `Intensity`, `Feature`, `Name`, `Annot`, `Gene`, `Description`, `taxonomy`, `totalInt`, `normInt`, `Pep_countPG`;
- experimental design fields: `lab`, `labID`, `Dataset`, `sample`, `method`, `ng`, `rep`, `Injection.order`, `MS_newName`, `Tier`.

`PME13_metadata.txt` provides the acquisition and sample-preparation metadata for each file, including instrument, reduction/alkylation, enzyme and amount, digestion buffer and volume, HPLC, gradient length, column length, and DDM status.

## Citation

If you use this code or data, please cite the preprint:

Arauz-Garofalo, G., Ciordia, S., Gonzalez de Peredo, A., et al. *A generalizable normalization framework to decouple protocol and instrument effects: Application to high-sensitivity proteomics multicentric study (PME13).* bioRxiv (2026). https://doi.org/10.64898/2026.08.16.744113

The full author list is available in [`CITATION.cff`](CITATION.cff). The citation will be updated when the peer-reviewed article is published.

## License

- **Analysis code** (`PME13_Analysis.R`): released under the [MIT License](LICENSE).
- **Processed data and metadata** (`PME13_CombinedTable.7z`, `PME13_metadata.txt`): released under the [Creative Commons Attribution 4.0 International License](LICENSE-DATA.txt) (CC BY 4.0).

## Contact

For questions, bug reports, or suggestions, please open an issue on this repository.
