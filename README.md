# Cal-ID / cpTurboID proteomics: in vitro and in vivo

Reproducible R scripts for two protein-level quantitative mass spectrometry analyses. The experiments are kept separate to avoid conflating their input formats and results. Original scripts are retained under `archive/`.

## Experimental groups

- **N**: negative control
- **C**: Cal-ID
- **T**: cpTurboID

Three labeled replicates per group (`N1`–`N3`, `C1`–`C3`, `T1`–`T3`).

## Repository structure

```text
scripts/
  in_vitro_CalID_analysis.R
  in_vivo_CalID_analysis.R
data/
  in_vitro/     
  in_vivo/      
results/
  in_vitro/
  in_vivo/
archive/
  original_analysis.R
  original_in_vivo_analysis.R
DATA_VALIDATION.md
IN_VIVO_VALIDATION.md
```

## Running the analyses

Install R and the packages `RColorBrewer` and `ggfortify` (the in vitro script also loads `dplyr`).

```r
install.packages(c("RColorBrewer", "ggfortify", "dplyr"))
```

Copy the input files to the following paths (they are excluded from Git by default):

- `data/in_vitro/Jan_Adeline_feb22-CalID_TMT-quant-sent.csv`
- `data/in_vivo/Cal-ID_IV_Mar2023.csv`

Run from the project root:

```r
source("scripts/in_vitro_CalID_analysis.R")
source("scripts/in_vivo_CalID_analysis.R")
```

## Analysis outline

Both workflows filter proteins supported by >1 quantitation peptide and remove keratin entries, apply the original per-column median division, summarize C/T replicates, fit LOESS (`MedC ~ MedT`, `span = 0.3`), and visualize selected proteins. The in vivo script additionally exports residuals and a sorted table. Both perform PCA on the nine original sample columns.

Interpretation: LOESS residuals quantify deviation from the fitted C/T relationship, not statistical significance.

