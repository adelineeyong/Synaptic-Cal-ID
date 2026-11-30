# synaptic Cal-ID quantitative proteomics: in vitro and in vivo

Reproducible R scripts for two protein-level quantitative mass spectrometry analyses. The experiments are kept separate to avoid conflating their input formats and results. Original scripts are retained under `archive/`.

## Experimental groups

- **N**: negative control
- **C**: Cal-ID
- **T**: cpTurboID

Three labeled replicates per group (`N1`–`N3`, `C1`–`C3`, `T1`–`T3`).


## Analysis outline

Both workflows filter proteins supported by >1 quantitation peptide and remove keratin entries, apply the original per-column median division, summarize C/T replicates, fit LOESS (`MedC ~ MedT`, `span = 0.3`), and visualize selected proteins. The in vivo script additionally exports residuals and a sorted table. Both perform PCA on the nine original sample columns.

Interpretation: LOESS residuals quantify deviation from the fitted C/T relationship, not statistical significance.

