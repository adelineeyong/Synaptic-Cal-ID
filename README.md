# synaptic Cal-ID in vitro and in vivo proteomics

Both experiments compare **Cal-ID (C)** and **cpTurboID (T)** with a **negative control (N)**, with three replicate measurements per condition.


The scripts read the **processed exports** provided with this project, not the raw MS instrument data. This is for synaptic Cal-ID manuscript review process.
They regenerate candidate tables and visualization using the revised screening thresholds (**Z > 1.3 in vitro**, **Z > 1.0 in vivo**). 
They do not reproduce upstream quantification or establish inferential significance.

**System requirements**

The analyses require R and the following R packages:

ggplot2

ggrepel

ggfortify

No non-standard hardware is required. The scripts can be run on a standard desktop or laptop computer.

**Installation**

Install R from the Comprehensive R Archive Network (CRAN).

Required packages can be installed in R using:

install.packages(c("ggplot2", "ggrepel", "ggfortify"))

Typical setup time is less than 10 minutes on a standard desktop computer, assuming R is already installed.

**Running the analysis**
The repository contains separate R scripts for analysis of the in vitro and in vivo datasets:

To reproduce an analysis, open the appropriate script in R or RStudio and ensure that the corresponding processed input data file is available at the path specified in the script.

Run the complete script to regenerate the candidate protein tables and associated visualizations.

Expected runtime on a standard desktop computer is approximately 2 mins per analysis.

**Expected output**

The scripts generate:
- candidate protein tables based on the specified Z-score screening thresholds;
- processed values used for visualization; and
- visualizations of the proteomics results.

The generated candidate lists should be interpreted as proteins meeting these screening criteria and not as proteins identified as statistically significant by inferential hypothesis testing.

**Reproducing the manuscript analysis****

To reproduce the proteomics analyses used during review of the Synaptic Cal-ID manuscript:
1. Use the processed input datasets provided with the project.
2. Run in_vitro_analysis for the in vitro proteomics analysis.
3. Run in_vivo_analysis for the in vivo proteomics analysis.
4. Use the screening threshold Z > 1.3 for the in vitro analysis and Z > 1.0 for the in vivo analysis.
5. Compare the resulting candidate tables and visualizations with the corresponding results reported in the manuscript.
