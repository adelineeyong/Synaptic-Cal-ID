# In vitro TMT quantitative proteomics: Cal-ID versus cpTurboID
# Documented adaptation of the April 2023 re-analysis.
# Groups: N = negative control; C = Cal-ID; T = cpTurboID.
# Three labeled replicates per group: N1-N3, C1-C3, T1-T3.
# Run from the repository root; place the input CSV in data/.
# Packages: RColorBrewer, ggfortify, dplyr (loaded but not explicitly used).
# This script has not been executed or validated against the input dataset.

# Create an output directory before opening PDF devices.
dir.create(file.path("results", "in_vitro"), showWarnings = FALSE, recursive = TRUE)

# 2023Apr re-analysis for consistency

# INPUT: expects the original exported TMT protein-level quantitation CSV.
# Column names are renamed below to distinguish sample comparisons.

# Reading results
mCN_PSD <- read.csv(file.path("data", "in_vitro", "Jan_Adeline_feb22-CalID_TMT-quant-sent.csv"))
#organizing column names 
colnames(mCN_PSD) <- sub("([CNT][123])$", "\\1vN", colnames(mCN_PSD))
colnames(mCN_PSD) <- sub("([CNT][123])[.]1$", "\\1vT", colnames(mCN_PSD))
colnames(mCN_PSD) <- sub("([CNT][123])[.]2$", "\\1vNsd", colnames(mCN_PSD))
colnames(mCN_PSD) <- sub("([CNT][123])[.]3$", "\\1vTsd", colnames(mCN_PSD))


# QUALITY FILTERS: retain proteins supported by at least two peptides;
# remove entries whose Protein.Name contains the case-sensitive text "Keratin".

#remove rows with count less than 2
mCN_PSD <- mCN_PSD[(mCN_PSD$n.Peptides.used.in.quantitation > 1),]
#remove keratin
mCN_PSD <- mCN_PSD[!grepl("Keratin", mCN_PSD$Protein.Name),]

# PER-REPLICATE MEDIAN SCALING: each ratio column is divided by its
# column median. This does not log-transform the measurements.
# Missing values or zero medians may require additional handling.

#internal normalization by median value
mCN_PSD$C1N <- (mCN_PSD$C1vN) / median(mCN_PSD$C1vN)
mCN_PSD$C2N <- (mCN_PSD$C2vN) / median(mCN_PSD$C2vN)
mCN_PSD$C3N <- (mCN_PSD$C3vN) / median(mCN_PSD$C3vN)

mCN_PSD$T1N <- (mCN_PSD$T1vN) / median(mCN_PSD$T1vN)
mCN_PSD$T2N <- (mCN_PSD$T2vN) / median(mCN_PSD$T2vN)
mCN_PSD$T3N <- (mCN_PSD$T3vN) / median(mCN_PSD$T3vN)

# SUMMARIZE: per-protein median across three C and three T replicates.

#adding columns of median (biological replicates)
mCN_PSD$MedC <- apply(mCN_PSD[,c("C1N", "C2N", "C3N")], 1, "median")
mCN_PSD$MedT <- apply(mCN_PSD[,c("T1N", "T2N", "T3N")], 1, "median")

#preparing for plotting
library("RColorBrewer")
pal <- brewer.pal(6, "Dark2")

# LOESS: fit the relationship MedC ~ MedT (span = 0.3).
# Cdiff is the observed minus fitted MedC; it is NOT a p-value.

## Predict Cal-ID/negative-control values (MedC) from cpTurboID/negative-control values (MedT); calculate observed-minus-predicted residuals.
f <- loess(MedC ~ MedT, mCN_PSD, span=0.3)
mCN_PSD$Cpred <- predict(f, mCN_PSD$MedT)
mCN_PSD$Cdiff <- mCN_PSD$MedC - mCN_PSD$Cpred

#preparing for plotting: resetting color value
mCN_PSD$color <- NA

# VISUAL ANNOTATION: assign colors to a predefined set of gene symbols.

#assigning color values to selected genes
mCN_PSD[mCN_PSD$Gene == "Dlg4",]$color <- "black"
mCN_PSD[mCN_PSD$Gene == "Calm1",]$color <- pal[[1]]
mCN_PSD[mCN_PSD$Gene == "Ctnnd2",]$color <- pal[[2]]
mCN_PSD[mCN_PSD$Gene == "Traf3",]$color <- pal[[3]]
mCN_PSD[mCN_PSD$Gene == "Arl8a",]$color <- pal[[4]]
mCN_PSD[mCN_PSD$Gene == "Anxa2",]$color <- pal[[5]]
mCN_PSD[mCN_PSD$Gene == "Ppp1cb",]$color <- pal[[6]]

# OUTPUT 1: scatter plot with fitted LOESS trend and selected gene labels.
# The plotting limits are fixed to the original analysis.

#generate a PDF file, plot regression with annotations, and close/write the file
pdf(file.path("results", "in_vitro", "20230420_mCN_regression.pdf"), useDingbats=FALSE)
plot(mCN_PSD$MedT, mCN_PSD$MedC, pch=21, cex=0.25, col="darkgrey", bg="darkgrey",
     xlim=c(-2,6), ylim=c(-3,16),
     xlab="cpTurboID vs Ctrl", ylab="Cal-ID vs Ctrl")
points(mCN_PSD$MedT, mCN_PSD$MedC, pch=21, col=mCN_PSD$color, bg=mCN_PSD$color)
px <- seq(quantile(mCN_PSD$MedC, 0.02), quantile(mCN_PSD$MedT, 0.98), length.out=100)
lines(px, predict(f, px), type="l", col=pal[[4]])
text(x=mCN_PSD$MedT, y=mCN_PSD$MedC, pos=3, labels=ifelse(is.na(mCN_PSD$color), NA, mCN_PSD$Gene), col=mCN_PSD$color)
dev.off()


# PCA: inspect variation among nine samples (N/C/T, three each).
# IMPORTANT: original code selects columns 10:18 by POSITION; confirm
# they are the intended quantitative measurements in your CSV.
# prcomp() requires numeric data without missing/non-finite values.

#preparing for PCA plotting
library(ggfortify)
library(dplyr)

#extracing values that you need for PCA
tmp <- mCN_PSD[,c(10:18)]
row.names(tmp) <- NULL

# SAMPLE METADATA: sample order must match columns in tmp exactly.

#generate a table with your sample info
sampleinfo <- data.frame(Sample=c("N1", "N2", "N3","C1", "C2", "C3","T1", "T2", "T3" ), Type=c("N", "N", "N","C", "C", "C","T", "T", "T"), rep=c("1", "2", "3","1", "2", "3","1", "2", "3"))
# OUTPUT 2: PCA PDF, with point color representing replicate number
# and point shape representing sample type.

#PCA computation and plotting
pcDat <- prcomp(t(tmp))
pdf(file.path("results", "in_vitro", "20230420_mCN_PCA.pdf"), width=8, height=5, useDingbats=FALSE)
autoplot(pcDat,
         data = sampleinfo, 
         colour="rep", 
         shape="Type",
         size=5)
dev.off()
