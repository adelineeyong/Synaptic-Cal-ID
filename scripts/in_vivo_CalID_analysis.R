# In vivo Cal-ID versus cpTurboID quantitative proteomics
# Documented adaptation of Cal-ID_IV_Mar2023_analysis.R.
# N = negative control; C = Cal-ID; T = cpTurboID (verify for in vivo).
# Run from repository root. Requires RColorBrewer and ggfortify.
# IMPORTANT: original median division is retained; confirm quantitative scale.

input_file <- file.path("data", "in_vivo", "Cal-ID_IV_Mar2023.csv")
output_dir <- file.path("results", "in_vivo")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Import protein-level MS quantification and filter low peptide support.
Cal_PSD <- read.csv(input_file, check.names = TRUE)
Cal_PSD <- Cal_PSD[Cal_PSD$n.peptides.used.in.Quant > 1, ]
Cal_PSD <- Cal_PSD[!grepl("Keratin", Cal_PSD$Protein.Name), ]

# 2. Divide each C/T replicate by its column median (original procedure).
# WARNING: negative values are present in the CSV. If these are log2 ratios,
# dividing by medians may be inappropriate; verify upstream processing.
for (group in c("C", "T")) {
  for (replicate in 1:3) {
    column <- paste0(group, replicate)
    column_median <- median(Cal_PSD[[column]])
    if (!is.finite(column_median) || column_median == 0) {
      stop("Cannot median-divide column: ", column)
    }
    Cal_PSD[[paste0(column, "N")]] <- Cal_PSD[[column]] / column_median
  }
}

# 3. Median across the three replicates per experimental condition.
Cal_PSD$MedC <- apply(Cal_PSD[, c("C1N", "C2N", "C3N")], 1, median)
Cal_PSD$MedT <- apply(Cal_PSD[, c("T1N", "T2N", "T3N")], 1, median)

# 4. Fit a non-linear LOESS relationship; residuals are descriptive, not p-values.
library(RColorBrewer)
pal <- brewer.pal(6, "Dark2")
f <- loess(MedC ~ MedT, data = Cal_PSD, span = 0.3)
Cal_PSD$Cpred <- predict(f, newdata = Cal_PSD)
Cal_PSD$Cdiff <- Cal_PSD$MedC - Cal_PSD$Cpred

# 5. Highlight selected proteins on the comparison plot.
Cal_PSD$color <- NA_character_
gene_colors <- c(Dlg4 = "black", Calm1 = pal[1], Plec = pal[2],
                 Grm7 = pal[3], Shisa6 = pal[4], Sorbs2 = pal[5], Magi3 = pal[6])
for (gene in names(gene_colors)) {
  Cal_PSD$color[Cal_PSD$Gene == gene] <- gene_colors[[gene]]
}

pdf(file.path(output_dir, "in_vivo_regression.pdf"), useDingbats = FALSE)
plot(Cal_PSD$MedT, Cal_PSD$MedC, pch = 21, cex = 0.25,
     col = "darkgrey", bg = "darkgrey", xlim = c(-1.5, 4.5),
     ylim = c(-3, 10), xlab = "cpTurboID vs Ctrl", ylab = "Cal-ID vs Ctrl")
points(Cal_PSD$MedT, Cal_PSD$MedC, pch = 21,
       col = Cal_PSD$color, bg = Cal_PSD$color)
# Correct the original plot's x-axis grid: both endpoints must use MedT.
px <- seq(quantile(Cal_PSD$MedT, 0.02),
          quantile(Cal_PSD$MedT, 0.98), length.out = 100)
lines(px, predict(f, newdata = data.frame(MedT = px)), col = pal[4])
text(Cal_PSD$MedT, Cal_PSD$MedC, pos = 3,
     labels = ifelse(is.na(Cal_PSD$color), NA, Cal_PSD$Gene),
     col = Cal_PSD$color)
dev.off()

# 6. Residual plot: positive Cdiff = Cal-ID above fitted expectation.
pdf(file.path(output_dir, "in_vivo_residuals.pdf"), useDingbats = FALSE)
plot(Cal_PSD$MedT, Cal_PSD$Cdiff, pch = 21, cex = 0.25,
     col = "darkgrey", bg = "darkgrey", xlim = c(-3, 5), ylim = c(-3, 10),
     xlab = "cpTurboID vs negative control", ylab = "Cal-ID LOESS residual")
points(Cal_PSD$MedT, Cal_PSD$Cdiff, pch = 21,
       col = Cal_PSD$color, bg = Cal_PSD$color)
text(Cal_PSD$MedT, Cal_PSD$Cdiff, pos = 3,
     labels = ifelse(is.na(Cal_PSD$color), NA, Cal_PSD$Gene),
     col = Cal_PSD$color)
dev.off()

# 7. Export ranked table (descending residual, matching original analysis).
Cal_PSD <- Cal_PSD[order(-Cal_PSD$Cdiff), ]
write.csv(Cal_PSD, file.path(output_dir, "in_vivo_loess.csv"), row.names = FALSE)

# 8. PCA on original nine numeric sample columns (not normalized derivatives).
# Explicit names prevent accidental changes if the CSV column order changes.
library(ggfortify)
sample_cols <- c("N1", "N2", "N3", "C1", "C2", "C3", "T1", "T2", "T3")
tmp <- Cal_PSD[, sample_cols]
stopifnot(all(vapply(tmp, is.numeric, logical(1))), !anyNA(tmp))
sampleinfo <- data.frame(Sample = sample_cols,
                         Type = rep(c("N", "C", "T"), each = 3),
                         rep = rep(as.character(1:3), 3))
pcDat <- prcomp(t(tmp))
pdf(file.path(output_dir, "in_vivo_PCA.pdf"), width = 8, height = 5,
    useDingbats = FALSE)
print(autoplot(pcDat, data = sampleinfo, colour = "rep", shape = "Type", size = 5))
dev.off()
