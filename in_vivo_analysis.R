# Cal-ID / cpTurboID in vivo analysis
# Input: processed protein-level CSV
# N = negative control; C = Cal-ID; T = cpTurboID; three replicates per group.
# This script uses precomputed normalized columns, residuals, and Z-scores.
# It does NOT recompute normalization or claim inferential significance.

required_packages <- c("ggplot2", "ggrepel", "ggfortify")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing_packages)) stop("Install R packages: ", paste(missing_packages, collapse=", "))

input_file <- "data/in_vivo/Syn-Cal-ID in vivo.csv"
output_dir <- "results/in_vivo"
dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)
dat <- read.csv(input_file, check.names=FALSE, stringsAsFactors=FALSE)
required_cols <- c("Gene", "MedC", "MedT", "Cdiff", "Zscore", "is_hit",
                   "N1", "N2", "N3",
                   "C1", "C2", "C3",
                   "T1", "T2", "T3")
stopifnot(all(required_cols %in% names(dat)))

# Positive residual: Cal-ID is above the value predicted by the original LOESS model.
# The threshold is a descriptive screening rule, not a corrected p-value.
threshold <- 1.0
dat$highlight <- ifelse(!is.na(dat$Zscore) & dat$Zscore > threshold, "candidate", "other")
hits <- dat[!is.na(dat$Zscore) & dat$Zscore > threshold, , drop=FALSE]
hits <- hits[order(-hits$Zscore), , drop=FALSE]
write.csv(hits, file.path(output_dir, "candidate_proteins.csv"), row.names=FALSE)

# Highlight genes selected in the script.
selected_genes <- c("Dlg4", "Calm1", "Iqsec1", "Dlg1", "Anks1a", "Dlgap4", "Actn1", "Shisa6")
label_df <- dat[!is.na(dat$Gene) & dat$Gene %in% selected_genes, , drop=FALSE]
label_df$Label <- label_df$Gene

# Plot the same MedT/MedC comparison and candidate highlight threshold as JWK.
# Explicitly draw the LOESS fit using the original span=0.3 (rather than ggplot default).
fit <- stats::loess(MedC ~ MedT, data=dat, span=0.3)
plot_dat <- data.frame(MedT=seq(min(dat$MedT,na.rm=TRUE), max(dat$MedT,na.rm=TRUE),length.out=200))
plot_dat$MedC <- predict(fit, newdata=plot_dat)
plot_dat <- plot_dat[is.finite(plot_dat$MedC), , drop=FALSE]
p <- ggplot2::ggplot(dat, ggplot2::aes(x=MedT, y=MedC)) +
  ggplot2::geom_point(data=dat[dat$highlight=="other",,drop=FALSE], color="grey70", size=1.2, alpha=0.6) +
  ggplot2::geom_point(data=dat[dat$highlight=="candidate",,drop=FALSE], color="red3", size=1.5, alpha=0.75) +
  ggplot2::geom_line(data=plot_dat, ggplot2::aes(x=MedT,y=MedC), inherit.aes=FALSE, color="#1B9E77", linewidth=0.8) +
  ggplot2::geom_point(data=label_df, ggplot2::aes(color=Gene), size=2) +
  ggrepel::geom_text_repel(data=label_df, ggplot2::aes(label=Label, color=Gene), size=3.5, max.overlaps=Inf, show.legend=FALSE) +
  ggplot2::coord_cartesian(xlim=c(-1,4), ylim=c(-2,9)) +
  ggplot2::labs(x="cpTurboID vs negative control", y="Cal-ID vs negative control",
                title="In Vivo Cal-ID vs cpTurboID", subtitle=paste0("Red: residual Z-score > ",threshold)) +
  ggplot2::theme_classic() + ggplot2::theme(legend.position="none")
ggplot2::ggsave(file.path(output_dir,"regression_candidates.pdf"), p, width=7,height=6)

# PCA on the nine ORIGINAL measurement columns, in the same N/C/T order.
sample_cols <- c("N1", "N2", "N3", "C1", "C2", "C3", "T1", "T2", "T3")
x <- as.matrix(dat[,sample_cols,drop=FALSE])
storage.mode(x) <- "double"
valid <- rowSums(!is.finite(x)) == 0
x <- x[valid,,drop=FALSE]
# Remove constant proteins to avoid zero-variance features dominating PCA diagnostics.
x <- x[apply(x,1,sd)>0,,drop=FALSE]
if (nrow(x)<2) stop("Too few complete nonconstant proteins for PCA")
pc <- prcomp(t(x), center=TRUE, scale.=FALSE)
sampleinfo <- data.frame(Sample=c("N1","N2","N3","C1","C2","C3","T1","T2","T3"),
                         Type=rep(c("N","C","T"),each=3), rep=rep(c("1","2","3"),3))
p_pca <- ggfortify::autoplot(pc, data=sampleinfo, colour="rep", shape="Type", size=4) + ggplot2::theme_classic()
ggplot2::ggsave(file.path(output_dir,"PCA.pdf"),p_pca,width=8,height=5)
message("in_vivo: ",nrow(dat)," proteins; ",nrow(hits)," candidate proteins (Z > ",threshold,")")
