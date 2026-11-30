# Optional SynGO gene-list enrichment; requires external reference files.
# Run from repository root AFTER checking the annotation release and gene mapping.

if (!requireNamespace("readxl",quietly=TRUE) || !requireNamespace("clusterProfiler",quietly=TRUE) ||
    !requireNamespace("org.Mm.eg.db",quietly=TRUE)) stop("Install readxl, clusterProfiler, org.Mm.eg.db")
syngo_path <- "references/SynGO_genes.xlsx"  # not bundled
mapping_path <- "references/human_mouse_names.csv"  # not bundled
if (!file.exists(syngo_path) || !file.exists(mapping_path)) stop("Provide SynGO and gene-mapping reference files in references/")
dat <- read.csv("data/in_vitro/Syn-Cal-ID mCN.csv",stringsAsFactors=FALSE)
syngo <- readxl::read_excel(syngo_path)
mapping <- read.csv(mapping_path,stringsAsFactors=FALSE)
stopifnot("hgnc_symbol" %in% names(syngo),all(c("human","mouse") %in% names(mapping)))
syngo_mouse <- merge(syngo,mapping,by.x="hgnc_symbol",by.y="human")
syngo_mouse <- syngo_mouse[!duplicated(syngo_mouse$hgnc_symbol),]

# Original screen: residual Z-score > 1.3.
hits <- unique(na.omit(dat$Gene[dat$Zscore > 1.3 & !is.na(dat$Zscore)]))
background <- unique(na.omit(syngo_mouse$mouse))

# Evaluate whether this is the correct statistical background before interpreting enrichment.
res_bp <- clusterProfiler::enrichGO(gene=hits,OrgDb=org.Mm.eg.db::org.Mm.eg.db,
    keyType="SYMBOL",ont="BP",pvalueCutoff=0.05,qvalueCutoff=0.1,universe=background)
res_mf <- clusterProfiler::enrichGO(gene=hits,OrgDb=org.Mm.eg.db::org.Mm.eg.db,
    keyType="SYMBOL",ont="MF",pvalueCutoff=0.05,qvalueCutoff=0.1,universe=background)
dir.create("results/in_vitro",recursive=TRUE,showWarnings=FALSE)
write.csv(as.data.frame(res_bp),"results/in_vitro/GO_BP.csv",row.names=FALSE)
write.csv(as.data.frame(res_mf),"results/in_vitro/GO_MF.csv",row.names=FALSE)
