# We can do the analysis with dmrs, but it doesn't matter
# it might be desirable to summarize methylation information over tiling windows rather than doing base-pair
tiles = tileMethylCounts(meth,win.size=1000,step.size=1000,cov.bases = 5)
head(tiles[[1]],3)

saveRDS(tiles, "/home/arbya/wrk/dna_methylation/differential_methylation_analysis/meth_filt5_norm_10sam_overlap_sds_ctot_dmr.rds")

# Performed analysis on command line using SLURM 
myDiff_dmr <- readRDS("/home/arbya/wrk/dna_methylation/differential_methylation_analysis/methdiff_filt5_norm_10sam_overlap_sds_ctot_dmr.rds")

# Least stringent (shrinMN, FDR = 0.1), medium stringent (MN, FDR = 0.1), most stringent (MN, FDR = 0.05) 
df_dmr <- getData(myDiff)
df_sig_dmr <- df_dmr[df_dmr$qvalue < 0.1, ]

# Keep only canonical
canonical_chr <- paste0("chr", c(1:38, "X"))
# Logical vector: TRUE for CpGs on canonical chromosomes
df_sig_dmr <- df_sig_dmr[df_sig_dmr$chr %in% canonical_chr, ]
cat("Rows retained:", nrow(df_sig_dmr), "\n")

# Create GRanges object for significant CpGs
dmr_gr <- GRanges(
  seqnames = df_sig_dmr$chr, 
  ranges = IRanges(start = df_sig_dmr$start, end = df_sig_dmr$end),
  strand = "*", 
  methyl_dff = df_sig_dmr$meth.diff, 
  qvalue = df_sig_dmr$qvalue, 
  pvalue = df_sig_dmr$pvalue
)

# map those cpgs onto genes
gtf <- rtracklayer::import("/home/arbya/wrk/scRNAseq_analysis/reference_genomes/ucsc_canfam4/canFam4.ncbiRefSeq.gtf")
# transcripts <- gtf[gtf$type == "transcript"]

overlaps <- findOverlaps(dmr_gr, gtf)

dmrs_matched <- dmr_gr[queryHits(overlaps)]
genes_matched <- gtf[subjectHits(overlaps)]

overlap_dmr_df <- data.frame(
  chr = as.character(seqnames(dmrs_matched)),
  dmr_start = start(dmrs_matched),
  dmr_end = end(dmrs_matched),
  meth_diff = mcols(dmrs_matched)$methyl_dff,
  qvalue = mcols(dmrs_matched)$qvalue,
  pvalue = mcols(dmrs_matched)$pvalue,
  
  gene_chr = as.character(seqnames(genes_matched)),
  gene_start = start(genes_matched),
  gene_end = end(genes_matched),
  gene_strand = as.character(strand(genes_matched)),
  gene_id = mcols(genes_matched)$gene_id,
  gene_name = mcols(genes_matched)$gene_name
)

length(unique(overlap_dmr_df$gene_name))
