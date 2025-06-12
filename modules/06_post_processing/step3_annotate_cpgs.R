myDiff <- readRDS("/home/arbya/wrk/dna_methylation/differential_methylation_analysis/methdiff_filt5_norm_10sam_overlap_sds_ctot.rds")

# Least stringent (shrinMN, FDR = 0.1), medium stringent (MN, FDR = 0.1), most stringent (MN, FDR = 0.05) 
df <- getData(myDiff)
df_sig <- df[df$qvalue < 0.1, ]

# Keep only canonical
canonical_chr <- paste0("chr", c(1:38, "X"))
# Logical vector: TRUE for CpGs on canonical chromosomes
df_sig <- df_sig[df_sig$chr %in% canonical_chr, ]
cat("Rows retained:", nrow(df_sig), "\n")

# Create GRanges object for significant CpGs
cpg_gr <- GRanges(
  seqnames = df_sig$chr, 
  ranges = IRanges(start = df_sig$start, end = df_sig$end),
  strand = "*", 
  methyl_dff = df_sig$meth.diff, 
  qvalue = df_sig$qvalue, 
  pvalue = df_sig$pvalue
)

# map those cpgs onto genes
gtf <- rtracklayer::import("/home/arbya/wrk/scRNAseq_analysis/reference_genomes/ucsc_canfam4/canFam4.ncbiRefSeq.gtf")
# transcripts <- gtf[gtf$type == "transcript"]

overlaps <- findOverlaps(cpg_gr, gtf)

cpgs_matched <- cpg_gr[queryHits(overlaps)]
genes_matched <- gtf[subjectHits(overlaps)]

overlap_df <- data.frame(
  chr = as.character(seqnames(cpgs_matched)),
  dmr_start = start(cpgs_matched),
  dmr_end = end(cpgs_matched),
  meth_diff = mcols(cpgs_matched)$methyl_dff,
  qvalue = mcols(cpgs_matched)$qvalue,
  pvalue = mcols(cpgs_matched)$pvalue,
  
  gene_chr = as.character(seqnames(genes_matched)),
  gene_start = start(genes_matched),
  gene_end = end(genes_matched),
  gene_strand = as.character(strand(genes_matched)),
  gene_id = mcols(genes_matched)$gene_id,
  gene_name = mcols(genes_matched)$gene_name
)

length(unique(overlap_df$gene_name))

hyper_methyl <- filter(overlap_df, meth_diff > 0)
hypo_methyl <- filter(overlap_df, meth_diff < 0)

hyper_methyl <- as.data.frame(unique(hyper_methyl$gene_name))
hypo_methyl <- as.data.frame(unique(hypo_methyl$gene_name))

gene_name_df <- as.data.frame(unique(overlap_df$gene_name))
colnames(gene_name_df) <- "gene_name"
write.table(gene_name_df, "/home/arbya/wrk/dna_methylation/differential_methylation_analysis/cfam_wgbs_analysis/diffmeth_genes_5filt_norm_sds_ctot.tsv", quote = F, sep = "\t", row.names = F)

# Let's see where these bases are in regards to genes
unique(gtf$type)

transcripts <- gtf[gtf$type == "transcript"]
exons <- gtf[gtf$type == "exon"]
exons$type <- "exon"

# Split the exons by transcript
exons_by_tx <- split(exons, exons$transcript_id)

# Function to get introns from a list of exons
get_introns <- function(exons) {
  if (length(exons) < 2) return(NULL)
  exons <- sort(exons)  # sort by start
  gaps_all <- gaps(exons) # compute gaps between exons
  
  tx_range <- range(exons)
  
  introns <- gaps_all[
    seqnames(gaps_all) == seqnames(tx_range) &
      strand(gaps_all) == strand(tx_range) &
      start(gaps_all) > start(tx_range) &
      end(gaps_all) < end(tx_range)
  ]
  
  if (length(introns) == 0) return(NULL)
  
  return(introns)
}

# test 
exons_by_tx_test <- exons_by_tx[[3]] # worked
get_introns(exons_by_tx_test)

# Filter for multi-exon transcripts
exons_by_tx_filtered <- exons_by_tx[lengths(exons_by_tx) >= 2]

# Extract introns
introns_list <- lapply(names(exons_by_tx_filtered), function(tx_id) {
  exons <- exons_by_tx_filtered[[tx_id]]
  introns <- get_introns(exons)
  if (!is.null(introns)) {
    introns$transcript_id <- tx_id  # add transcript_id directly
    return(introns)
  } else {
    return(NULL)
  }
})
# Drop NULLs safely
introns_list_clean <- compact(introns_list)
# Combine into one GRanges
introns_gr <- do.call(c, introns_list_clean)
# Confirm
introns_gr

transcripts_df <- as.data.frame(transcripts)
transcripts_df <- select(transcripts_df, c("transcript_id", "gene_id", "gene_name"))
introns_df <- as.data.frame(introns_gr)
introns_df <-inner_join(transcripts_df, introns_df, by = "transcript_id")
introns_gr <- GRanges(introns_df)
saveRDS(introns_gr, "/home/arbya/wrk/dna_methylation/differential_methylation_analysis/cfam_wgbs_analysis/introns_gr_complete.rds")

# Create the features
start_codons <- gtf[gtf$type == "start_codon"]
stop_codons <- gtf[gtf$type == "stop_codon"]
UTR5 <- gtf[gtf$type == "5UTR"]
UTR3 <- gtf[gtf$type == "3UTR"]
tss <- resize(transcripts, width = 1, fix = "start")
tss$type <- "tss"
promoters <- promoters(transcripts, upstream = 2000, downstream = 500)
promoters$type <- "promoter"

# Find the overlaps
gene_regions <- c(exons, introns_gr, tss, promoters, UTR3, UTR5, start_codons, stop_codons)
overlaps <- findOverlaps(cpg_gr, gene_regions)
cpg_gr$in_promoter <- countOverlaps(cpg_gr, promoters) > 0
cpg_gr$in_tss <- countOverlaps(cpg_gr, tss) > 0
cpg_gr$in_exon <- countOverlaps(cpg_gr, exons) > 0
cpg_gr$in_5UTR <- countOverlaps(cpg_gr, UTR5) > 0
cpg_gr$in_3UTR <- countOverlaps(cpg_gr, UTR3) > 0
cpg_gr$in_start_codon <- countOverlaps(cpg_gr, start_codons) > 0
cpg_gr$in_stop_codon <- countOverlaps(cpg_gr, stop_codons) > 0
cpg_gr$in_introns <- countOverlaps(cpg_gr, introns_gr) > 0
cpg_gr$annotation <- NA_character_

annotation_cols   <- c("in_introns", "in_exon", "in_tss", "in_promoter", "in_5UTR", "in_3UTR", "in_start_codon", "in_stop_codon")
annotation_labels <- c("intron", "exon", "tss", "promoter", "5UTR", "3UTR", "start_codon", "stop_codon")

mat <- as.data.frame(mcols(cpg_gr)[, annotation_cols])

annot_out <- pmap(
  mat,
  function(...) {
    hits <- as.logical(c(...))
    labs <- annotation_labels[hits]
    n <- length(labs)
    list(
      annotation = if (n == 0) "intergenic" else paste(labs, collapse = ";"),
      annotation_count = n
    )
  }
)

mcols(cpg_gr)$annotation       <- sapply(annot_out, `[[`, "annotation")
mcols(cpg_gr)$annotation_count <- sapply(annot_out, `[[`, "annotation_count")

cpg_gr$nearest_gene_id <- NA_character_
cpg_gr$nearest_gene_name <- NA_character_
cpg_gr$nearest_transcript_name <- NA_character_
cpg_gr$distance_to_gene <- NA_character_

# features: a list of GRanges objects, in the order of annotation_labels
# annotation_labels: a character vector, one label per feature GRanges (in the same order)
# cpg_gr: your CpG GRanges to annotate

annotate_cpgs_multi_full <- function(cpg_gr, features, annotation_labels,
                                     gene_id_col="gene_id",
                                     gene_name_col="gene_name",
                                     transcript_id_col="transcript_id") {
  
  n_cpg <- length(cpg_gr)
  stopifnot(length(features) == length(annotation_labels))
  
  # Storage for feature labels and all gene ids/names/transcripts per CpG
  feature_matrix <- matrix(NA_character_, nrow=n_cpg, ncol=length(features))
  gene_id_list      <- vector("list", n_cpg)
  gene_name_list    <- vector("list", n_cpg)
  transcript_id_list<- vector("list", n_cpg)
  
  for (i in seq_along(features)) {
    feat_label <- annotation_labels[i]
    feat_gr    <- features[[i]]
    hits <- findOverlaps(cpg_gr, feat_gr)
    if (length(hits)==0) next
    
    # For each overlap, record feature label and collect attributes
    # hits: query = CpG index, subject = feature index
    for (h in seq_along(queryHits(hits))) {
      idx_cpg <- queryHits(hits)[h]
      idx_feat<- subjectHits(hits)[h]
      # Record this feature label (for multi-hit case)
      feature_matrix[idx_cpg, i] <- feat_label
      
      # Append feature's gene id/name/transcript info to lists
      gene_id_list[[idx_cpg]]        <- c(gene_id_list[[idx_cpg]],      mcols(feat_gr)[[gene_id_col]][idx_feat])
      gene_name_list[[idx_cpg]]      <- c(gene_name_list[[idx_cpg]],    mcols(feat_gr)[[gene_name_col]][idx_feat])
      transcript_id_list[[idx_cpg]]  <- c(transcript_id_list[[idx_cpg]],mcols(feat_gr)[[transcript_id_col]][idx_feat])
    }
  }
  
  # Collapse annotations
  feature_anno   <- apply(feature_matrix, 1, function(row) { s <- na.omit(row); if(length(s)) paste(unique(s), collapse=";") else NA_character_ })
  gene_id_anno   <- sapply(gene_id_list,      function(ids) { s <- na.omit(ids); if(length(s)) paste(unique(s), collapse=";") else NA_character_ })
  gene_name_anno <- sapply(gene_name_list,    function(nms) { s <- na.omit(nms); if(length(s)) paste(unique(s), collapse=";") else NA_character_ })
  trans_id_anno  <- sapply(transcript_id_list,function(ids) { s <- na.omit(ids); if(length(s)) paste(unique(s), collapse=";") else NA_character_ })
  
  mcols(cpg_gr)$annotation              <- feature_anno
  mcols(cpg_gr)$nearest_gene_id         <- gene_id_anno
  mcols(cpg_gr)$nearest_gene_name       <- gene_name_anno
  mcols(cpg_gr)$nearest_transcript_name <- trans_id_anno
  
  return(cpg_gr)
}

features <- list(introns_gr, exons, tss, promoters, UTR5, UTR3, start_codons, stop_codons)
annotation_labels <- c("intron", "exon", "tss", "promoter", "5UTR", "3UTR", "start_codon", "stop_codon")
# Annotate
cpg_gr_auto <- annotate_cpgs_multi_full(cpg_gr, features, annotation_labels)

# 2. Assign "intergenic" to those with no feature overlap
mcols(cpg_gr_auto)$annotation[is.na(mcols(cpg_gr_auto)$annotation)] <- "intergenic"

# 3. For intergenic CpGs, use distanceToNearest for nearest gene attributes
cpgs_intergenic <- cpg_gr_auto[cpg_gr_auto$annotation == "intergenic"]
nearest_hits <- distanceToNearest(cpgs_intergenic, transcripts)
nearest_gene_id <- transcripts$gene_id[subjectHits(nearest_hits)]
nearest_gene_name <- transcripts$gene_name[subjectHits(nearest_hits)]
nearest_transcript_name <- transcripts$transcript_id[subjectHits(nearest_hits)]

# Assign (making sure the assignment lines up)
intergenic_idx <- which(cpg_gr_auto$annotation == "intergenic")
cpg_gr_auto$nearest_gene_id[intergenic_idx][queryHits(nearest_hits)] <- nearest_gene_id
cpg_gr_auto$nearest_gene_name[intergenic_idx][queryHits(nearest_hits)] <- nearest_gene_name
cpg_gr_auto$nearest_transcript_name[intergenic_idx][queryHits(nearest_hits)] <- nearest_transcript_name
# Add distance
cpg_gr_auto$distance_to_gene[intergenic_idx][queryHits(nearest_hits)] <- mcols(nearest_hits)$distance

full_differential_methylation <- as.data.frame(cpg_gr_auto)
full_differential_methylation$distance_to_gene[is.na(full_differential_methylation$distance_to_gene)] <- 0

# Ensure distance_to_gene is numeric
full_differential_methylation$distance_to_gene <- as.numeric(full_differential_methylation$distance_to_gene)

# Logical index for relevant rows
is_intergenic <- full_differential_methylation$annotation == "intergenic" & !is.na(full_differential_methylation$distance_to_gene)

# Determine whether proximal or distal 
full_differential_methylation$annotation[is_intergenic & full_differential_methylation$distance_to_gene > 5e5]  <- "intergenic_distal"
full_differential_methylation$annotation[is_intergenic & full_differential_methylation$distance_to_gene <= 5e5] <- "intergenic_proximal"
