# =======================================================
# 1. Filter by Coverage: Remove PCR bias and low coverage
# =======================================================
myobj.filt <- filterByCoverage(
  myobj,
  lo.count = NULL,
  lo.perc  = NULL,
  hi.count = NULL,
  hi.perc  = 99.9   # filter out top 0.1% coverage as PCR artifacts
)

# =============================
# 2. Normalize Coverage
# =============================
normalized_obj <- normalizeCoverage(myobj.filt)

# ==============================================================
# 3. Unite Loci: Keep loci present in at least 10 samples/group
# ==============================================================

meth <- unite(normalized_obj, destrand = FALSE, min.per.group = 10L)
cat("Number of CpG sites after unite step:", nrow(meth), "\n")

# (Alternative: Load previously processed object for speed)
# meth <- readRDS("/home/arbya/wrk/dna_methylation/differential_methylation_analysis/meth_filt5_norm_10sample_overlap.rds")

# ===============================================
# 4. CpG-wise Filtering by Methylation Variability
# ===============================================
pm <- percMethylation(meth)
pm[is.na(pm)] <- 0   # NAs set to 0

sds <- matrixStats::rowSds(pm)

# Visual check on SD cut-off
hist(sds, breaks = 100, main = "CpG Methylation SD", xlab = "SD (%)")

# Keep only CpGs with sd > 2%
meth <- meth[sds > 2]
cat("CpG count after SD > 2% filter:", nrow(meth), "\n")

# ===================================
# 5. Remove CpGs Overlapping Known SNPs
# ===================================
# Generated those SNPs from low-pass sequencing data and used awk to only get C to T SNPs
snp_path <- "/home/arbya/wrk/low_pass_WGS_canine_Oct2024/alignment_bwa/deduplicated/gvariants/output/genotypes/c_to_t_positions.txt"
c_to_t_snps <- fread(snp_path, col.names = c("seqnames", "start"))
c_to_t_snps$end <- c_to_t_snps$start
c_to_t_snps_grange <- GRanges(c_to_t_snps)

meth <- meth[!as(meth, "GRanges") %over% c_to_t_snps_grange, ]
cat("CpG count after SNP overlap filter:", nrow(meth), "\n")

# ===============================
# 6. Save Processed Methylation Matrix
# ===============================
meth_save_path <- "/home/arbya/wrk/dna_methylation/differential_methylation_analysis/meth_filt5_norm_10sam_overlap_sds_ctot.rds"
saveRDS(meth, meth_save_path)

# (Optional, for reproducibility: reload to verify)
meth <- readRDS(meth_save_path)

# ===============================
# 7. Tiling: Summarize to Genomic Windows
# ===============================
tiles <- tileMethylCounts(meth,
                          win.size    = 1000,
                          step.size   = 1000,
                          cov.bases   = 5)
cat("Example tiled regions:\n")
print(head(tiles[[1]], 3))

# Save tiles for DMR analysis
tile_save_path <- "/home/arbya/wrk/dna_methylation/differential_methylation_analysis/meth_filt5_norm_10sam_overlap_sds_ctot_dmr.rds"
saveRDS(tiles, tile_save_path)

# ===============================
# 8. Checking data and providing statistics
# ===============================

# Get correlation
getCorrelation(meth,plot=TRUE)

# Let's cluster the samples 
clusterSamples(meth, dist="correlation", method="ward", plot=TRUE)

# Let's do the PCA on this 
PCASamples(meth)

# if the median coverage is between 70-90% then it is considered normal for bulk tissue  
df <- getData(meth)
coverage_cols <- grep("^coverage", colnames(df), value = T)
numCs_cols <- grep("^numCs", colnames(df), value = T)

coverage_matrix <- as.matrix(df[, coverage_cols])
numCs_matrix <- as.matrix(df[, numCs_cols])

meth_percent_matrix <- (numCs_matrix / coverage_matrix) * 100
median(meth_percent_matrix, na.rm = TRUE)
mean(meth_percent_matrix, na.rm = TRUE)
min(meth_percent_matrix, na.rm = TRUE)
max(meth_percent_matrix, na.rm = TRUE)
cat("Step 2 complete: Preprocessed methylation data and tiles saved.\n")
