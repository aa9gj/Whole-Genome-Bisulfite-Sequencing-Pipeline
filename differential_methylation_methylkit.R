## Taking notes from the following resources 
# https://nbis-workshop-epigenomics.readthedocs.io/en/latest/content/tutorials/methylationSeq/Seq_Tutorial.html#datasets)
# https://www.bioconductor.org/packages/devel/bioc/vignettes/methylKit/inst/doc/methylKit.html#:~:text=methylKit%20comes%20with%20a%20simple,to%20normalize%20coverage%20between%20samples.
.libPaths("/software/R/4.4.0/lib/R/library")
# install_version("data.table", version = "1.16")  # for example, or any version compatible with `methylKit`
library("data.table")
library("methylKit")
library("genomation")
library("GenomicRanges")
library("tidyverse")
library("dplyr")
library("tidyr")
library("lubridate")
library("ggplot2")

setwd("/data/Genetics/cfam_WGBS_young_vs_old_jan2025/analysis_results_from_shared_to_increase_space/bismark_run_bonafide_and_fa_only_032025/meth_extractor_res")
# Create the file list with full paths
# remove bomber beagle due to problematic PCA (file 15), we might also have to move Tiny-tim-bot (old_15, sample 24), nope keep all 40 

file.list <- list(
  "HPET103-0001_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0002_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0003_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0004_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0005_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0006_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0007_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0008_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0009_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0010_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0011_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0012_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0013_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0014_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0015_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0016_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0017_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0018_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0019_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0020_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0021_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0022_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0023_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0025_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0025_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0026_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0027_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0028_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0029_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0030_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0031_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0032_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0033_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0034_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0035_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0036_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0037_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0038_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0039_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz",
  "HPET103-0040_R1_combined_val_1_bismark_hisat2_pe.deduplicated.bismark.cov.gz"
)

# Optionally, ensure these files exist in your directory
sapply(file.list, file.exists)

# we need to get sample info and age information
sample_info <- read.table("/home/arbya/shared-folder/arby/wrk/dna_methylation/differential_methylation_analysis/dna_methylation_sample_sheet.txt")
canine_metadata_snowflake <- fread("/data/Genetics/cfam_WGBS_young_vs_old_jan2025/analysis_results_from_shared_to_increase_space/bismark_run_bonafide_and_fa_only_032025/meth_extractor_res/canine_metadata.tsv")
canine_metadata_snowflake$animal_name <- gsub(" ", "-", canine_metadata_snowflake$animal_name)
canine_metadata_snowflake <- canine_metadata_snowflake %>%
  unite("combined_column", animal_name, tattoo_number, sep = "-")

animal_metadata_full <- inner_join(canine_metadata_snowflake, sample_info, by = c("combined_column" = "V2"))

animal_metadata_full <- animal_metadata_full %>% select(c("combined_column", "gender", "birth_date", "V1", "V3"))
colnames(animal_metadata_full) <- c("animal", "sex", "dob", "test_number", "eremid_id")
animal_metadata_full <- animal_metadata_full %>% arrange(eremid_id)
# get age at time of collecion 
reference_date <- as.Date("2023-06-01")
# Calculate the date differential
animal_metadata_full$age_at_collection <- round(as.numeric(difftime(reference_date, animal_metadata_full$dob, units = "days")) / 365.25)
animal_metadata_full$treatment <- ifelse(animal_metadata_full$age_at_collection < 7, 0, 1)

df <- animal_metadata_full %>%
  group_by(treatment) %>%
  mutate(sample.id = paste0(if_else(treatment == 0, "young_", "old_"), row_number())) %>%
  ungroup()

# Confirm this list and the treatments etc
files <- list.files(pattern = "*.cov")
sample_ids <- df$eremid_id
sample_cat <- df$sample.id
treatment <- df$treatment

for (i in seq_along(files)) {
  cat("File:", files[i], "Sample_id:", sample_ids[i], "Cat:", sample_cat[i],"Treatment:", treatment[i], "\n")
}

myobj <- methRead(file.list, 
                  sample.id=list("young_1", "old_1", "young_2", "old_2", "young_3", "old_3", 
                                   "young_4", "young_5", "young_6", "young_7", "young_8", "old_4", 
                                   "old_5", "old_6", "old_7", "old_8", "old_9", "old_10", "old_11", 
                                   "young_9", "old_12", "old_13", "old_14", "old_15", "young_10", 
                                   "old_16", "old_17", "young_11", "young_12", "young_13", "young_14", 
                                   "young_15", "young_16", "young_17", "young_18", "old_18", 
                                   "young_19", "old_19", "young_20", "old_20"),
                  pipeline = "bismarkCoverage",
                  assembly="canfam4",
                  treatment=c(0, 1, 0, 1, 0, 1, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 1),
                  context = "CpG",
                  header = FALSE,
                  mincov = 10)

# filter coverage to remove PCR bias high coverage CpGs and low count reads (< 5)
myobj.filt <- filterByCoverage(myobj,
                               lo.count=10,
                               lo.perc=NULL,
                               hi.count=NULL,
                               hi.perc=99.9)


# Get a histogram of the methylation percentage per sample
# Here for sample 1
getMethylationStats(myobj.filt[[1]], plot=TRUE, both.strands=FALSE)

lapply(myobj, function(x) getMethylationStats(x, plot = TRUE, both.strands = FALSE))

# Access coverage
coverage <- myobj.filt[[1]]$coverage

# Create a data frame
cov_df <- data.frame(coverage=coverage)

# Plot
ggplot(cov_df, aes(x=coverage)) +
  geom_histogram(binwidth=1, fill="steelblue", color="black") +
  scale_x_continuous(limits=c(0, 50)) +  # You can change 50 to 100 if needed
  labs(title="Coverage Distribution", x="Coverage (X)", y="Number of CpGs") +
  theme_minimal()

# normalize methylation (just in case), this should help with stats
normalized_obj <- normalizeCoverage(myobj.filt)
nrow(normalized_obj)

# Global Methylation. I kept all the CpGs for now, becuase I am trying to reduce the number of tests by removing non-variable CpGs
meth <- methylKit::unite(normalized_obj, destrand=FALSE, min.per.group = 10L)
nrow(meth)

saveRDS(meth, "/data/Genetics/cfam_WGBS_young_vs_old_jan2025/analysis_results_from_shared_to_increase_space/bismark_run_bonafide_and_fa_only_032025/meth_extractor_res/meth_filt_norm_10sample_overlap.rds")

# Get correlation
getCorrelation(meth,plot=TRUE)

# Let's cluster the samples 
clusterSamples(meth, dist="correlation", method="ward", plot=TRUE)

# Let's do the PCA on this 
PCASamples(meth)

# Test for differential methylation... This might take a few minutes.
myDiff <- calculateDiffMeth(meth,
                            overdispersion = "shrinkMN",
                            adjust="BH",
                            mc.cores = 4)

saveRDS(meth, "/data/Genetics/cfam_WGBS_young_vs_old_jan2025/analysis_results_from_shared_to_increase_space/bismark_run_bonafide_and_fa_only_032025/meth_extractor_res/meth_10sample_overlap_shrinkMN_4cores_0429.rds")

meth <- readRDS("/data/Genetics/cfam_WGBS_young_vs_old_jan2025/analysis_results_from_shared_to_increase_space/bismark_run_bonafide_and_fa_only_032025/meth_extractor_res/meth_10sample_overlap_MN_16cores.rds")
# load the one without bomber beagle
meth <- readRDS("/data/Genetics/cfam_WGBS_young_vs_old_jan2025/analysis_results_from_shared_to_increase_space/bismark_run_bonafide_and_fa_only_032025/meth_extractor_res/meth_10sample_removeold7_overlap_MN_16cores.rds")

# if the median coverage is between 70-90% then it is considered normal for bulk tissue  
df <- getData(meth)
coverage_cols <- grep("^coverage", colnames(df), value = T)
numCs_cols <- grep("^numCs", colnames(df), value = T)

coverage_matrix <- as.matrix(df[, coverage_cols])
numCs_matrix <- as.matrix(df[, numCs_cols])

meth_percent_matrix <- (numCs_matrix / coverage_matrix) * 100
median(meth_percent_matrix, na.rm = TRUE)
# # give the locations of 2 example SNPs
# mut <- GRanges(seqnames=c("chr1","chr18"),
#                ranges=IRanges(start=c(3020690, 9853326),
#                               end=c(3020690,9853326)))
# 
# # select CpGs that do not overlap with mutations
# meth <- meth[!as(meth,"GRanges") %over% mut, ]

# getCorrelation(meth,plot=TRUE)
# clusterSamples(meth, dist="correlation", method="ward", plot=TRUE)

PCASamples(meth)

meth@treatment <- as.integer(meth@treatment)

parallel::detectCores()

# remove large objects to free up memory 
rm(df)
# Test for differential methylation... This might take a few minutes.
myDiff <- calculateDiffMeth(meth,
                            overdispersion = "MN",
                            adjust="BH",
                            mc.cores = 4)


saveRDS(myDiff, "/data/Genetics/cfam_WGBS_young_vs_old_jan2025/analysis_results_from_shared_to_increase_space/bismark_run_bonafide_and_fa_only_032025/meth_extractor_res/diffmeth_5sample_overlap_MN_16cores.rds")

myDiff <- readRDS("/data/Genetics/cfam_WGBS_young_vs_old_jan2025/analysis_results_from_shared_to_increase_space/bismark_run_bonafide_and_fa_only_032025/meth_extractor_res/diffmeth_10sample_overlap_MN_16cores.rds")

## Let's set the stringency and provide a list of the results that we can use
# Least stringent (shrinkMN, FDR = 0.1), medium stringent (MN, FDR = 0.1), most stringent (MN, FDR = 0.05) 
df <- getData(myDiff)
df_sig <- df[df$qvalue < 0.1, ]
nrow(df_sig)

# For significant p-values
dmr_gr <- GRanges(
  seqnames = df_sig$chr, 
  ranges = IRanges(start = df_sig$start, end = df_sig$end),
  strand = "*", 
  methyl_dff = df_sig$meth.diff, 
  qvalue = df_sig$qvalue, 
  pvalue = df_sig$pvalue
)

# Simple volcano plot to get an overview of differential methylation
#plot(myDiff$meth.diff, -log10(myDiff$qvalue))
#abline(v=0)

# map those cpgs onto genes
gtf <- rtracklayer::import("/home/arbya/shared-folder/arby/wrk/bulk_RNAseq/dog_genome_reference/ensembl/Canis_lupus_familiaris.ROS_Cfam_1.0.106.gtf")
genes <- gtf[gtf$type == "gene"]


overlaps <- findOverlaps(dmr_gr, genes)

dmrs_matched <- dmr_gr[queryHits(overlaps)]
genes_matched <- genes[subjectHits(overlaps)]

overlap_df <- data.frame(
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

unknown_id <- overlap_df[is.na(overlap_df$gene_name), ]
unknown_id <- as.data.frame(unique(unknown_id$gene_id))
colnames(unknown_id) <- "gene_id"
write.table(unknown_id, "/home/arbya/shared-folder/arby/wrk/dna_methylation/differential_methylation_analysis/unknown_ids.txt", quote = F, row.names = F)

unknown_ids_converted <- fread("/home/arbya/shared-folder/arby/wrk/dna_methylation/differential_methylation_analysis/unknown_ids_converted_orthodb.tsv")

# Bring them together
overlap_final <- overlap_df %>% 
  left_join(unknown_ids_converted %>% select(gene_id, gene_name), by = "gene_id", suffix = c("", "_df2")) %>%
  mutate(gene_name = coalesce(gene_name, gene_name_df2)) %>% 
  select(-gene_name_df2)

length(unique(overlap_final$gene_name))

# Let's annotate our findings

exons <- gtf[gtf$type == "exon"]
exons$type <- "exon"
genes <- gtf[gtf$type == "gene"]
tss <- resize(genes, width = 1, fix = "start")
tss$type <- "tss"
promoters <- promoters(genes, upstream = 2000, downstream = 500)
promoters$type <- "promoter"

exons_by_gene <- split(exons, exons$gene_id)
genes_gr <- unlist(split(genes, genes$gene_id))
introns_by_gene <- psetdiff(genes_gr, exons_by_gene)

# checked the introns and they work, awesome
gene_id <- names(introns_by_gene)[5]
introns_by_gene[[gene_id]]
exons_by_gene[[gene_id]]
genes[genes$gene_id == gene_id]

# flatten the introns for overlap 
introns_flat <- unlist(introns_by_gene, use.names = F)
introns_flat$type <- "intron"

# Let's do all the overlaps
gene_regions <- c(exons, introns_flat, tss, promoters)
overlaps <- findOverlaps(dmr_gr, gene_regions)

dmr_gr$in_promoter <- countOverlaps(dmr_gr, promoters) > 0
dmr_gr$in_tss <- countOverlaps(dmr_gr, tss) > 0
dmr_gr$in_exon <- countOverlaps(dmr_gr, exons) > 0
dmr_gr$in_intron <- countOverlaps(dmr_gr, introns_flat) > 0
dmr_gr$annotation <- "intergenic"
dmr_gr$annotation[dmr_gr$in_intron] <- "intron"
dmr_gr$annotation[dmr_gr$in_exon] <- "exon"
dmr_gr$annotation[dmr_gr$in_tss] <- "tss"
dmr_gr$annotation[dmr_gr$in_promoter] <- "promoter"

table(dmr_gr$annotation)

dmr_gr$nearest_gene_id <- NA_character_
dmr_gr$nearest_gene_name <- NA_character_
dmr_gr$distance_to_gene <- NA_character_

cpgs_intergenic <- dmr_gr[dmr_gr$annotation == "intergenic"]
nearest_hits <- distanceToNearest(cpgs_intergenic, genes)
nearest_gene_id <- genes$gene_id[subjectHits(nearest_hits)]
nearest_gene_name <- genes$gene_name[subjectHits(nearest_hits)]

dmr_gr$nearest_gene_id[which(dmr_gr$annotation == "intergenic")]   <- nearest_gene_id
dmr_gr$nearest_gene_name[which(dmr_gr$annotation == "intergenic")] <- nearest_gene_name
dmr_gr$distance_to_gene[which(dmr_gr$annotation == "intergenic")]  <- mcols(nearest_hits)$distance

cpgs_exons <- dmr_gr[dmr_gr$annotation == "exon"]
nearest_hits <- findOverlaps(cpgs_exons, genes)
nearest_gene_id <- genes$gene_id[subjectHits(nearest_hits)]
nearest_gene_name <- genes$gene_name[subjectHits(nearest_hits)]
dmr_gr$nearest_gene_id[which(dmr_gr$annotation == "exon")]   <- nearest_gene_id
dmr_gr$nearest_gene_name[which(dmr_gr$annotation == "exon")] <- nearest_gene_name

cpgs_introns <- dmr_gr[dmr_gr$annotation == "intron"]
nearest_hits <- findOverlaps(cpgs_introns, genes)
nearest_gene_id <- genes$gene_id[subjectHits(nearest_hits)]
nearest_gene_name <- genes$gene_name[subjectHits(nearest_hits)]
dmr_gr$nearest_gene_id[which(dmr_gr$annotation == "intron")]   <- nearest_gene_id
dmr_gr$nearest_gene_name[which(dmr_gr$annotation == "intron")] <- nearest_gene_name

cpgs_promoters <- dmr_gr[dmr_gr$annotation == "promoter"]
nearest_hits <- findOverlaps(cpgs_promoters, genes)
nearest_gene_id <- genes$gene_id[subjectHits(nearest_hits)]
nearest_gene_name <- genes$gene_name[subjectHits(nearest_hits)]
dmr_gr$nearest_gene_id[which(dmr_gr$annotation == "promoter")]   <- nearest_gene_id
dmr_gr$nearest_gene_name[which(dmr_gr$annotation == "promoter")] <- nearest_gene_name

full_differential_methylation <- as.data.frame(dmr_gr)
full_differential_methylation[full_differential_methylation$annotation == "intron",]
full_differential_methylation$distance_to_gene[is.na(full_differential_methylation$distance_to_gene)] <- 0
write.table(full_differential_methylation, "/home/arbya/shared-folder/arby/wrk/dna_methylation/differential_methylation_analysis/full_differential_methylation", quote = F, row.names = F, sep = "\t")

overlap_df_down <- dplyr::filter(overlap_df, overlap_df$meth_diff < 0)
overlap_df_up <- dplyr::filter(overlap_df, overlap_df$meth_diff > 0)

length(unique(overlap_df_down$gene_id))
length(unique(overlap_df_up$gene_id))

overlaps_df <- as.data.frame(overlaps)
filter(dmrs_matched, meth_diff > 0)

genes_matched
length(unique(genes_matched$gene_id))

# Using nearest genes isn't even worth it since the number is not that much different. But we should look into what pathways are changing 
nearest_idx <- nearest(dmr_gr, genes)
nearest_genes<- genes[nearest_idx]

distances <- distanceToNearest(dmr_gr, genes)
nearest_distances <- mcols(distances)$distance

# Combine info into a dataframe
results <- data.frame(
  DMR_chr=seqnames(dmr_gr),
  DMR_start=start(dmr_gr),
  DMR_end=end(dmr_gr),
  nearest_gene=nearest_genes$gene_name,
  gene_chr=seqnames(nearest_genes),
  gene_start=start(nearest_genes),
  gene_end=end(nearest_genes),
  distance=nearest_distances
)

unique(results$nearest_gene)

# Alright well now let's makes sure we have DMRs instead of CpGs so we can have less multiple hypothesis tests and more biologically relevant information 

# tiles_meth <- tileMethylCounts(meth, win.size = 1000, step.size = 1000, cov.bases = 10)
# 
# tiles_diff <- calculateDiffMeth(tiles_meth,
#                             overdispersion = "shrinkMN",
#                             adjust="BH",
#                             mc.cores = 4)
# 
# df <- getData(tiles_diff)
# 
# df_sig <- df[df$qvalue < 0.05, ]
# nrow(df_sig)




# get hyper methylated bases and order by qvalue
myDiff10p.hyper <- getMethylDiff(myDiff,
                                 difference=10,
                                 qvalue=0.1,
                                 type="hyper")

myDiff10p.hyper <- myDiff10p.hyper[order(myDiff10p.hyper$qvalue),]

# get hypo methylated bases and order by qvalue
myDiff10p.hypo <- getMethylDiff(myDiff,
                                difference=10,
                                qvalue=0.1,
                                type="hypo")
myDiff10p.hypo <- myDiff10p.hypo[order(myDiff10p.hypo$qvalue),]

# get all differentially methylated bases and order by qvalue
myDiff10p <- getMethylDiff(myDiff,
                           difference=10,
                           qvalue=0.1)
myDiff10p <- myDiff10p[order(myDiff10p$qvalue),]
