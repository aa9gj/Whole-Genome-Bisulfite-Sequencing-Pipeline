# 1. Read Methylation Data
# ========================
myobj <- methRead(
  file.list,
  sample.id = c("young_1", "old_1", "young_2", "old_2", "young_3", "old_3", 
                "young_4", "young_5", "young_6", "young_7", "young_8", "old_4", 
                "old_5", "old_6", "old_7", "old_8", "old_9", "old_10", "old_11", 
                "young_9", "old_12", "old_13", "old_14", "old_15", "young_10", 
                "old_16", "old_17", "young_11", "young_12", "young_13", "young_14", 
                "young_15", "young_16", "young_17", "young_18", "old_18", 
                "young_19", "old_19", "young_20", "old_20"),
  pipeline    = "bismarkCoverage",
  assembly    = "canfam4",
  treatment   = c(0, 1, 0, 1, 0, 1, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 1),
  context     = "CpG",
  header      = FALSE,
  mincov      = 5
)

## Most of QC is done on the command line and this is just a double check 
# Get a histogram of the methylation percentage per sample
# Here for sample 1
getMethylationStats(myobj.filt[[1]], plot=TRUE, both.strands=FALSE)
lapply(myobj, function(x) getMethylationStats(x, plot = TRUE, both.strands = FALSE))

# Access coverage
coverage <- myobj[[1]]$coverage
# Plot
ggplot(cov_df, aes(x=coverage)) +
  geom_histogram(binwidth=1, fill="steelblue", color="black") +
  scale_x_continuous(limits=c(0, 50)) +  # You can change 50 to 100 if needed
  labs(title="Coverage Distribution", x="Coverage (X)", y="Number of CpGs") +
  theme_minimal()
