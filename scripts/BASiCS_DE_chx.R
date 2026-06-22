library(BASiCS)
library(dplyr)

log2_fc_threshold <- log2(1.33)

# Load MCMC result files (full path to server location)
message("Loading MCMC objects...")
MCMC_cnt   <- readRDS('../data/MCMC_objects/MCMC_cnt.rds')
MCMC_chx3h <- readRDS('../data/MCMC_objects/MCMC_chx3.rds')
MCMC_chx6h <- readRDS('../data/MCMC_objects/MCMC_chx6.rds')


# Compare control vs chx 3h
message("Running TestDE for 3h...")
Test_3h <- BASiCS_TestDE(Chain1 = MCMC_cnt, Chain2 = MCMC_chx3h,
                         EpsMu = log2_fc_threshold,
                         EpsDelta = log2_fc_threshold,
                         ProbThresholdM = 0.75,
                         ProbThresholdD = 0.75)


# Compare control vs chx 6h
message("Running TestDE for 6h...")
Test_6h <- BASiCS_TestDE(Chain1 = MCMC_cnt, Chain2 = MCMC_chx6h,
                         EpsMu = log2_fc_threshold,
                         EpsDelta = log2_fc_threshold,
                         ProbThresholdM = 0.75,
                         ProbThresholdD = 0.75)



# ==============================================================================
# Filtering for NOISE (Stable mean, change in overdispersion)
# ==============================================================================

# Tables for mean and dispersion
message("Extracting results...")
mean_3h <- as.data.frame(Test_3h@Results[["Mean"]]@Table)
disp_3h <- as.data.frame(Test_3h@Results[["Disp"]]@Table)
mean_6h <- as.data.frame(Test_6h@Results[["Mean"]]@Table)
disp_6h <- as.data.frame(Test_6h@Results[["Disp"]]@Table)

message("Merging tables...")
res_3h <- inner_join(mean_3h, disp_3h, by = "GeneName")
res_6h <- inner_join(mean_6h, disp_6h, by = "GeneName")


# Filtering for 3h (Stable mean, change in overdispersion)
message("Filtering noise genes...")
# Group2+ = higher in CHX (Chain2), Group1+ = higher in control (Chain1)
enhanced_3h  <- res_3h %>% filter(ResultDiffMean == "NoDiff" & ResultDiffDisp == "Group2+") %>% pull(GeneName)
repressed_3h <- res_3h %>% filter(ResultDiffMean == "NoDiff" & ResultDiffDisp == "Group1+") %>% pull(GeneName)

# Filtering for 6h
enhanced_6h  <- res_6h %>% filter(ResultDiffMean == "NoDiff" & ResultDiffDisp == "Group2+") %>% pull(GeneName)
repressed_6h <- res_6h %>% filter(ResultDiffMean == "NoDiff" & ResultDiffDisp == "Group1+") %>% pull(GeneName)


# Find common genes for 3h and 6h (enhanced and repressed separately)
FINAL_noise_enhanced_CHX  <- intersect(enhanced_3h, enhanced_6h)
FINAL_noise_repressed_CHX <- intersect(repressed_3h, repressed_6h)


# Save results to txt files
writeLines(FINAL_noise_enhanced_CHX,  "../data/gene_lists/final_noise_enhanced_genes_CHX.txt")
writeLines(FINAL_noise_repressed_CHX, "../data/gene_lists/final_noise_repressed_genes_CHX.txt")

cat(length(FINAL_noise_enhanced_CHX),  "noise-enhanced genes found.\n")
cat(length(FINAL_noise_repressed_CHX), "noise-repressed genes found.\n")



# ==============================================================================
# Filtering for MEAN EXPRESSION (Up, Down & Unregulated)
# ==============================================================================
message("Filtering mean expression genes...")

# --- 3h ---
mean_up_3h        <- res_3h %>% filter(ResultDiffMean == "Group2+") %>% pull(GeneName)
mean_down_3h      <- res_3h %>% filter(ResultDiffMean == "Group1+") %>% pull(GeneName)
mean_unregulated_3h <- res_3h %>% filter(ResultDiffMean == "NoDiff")   %>% pull(GeneName)

# --- 6h ---
mean_up_6h        <- res_6h %>% filter(ResultDiffMean == "Group2+") %>% pull(GeneName)
mean_down_6h      <- res_6h %>% filter(ResultDiffMean == "Group1+") %>% pull(GeneName)
mean_unregulated_6h <- res_6h %>% filter(ResultDiffMean == "NoDiff")   %>% pull(GeneName)

# --- Common genes (Intersection 3h και 6h) ---
FINAL_mean_up_CHX          <- intersect(mean_up_3h, mean_up_6h)
FINAL_mean_down_CHX        <- intersect(mean_down_3h, mean_down_6h)
FINAL_mean_unregulated_CHX <- intersect(mean_unregulated_3h, mean_unregulated_6h)

# Save results to txt files
writeLines(FINAL_mean_up_CHX,          "../data/gene_lists/final_mean_up_genes_CHX.txt")
writeLines(FINAL_mean_down_CHX,        "../data/gene_lists/final_mean_down_genes_CHX.txt")
writeLines(FINAL_mean_unregulated_CHX, "../data/gene_lists/final_mean_unregulated_genes_CHX.txt")

cat(length(FINAL_mean_up_CHX),          "mean up-regulated genes found.\n")
cat(length(FINAL_mean_down_CHX),        "mean down-regulated genes found.\n")
cat(length(FINAL_mean_unregulated_CHX), "mean unregulated (stable) genes found.\n")
