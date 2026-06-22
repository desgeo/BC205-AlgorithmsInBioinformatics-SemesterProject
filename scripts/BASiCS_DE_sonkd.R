library(BASiCS)
library(dplyr)

log2_fc_threshold <- log2(1.33)

# Load MCMC result files (full path to server location)
message("Loading MCMC objects...")
MCMC_cnt   <- readRDS('../data/MCMC_objects/MCMC_son_cnt.rds')
MCMC_sonkd <- readRDS('../data/MCMC_objects/MCMC_sonkd.rds')


# Compare control vs SonKD
message("Running TestDE for SonKD...")
Test_sonkd <- BASiCS_TestDE(Chain1 = MCMC_cnt, Chain2 = MCMC_sonkd,
                         EpsMu = log2_fc_threshold,
                         EpsDelta = log2_fc_threshold,
                         ProbThresholdM = 0.75,
                         ProbThresholdD = 0.75)



# ==============================================================================
# Filtering for NOISE (Stable mean, change in overdispersion)
# ==============================================================================

# Tables for mean and dispersion
message("Extracting results...")
mean_sonkd <- as.data.frame(Test_sonkd@Results[["Mean"]]@Table)
disp_sonkd <- as.data.frame(Test_sonkd@Results[["Disp"]]@Table)

message("Merging tables...")
res_sonkd <- inner_join(mean_sonkd, disp_sonkd, by = "GeneName")


# Filtering for 3h (Stable mean, change in overdispersion)
message("Filtering noise genes...")
# Group2+ = higher in CHX (Chain2), Group1+ = higher in control (Chain1)
enhanced_sonkd  <- res_sonkd %>% filter(ResultDiffMean == "NoDiff" & ResultDiffDisp == "Group2+") %>% pull(GeneName)
repressed_sonkd <- res_sonkd %>% filter(ResultDiffMean == "NoDiff" & ResultDiffDisp == "Group1+") %>% pull(GeneName)


# Save results to txt files
writeLines(enhanced_sonkd,  "../data/gene_lists/final_noise_enhanced_genes_sonkd.txt")
writeLines(repressed_sonkd, "../data/gene_lists/final_noise_repressed_genes_sonkd.txt")

cat(length(enhanced_sonkd),  "noise-enhanced genes found.\n")
cat(length(repressed_sonkd), "noise-repressed genes found.\n")



# ==============================================================================
# Filtering for MEAN EXPRESSION (Up, Down & Unregulated)
# ==============================================================================
message("Filtering mean expression genes...")

# --- SonKD ---
mean_up_sonkd        <- res_sonkd %>% filter(ResultDiffMean == "Group2+") %>% pull(GeneName)
mean_down_sonkd      <- res_sonkd %>% filter(ResultDiffMean == "Group1+") %>% pull(GeneName)
mean_unregulated_sonkd <- res_sonkd %>% filter(ResultDiffMean == "NoDiff")   %>% pull(GeneName)

# Save results to txt files
writeLines(mean_up_sonkd,          "../data/gene_lists/final_mean_up_genes_sonkd.txt")
writeLines(mean_down_sonkd,        "../data/gene_lists/final_mean_down_genes_sonkd.txt")
writeLines(mean_unregulated_sonkd, "../data/gene_lists/final_mean_unregulated_genes_sonkd.txt")

cat(length(mean_up_sonkd),          "mean up-regulated genes found.\n")
cat(length(mean_down_sonkd),        "mean down-regulated genes found.\n")
cat(length(mean_unregulated_sonkd), "mean unregulated (stable) genes found.\n")
