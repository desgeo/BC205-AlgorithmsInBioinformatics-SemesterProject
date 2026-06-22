library(data.table)
library(BASiCS)
library(dplyr)

# Function to read quickly and convert to count matrix
load_and_format <- function(file_path) {
  # Load the data
  df <- fread(file_path, data.table = FALSE)
  rownames(df) <- df[,1]
  counts <- as.matrix(df[,-1])
  
  # Calculate total counts per cell
  total_counts <- colSums(counts)
  
  # Calculate mitochondrial percentage per cell
  mito_genes <- grep("^mt-", rownames(counts), value = TRUE)
  if(length(mito_genes) > 0) {
    mito_counts <- colSums(counts[mito_genes, , drop=FALSE])
    pct_mito <- (mito_counts / total_counts) * 100
  } else {
    pct_mito <- rep(0, ncol(counts))
  }
  
  # QC filter: apply paper's filtering, 
  # total RNA count > 4000 and mitochondrial genes <5%
  keep_cells <- (total_counts > 4000) & (pct_mito < 5)
  counts_filtered <- counts[, keep_cells, drop=FALSE]
  
  # Keep only genes that have at least one count in at least three cells 
  counts_filtered <- counts_filtered[rowSums(counts_filtered > 0) >= 3, ]
  
  return(counts_filtered)
}


# Data loading

# 2nd experiment (full path to server location)
counts_cnt <- load_and_format("../data/raw_counts/cnt_sonkd_raw_counts.csv.gz")
counts_sonkd <- load_and_format("./data/raw_counts/sonKD_raw_counts.csv.gz")


# Find common genes between the 2 files
common_genes_sonkd <- intersect(rownames(counts_cnt), rownames(counts_sonkd))

counts_cnt <- counts_cnt[common_genes_sonkd,]
counts_sonkd <- counts_sonkd[common_genes_sonkd,]


# Create BASiCS items (Tech = FALSE -> regression mode)
Data_cnt <- newBASiCS_Data(Counts = counts_cnt, Tech = FALSE)
Data_sonkd <- newBASiCS_Data(Counts = counts_sonkd, Tech = FALSE)


# Execute MCMC (Markov Chain Monte Carlo)
N_iter <- 3000 # number of total iterations
Burn_in <- 750 # throw first random steps until convergence to real distribution
Thinning <- 10 # because 2 consecutive steps look alike, keep 1 out of 10 samples


print("Running MCMC for Control...")
MCMC_cnt <- BASiCS_MCMC(Data_cnt, N = N_iter, Burn = Burn_in, Thin = Thinning, Regression = TRUE, WithSpikes = FALSE)

saveRDS(MCMC_cnt, "../data/MCMC_objects/MCMC_son_cnt.rds")

print("Running MCMC for SonKD...")
MCMC_sonkd <- BASiCS_MCMC(Data_sonkd, N = N_iter, Burn = Burn_in, Thin = Thinning, Regression = TRUE, WithSpikes = FALSE)

saveRDS(MCMC_sonkd, "../data/MCMC_objects/MCMC_sonkd.rds")

